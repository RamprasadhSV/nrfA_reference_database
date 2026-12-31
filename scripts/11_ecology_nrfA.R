# 11_ecology_nrfA.R
# Step 8: what shapes the nrfA (DNRA) community in these soils?
#
# The same questions as the paper asked for 16S, now for the nrfA gene:
#   a. Diversity: does nrfA Shannon diversity differ between sites, rotations and
#      fertiliser levels? (rarefied counts, 100 rarefactions, fixed seed;
#      ANOVA per site on rotation x fertilisation, as for the qPCR genes in Table S4)
#   b. Composition: how much of the nrfA community variation is explained by site,
#      rotation and fertilisation? PERMANOVA (adonis2) on Aitchison distance
#      (CLR of counts + 1), the version that matched the paper for 16S.
#      Rotation and fertilisation are tested within sites (strata = site).
#   c. Links to the N cycle: per site, is nrfA composition related to C:NO3-, nitrate,
#      pH and total C (envfit on a PCA)? Is nrfA diversity related to the qPCR
#      nrfA abundance and the nrfA:nir ratio (Spearman)?
#   d. Who: best-hit phylum and clade per rotation and site. Note: only about 40 %
#      of reads can be named to phylum with confidence (step 4); the best-hit phylum
#      of the rest is shown separately and is a hint, not a name.
#
# Input : database/nrfA_refdb.sqlite (tables from 09), results/asv_table_nrfA.csv,
#         data/metadata/sample_data.csv
# Output: results/ecology_*.csv, results/figures/ecology_*.png
#
# Run in RStudio (nrfA_reference_db project): source("scripts/11_ecology_nrfA.R", echo = TRUE)

library(DBI)
library(vegan)
set.seed(2026)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

# Data ------------------------------------------------------------------------------
counts <- t(read.csv("results/asv_table_nrfA.csv", row.names = 1, check.names = FALSE))
rownames(counts) <- sub("_nrfA$", "", rownames(counts))
meta <- read.csv("data/metadata/sample_data.csv")
meta <- meta[match(rownames(counts), meta$Sample), ]
meta$site <- factor(meta$Site, levels = c("R", "S", "L"), labels = c("Röbäcksdalen", "Säby", "Lönnstorp"))
meta$rotation <- factor(meta$Rotation.1, levels = c("Cereal", "Cereal_straw", "Ley"))
meta$fert <- factor(meta$Fertilization_code, levels = c("Zero", "Low", "Medium", "High"))
meta$nrfA_nir <- meta$nrfA_MOD_dw / (meta$nirK_dw + meta$nirS_dw)
stopifnot(!any(is.na(meta$Sample)))

# a. Diversity ------------------------------------------------------------------------
depth <- min(rowSums(counts))
cat("Rarefying to", depth, "reads per sample (smallest sample), 100 times\n")
rar <- suppressWarnings(lapply(1:100, function(i) rrarefy(counts, depth)))   # "smallest count is 2" is expected
meta$shannon <- rowMeans(sapply(rar, diversity))
meta$richness <- rowMeans(sapply(rar, specnumber))

cat("\nMean nrfA Shannon by site and rotation:\n")
print(round(tapply(meta$shannon, list(meta$site, meta$rotation), mean), 2))

aov_tab <- do.call(rbind, lapply(levels(meta$site), function(s) {
  d <- meta[meta$site == s, ]
  a <- summary(aov(shannon ~ rotation * fert, data = d))[[1]]
  data.frame(site = s, term = trimws(rownames(a))[1:3], F = round(a$`F value`[1:3], 2),
             p = signif(a$`Pr(>F)`[1:3], 3))
}))
cat("\nANOVA of nrfA Shannon per site:\n"); print(aov_tab, row.names = FALSE)
write.csv(aov_tab, "results/ecology_shannon_anova.csv", row.names = FALSE)

png("results/figures/ecology_shannon.png", width = 1800, height = 900, res = 200)
par(mar = c(5, 4.5, 2, 1))
boxplot(shannon ~ rotation + site, data = meta, col = c("#E07B6A", "#3DAA5C", "#5B8FD9"),
        las = 2, xlab = "", ylab = "nrfA Shannon (rarefied)", names = rep(c("Cereal", "Cereal+straw", "Ley"), 3),
        cex.axis = 0.8)
mtext(levels(meta$site), side = 3, at = c(2, 5, 8), line = 0.3)
abline(v = c(3.5, 6.5), lty = 3)
dev.off()

# b. Composition: PERMANOVA on Aitchison distance ----------------------------------------
keep_asv <- colSums(counts > 0) >= 2                    # ASVs seen in at least 2 samples
clr <- log(counts[, keep_asv] + 1)
clr <- clr - rowMeans(clr)
d_ait <- dist(clr)
perm <- rbind(
  data.frame(model = "site", as.data.frame(adonis2(d_ait ~ site, data = meta, permutations = 999))[1, ]),
  data.frame(model = "rotation within site",
             as.data.frame(adonis2(d_ait ~ site + rotation, data = meta, by = "terms",
                                   permutations = how(blocks = meta$site, nperm = 999)))[2, ]),
  data.frame(model = "fertilisation within site and rotation",
             as.data.frame(adonis2(d_ait ~ site + rotation + fert, data = meta, by = "terms",
                                   permutations = how(blocks = meta$site, nperm = 999)))[3, ]))
perm$R2 <- round(perm$R2, 3)
cat("\nPERMANOVA, nrfA community (Aitchison distance):\n")
print(perm[, c("model", "R2", "F", "Pr..F.")], row.names = FALSE)
write.csv(perm, "results/ecology_permanova.csv", row.names = FALSE)

# c. Links to soil chemistry and functional genes, per site --------------------------
env_vars <- c("C_NO3", "NO3_mg_kg", "NH4_mg_kg", "pH", "tot_C_perc")
env_res <- list(); pca_var <- list()
png("results/figures/ecology_pca.png", width = 2400, height = 800, res = 200)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 2, 1))
for (s in levels(meta$site)) {
  idx <- meta$site == s
  x <- clr[idx, colSums(counts[idx, keep_asv] > 0) >= 2]
  pca <- rda(x)
  ev <- round(100 * pca$CA$eig[1:2] / sum(pca$CA$eig), 1)
  pca_var[[s]] <- data.frame(site = s, PC1 = ev[1], PC2 = ev[2])
  ef <- envfit(pca, meta[idx, env_vars], permutations = 999, na.rm = TRUE)
  env_res[[s]] <- data.frame(site = s, variable = names(ef$vectors$r),
                             r2 = round(ef$vectors$r, 3), p = ef$vectors$pvals)
  sc <- scores(pca, display = "sites")
  plot(sc, col = c("#E07B6A", "#3DAA5C", "#5B8FD9")[meta$rotation[idx]], pch = 19,
       xlab = paste0("PC1 (", ev[1], " %)"), ylab = paste0("PC2 (", ev[2], " %)"), main = s)
  plot(ef, p.max = 0.05, col = "grey20", cex = 0.8)
  if (s == "Röbäcksdalen") legend("topleft", legend = levels(meta$rotation), pch = 19, bty = "n", cex = 0.8,
                                  col = c("#E07B6A", "#3DAA5C", "#5B8FD9"))
}
dev.off()
env_res <- do.call(rbind, env_res)
cat("\nPCA of nrfA community per site, % variance on PC1 and PC2:\n"); print(do.call(rbind, pca_var), row.names = FALSE)
cat("\nenvfit (soil variables vs nrfA community, per site):\n"); print(env_res, row.names = FALSE)
write.csv(env_res, "results/ecology_envfit.csv", row.names = FALSE)

cors <- do.call(rbind, lapply(levels(meta$site), function(s) {
  d <- meta[meta$site == s, ]
  do.call(rbind, lapply(c("C_NO3", "nrfA_MOD_dw", "nrfA_nir"), function(v) {
    ct <- suppressWarnings(cor.test(d$shannon, d[[v]], method = "spearman"))
    data.frame(site = s, variable = v, rho = round(unname(ct$estimate), 2), p = signif(ct$p.value, 3))
  }))
}))
cat("\nSpearman: nrfA Shannon vs C:NO3, qPCR nrfA copies and nrfA:nir, per site:\n"); print(cors, row.names = FALSE)
write.csv(cors, "results/ecology_spearman.csv", row.names = FALSE)

# d. Who is there --------------------------------------------------------------------
con <- dbConnect(RSQLite::SQLite(), "database/nrfA_refdb.sqlite")
who <- dbGetQuery(con, "
  SELECT c.sample, h.clade, h.phylum AS phylum_confident, g.phylum_gtdb AS phylum_best_hit, c.reads
  FROM asv_count c JOIN asv_hit h USING (asv_id)
  JOIN protein p ON p.seq_id = h.best_hit JOIN genome g ON g.accession = p.accession")
dbDisconnect(con)
who <- merge(who, data.frame(sample = meta$Sample, site = meta$site, rotation = meta$rotation), by = "sample")
tot <- tapply(who$reads, who$sample, sum)
who$rel <- who$reads / tot[who$sample]
summ <- function(col) {
  a <- aggregate(rel ~ get(col) + site + rotation, data = who, FUN = sum)
  names(a)[1] <- col
  a$rel <- a$rel / 16                                 # 16 plots per site and rotation
  a$percent <- round(100 * a$rel, 1)
  a[order(a$site, a$rotation, -a$percent), c(col, "site", "rotation", "percent")]
}
by_conf <- summ("phylum_confident"); by_best <- summ("phylum_best_hit"); by_clade <- summ("clade")
write.csv(by_conf, "results/ecology_phylum_confident.csv", row.names = FALSE)
write.csv(by_best, "results/ecology_phylum_best_hit.csv", row.names = FALSE)
write.csv(by_clade, "results/ecology_clade.csv", row.names = FALSE)
top <- names(sort(tapply(who$rel, who$phylum_best_hit, sum), decreasing = TRUE))[1:6]
cat("\nBest-hit phylum (a hint, not a confident name), mean % of reads per site and rotation:\n")
wide <- with(by_best[by_best$phylum_best_hit %in% top, ],
             tapply(percent, list(paste(site, rotation), phylum_best_hit), sum))
print(round(wide, 1))

cat("\nWritten: results/ecology_*.csv and results/figures/ecology_shannon.png, ecology_pca.png\n")
