# 10_check_samples.R
# Step 7: check the results on the real ("unknown") samples.
#
# Unknown samples have no right answer, so the checks are indirect:
#   a. Did the reads behave like nrfA? Share of reads in ASVs with a correct reading
#      frame and no stop codon (from 08), and share named NrfA by the database (from 09).
#   b. Is my processing comparable to the authors'? The authors published a Shannon
#      diversity of the nrfA community for every sample (sample_data.csv, shannon_nrfA),
#      although they did not analyse the nrfA amplicons in the 2025 paper. If my Shannon
#      values correlate well with theirs, my nrfA processing is sound.
#      Shannon is computed on rarefied counts (same depth for all samples), averaged over
#      100 rarefactions, with a fixed seed.
#   c. How much could the database name? Share of reads named to phylum, per site.
#
# Input : database/nrfA_refdb.sqlite (tables from 09), results/dada2_tracking_nrfA.csv,
#         results/asv_table_nrfA.csv
# Output: results/check_samples_nrfA.csv, results/figures/shannon_nrfA_vs_published.png
#
# Run in RStudio (nrfA_reference_db project): source("scripts/10_check_samples.R", echo = TRUE)
# Packages (once): install.packages("vegan")

library(DBI)
library(vegan)
set.seed(2026)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

con <- dbConnect(RSQLite::SQLite(), "database/nrfA_refdb.sqlite")
smp <- dbGetQuery(con, "SELECT * FROM sample")
named <- dbGetQuery(con, "
  SELECT c.sample,
         ROUND(100.0 * SUM(CASE WHEN h.nrfA THEN c.reads END) / SUM(c.reads), 1) AS pct_named_nrfA,
         ROUND(100.0 * SUM(CASE WHEN h.phylum <> 'unclassified' THEN c.reads END) / SUM(c.reads), 1) AS pct_named_phylum
  FROM asv_count c JOIN asv_hit h USING (asv_id) GROUP BY c.sample")
dbDisconnect(con)

# a. reads through the pipeline -----------------------------------------------------
track <- read.csv("results/dada2_tracking_nrfA.csv")
track$sample <- sub("_nrfA$", "", track$sample)
track$pct_in_frame <- round(100 * track$final_in_frame / track$nonchim, 1)
track$pct_kept_overall <- round(100 * track$final_in_frame / track$trimmed, 1)

# b. Shannon on rarefied counts -----------------------------------------------------
counts <- t(read.csv("results/asv_table_nrfA.csv", row.names = 1, check.names = FALSE))  # samples x ASVs
rownames(counts) <- sub("_nrfA$", "", rownames(counts))
depth <- min(rowSums(counts))
cat("Rarefaction depth (smallest sample):", depth, "reads\n")
if (depth < 1000) cat("Note: the smallest sample has fewer than 1,000 reads; consider dropping it.\n")
# vegan warns "smallest count is 2": DADA2 removes singletons, so this warning is expected and harmless
shannon  <- suppressWarnings(rowMeans(replicate(100, diversity(rrarefy(counts, depth), index = "shannon"))))
richness <- suppressWarnings(rowMeans(replicate(100, specnumber(rrarefy(counts, depth)))))
div <- data.frame(sample = rownames(counts), shannon_mine = round(shannon, 2),
                  asvs_rarefied = round(richness))

out <- Reduce(function(a, b) merge(a, b, by = "sample", all.x = TRUE),
              list(smp, track[, c("sample", "trimmed", "final_in_frame", "pct_in_frame", "pct_kept_overall")],
                   div, named))
out$shannon_diff <- round(out$shannon_mine - out$shannon_nrfA_published, 2)
write.csv(out, "results/check_samples_nrfA.csv", row.names = FALSE)

cat("\na. Reads in ASVs with correct frame and no stop codon: median",
    median(out$pct_in_frame), "% (lowest", min(out$pct_in_frame), "%)\n")
cat("   Reads named NrfA by the database: median", median(out$pct_named_nrfA), "%\n")

ok <- complete.cases(out$shannon_mine, out$shannon_nrfA_published)
if (sum(ok) >= 3) {
  r <- cor(out$shannon_mine[ok], out$shannon_nrfA_published[ok], method = "pearson")
  cat("\nb. Shannon (mine vs published), n =", sum(ok), ": r =", round(r, 3),
      "; mean difference", round(mean(out$shannon_diff[ok]), 2), "\n")
  png("results/figures/shannon_nrfA_vs_published.png", width = 1200, height = 1100, res = 200)
  cols <- c(L = "#E07B6A", R = "#3DAA5C", S = "#5B8FD9")[out$site[ok]]
  plot(out$shannon_nrfA_published[ok], out$shannon_mine[ok], pch = 19, col = cols,
       xlab = "Shannon, nrfA (published, sample_data.csv)", ylab = "Shannon, nrfA (this study)",
       main = sprintf("nrfA diversity per sample (r = %.2f)", r))
  abline(0, 1, lty = 2)
  legend("topleft", legend = c("Lönnstorp", "Röbäcksdalen", "Säby"), col = c("#E07B6A", "#3DAA5C", "#5B8FD9"),
         pch = 19, bty = "n", cex = 0.8)
  dev.off()
}

cat("\nc. Reads named to phylum, median per site (%):\n")
print(aggregate(pct_named_phylum ~ site, data = out, FUN = median))
cat("\nWritten: results/check_samples_nrfA.csv, results/figures/shannon_nrfA_vs_published.png\n")
