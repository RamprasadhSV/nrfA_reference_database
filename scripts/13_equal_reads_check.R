# 13_equal_reads_check.R
# The three sites differ in sequencing depth, so I check that the site effect from
# step 11 is not only a matter of read numbers. I rarefy every sample to the smallest
# sample and repeat the PERMANOVA for site and rotation.
#
# Run:    source("scripts/13_equal_reads_check.R", echo = TRUE)
# Input:  results/asv_table_nrfA.csv, data/metadata/sample_data.csv
# Output: results/ecology_permanova_equal_reads.csv

library(vegan)
set.seed(2026)

counts <- t(read.csv("results/asv_table_nrfA.csv", row.names = 1, check.names = FALSE))
rownames(counts) <- sub("_nrfA$", "", rownames(counts))
meta <- read.csv("data/metadata/sample_data.csv")
meta <- meta[match(rownames(counts), meta$Sample), ]
meta$site <- factor(meta$Site)
meta$rotation <- factor(meta$Rotation.1)
stopifnot(!any(is.na(meta$Sample)))

cat("Median reads per sample, by site:\n")
print(tapply(rowSums(counts), meta$site, median))

# PERMANOVA on Aitchison distance, as in step 11
permanova <- function(x, label) {
  x <- x[, colSums(x > 0) >= 2]
  clr <- log(x + 1)
  d <- dist(clr - rowMeans(clr))
  a <- as.data.frame(adonis2(d ~ site + rotation, data = meta, by = "terms",
                             permutations = how(blocks = meta$site, nperm = 999)))
  data.frame(reads = label, term = c("site", "rotation within site"),
             R2 = round(a$R2[1:2], 3), p = c(NA, a$`Pr(>F)`[2]))
}

depth <- min(rowSums(counts))
res <- rbind(permanova(counts, "all reads"),
             permanova(suppressWarnings(rrarefy(counts, depth)), paste(depth, "reads per sample")))
print(res, row.names = FALSE)
write.csv(res, "results/ecology_permanova_equal_reads.csv", row.names = FALSE)
