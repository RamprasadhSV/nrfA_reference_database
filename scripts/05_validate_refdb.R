# 05_validate_refdb.R
# Step 4 of the plan: test the database on sequences whose answer we know.
#
# Idea: before trusting the database on unknown soil reads, check how well it names
# sequences whose taxonomy is known. Each reference peptide (the in silico amplicon
# from step 3) is hidden in turn and searched against all the others, like a read
# from an "unknown" organism. If the best hit has the same phylum, class and clade,
# the database got it right.
#
#   a. Leave-one-out test: every peptide against all others (peptides from the same
#      genome are also left out, so a second copy of the gene cannot give it away).
#   b. Accuracy by % identity of the best hit -> identity thresholds for naming
#      a read at clade, phylum and class level.
#   c. Negative controls: shuffled peptides (same amino acids, random order) and
#      ONR proteins (a related enzyme, octaheme nitrite reductase, not NrfA).
#      They should get clearly lower identities than true NrfA.
#   d. The thresholds are stored in a new table classification_rule.
#
# Input : database/nrfA_refdb.sqlite (tables protein, genome, amplicon_region)
#         source/zenodo_8026657/alignments_and_HMMs.zip (ONR sequences)
# Output: results/validation_leave_one_out.tsv, results/validation_accuracy.tsv,
#         results/validation_negative_controls.tsv, results/figures/validation_accuracy.png,
#         table classification_rule in the database
#
# Run in RStudio with the nrfA_reference_db project open:
#   source("scripts/05_validate_refdb.R", echo = TRUE)
# Packages (once): BiocManager::install(c("Biostrings", "pwalign")); install.packages(c("DBI", "RSQLite"))

library(DBI)
library(Biostrings)

# pairwiseAlignment() moved from Biostrings to the pwalign package in Bioconductor 3.19
aligner <- if (requireNamespace("pwalign", quietly = TRUE)) pwalign::pairwiseAlignment else Biostrings::pairwiseAlignment
count_matches <- if (requireNamespace("pwalign", quietly = TRUE)) pwalign::nmatch else Biostrings::nmatch

set.seed(2026)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
con <- dbConnect(RSQLite::SQLite(), "database/nrfA_refdb.sqlite")

ref <- dbGetQuery(con, "
  SELECT a.seq_id, a.peptide, p.accession, p.clade, g.phylum_gtdb AS phylum, g.class_gtdb AS class
  FROM amplicon_region a
  JOIN protein p USING (seq_id)
  JOIN genome  g USING (accession)")
cat("Reference peptides:", nrow(ref), "\n")
peptides <- AAStringSet(setNames(ref$peptide, ref$seq_id))

# Search one query against a set of subjects and return the best hit.
# Local alignment with the BLOSUM62 matrix (standard for proteins).
# Identity = identical amino acids / length of the query, so a short partial match
# cannot look like 100 %.
best_hit <- function(query, subjects) {
  aln <- aligner(subjects, query, type = "local", substitutionMatrix = "BLOSUM62",
                 gapOpening = 10, gapExtension = 1)
  s <- score(aln)
  i <- which.max(s)
  list(index = i, score = s[i], identity = 100 * count_matches(aln[i]) / nchar(query))
}

# a. Leave-one-out --------------------------------------------------------------
cat("Leave-one-out test on", nrow(ref), "peptides (takes a few minutes) ...\n")
t0 <- Sys.time()
loo <- do.call(rbind, lapply(seq_len(nrow(ref)), function(k) {
  if (k %% 100 == 0) cat("  ", k, "of", nrow(ref), "\n")
  others <- which(ref$accession != ref$accession[k])        # leave out the whole genome
  h <- best_hit(peptides[[k]], peptides[others])
  j <- others[h$index]
  data.frame(query = ref$seq_id[k], best_hit = ref$seq_id[j], identity = round(h$identity, 1),
             same_clade = ref$clade[k] == ref$clade[j],
             same_phylum = ref$phylum[k] == ref$phylum[j],
             same_class = ref$class[k] == ref$class[j])
}))
cat("Done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
write.table(loo, "results/validation_leave_one_out.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

cat("\nOverall: best hit has the same clade in", round(100 * mean(loo$same_clade)), "%,",
    "same phylum in", round(100 * mean(loo$same_phylum)), "%,",
    "same class in", round(100 * mean(loo$same_class)), "% of peptides\n")

# b. Accuracy by identity -------------------------------------------------------
breaks <- c(0, 40, 50, 60, 70, 80, 90, 100.1)
loo$bin <- cut(loo$identity, breaks, right = FALSE,
               labels = c("<40", "40-50", "50-60", "60-70", "70-80", "80-90", "90-100"))
acc <- aggregate(cbind(same_clade, same_phylum, same_class) ~ bin, data = loo, FUN = mean)
acc$n <- as.vector(table(loo$bin)[as.character(acc$bin)])
acc[, 2:4] <- round(100 * acc[, 2:4], 1)
cat("\nAccuracy (% correct) by identity of the best hit\n")
print(acc, row.names = FALSE)
write.table(acc, "results/validation_accuracy.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

# Threshold = lowest identity from which the level is right in at least 95 % of cases
# (computed on all peptides at or above that identity, in 1 % steps).
threshold <- function(correct, target = 0.95) {
  for (t in 30:100) {
    keep <- loo$identity >= t
    if (sum(keep) >= 10 && mean(correct[keep]) >= target) return(t)
  }
  NA
}
rules <- data.frame(
  level = c("clade", "phylum", "class"),
  min_identity = c(threshold(loo$same_clade), threshold(loo$same_phylum), threshold(loo$same_class)))
rules$accuracy_above <- sapply(seq_len(nrow(rules)), function(i) {
  col <- paste0("same_", rules$level[i]); keep <- loo$identity >= rules$min_identity[i]
  round(100 * mean(loo[[col]][keep]), 1)
})
rules$share_of_references_above <- sapply(rules$min_identity, function(t) round(100 * mean(loo$identity >= t), 1))

# c. Negative controls -------------------------------------------------------------
cat("\nNegative controls ...\n")
# shuffled peptides: same amino acid composition, random order (100 of them)
pick <- sample(seq_len(nrow(ref)), 100)
shuffled <- sapply(ref$peptide[pick], function(p) paste(sample(strsplit(p, "")[[1]]), collapse = ""))
shuf_id <- sapply(shuffled, function(p) best_hit(AAString(p), peptides)$identity)

# ONR proteins: a different enzyme of the same family. Search a 65-aa window of each
# ONR protein, taken where it aligns best to NrfA peptides (the most similar part).
tmp <- tempfile()
unzip("source/zenodo_8026657/alignments_and_HMMs.zip",
      files = "alignments_and_HMMs/ONR_alignment_for_HMM.fasta", exdir = tmp)
onr <- readAAStringSet(file.path(tmp, "alignments_and_HMMs/ONR_alignment_for_HMM.fasta"))
onr <- AAStringSet(gsub("[-.]", "", as.character(onr)))
onr_id <- sapply(seq_along(onr), function(k) {
  # align the full ONR protein to every NrfA peptide and keep the best identity
  aln <- aligner(peptides, onr[[k]], type = "local", substitutionMatrix = "BLOSUM62",
                 gapOpening = 10, gapExtension = 1)
  i <- which.max(score(aln))
  100 * count_matches(aln[i]) / nchar(peptides[i])
})

neg <- data.frame(control = c(rep("shuffled NrfA peptide", length(shuf_id)), rep("ONR protein", length(onr_id))),
                  best_identity = round(c(shuf_id, onr_id), 1))
write.table(neg, "results/validation_negative_controls.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat("Best identity of shuffled peptides: median", median(shuf_id), " max", round(max(shuf_id), 1), "\n")
cat("Best identity of ONR proteins:      median", round(median(onr_id), 1), " max", round(max(onr_id), 1), "\n")
cat("True NrfA (leave-one-out):          median", median(loo$identity), " 5th percentile",
    quantile(loo$identity, 0.05), "\n")

# minimum identity to call a read "NrfA" at all: above every negative control
is_nrfa <- ceiling(max(neg$best_identity)) + 1
rules <- rbind(data.frame(level = "is NrfA", min_identity = is_nrfa,
                          accuracy_above = NA,
                          share_of_references_above = round(100 * mean(loo$identity >= is_nrfa), 1)),
               rules)
rules$rule <- "leave-one-out on amplicon_region peptides, local alignment BLOSUM62, identity over query length, >= 95 % correct"
rules$date <- as.character(Sys.Date())
cat("\nClassification rules\n")
print(rules[, 1:4], row.names = FALSE)

# d. Store the rules in the database ------------------------------------------------
dbWriteTable(con, "classification_rule", rules, overwrite = TRUE)
dbDisconnect(con)

# Figure: identity distributions and accuracy ------------------------------------
png("results/figures/validation_accuracy.png", width = 2000, height = 900, res = 200)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2, 1))
hist(loo$identity, breaks = seq(0, 100, 2.5), col = "grey80", border = "white", xlim = c(0, 100),
     main = "Best-hit identity", xlab = "% identity of best hit", ylab = "Peptides")
hist(shuf_id, breaks = seq(0, 100, 2.5), col = adjustcolor("firebrick", 0.6), border = "white", add = TRUE)
hist(onr_id, breaks = seq(0, 100, 2.5), col = adjustcolor("steelblue", 0.7), border = "white", add = TRUE)
legend("topleft", fill = c("grey80", adjustcolor("firebrick", 0.6), adjustcolor("steelblue", 0.7)),
       legend = c("NrfA, leave-one-out", "shuffled peptides", "ONR proteins"), bty = "n", cex = 0.8)
mids <- c(35, 45, 55, 65, 75, 85, 95)[match(acc$bin, c("<40", "40-50", "50-60", "60-70", "70-80", "80-90", "90-100"))]
plot(mids, acc$same_phylum, type = "b", pch = 19, ylim = c(0, 100), xlim = c(30, 100),
     xlab = "% identity of best hit", ylab = "% correct", main = "Accuracy by identity")
lines(mids, acc$same_class, type = "b", pch = 17, col = "darkorange")
lines(mids, acc$same_clade, type = "b", pch = 15, col = "steelblue")
abline(h = 95, lty = 2, col = "grey50")
legend("bottomright", legend = c("phylum", "class", "clade"), col = c("black", "darkorange", "steelblue"),
       pch = c(19, 17, 15), lty = 1, bty = "n", cex = 0.8)
dev.off()
cat("\nWritten: results/validation_*.tsv, results/figures/validation_accuracy.png, table classification_rule\n")
