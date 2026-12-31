# 09_classify_asvs.R
# Step 6: name every nrfA ASV with the reference database, using the rules from step 4.
#
# Each translated ASV (results/asv_nrfA_peptides.fasta, from 08_dada2_nrfA.R) is
# searched against the 933 reference peptides (table amplicon_region), with exactly
# the same method as in the validation (local alignment, BLOSUM62, identity over the
# query length). Then the rules in table classification_rule decide how far down
# the ASV can be named:
#     identity <  "is NrfA" threshold  -> not NrfA (should be rare)
#     identity >= "is NrfA" threshold  -> NrfA, clade of the best hit
#     identity >= phylum threshold     -> also phylum
#     identity >= class threshold      -> also class
#
# The database grows from a reference database into a project database. New tables:
#     sample      one row per sample, with site, rotation and fertilisation
#     asv         asv_id, DNA sequence, peptide, length
#     asv_count   asv_id, sample, reads   (the ASV table in "long" form)
#     asv_hit     asv_id, best reference hit, identity and the names it gets
#
# Input : results/asv_nrfA_peptides.fasta, results/asv_nrfA.fasta, results/asv_table_nrfA.csv,
#         data/metadata/sample_data.csv (the authors' sample data, copied from Zenodo 14169768)
# Output: the tables above, results/asv_classification_nrfA.csv,
#         results/classification_per_sample_nrfA.csv
#
# The search is done in chunks of 500 ASVs that are saved, so it can be stopped and resumed.
# Run in RStudio (nrfA_reference_db project): source("scripts/09_classify_asvs.R", echo = TRUE)

library(DBI)
library(Biostrings)
aligner <- if (requireNamespace("pwalign", quietly = TRUE)) pwalign::pairwiseAlignment else Biostrings::pairwiseAlignment
count_matches <- if (requireNamespace("pwalign", quietly = TRUE)) pwalign::nmatch else Biostrings::nmatch

chunk_size <- 500
con <- dbConnect(RSQLite::SQLite(), "database/nrfA_refdb.sqlite")

ref <- dbGetQuery(con, "
  SELECT a.seq_id, a.peptide, p.clade, g.phylum_gtdb AS phylum, g.class_gtdb AS class
  FROM amplicon_region a JOIN protein p USING (seq_id) JOIN genome g USING (accession)")
ref_pep <- AAStringSet(setNames(ref$peptide, ref$seq_id))
rules <- dbGetQuery(con, "SELECT level, min_identity FROM classification_rule")
thr <- setNames(rules$min_identity, rules$level)
cat("Rules (minimum % identity):", paste(names(thr), thr, sep = " ", collapse = "; "), "\n")

asv_pep <- readAAStringSet("results/asv_nrfA_peptides.fasta")
asv_dna <- readDNAStringSet("results/asv_nrfA.fasta")
cat("ASVs to classify:", length(asv_pep), "\n")

# 1. Best hit for every ASV, in resumable chunks -------------------------------------
ck <- "data/processed/checkpoints/classify"
dir.create(ck, recursive = TRUE, showWarnings = FALSE)
chunks <- split(seq_along(asv_pep), ceiling(seq_along(asv_pep) / chunk_size))
for (k in seq_along(chunks)) {
  f <- file.path(ck, sprintf("chunk_%03d.rds", k))
  if (file.exists(f)) next
  t0 <- Sys.time()
  idx <- chunks[[k]]
  hits <- do.call(rbind, lapply(idx, function(i) {
    aln <- aligner(ref_pep, asv_pep[[i]], type = "local", substitutionMatrix = "BLOSUM62",
                   gapOpening = 10, gapExtension = 1)
    j <- which.max(score(aln))
    data.frame(asv_id = names(asv_pep)[i], best_hit = ref$seq_id[j],
               identity = round(100 * count_matches(aln[j]) / width(asv_pep)[i], 1))
  }))
  saveRDS(hits, f)
  cat(sprintf("  chunk %d of %d done (%.1f min)\n", k, length(chunks),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
hits <- do.call(rbind, lapply(seq_along(chunks), function(k) readRDS(file.path(ck, sprintf("chunk_%03d.rds", k)))))

# 2. Apply the rules ---------------------------------------------------------------
m <- match(hits$best_hit, ref$seq_id)
is_nrfa <- hits$identity >= thr[["is NrfA"]]
hits$nrfA   <- is_nrfa
hits$clade  <- ifelse(is_nrfa, ref$clade[m], NA)
hits$phylum <- ifelse(hits$identity >= thr[["phylum"]], ref$phylum[m], ifelse(is_nrfa, "unclassified", NA))
hits$class  <- ifelse(hits$identity >= thr[["class"]],  ref$class[m],  ifelse(is_nrfa, "unclassified", NA))
hits$best_hit_phylum <- ref$phylum[m]          # kept for reference, NOT a confident name
hits$level <- ifelse(!is_nrfa, "not NrfA",
              ifelse(hits$identity >= max(thr[["phylum"]], thr[["class"]]), "class",
              ifelse(hits$identity >= thr[["phylum"]], "phylum", "clade only")))

# 3. Tables in the database ---------------------------------------------------------
counts <- read.csv("results/asv_table_nrfA.csv", row.names = 1, check.names = FALSE)   # ASVs x samples
long <- data.frame(asv_id = rep(rownames(counts), times = ncol(counts)),
                   sample = rep(sub("_nrfA$", "", colnames(counts)), each = nrow(counts)),
                   reads  = unlist(counts, use.names = FALSE))
long <- long[long$reads > 0, ]

meta <- read.csv("data/metadata/sample_data.csv", check.names = TRUE)   # second "Rotation" column becomes Rotation.1
smp <- data.frame(sample = sub("_nrfA$", "", colnames(counts)))
smp <- merge(smp, data.frame(sample = meta$Sample, site = meta$Site, block = meta$Block,
                             rotation = meta$Rotation.1, fertilisation = meta$Fertilization_code,
                             shannon_nrfA_published = meta$shannon_nrfA),
             by = "sample", all.x = TRUE)

dbWriteTable(con, "sample", smp, overwrite = TRUE)
dbWriteTable(con, "asv", data.frame(asv_id = names(asv_dna), dna = as.character(asv_dna),
                                    peptide = as.character(asv_pep[names(asv_dna)]),
                                    length_nt = width(asv_dna)), overwrite = TRUE)
dbWriteTable(con, "asv_count", long, overwrite = TRUE)
dbWriteTable(con, "asv_hit", hits, overwrite = TRUE)

# 4. Summaries ------------------------------------------------------------------------
write.csv(hits, "results/asv_classification_nrfA.csv", row.names = FALSE)
cat("\nASVs by how far they could be named:\n")
print(table(factor(hits$level, levels = c("class", "phylum", "clade only", "not NrfA"))))

per_sample <- dbGetQuery(con, "
  SELECT c.sample,
         SUM(c.reads) AS reads,
         ROUND(100.0 * SUM(CASE WHEN h.nrfA THEN c.reads END) / SUM(c.reads), 1) AS pct_reads_nrfA,
         ROUND(100.0 * SUM(CASE WHEN h.phylum NOT IN ('unclassified') THEN c.reads END) / SUM(c.reads), 1) AS pct_reads_phylum,
         ROUND(100.0 * SUM(CASE WHEN h.clade = 'NrfA-CXXCH' THEN c.reads END) / SUM(c.reads), 1) AS pct_reads_CXXCH
  FROM asv_count c JOIN asv_hit h USING (asv_id)
  GROUP BY c.sample ORDER BY c.sample")
write.csv(per_sample, "results/classification_per_sample_nrfA.csv", row.names = FALSE)
cat("\nPer sample (first rows):\n"); print(head(per_sample))
cat("\nMedian % of reads named NrfA:", median(per_sample$pct_reads_nrfA),
    "; named to phylum:", median(per_sample$pct_reads_phylum, na.rm = TRUE), "\n")

cat("\nPhyla named with confidence (share of all reads):\n")
print(dbGetQuery(con, "
  SELECT h.phylum, ROUND(100.0 * SUM(c.reads) / (SELECT SUM(reads) FROM asv_count), 1) AS pct_reads
  FROM asv_count c JOIN asv_hit h USING (asv_id)
  GROUP BY h.phylum ORDER BY pct_reads DESC"))
dbDisconnect(con)
cat("\nNew tables in the database: sample, asv, asv_count, asv_hit\n")
