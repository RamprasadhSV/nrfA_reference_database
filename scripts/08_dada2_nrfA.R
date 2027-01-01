# 08_dada2_nrfA.R
# I turn the trimmed reads into nrfA ASVs and translate them into peptides.
#
# Differences from my 16S analysis:
#   1. No truncation, because cutadapt already cut the reads at both primers and the
#      length differs between organisms.
#   2. I keep only ASVs that fit the reading frame. The piece starts with the last base
#      of a codon, so length - 1 must be a multiple of 3.
#   3. I translate each ASV and remove those with a stop codon.
#
# I run it in batches; finished samples are saved in data/processed/checkpoints/.
#
# Run:    source("scripts/08_dada2_nrfA.R", echo = TRUE)   (repeat until all are done)
# Input:  data/manifest.tsv, data/trimmed/
# Output: results/asv_table_nrfA.csv, asv_nrfA.fasta, asv_nrfA_peptides.fasta,
#         dada2_tracking_nrfA.csv, asv_filter_summary_nrfA.csv

library(dada2)
library(Biostrings)

batch_size  <- 30            # samples per run; NA = all at once
threads     <- 2             # CPU cores
set.seed(2026)

manifest <- read.delim("data/manifest.tsv")
manifest$F <- file.path("data/trimmed", paste0(manifest$sample, "_R1.fastq.gz"))
manifest$R <- file.path("data/trimmed", paste0(manifest$sample, "_R2.fastq.gz"))
manifest <- manifest[file.exists(manifest$F) & file.exists(manifest$R), ]
samples <- manifest$sample
cat("Samples with trimmed reads:", length(samples), "\n")

ck <- file.path("data/processed/checkpoints", paste0("n", length(samples)))
dir.create(file.path(ck, "samples"), recursive = TRUE, showWarnings = FALSE)
dir.create("data/filtered", recursive = TRUE, showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# 1. Quality filtering ------------------------------------------------------------
filtF <- file.path("data/filtered", paste0(samples, "_F_filt.fastq.gz"))
filtR <- file.path("data/filtered", paste0(samples, "_R_filt.fastq.gz"))
names(filtF) <- names(filtR) <- samples
f_ck <- file.path(ck, "filter_out.rds")
if (file.exists(f_ck)) {
  filter_out <- readRDS(f_ck)
} else {
  cat("Filtering ...\n")
  filter_out <- filterAndTrim(manifest$F, filtF, manifest$R, filtR,
                              maxN = 0, maxEE = c(2, 2), truncQ = 2, minLen = 150,
                              rm.phix = TRUE, compress = TRUE, multithread = threads)
  rownames(filter_out) <- samples
  saveRDS(filter_out, f_ck)
}
print(head(filter_out))

# 2. Error models (learned once from all samples) ---------------------------------
e_ck <- file.path(ck, "error_models.rds")
if (file.exists(e_ck)) {
  err <- readRDS(e_ck)
} else {
  cat("Learning error rates ...\n")
  errF <- learnErrors(filtF, multithread = threads, randomize = TRUE)
  errR <- learnErrors(filtR, multithread = threads, randomize = TRUE)
  err <- list(F = errF, R = errR)
  saveRDS(err, e_ck)
}

# 3. Denoise and merge, one sample at a time --------------------------------------
todo <- samples[!file.exists(file.path(ck, "samples", paste0(samples, ".rds")))]
if (!is.na(batch_size)) todo <- head(todo, batch_size)
for (s in todo) {
  t0 <- Sys.time()
  dF <- dada(derepFastq(filtF[[s]]), err = err$F, multithread = threads, verbose = FALSE)
  dR <- dada(derepFastq(filtR[[s]]), err = err$R, multithread = threads, verbose = FALSE)
  m  <- mergePairs(dF, filtF[[s]], dR, filtR[[s]], minOverlap = 20)
  saveRDS(list(denoisedF = sum(getUniques(dF)), denoisedR = sum(getUniques(dR)), merged = m),
          file.path(ck, "samples", paste0(s, ".rds")))
  cat(sprintf("  %s: %d merged reads (%.1f min)\n", s, sum(m$abundance),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
done <- file.exists(file.path(ck, "samples", paste0(samples, ".rds")))
cat("Samples finished:", sum(done), "of", length(samples), "\n")
if (!all(done)) {
  cat("Run the script again for the next batch.\n")
  invokeRestart("abort")
}

# 4. Sequence table and chimeras ---------------------------------------------------
res <- lapply(samples, function(s) readRDS(file.path(ck, "samples", paste0(s, ".rds"))))
names(res) <- samples
seqtab <- makeSequenceTable(lapply(res, `[[`, "merged"))
seqtab_nochim <- removeBimeraDenovo(seqtab, method = "consensus", multithread = threads, verbose = TRUE)

# 5. Reading-frame and stop-codon checks ---------------------------------------------
asv <- DNAStringSet(colnames(seqtab_nochim))
len <- width(asv)
in_frame <- (len - 1) %% 3 == 0 & len >= 180 & len <= 240
pep <- rep(NA_character_, length(asv))
pep[in_frame] <- as.character(translate(subseq(asv[in_frame], start = 2), if.fuzzy.codon = "X"))
no_stop <- !is.na(pep) & !grepl("*", pep, fixed = TRUE)
keep <- in_frame & no_stop

reads_total <- sum(seqtab_nochim)
filt_summary <- data.frame(
  check = c("ASVs after chimera removal", "length fits reading frame", "no stop codon (kept)"),
  ASVs = c(length(asv), sum(in_frame), sum(keep)),
  percent_reads = round(100 * c(reads_total, sum(seqtab_nochim[, in_frame]), sum(seqtab_nochim[, keep])) / reads_total, 1))
print(filt_summary)
write.csv(filt_summary, "results/asv_filter_summary_nrfA.csv", row.names = FALSE)

final <- seqtab_nochim[, keep, drop = FALSE]
ids <- sprintf("nrfA_ASV%05d", seq_len(ncol(final)))
seqs <- colnames(final)
peps <- pep[keep]
colnames(final) <- ids

writeXStringSet(setNames(DNAStringSet(seqs), ids), "results/asv_nrfA.fasta")
writeXStringSet(setNames(AAStringSet(peps), ids), "results/asv_nrfA_peptides.fasta")
write.csv(t(final), "results/asv_table_nrfA.csv")          # rows = ASVs, columns = samples

# 6. Read tracking --------------------------------------------------------------------
track <- data.frame(
  sample   = samples,
  trimmed  = filter_out[samples, 1],
  filtered = filter_out[samples, 2],
  denoisedF = sapply(res, `[[`, "denoisedF"),
  denoisedR = sapply(res, `[[`, "denoisedR"),
  merged   = sapply(res, function(r) sum(r$merged$abundance)),
  nonchim  = rowSums(seqtab_nochim)[samples],
  final_in_frame = rowSums(final)[samples],
  asvs     = rowSums(final > 0)[samples])
write.csv(track, "results/dada2_tracking_nrfA.csv", row.names = FALSE)
print(track)

cat("\nLengths of the final ASVs (nt):\n")
print(sort(table(width(DNAStringSet(seqs))), decreasing = TRUE)[1:6])
cat("\nFinal:", ncol(final), "nrfA ASVs in", nrow(final), "samples\n")
