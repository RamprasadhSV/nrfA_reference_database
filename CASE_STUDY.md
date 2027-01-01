# Case study: building an nrfA reference database and using it on 144 soil samples

*Ramprasadh, December 2026*

## 1. What I set out to do
After reproducing the 16S rRNA analysis of Saghaï et al. (2025, *Soil Biology and Biochemistry* 208: 109858), I wanted to learn how a reference database for a functional gene is built, and then use it on real data. The same BioProject (PRJNA1187866) holds 144 amplicon runs of *nrfA*, the gene for the enzyme that reduces nitrite to ammonium (DNRA). DNRA keeps nitrogen in the soil, while denitrification loses it as gas, so *nrfA* is directly relevant to the paper's question about ley and cereal rotations.

The paper reports *nrfA* gene copies (qPCR) but not the *nrfA* sequencing. The authors' shared data file (Zenodo 10.5281/zenodo.14169768) also holds a Shannon diversity value for *nrfA* in each sample (`shannon_nrfA`), but I found no description of how those sequences were processed or who carries the gene. So this part is not a reproduction. It is my own analysis of public data, and I describe it as such.

## 2. What I did, step by step, and why

| Step | What I did | Why |
|---|---|---|
| 1. Reference set | Built a SQLite database from the curated NrfA set of Saghaï, Pold, Jones and Hallin (2023, *Nature Communications* 14: 8249; Zenodo 10.5281/zenodo.8026657): 1,150 proteins from 1,121 genomes, 55 GTDB phyla, two clades (NrfA and NrfA-CXXCH). | A curated set gives me tested quality control and a GTDB taxonomy for every genome. Building it at small scale let me understand every table. |
| 2. Read layout | Inspected 3 runs: 251-nt reads, 4 random nucleotides, then the 20-nt primer (nrfAF2awMOD / nrfAR1MOD). The gene piece between the primers is 196, 208 or 211 nt depending on the organism. | Because the length varies, the reads run into the opposite primer for short inserts, so a fixed trimming length (as in 16S) would leave primer sequence in some reads. |
| 3. In silico amplicon | Located the region between the two primer motifs (QCH.E and C..CH[ML]) in each reference protein and stored it as table `amplicon_region` (933 of 1,150 proteins). | Comparing reads with the matching piece of each reference is fairer than with the whole protein. The predicted lengths (196, 211, 199, 208 nt) matched what I saw in the reads. |
| 4. Validation | Leave-one-genome-out test: each reference peptide was classified against all others from different genomes (local alignment, BLOSUM62). Negative controls: shuffled peptides and the related ONR proteins. | I wanted to know, before using real data, how far I can trust a name at each identity level. |
| 5. Reads to ASVs | cutadapt with linked adapters (primer at the start, the other primer's reverse complement at the end), then DADA2 without truncation, chimera removal, a reading-frame check and translation. Sequences with stop codons were removed. | cutadapt handles the variable length. Working at the protein level removes sequencing errors that would give broken proteins. |
| 6. Classification | Best hit of each ASV peptide against the reference peptides, named only as far as the step 4 thresholds allow. Results stored as new tables in the same database. | A name is only given when the validation shows it is reliable. |
| 7. Checks | Compared my per-sample Shannon diversity with the published `shannon_nrfA` values. | A direct check against the authors' own numbers. |
| 8. Ecology | Diversity by site, rotation and fertiliser (ANOVA per site), community composition (PERMANOVA on Aitchison distance), links to soil chemistry (envfit) and to qPCR data (Spearman). | The same questions the paper asked for 16S, now for DNRA bacteria. |

I ran Python steps in a conda environment (Anaconda Prompt) and R steps in RStudio with renv, on my Windows laptop (4 cores). The DADA2 step saves each sample as it finishes, so it could be run in batches and resumed.

## 3. What the database looks like
One SQLite file (about 11 MB) with nine linked tables:
- **Reference part:** `source` (2 files and their md5 checksums), `genome` (1,121), `protein` (1,150), `amplicon_region` (933), `classification_rule` (4 thresholds).
- **Sample part:** `sample` (144), `asv` (16,499), `asv_count` (101,445 sample by ASV counts), `asv_hit` (16,499 best hits and names).

## 4. Results

### Validation of the database
- The clade of the best hit was right in 99.8 % of cases (931 of 933), the phylum in 84 % and the class in 78 %.
- Shuffled peptides never exceeded 29 % identity and ONR proteins never exceeded 49 %, while true NrfA peptides had a median of 82 %.
- My rules: a sequence is NrfA from 51 % identity, its clade is given from 30 %, and phylum and class only from 87 % (where accuracy is at least 95 %).

### Processing the 144 samples
- 13.1 million read pairs; cutadapt kept a median 98.9 % of pairs.
- After DADA2, a median of 50,334 reads per sample (lowest 3,457) and 16,499 ASVs. 99.4 % of reads were in the correct reading frame without stop codons.
- Nearly all ASVs were classified as NrfA; 38 of 16,499 fell below the 51 % limit. 99.5 % of reads fell in the NrfA-CXXCH clade, although only 27 % of the reference proteins belong to it.
- A median of 43 % of reads per sample could be named to phylum with confidence. The rest have no close relative among sequenced genomes.

### Comparison with the published nrfA Shannon values
My values do not track the published ones (r = 0.2). Site means differ in different directions (Lönnstorp 5.28 vs 4.13, Röbäcksdalen 4.78 vs 4.73, Säby 4.56 vs 4.87). The published values rise with sequencing depth (Spearman 0.61), while mine, from rarefied counts, do not. Unrarefied and amino-acid level diversity did not match better either. I think the authors processed the *nrfA* reads differently, and this is a question I am taking to them.

### Ecology
- **Site** explains 42 % of the variation in *nrfA* community composition, **rotation** 3 % (p = 0.001) and **fertiliser** nothing measurable (p = 0.40). This is the same pattern the paper found for 16S (0.37 / 0.05 / 0.02). The sites differ in sequencing depth, so I repeated the test with 3,457 reads in every sample: site 49 %, rotation still 3 % (p = 0.001; `scripts/13_equal_reads_check.R`).
- ***nrfA* diversity is lower under ley** at all three sites, most strongly at Röbäcksdalen (Shannon 3.94 under ley vs 5.26 under cereal). Fertiliser affected diversity only at Säby.
- **C:NO₃⁻** was related to community composition at every site (envfit r² 0.21, 0.44 and 0.38) and, at Röbäcksdalen and Lönnstorp, to lower diversity (Spearman ρ about −0.4).
- The **nrfA:nir ratio** from qPCR rose with *nrfA* diversity at Röbäcksdalen (ρ = 0.49) but not at the other sites.
- By best hit, the community is dominated by relatives of Acidobacteriota, Myxococcota (about 45 % at Röbäcksdalen) and Proteobacteria. Proteobacteria-like *nrfA* increased under ley at Säby and Lönnstorp. These best-hit names are hints, because most reads are below the 87 % threshold.

## 5. Limitations
- The primers miss part of the known diversity: only 933 of 1,150 references carry both primer sites, and coverage is low for Nitrospirota, Desulfobacterota_F and Campylobacterota.
- Below 87 % identity I can name the clade but not the phylum. More than half of the reads stay unnamed at phylum level.
- The reference set comes from sequenced genomes, which under-represent soil bacteria.
- The published `shannon_nrfA` could not be matched, so I cannot say my diversity values are comparable with the authors'.

## 6. What I learned
- How to design a small relational database for sequences, taxonomy and sample results, and query it from R.
- That a reference database has to be validated before use, and that the validation sets the identity thresholds.
- How a functional gene amplicon differs from 16S: variable insert length, primer removal with cutadapt, and checks at the protein level.
- That a mismatch with published values is a result in itself, and the right next step is to ask the authors.
