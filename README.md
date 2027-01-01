# nrfA reference database

A small, documented reference database of NrfA proteins that I built to learn how a sequence reference database is made, tested and used. I used it to classify the *nrfA* amplicon reads from 144 soil samples in BioProject PRJNA1187866, the same field experiment I worked with in my reproduction of Saghaï et al. (2025).

In one sentence: I built and validated a small nrfA reference database from the curated NrfA sequences of Saghaï et al. (2023), and used it to classify *nrfA* reads from 144 soil samples.

What I did with it, the results and my interpretation are in [CASE_STUDY.md](CASE_STUDY.md).

**Web page:** https://ramprasadhsv.github.io/nrfA_reference_database/. There you can browse the proteins and identify your own *nrfA* sequence.

## Why I built this
In my earlier project I reproduced the 16S rRNA analysis of Saghaï et al. (2025). For 16S I could use SILVA, but SILVA only contains rRNA genes. The same BioProject also has 144 amplicon runs of *nrfA*, the gene for the enzyme that reduces nitrite to ammonium (DNRA, which keeps nitrogen in the soil). To find out which organisms these *nrfA* reads come from, I needed a reference set of *nrfA* genes from organisms whose identity is known. I built that reference myself, at a small scale, so that I understand each part of it.

## Where the reference sequences come from
I did not collect new sequences. I build on the curated NrfA set published by Saghaï, Pold, Jones and Hallin (2023), *Nature Communications* 14: 8249, deposited on Zenodo (10.5281/zenodo.8026657, version R1, CC BY 4.0). The authors searched about one million GenBank genomes with an NrfA profile, kept only full-length proteins with the expected catalytic motifs, removed duplicates and gave every genome a GTDB taxonomy. I use two of their files:
- `NrfA_alignment_for_HMM.fasta`: 1,150 aligned NrfA protein sequences
- `Metadata_nrfA_assemblies.csv`: genome accession, GTDB phylum and class, clade and genome quality

My own contribution is the database design, the primer-region table, the validation and naming rules, and the use on real soil samples.

## What is in the database
One SQLite file with nine tables. Five form the reference; four hold my 144 samples and their classification.

```mermaid
erDiagram
    source ||--o{ protein : "source_id"
    genome ||--o{ protein : "accession"
    protein ||--o| amplicon_region : "seq_id"
    amplicon_region ||--o{ asv_hit : "best_hit"
    asv ||--|| asv_hit : "asv_id"
    asv ||--o{ asv_count : "asv_id"
    sample ||--o{ asv_count : "sample"
```

| Table | Rows | One row per | Main columns | Made by |
|---|---|---|---|---|
| `source` | 2 | source file | DOI, file name, md5, download date | 01 |
| `genome` | 1,121 | genome (NCBI assembly) | accession (key), GTDB phylum and class, genome type, BUSCO completeness, number of *nrfA* copies | 01 |
| `protein` | 1,150 | NrfA protein | seq_id (key), accession, clade, length, sequence | 01 |
| `amplicon_region` | 933 | protein that carries both primer sites | start and end position, insert length in nt, peptide between the primers | 04 |
| `classification_rule` | 4 | naming level | minimum identity, accuracy above it, share of references above it | 05 |
| `sample` | 144 | soil sample | site, block, rotation, fertilisation, published nrfA Shannon | 09 |
| `asv` | 16,499 | *nrfA* ASV | DNA sequence, translated peptide, length | 09 |
| `asv_count` | 101,445 | ASV in a sample | reads | 09 |
| `asv_hit` | 16,499 | ASV | best reference hit, identity, clade, phylum and class (where the rules allow) | 09 |

I keep genomes and proteins in separate tables because some genomes carry more than one copy of *nrfA*. This way each genome's taxonomy is stored once, and a `JOIN` gives every protein its taxonomy. `asv_hit` is the bridge between my samples and the reference.

**Reference contents:**
- 1,150 proteins from 1,121 genomes. 24 genomes have two to four copies.
- Two clades: NrfA (837) and NrfA-CXXCH (313).
- 55 GTDB phyla. The most common are Bacteroidota (287), Desulfobacterota (100), Proteobacteria (94), Actinobacteriota (79) and Firmicutes_A (74).
- Protein length 390 to 817 amino acids (median about 500).

**Naming rules (from my leave-one-out test, step 4):** a sequence is NrfA from 51 % amino-acid identity to its best hit, its clade is given from 30 %, and phylum and class only from 87 %. Each threshold is where at least 95 % of test sequences were named correctly.

## Download the reference without running the scripts
The reference files are attached to the GitHub release **v1.0** of this repository:
- `nrfA_refdb_reference.sqlite`: the five reference tables
- `nrfA_ref_proteins.fasta`: 1,150 full-length NrfA proteins
- `nrfA_amplicon_peptides.fasta`: 933 peptides of the region between the primers nrfAF2awMOD and nrfAR1MOD
- `nrfA_ref_taxonomy.tsv`: seq_id, GTDB phylum and class, clade
- `nrfA_classification_rules.tsv`: the identity thresholds

## How I rebuild everything
The downloaded source files (`source/`), the database (`database/`) and the reads and intermediate files in `data/` (several GB) are not stored on GitHub. The result tables and figures in `results/` are. I run the scripts in this order from the project folder: Python in Anaconda Prompt (conda environment `soil16s`), R in RStudio with `source("scripts/<name>.R", echo = TRUE)`.

| Script | Where | What it does |
|---|---|---|
| `01_build_nrfA_refdb.py` | Anaconda Prompt | Downloads the two Zenodo files (md5 checked) and builds `source`, `genome` and `protein`, plus the FASTA and taxonomy files. Under a minute. |
| `02_explore_refdb.R` | RStudio | Example queries on the reference tables. |
| `03_inspect_nrfA_reads.py` | Anaconda Prompt | Downloads 3 test runs and checks primers, read layout and insert length. |
| `04_insilico_amplicon.py` | Anaconda Prompt | Finds the primer region in every reference protein; table `amplicon_region`. |
| `05_validate_refdb.R` | RStudio | Leave-one-genome-out test and negative controls; table `classification_rule`. |
| `06_download_nrfA.py` | Anaconda Prompt | Downloads all 144 *nrfA* runs from ENA (about 3.4 GB, md5 checked, resumable). |
| `07_cutadapt.py` | Anaconda Prompt | Removes primers with linked adapters, because the insert length varies. |
| `08_dada2_nrfA.R` | RStudio | DADA2, chimera removal, reading-frame check and translation. Resumable in batches. |
| `09_classify_asvs.R` | RStudio | Best hit of every ASV and its name; tables `sample`, `asv`, `asv_count`, `asv_hit`. |
| `10_check_samples.R` | RStudio | Shannon diversity compared with the published values. |
| `11_ecology_nrfA.R` | RStudio | Diversity, PERMANOVA, links to soil chemistry and qPCR, community composition. |
| `12_view_database.R` | RStudio | Browse the tables and draw the table diagram. |
| `13_equal_reads_check.R` | RStudio | Repeats the PERMANOVA with the same number of reads in every sample. |

## Status
| Step | What | Status |
|---|---|---|
| 1 | Build the reference from the curated proteins | Done (29 Dec 2026) |
| 2 | Look at the *nrfA* reads: primers, read layout, length of the amplified piece | Done (29 Dec 2026) |
| 3 | In silico amplicon: which part of NrfA the primers amplify | Done (29 Dec 2026): 933 of 1,150 references carry both primer sites |
| 4 | Validation and naming thresholds | Done (29 Dec 2026): NrfA from 51 %; clade right in 99.8 % of tests; phylum and class only from 87 % |
| 5 | Process the 144 *nrfA* runs | Done (30 Dec 2026): 16,499 ASVs, 99.4 % of reads in frame, median 50,334 reads per sample |
| 6 | Classify the ASVs | Done (30 Dec 2026): nearly all ASVs are NrfA (38 of 16,499 fall below 51 %), 99.5 % of reads NrfA-CXXCH, median 43 % named to phylum |
| 7 | Check against the published nrfA Shannon values | Done (30 Dec 2026): no match (r = 0.2); open question for the authors |
| 8 | Ecology: ley vs cereal, sites, C:NO₃⁻ | Done (30 Dec 2026): site 42 %, rotation 3 % of community variation; lower diversity under ley |

## Software
Python 3.12 (standard library, plus cutadapt 5 for step 5) in conda; R 4.6.2 with DBI, RSQLite, Biostrings, pwalign, dada2 and vegan, managed with renv (`renv.lock`).

## Credit and licence
The reference sequences and their curation are the work of Saghaï A, Pold G, Jones CM and Hallin S (2023). Phyloecology of nitrate ammonifiers and their importance relative to denitrifiers in global terrestrial biomes. *Nature Communications* 14: 8249. Data: Zenodo 10.5281/zenodo.8026657, licensed under CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). Please cite them if you use this database.

What I changed from their files: I removed the alignment gaps, joined each protein with its genome metadata, cut out the region between the two primers, and added identity thresholds from my own validation. The *nrfA* reads are from BioProject PRJNA1187866 (Saghaï et al. 2025, *Soil Biology and Biochemistry* 208: 109858). The soil, qPCR and sample data (`sample_data.csv`) are from the same study, Zenodo 10.5281/zenodo.14169768, CC BY 4.0.

My scripts are under the MIT licence (see `LICENSE`). The database files, tables, figures and text are under CC BY 4.0.

I used AI assistants to help write the scripts and the text. I ran the analysis on my own laptop, and I am responsible for the content.

Ramprasadh
