"""
04_insilico_amplicon.py
I cut out of every reference protein the piece that the PCR amplifies, so that I can
compare the reads with the matching part of each protein.

The primers code for two conserved stretches of NrfA:
    nrfAF2awMOD  ->  Q C H V E
    nrfAR1MOD    ->  C [ATVI] D C H M
I search for these motifs and keep the peptide between them, at two levels:
  strict   QCHVE ... C[ATVI]DCHM   exactly what the primers encode
  relaxed  QCH.E ... C..CH[ML]     some variation allowed, to keep more references
I use the relaxed set to classify the reads.

Run from the project folder:
    python scripts\\04_insilico_amplicon.py

Output: table amplicon_region in database/nrfA_refdb.sqlite
        database/nrfA_amplicon_peptides.fasta
        results/amplicon_coverage.tsv, results/amplicon_lengths.tsv
"""

import collections
import csv
import re
import sqlite3
from pathlib import Path

DB = Path("database/nrfA_refdb.sqlite")
RESULTS = Path("results")
STRICT = (re.compile("QCHVE"), re.compile("C[ATVI]DCHM"))
RELAXED = (re.compile("QCH.E"), re.compile("C..CH[ML]"))
GAP_RANGE = (50, 90)          # amino acids between the motifs; my reads give 66 to 71


def find_window(seq, motifs):
    """Return (start, end) of the peptide between the two motifs, or None.
    I skip the residue right after QCH.E, because the primer cuts its codon."""
    f, r = motifs
    for a in f.finditer(seq):
        b = r.search(seq, a.end())
        if b and GAP_RANGE[0] <= b.start() - a.end() <= GAP_RANGE[1]:
            return a.end() + 1, b.start()
    return None


def main():
    if not DB.exists():
        raise SystemExit("Database not found. Run scripts\\01_build_nrfA_refdb.py first.")
    RESULTS.mkdir(exist_ok=True)
    con = sqlite3.connect(DB)
    con.executescript("""
        DROP TABLE IF EXISTS amplicon_region;
        CREATE TABLE amplicon_region (
            seq_id        TEXT PRIMARY KEY REFERENCES protein(seq_id),
            start_aa      INTEGER,   -- 0-based position in the full protein
            end_aa        INTEGER,
            length_aa     INTEGER,
            insert_nt     INTEGER,   -- expected length between the primers in the reads
            strict_match  INTEGER,   -- 1 if the protein has exactly the primer amino acids
            peptide       TEXT
        );
    """)
    rows = con.execute("""SELECT p.seq_id, p.clade, g.phylum_gtdb, p.sequence
                          FROM protein p JOIN genome g USING (accession)""").fetchall()

    cover = collections.defaultdict(lambda: [0, 0, 0])   # group -> [total, strict, relaxed]
    lengths = collections.Counter()
    with open("database/nrfA_amplicon_peptides.fasta", "w") as fa:
        for seq_id, clade, phylum, seq in rows:
            strict = find_window(seq, STRICT) is not None
            win = find_window(seq, RELAXED)
            for group in ("All", f"clade: {clade}", f"phylum: {phylum}"):
                cover[group][0] += 1
                cover[group][1] += strict
                cover[group][2] += win is not None
            if win:
                start, end = win
                pep = seq[start:end]
                con.execute("INSERT INTO amplicon_region VALUES (?,?,?,?,?,?,?)",
                            (seq_id, start, end, len(pep), 1 + 3 * len(pep), int(strict), pep))
                fa.write(f">{seq_id}\n{pep}\n")
                lengths[(clade, len(pep), 1 + 3 * len(pep))] += 1
    con.commit()

    # coverage table: all, clades, then phyla with at least 10 references
    keep = [g for g in cover if not g.startswith("phylum") or cover[g][0] >= 10]
    keep.sort(key=lambda g: (g != "All", not g.startswith("clade"), -cover[g][0]))
    with open(RESULTS / "amplicon_coverage.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["group", "references", "strict_match", "strict_pct", "relaxed_match", "relaxed_pct"])
        print("\nHow many reference proteins carry the primer sites (amino-acid level)")
        print(f"{'group':35s} {'n':>5s} {'strict':>13s} {'relaxed':>13s}")
        for g in keep:
            n, s, r = cover[g]
            w.writerow([g, n, s, round(100 * s / n, 1), r, round(100 * r / n, 1)])
            print(f"{g:35s} {n:5d} {s:6d} ({100 * s / n:3.0f} %) {r:6d} ({100 * r / n:3.0f} %)")

    with open(RESULTS / "amplicon_lengths.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["clade", "peptide_aa", "insert_nt", "references"])
        for (clade, aa, nt), k in sorted(lengths.items()):
            w.writerow([clade, aa, nt, k])
    print("\nMost common lengths of the in silico amplicon (compare: reads 196, 208, 211 nt)")
    by_len = collections.Counter()
    for (clade, aa, nt), k in lengths.items():
        by_len[(aa, nt)] += k
    for (aa, nt), k in by_len.most_common(6):
        clades = {c: v for (c, a, _), v in lengths.items() if a == aa}
        print(f"  {aa} aa = {nt} nt: {k} references  {clades}")

    n_regions = con.execute("SELECT COUNT(*) FROM amplicon_region").fetchone()[0]
    con.close()
    print(f"\nTable amplicon_region: {n_regions} peptides. "
          "Also written: database/nrfA_amplicon_peptides.fasta, results/amplicon_coverage.tsv, "
          "results/amplicon_lengths.tsv")


if __name__ == "__main__":
    main()
