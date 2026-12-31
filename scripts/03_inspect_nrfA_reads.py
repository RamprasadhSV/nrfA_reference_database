"""
03_inspect_nrfA_reads.py
Step 2 of the plan: look at real nrfA amplicon reads before processing them.

The nrfA amplicons of BioProject PRJNA1187866 were made with the primers
(Saghai et al. 2025, Table S2; Cannon et al. 2019):
    nrfAF2awMOD  GSICARTGYCAYGTIGARTA   (forward, 20 nt)
    nrfAR1MOD    GGCATRTGRCARTCIRYRCA   (reverse, 20 nt)
I = inosine, which pairs with any base, so it is treated like N.

What the script does
  1. asks ENA for the list of runs in the BioProject and keeps the 144 nrfA runs
     -> data/nrfA_runs.tsv
  2. downloads 3 runs (one per site) to data/raw/, checking md5
  3. for each run: read count and length, where the primer starts in R1 and R2,
     and where R1 reads through into the reverse primer, which gives the length of
     the gene piece between the primers (it differs between organisms)
     -> results/read_check.tsv

Run from the project folder in Anaconda Prompt:
    python scripts\\03_inspect_nrfA_reads.py
"""

import collections
import csv
import gzip
import hashlib
import re
import time
import urllib.request
from pathlib import Path

PROJECT = "PRJNA1187866"
TEST_SAMPLES = ["L21_D_B1_nrfA", "R21_D_B1_nrfA", "S21_D_B4_nrfA"]   # one per site
PRIMER_F = "GSICARTGYCAYGTIGARTA"
PRIMER_R = "GGCATRTGRCARTCIRYRCA"

RAW = Path("data/raw")
RESULTS = Path("results")
IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "[AG]", "Y": "[CT]", "S": "[GC]",
         "W": "[AT]", "K": "[GT]", "M": "[AC]", "B": "[CGT]", "D": "[AGT]", "H": "[ACT]",
         "V": "[ACG]", "N": "[ACGT]", "I": "[ACGT]"}
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A", "R": "Y", "Y": "R", "S": "S", "W": "W",
              "K": "M", "M": "K", "B": "V", "V": "B", "D": "H", "H": "D", "N": "N", "I": "I"}


def revcomp(p):
    return "".join(COMPLEMENT[c] for c in reversed(p))


def pattern(p):
    """Turn a degenerate primer into a regular expression."""
    return re.compile("".join(IUPAC[c] for c in p))


def get(url, tries=4):
    for attempt in range(1, tries + 1):
        try:
            with urllib.request.urlopen(url, timeout=300) as r:
                return r.read()
        except Exception as e:                      # network hiccup: wait and retry
            if attempt == tries:
                raise
            print(f"  {e}; retrying in {10 * attempt} s")
            time.sleep(10 * attempt)


def list_runs():
    fields = "run_accession,sample_alias,read_count,fastq_ftp,fastq_md5,fastq_bytes"
    url = (f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={PROJECT}"
           f"&result=read_run&fields={fields}&format=tsv")
    rows = list(csv.DictReader(get(url).decode().splitlines(), delimiter="\t"))
    nrfa = sorted([r for r in rows if r["sample_alias"].endswith("_nrfA")], key=lambda r: r["sample_alias"])
    Path("data").mkdir(exist_ok=True)
    with open("data/nrfA_runs.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields.split(","), delimiter="\t")
        w.writeheader()
        w.writerows(nrfa)
    print(f"Runs in {PROJECT}: {len(rows)}, of which nrfA: {len(nrfa)} -> data/nrfA_runs.tsv")
    return {r["sample_alias"]: r for r in nrfa}


def download(run):
    RAW.mkdir(parents=True, exist_ok=True)
    paths = []
    name = run["sample_alias"]
    for k, (ftp, md5) in enumerate(zip(run["fastq_ftp"].split(";"), run["fastq_md5"].split(";")), start=1):
        path = RAW / f"{name}_R{k}.fastq.gz"
        if not path.exists() or hashlib.md5(path.read_bytes()).hexdigest() != md5:
            print(f"  downloading {path.name}")
            path.write_bytes(get("https://" + ftp))
        ok = hashlib.md5(path.read_bytes()).hexdigest() == md5
        print(f"  {path.name}: md5 {'OK' if ok else 'MISMATCH'}")
        paths.append(path)
    return paths


def sequences(path):
    with gzip.open(path, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                yield line.strip()


def first_position(path, primer, window=None):
    """Where does the primer start in each read? Returns a Counter of positions."""
    rx = pattern(primer)
    counts = collections.Counter()
    for s in sequences(path):
        m = rx.search(s if window is None else s[:window])
        counts[m.start() if m else "not found"] += 1
    return counts


def main():
    runs = list_runs()
    RESULTS.mkdir(exist_ok=True)
    out = []
    for name in TEST_SAMPLES:
        print(f"\n{name}")
        r1, r2 = download(runs[name])
        lengths = collections.Counter(len(s) for s in sequences(r1))
        n = sum(lengths.values())
        f_pos = first_position(r1, PRIMER_F, window=40)
        r_pos = first_position(r2, PRIMER_R, window=40)
        # Where does R1 run into the reverse primer? Search for its first 12 nt only,
        # so that a mismatch near the primer's 3' end does not hide it.
        through = first_position(r1, revcomp(PRIMER_R)[:12])
        top = lambda c: c.most_common(1)[0]
        f_start, f_n = top(f_pos)
        r_start, r_n = top(r_pos)
        print(f"  reads: {n}, read length: {lengths.most_common(1)[0][0]}")
        print(f"  forward primer starts at position {f_start} in {100 * f_n / n:.0f} % of R1 reads")
        print(f"  reverse primer starts at position {r_start} in {100 * r_n / n:.0f} % of R2 reads")
        print("  amplicon length between the primers (from where R1 reaches the reverse primer):")
        found = [(pos, k) for pos, k in through.most_common() if isinstance(pos, int) and pos > f_start + 100]
        for pos, k in found[:4]:
            insert = pos - (f_start + len(PRIMER_F))
            print(f"    {insert} nt ({insert / 3:.1f} codons) in {100 * k / n:.0f} % of reads")
        not_found = through.get("not found", 0)
        print(f"    reverse primer not found in {100 * not_found / n:.0f} % of reads")
        main_insert = found[0][0] - (f_start + len(PRIMER_F)) if found else None
        out.append({"sample": name, "reads": n, "read_length": lengths.most_common(1)[0][0],
                    "primer_F_start": f_start, "primer_F_pct": round(100 * f_n / n, 1),
                    "primer_R_start": r_start, "primer_R_pct": round(100 * r_n / n, 1),
                    "insert_lengths": "; ".join(f"{pos - (f_start + len(PRIMER_F))} nt: {100 * k / n:.0f} %"
                                                for pos, k in found[:4]),
                    "main_insert_nt": main_insert})
    with open(RESULTS / "read_check.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t")
        w.writeheader()
        w.writerows(out)
    print(f"\nWritten: {RESULTS / 'read_check.tsv'}")


if __name__ == "__main__":
    main()
