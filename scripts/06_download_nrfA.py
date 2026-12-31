"""
06_download_nrfA.py
Step 5a: download all 144 nrfA amplicon runs of PRJNA1187866 from ENA.

- Reads the run list written by scripts/03_inspect_nrfA_reads.py (data/nrfA_runs.tsv);
  if it is missing, it asks ENA again.
- Skips files that are already complete (md5 checked), so you can stop and restart.
- Writes data/raw/<sample>_R1.fastq.gz and _R2.fastq.gz, and data/manifest.tsv.
- About 3.4 GB in total.

Run from the project folder (Anaconda Prompt):
    python scripts\\06_download_nrfA.py
"""

import csv
import hashlib
import time
import urllib.request
from pathlib import Path

PROJECT = "PRJNA1187866"
RAW = Path("data/raw")
RUNS = Path("data/nrfA_runs.tsv")
FIELDS = "run_accession,sample_alias,read_count,fastq_ftp,fastq_md5,fastq_bytes"


def get(url, tries=5):
    for attempt in range(1, tries + 1):
        try:
            with urllib.request.urlopen(url, timeout=600) as r:
                return r.read()
        except Exception as e:
            if attempt == tries:
                raise
            print(f"    {e}; retrying in {15 * attempt} s")
            time.sleep(15 * attempt)


def md5(path):
    return hashlib.md5(path.read_bytes()).hexdigest()


def run_list():
    if not RUNS.exists():
        url = (f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={PROJECT}"
               f"&result=read_run&fields={FIELDS}&format=tsv")
        rows = list(csv.DictReader(get(url).decode().splitlines(), delimiter="\t"))
        rows = sorted([r for r in rows if r["sample_alias"].endswith("_nrfA")], key=lambda r: r["sample_alias"])
        RUNS.parent.mkdir(exist_ok=True)
        with open(RUNS, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=FIELDS.split(","), delimiter="\t")
            w.writeheader()
            w.writerows(rows)
    with open(RUNS, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    RAW.mkdir(parents=True, exist_ok=True)
    runs = run_list()
    print(f"nrfA runs: {len(runs)}")
    manifest = []
    for i, run in enumerate(runs, start=1):
        name = run["sample_alias"]
        ok_both = True
        for k, (ftp, expected) in enumerate(zip(run["fastq_ftp"].split(";"), run["fastq_md5"].split(";")), start=1):
            path = RAW / f"{name}_R{k}.fastq.gz"
            if path.exists() and md5(path) == expected:
                continue
            print(f"[{i}/{len(runs)}] downloading {path.name}")
            path.write_bytes(get("https://" + ftp))
            if md5(path) != expected:
                print(f"    md5 MISMATCH for {path.name}; run the script again to retry")
                ok_both = False
        manifest.append({"sample": name, "run": run["run_accession"], "read_pairs": run["read_count"],
                         "R1": str(RAW / f"{name}_R1.fastq.gz"), "R2": str(RAW / f"{name}_R2.fastq.gz"),
                         "md5_ok": ok_both})
    with open("data/manifest.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(manifest[0]), delimiter="\t")
        w.writeheader()
        w.writerows(manifest)
    n_ok = sum(m["md5_ok"] for m in manifest)
    pairs = sum(int(m["read_pairs"]) for m in manifest)
    print(f"\nComplete: {n_ok} of {len(manifest)} samples, {pairs:,} read pairs -> data/manifest.tsv")


if __name__ == "__main__":
    main()
