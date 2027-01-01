"""
07_cutadapt.py
I remove the primers from every read pair with cutadapt. A fixed trim does not work
here: the piece between the primers is 196, 208 or 211 nt long, so the 251 nt reads
run into the opposite primer at different positions.

What I cut:
    R1:  ^ NNNN + forward primer  ...  reverse complement of the reverse primer
    R2:  ^ NNNN + reverse primer  ...  reverse complement of the forward primer
I discard pairs that do not start with the primer and pairs shorter than 150 nt.
Inosine (I) in the primers is written as N.

Run from the project folder (needs: pip install cutadapt):
    python scripts\\07_cutadapt.py

Output: data/trimmed/<sample>_R1.fastq.gz and _R2.fastq.gz,
        results/cutadapt_summary.tsv
"""

import csv
import json
import subprocess
import sys
from pathlib import Path

PRIMER_F = "GSICARTGYCAYGTIGARTA".replace("I", "N")
PRIMER_R = "GGCATRTGRCARTCIRYRCA".replace("I", "N")
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A", "R": "Y", "Y": "R", "S": "S", "W": "W",
              "K": "M", "M": "K", "B": "V", "V": "B", "D": "H", "H": "D", "N": "N"}
OUT = Path("data/trimmed")
LOGS = Path("data/trimmed/reports")


def revcomp(p):
    return "".join(COMPLEMENT[c] for c in reversed(p))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    LOGS.mkdir(parents=True, exist_ok=True)
    with open("data/manifest.tsv", newline="") as fh:
        samples = list(csv.DictReader(fh, delimiter="\t"))
    print(f"Samples in manifest: {len(samples)}")
    print(f"R1 adapter: ^NNNN{PRIMER_F}...{revcomp(PRIMER_R)}")
    print(f"R2 adapter: ^NNNN{PRIMER_R}...{revcomp(PRIMER_F)}")

    summary = []
    for i, s in enumerate(samples, start=1):
        name = s["sample"]
        out1, out2 = OUT / f"{name}_R1.fastq.gz", OUT / f"{name}_R2.fastq.gz"
        report = LOGS / f"{name}.json"
        if not report.exists():
            print(f"[{i}/{len(samples)}] {name}")
            cmd = [sys.executable, "-m", "cutadapt",
                   "-a", f"^NNNN{PRIMER_F}...{revcomp(PRIMER_R)}",
                   "-A", f"^NNNN{PRIMER_R}...{revcomp(PRIMER_F)}",
                   "--discard-untrimmed", "-e", "0.15", "--minimum-length", "150",
                   "--json", str(report), "-o", str(out1), "-p", str(out2), s["R1"], s["R2"]]
            res = subprocess.run(cmd, capture_output=True, text=True)
            if res.returncode != 0:
                print(res.stderr)
                sys.exit(f"cutadapt failed for {name}")
        rep = json.loads(report.read_text())
        reads_in = rep["read_counts"]["input"]
        reads_out = rep["read_counts"]["output"]
        summary.append({"sample": name, "pairs_in": reads_in, "pairs_out": reads_out,
                        "percent_kept": round(100 * reads_out / reads_in, 1) if reads_in else 0})

    with open("results/cutadapt_summary.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0]), delimiter="\t")
        w.writeheader()
        w.writerows(summary)
    kept = sorted(x["percent_kept"] for x in summary)
    print(f"\nDone: {len(summary)} samples. Read pairs kept: median {kept[len(kept) // 2]} %, "
          f"lowest {kept[0]} %  -> results/cutadapt_summary.tsv")


if __name__ == "__main__":
    main()
