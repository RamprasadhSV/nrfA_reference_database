"""
01_build_nrfA_refdb.py
Build a small nrfA reference database (SQLite + FASTA + taxonomy table).

Source: the curated NrfA protein set of Saghai, Pold, Jones & Hallin (2023)
Nature Communications 14:8249, deposited on Zenodo 10.5281/zenodo.8026657.
It holds 1,150 full-length NrfA proteins from genomes, checked for the
catalytic motifs, with GTDB taxonomy for every genome.

What the script does
  1. downloads two files from Zenodo (alignment + metadata), checks their md5
  2. reads the protein alignment and removes the gap characters ("-", ".")
  3. joins each protein with its taxonomy and clade from the metadata
  4. writes  database/nrfA_refdb.sqlite   (the database, 3 tables)
             database/nrfA_ref_proteins.fasta
             database/nrfA_ref_taxonomy.tsv
  5. prints a few example queries so you can see what the database is for

Run from the project folder (Python 3, standard library only):
    python scripts/01_build_nrfA_refdb.py
"""

import csv
import hashlib
import io
import sqlite3
import sys
import time
import urllib.error
import urllib.request
import zipfile
from datetime import date
from pathlib import Path

RECORD = "8026657"
OUT = Path("database")                     # built database (git-ignored, rebuild with this script)
RAW = Path("source/zenodo_8026657")        # downloaded source files (git-ignored)
ALN_IN_ZIP = "alignments_and_HMMs/NrfA_alignment_for_HMM.fasta"


# md5 checksums published on the Zenodo record (checked 29 Dec 2026)
EXPECTED_MD5 = {
    "alignments_and_HMMs.zip": "ae840f2c47af84897afde6fa34c46156",
    "Metadata_nrfA_assemblies.csv": "55dca887869eeebac8893783b9d51cbb",
}
VERSION = "Zenodo record 8026657"


def get(url, tries=4):
    """Download a URL and return the bytes. Zenodo sometimes answers
    504 Gateway Time-out when busy, so wait and try again a few times."""
    for attempt in range(1, tries + 1):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read()
        except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError) as e:
            if attempt == tries:
                raise
            wait = 10 * attempt
            print(f"  {e}; trying again in {wait} s (attempt {attempt + 1} of {tries})")
            time.sleep(wait)


def download_files(names):
    """Download each file once (skip it if it is already there) and check its md5."""
    RAW.mkdir(parents=True, exist_ok=True)
    for name in names:
        path = RAW / name
        if not path.exists():
            print(f"Downloading {name} ...")
            path.write_bytes(get(f"https://zenodo.org/records/{RECORD}/files/{name}?download=1"))
        md5 = hashlib.md5(path.read_bytes()).hexdigest()
        status = "OK" if md5 == EXPECTED_MD5[name] else "MISMATCH"
        print(f"  {name}: md5 {md5} {status}")
        if status != "OK":
            sys.exit(f"Checksum mismatch for {name}. Delete {path} and run again.")
    return VERSION, {n: {"checksum": "md5:" + EXPECTED_MD5[n]} for n in names}


def read_fasta(text):
    """Return a list of (id, sequence) from FASTA text."""
    records, name, parts = [], None, []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            if name:
                records.append((name, "".join(parts)))
            name, parts = line[1:].split()[0], []
        elif line:
            parts.append(line)
    if name:
        records.append((name, "".join(parts)))
    return records


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    version, files = download_files(["alignments_and_HMMs.zip", "Metadata_nrfA_assemblies.csv"])

    # 1. proteins: aligned sequences -> plain sequences (gaps removed)
    with zipfile.ZipFile(RAW / "alignments_and_HMMs.zip") as z:
        aln = z.read(ALN_IN_ZIP).decode()
    proteins = [(sid, seq.replace("-", "").replace(".", "").upper()) for sid, seq in read_fasta(aln)]
    print(f"Proteins in alignment: {len(proteins)}")

    # 2. metadata: one row per protein (sequence_id_tree), with GTDB taxonomy and clade
    with open(RAW / "Metadata_nrfA_assemblies.csv", newline="", encoding="utf-8") as fh:
        meta = {row["sequence_id_tree"]: row for row in csv.DictReader(fh)}
    missing = [sid for sid, _ in proteins if sid not in meta]
    print(f"Proteins without metadata: {len(missing)}")

    # 3. the database: three tables linked by keys
    db_path = OUT / "nrfA_refdb.sqlite"
    if db_path.exists():
        db_path.unlink()          # rebuild from scratch every time
    con = sqlite3.connect(db_path)
    con.executescript("""
        CREATE TABLE source (
            source_id   INTEGER PRIMARY KEY,
            name        TEXT,
            doi         TEXT,
            file        TEXT,
            md5         TEXT,
            downloaded  TEXT
        );
        CREATE TABLE genome (
            accession     TEXT PRIMARY KEY,   -- NCBI assembly, e.g. GCA_000685155.1
            phylum_gtdb   TEXT,
            class_gtdb    TEXT,
            genome_type   TEXT,               -- isolate, MAG, ...
            busco_completeness REAL,
            nrfA_copies   INTEGER
        );
        CREATE TABLE protein (
            seq_id     TEXT PRIMARY KEY,      -- name used in the alignment and tree
            accession  TEXT REFERENCES genome(accession),
            gene       TEXT,                  -- nrfA
            clade      TEXT,                  -- NrfA or NrfA-CXXCH
            length_aa  INTEGER,
            sequence   TEXT,
            source_id  INTEGER REFERENCES source(source_id)
        );
    """)
    today = date.today().isoformat()
    for i, name in enumerate(["alignments_and_HMMs.zip", "Metadata_nrfA_assemblies.csv"], start=1):
        con.execute("INSERT INTO source VALUES (?,?,?,?,?,?)",
                    (i, f"Saghai et al. 2023 Nat Commun, {version}",
                     "10.5281/zenodo.8026657", name,
                     files[name]["checksum"].replace("md5:", ""), today))

    def num(x, cast):
        try:
            return cast(x)
        except (TypeError, ValueError):
            return None

    for sid, seq in proteins:
        m = meta.get(sid, {})
        acc = m.get("NCBI_accession") or sid
        con.execute("INSERT OR IGNORE INTO genome VALUES (?,?,?,?,?,?)",
                    (acc, m.get("phylum_GTDB"), m.get("class_GTDB"), m.get("type"),
                     num(m.get("busco_completeness"), float), num(m.get("nrfA_copies"), int)))
        con.execute("INSERT INTO protein VALUES (?,?,?,?,?,?,?)",
                    (sid, acc, "nrfA", m.get("clade"), len(seq), seq, 1))
    con.commit()

    # 4. flat exports, the formats most classification tools read
    with open(OUT / "nrfA_ref_proteins.fasta", "w", encoding="utf-8") as fa, \
         open(OUT / "nrfA_ref_taxonomy.tsv", "w", encoding="utf-8") as tx:
        tx.write("seq_id\tphylum\tclass\tclade\n")
        for sid, phy, cla, clade, seq in con.execute("""
                SELECT p.seq_id, g.phylum_gtdb, g.class_gtdb, p.clade, p.sequence
                FROM protein p JOIN genome g USING (accession) ORDER BY p.seq_id"""):
            fa.write(f">{sid}\n")
            for k in range(0, len(seq), 60):
                fa.write(seq[k:k + 60] + "\n")
            tx.write(f"{sid}\t{phy}\t{cla}\t{clade}\n")

    # 5. example queries: what a database lets you ask
    print("\nExample queries")
    q = lambda sql: con.execute(sql).fetchall()
    print("Proteins, genomes:", q("SELECT COUNT(*) FROM protein")[0][0],
          q("SELECT COUNT(*) FROM genome")[0][0])
    print("By clade:", q("SELECT clade, COUNT(*) FROM protein GROUP BY clade"))
    print("Top phyla:", q("""SELECT g.phylum_gtdb, COUNT(*) n FROM protein p JOIN genome g USING (accession)
                             GROUP BY 1 ORDER BY n DESC LIMIT 6"""))
    print("Protein length (min, median-ish, max):",
          q("SELECT MIN(length_aa), (SELECT length_aa FROM protein ORDER BY length_aa "
            "LIMIT 1 OFFSET (SELECT COUNT(*)/2 FROM protein)), MAX(length_aa) FROM protein")[0])
    print("Genomes with more than one nrfA copy:",
          q("SELECT COUNT(*) FROM genome WHERE nrfA_copies > 1")[0][0])
    con.close()
    print(f"\nWritten: {db_path}, nrfA_ref_proteins.fasta, nrfA_ref_taxonomy.tsv in {OUT}")


if __name__ == "__main__":
    main()
