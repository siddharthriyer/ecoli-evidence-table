#!/usr/bin/env python3
"""Extract genome coordinates for every gene of E. coli K-12 MG1655.

Source: the RefSeq annotation of NC_000913.3 (assembly GCF_000005845.2, ASM584v2),
whose locus tags are the b-numbers this project joins on.

    curl -L -o mg1655.gff.gz https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/\\
GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.gff.gz
    python3 -I scripts/build_coords.py /path/to/mg1655.gff.gz

Every gene feature is kept, not just protein-coding ones, so the neighbourhood map
can show tRNA, rRNA and ncRNA neighbours instead of silently skipping them.
Writes data/genome_coords.tsv.
"""
import gzip, sys, re

GENOME_LEN = 4641652            # NC_000913.3, from the GFF's sequence-region line

path = sys.argv[1]
op = gzip.open if path.endswith(".gz") else open

rows = []
with op(path, "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        c = line.rstrip("\n").split("\t")
        if len(c) < 9 or c[2] not in ("gene", "pseudogene"):
            continue
        at = dict(kv.split("=", 1) for kv in c[8].split(";") if "=" in kv)
        tag = at.get("locus_tag", "")
        if not tag:
            continue
        rows.append((tag, at.get("Name", ""), int(c[3]), int(c[4]), c[6],
                     at.get("gene_biotype", "") or c[2]))

rows.sort(key=lambda r: r[2])
with open("data/genome_coords.tsv", "w") as out:
    out.write("b\tname\tstart\tend\tstrand\tbiotype\n")
    for r in rows:
        out.write("\t".join(map(str, r)) + "\n")

kinds = {}
for r in rows:
    kinds[r[5]] = kinds.get(r[5], 0) + 1
print(f"{len(rows)} genes -> data/genome_coords.tsv")
print(" genome length:", f"{GENOME_LEN:,}", "bp")
print(" biotypes:", dict(sorted(kinds.items(), key=lambda x: -x[1])))
print(" b-number tags:", sum(1 for r in rows if re.fullmatch(r"b\d+", r[0])))
