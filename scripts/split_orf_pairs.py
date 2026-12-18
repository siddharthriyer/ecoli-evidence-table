#!/usr/bin/env python3
"""Shortlist adjacent gene pairs that could be one frameshifted gene.

Keeps pairs that are on the same strand, close enough to be one gene, and in
different reading frames - the arrangement yabP/yabQ turned out to have. That
describes plenty of ordinary operon neighbours too, so this only narrows the
field; scripts/split_orf_scan.py does the test that decides.

Two numbers are computed for ranking:
  U       codons the downstream gene's own frame reads upstream of its start
          before hitting a stop. A gene split off by a frameshift carries on
          through the ancestral sequence; an unrelated neighbour does not.
  into_A  how far that run reaches back across the upstream gene, as a percent.

Needs the genome; downloads it once if missing.
Run from the project root:  python3 -I scripts/split_orf_pairs.py
Writes data/split_orf_pairs.json.
"""
import csv, json, os, re, urllib.request

GENOME = "/private/tmp/claude-501/s/435587083624/scratchpad/ecoli_genome/U00096.3.fna"
CAUTION = "/private/tmp/claude-501/s/435587083624/scratchpad/splitorf/caution.tsv"
STOPS = {"TAA", "TAG", "TGA"}
COMP = str.maketrans("ACGTacgt", "TGCAtgca")
rc = lambda s: s.translate(COMP)[::-1]

if not os.path.exists(GENOME):
    os.makedirs(os.path.dirname(GENOME), exist_ok=True)
    urllib.request.urlretrieve(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore"
        "&id=U00096.3&rettype=fasta&retmode=text", GENOME)
seq = "".join(l.strip() for l in open(GENOME) if not l.startswith(">"))

genes = {r["b"]: r for r in json.load(open("docs/genes.json")) if not r.get("rep")}
coords = {r["b"]: r for r in csv.DictReader(open("data/genome_coords.tsv"), delimiter="\t")}
loci = sorted((r for r in coords.values()
               if r["biotype"] in ("protein_coding", "pseudogene")),
              key=lambda r: int(r["start"]))

# UniProt's own caution / miscellaneous text, where there is any
caution = {}
if os.path.exists(CAUTION):
    M = "Miscellaneous [CC]"
    clean = lambda s: re.sub(r"\s+", " ", re.sub(r"\{ECO:[^}]*\}", "", re.sub(
        r"^(CAUTION|MISCELLANEOUS):\s*", "", s or ""))).strip()
    for r in csv.DictReader(open(CAUTION), delimiter="\t"):
        t = (clean(r["Caution"]) + " " + clean(r[M])).strip()
        if t:
            caution[r["Entry"]] = t
NOTE = re.compile(r"frameshift|frame shift|pseudogene|truncat|missing|"
                  r"interrupted|two ORFs|two separate", re.I)


def upstream_run(b, limit=400):
    c = coords[b]
    s, e, n = int(c["start"]), int(c["end"]), 0
    if c["strand"] == "+":
        p = s - 3
        while p >= 1 and n < limit and seq[p - 1:p + 2].upper() not in STOPS:
            p -= 3; n += 1
    else:
        p = e + 1
        while p + 2 <= len(seq) and n < limit and rc(seq[p - 1:p + 2]).upper() not in STOPS:
            p += 3; n += 1
    return n


out = []
for a, b in zip(loci, loci[1:]):
    if a["strand"] != b["strand"]:
        continue
    gap = int(b["start"]) - int(a["end"]) - 1
    if not (-30 <= gap <= 40) or (int(b["start"]) - int(a["start"])) % 3 == 0:
        continue
    ga, gb = genes.get(a["b"]), genes.get(b["b"])
    if not ga or not gb:
        continue
    up, dn = (ga, gb) if a["strand"] == "+" else (gb, ga)   # 5' gene first
    ua, ub = (a, b) if a["strand"] == "+" else (b, a)
    note = " | ".join(x for x in (caution.get(up["acc"], ""), caution.get(dn["acc"], "")) if x)
    U = upstream_run(ub["b"])
    la = int(ua["end"]) - int(ua["start"]) + 1
    out.append(dict(
        A=ua["b"], gA=up["g"], accA=up["acc"], lenA=up["len"], lvA=up["lv"],
        B=ub["b"], gB=dn["g"], accB=dn["acc"], lenB=dn["len"], lvB=dn["lv"],
        gap=gap, strand=a["strand"], U=U,
        into_A=round(100 * min(U * 3 - max(0, -gap), la) / la),
        weak=sum(1 for g in (up, dn) if g["lv"] in ("2A", "2B", "3A", "3B")),
        flagged=bool(NOTE.search(note)), note=note))

print(f"{len(out)} adjacent same-strand pairs, gap -30..40 nt, different frame")
both = [c for c in out if c["weak"] == 2]
print(f"  {len(both)} with no experimental evidence on either side")
both.sort(key=lambda c: -c["U"])
short = both[:45] + [c for c in both if c["flagged"] and c not in both[:45]]
json.dump(short, open("data/split_orf_pairs.json", "w"), indent=1)
print(f"  shortlisted {len(short)} -> data/split_orf_pairs.json")
