#!/usr/bin/env python3
"""Shortlist adjacent gene pairs that could be one gene written as two.

Keeps pairs on the same strand, adjacent, and close enough to be one gene.

The first version also demanded a different reading frame and no experimental
evidence on either side. Both were wrong, and the pairs UniProt already calls
two ORFs show why: ygeO/ygeN is split by an IS insertion that leaves the halves
IN THE SAME FRAME, and yjjP/yjjB - "a split-type ThrE family transporter", one
protein in other organisms - carries experimental evidence on both sides. A
premature stop codon splits a gene without shifting the frame at all. So frame
is recorded and ranked on, not required, and only pairs with experimental
evidence on BOTH sides are dropped.

This still only narrows the field; scripts/split_orf_scan.py does the test that
decides.

Two numbers are computed for ranking:
  U       codons the downstream gene's own frame reads upstream of its start
          before hitting a stop. A gene split off by a frameshift carries on
          through the ancestral sequence; an unrelated neighbour does not.
  into_A  how far that run reaches back across the upstream gene, as a percent.
  frame   0 means the two pieces are in the same frame, so a stop codon or an
          in-frame insertion would be what separates them, not a frameshift.

Needs the genome; downloads it once if missing.
Run from the project root:  python3 -I scripts/split_orf_pairs.py
Writes data/split_orf_pairs.json.
"""
import csv, json, os, re, urllib.request

GAP_LO, GAP_HI = -120, 100       # how far apart the two halves may sit
LIMIT = 360                      # how many pairs to hand to the scan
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

# Pairs UniProt already describes as one gene read as two. Kept whatever the
# filters say, and put at the head of the shortlist, because a run that does not
# reproduce them is not worth reading. Only yabP/yabQ is a positive: running
# them showed what the others really are.
#   yabP/yabQ   positive - two annotated halves, intact relatives in the cluster
#   ilvX/ilvG   negative - ilvG's missing half is not annotated as a gene, and
#               ilvX, upstream, is a different ORF entirely
#   ygeO/ygeN   negative - the two ORFs UniProt means are both inside ygeN's own
#               annotated span, not ygeN and its neighbour
#   yjjP/yjjB   negative here, though it is a real ancestral split: the fused
#               ThrE protein is too distant to share a UniRef50 cluster
# Two of the three say the same thing about this test's reach. A pair scan can
# only see a split whose halves are BOTH annotated, adjacent genes.
CONTROL = {("yjjP", "yjjB"), ("yabP", "yabQ"), ("ygeO", "ygeN"), ("ilvX", "ilvG")}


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
    if not (GAP_LO <= gap <= GAP_HI):
        continue
    ga, gb = genes.get(a["b"]), genes.get(b["b"])
    if not ga or not gb:
        continue
    pair = (ga["g"], gb["g"]) if a["strand"] == "+" else (gb["g"], ga["g"])
    if ga["lv"][0] == "1" and gb["lv"][0] == "1" and pair not in CONTROL:
        continue                                   # both already characterised
    up, dn = (ga, gb) if a["strand"] == "+" else (gb, ga)   # 5' gene first
    ua, ub = (a, b) if a["strand"] == "+" else (b, a)
    note = " | ".join(x for x in (caution.get(up["acc"], ""), caution.get(dn["acc"], "")) if x)
    U = upstream_run(ub["b"])
    la = int(ua["end"]) - int(ua["start"]) + 1
    out.append(dict(
        A=ua["b"], gA=up["g"], accA=up["acc"], lenA=up["len"], lvA=up["lv"],
        B=ub["b"], gB=dn["g"], accB=dn["acc"], lenB=dn["len"], lvB=dn["lv"],
        gap=gap, strand=a["strand"], U=U,
        frame=(int(b["start"]) - int(a["start"])) % 3,
        into_A=round(100 * min(U * 3 - max(0, -gap), la) / la),
        weak=sum(1 for g in (up, dn) if g["lv"][0] != "1"),
        flagged=bool(NOTE.search(note)), note=note))

print(f"{len(out)} adjacent same-strand pairs, gap {GAP_LO}..{GAP_HI} nt, "
      f"not both characterised")
print(f"  {sum(1 for c in out if c['weak'] == 2)} with no experimental evidence either side")
print(f"  {sum(1 for c in out if c['frame'] == 0)} in the same reading frame")
print(f"  {sum(1 for c in out if c['flagged'])} carrying a UniProt truncation note")

# controls first: four bugs in the scan were only visible because yabP/yabQ
# stopped passing
out.sort(key=lambda c: (0 if (c["gA"], c["gB"]) in CONTROL else 1,
                        -c["flagged"], -c["weak"], -c["U"]))
short = out[:LIMIT]
json.dump(short, open("data/split_orf_pairs.json", "w"), indent=1)
print(f"  shortlisted {len(short)} -> data/split_orf_pairs.json")
print(f"  controls present: "
      f"{sorted(c['gA']+'+'+c['gB'] for c in short if (c['gA'], c['gB']) in CONTROL)}")
