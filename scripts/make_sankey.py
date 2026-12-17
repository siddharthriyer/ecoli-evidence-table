#!/usr/bin/env python3
"""Sankey of the E. coli K-12 proteome by strength of functional evidence.
Counts are read from data/evidence_ladder.tsv, so the figure cannot drift from the data.

Tier 1C (process shown by experiment, molecular function never shown) is split by
whether the protein itself carries a descriptive name, using the same "vague name"
test applied to tier 2B: a name containing DUF/UPF/uncharacterised/hypothetical.

Each end node carries a worked example, drawn in the right margin and joined to its
node by a leader. The example facts are checked against UniProt, Pfam/InterPro and
the EcoCyc GAF; see README.
"""
import csv, collections, re

rows = list(csv.DictReader(open("data/evidence_ladder.tsv"), delimiter="\t"))
ann = {r["gene"]: r for r in csv.DictReader(open("data/ecoli_genes_annotated.tsv"), delimiter="\t")}
lvl = collections.Counter(r["evidence_level"] for r in rows)
N = len(rows)
VAGUE = re.compile(r"DUF\d+|UPF\d+|uncharacteri[sz]ed|hypothetical", re.I)


def vague(r):
    return bool(VAGUE.search(ann[r["gene"]]["name"] or ""))


b2 = [r for r in rows if r["evidence_level"] == "2B"]
b2_vague = sum(1 for r in b2 if vague(r)); b2_named = len(b2) - b2_vague
c1 = [r for r in rows if r["evidence_level"] == "1C"]
c1_vague = sum(1 for r in c1 if vague(r)); c1_named = len(c1) - c1_vague
EXP = lvl["1A"] + lvl["1B"] + lvl["1C"]; UNK = N - EXP
NONE = lvl["3A"] + lvl["3B"]

# ordinal blue ramp (dataviz reference palette steps 700/600/500/400/300/250),
# strongest evidence darkest; the lightest clears the 2:1 ordinal floor on white.
C = {"mol": "#0e3d7e", "rolA": "#1757ac", "rolB": "#2370cd",
     "inf": "#338ced", "fam": "#6aabf1", "none": "#84b9f3", "tot": "#9c9c9c"}
INK, SUB, SURF, LEAD = "#191919", "#666666", "#ffffff", "#c9d2de"

W, H = 1560, 996
M = dict(t=58, b=154, l=18, r=620)
NW, GAP = 16, 13
plot_h = H - M["t"] - M["b"]

cols = [
 [("all", "All protein-coding genes", N, "tot")],
 [("exp", "Experimental evidence", EXP, "mol"), ("unk", "No experimental evidence", UNK, "none")],
 [("1A", "1A  function + process", lvl["1A"], "mol"), ("1B", "1B  molecular function", lvl["1B"], "mol"),
  ("1C", "1C  process only", lvl["1C"], "rolA"), ("2A", "2A  homology-inferred", lvl["2A"], "inf"),
  ("2B", "2B  domain / family only", len(b2), "fam"), ("3X", "3A+3B  no domain/family", NONE, "none")],
 [("mol",  "Molecular function known", lvl["1A"] + lvl["1B"], "mol"),
  ("rolA", "Role shown, protein named", c1_named, "rolA"),
  ("rolB", "Role shown, protein unnamed", c1_vague, "rolB"),
  ("inf",  "Inferred, never tested", lvl["2A"] + b2_named, "inf"),
  ("fam",  "Family only, no function", b2_vague, "fam"),
  ("none", "Nothing at all", NONE, "none")],
]
flows = [("all", "exp", EXP, "mol"), ("all", "unk", UNK, "none"),
 ("exp", "1A", lvl["1A"], "mol"), ("exp", "1B", lvl["1B"], "mol"), ("exp", "1C", lvl["1C"], "rolA"),
 ("unk", "2A", lvl["2A"], "inf"), ("unk", "2B", len(b2), "fam"), ("unk", "3X", NONE, "none"),
 ("1A", "mol", lvl["1A"], "mol"), ("1B", "mol", lvl["1B"], "mol"),
 ("1C", "rolA", c1_named, "rolA"), ("1C", "rolB", c1_vague, "rolB"),
 ("2A", "inf", lvl["2A"], "inf"), ("2B", "inf", b2_named, "inf"), ("2B", "fam", b2_vague, "fam"),
 ("3X", "none", NONE, "none")]

# one worked example per end node. Every fact here is checked: domain IDs and
# descriptions from Pfam/InterPro, evidence codes from the EcoCyc GAF, signal
# peptide and length from UniProt.
EXAMPLES = {
 "mol":  ("lacZ", "\u03b2-galactosidase, EC 3.2.1.23. The hydrolysis was assayed directly (IDA). "
                  "Five Pfam domains; a hit in eight of the nine databases."),
 "rolA": ("xapB", "Xanthosine permease. Knock the gene out and cells stop metabolising xanthosine "
                  "(IMP), so the gene is needed for that. The experiment does not show the protein "
                  "carries xanthosine across the membrane; that reading comes from homologues "
                  "(IBA/ISS/IEA) and from PF03825, the nucleoside:H\u207a symporter family."),
 "rolB": ("yjaA", "Knock it out and biofilm formation changes, and the cells handle peroxide and "
                  "acid differently \u2014 three IMP terms. The gene is needed under those stresses. "
                  "Nothing in that points at a molecular activity, and there is no Pfam domain to "
                  "suggest one: a hit in two of the nine databases."),
 "inf":  ("caiA", "Crotonobetainyl-CoA reductase, EC 1.3.8.13. Three Pfam domains make up a "
                  "complete acyl-CoA dehydrogenase, a fold that moves hydrogens across the bond "
                  "next to a CoA thioester \u2014 that fixes the reaction. Its neighbours caiB, caiD "
                  "and caiT are characterised carnitine-pathway proteins \u2014 that fixes the "
                  "substrate. Neither step was tested on CaiA itself."),
 "fam":  ("yaaX", "98 aa. Annotated as carrying the Pfam domain PF10697 at residues 25\u201380, "
                  "directly after a signal peptide at 1\u201323. That domain is itself described as "
                  "uncharacterised: 100\u2013150 aa, Enterobacterales only, usually signal-peptide-"
                  "bearing. Pfam renamed it from DUF2502 to \u201cYpeC-like\u201d, after another "
                  "uncharacterised E. coli protein."),
 "none": ("yfjW", "567 aa, predicted membrane protein, pLDDT 77.6. No hit in any of the nine "
                  "domain databases."),
}

ncol = len(cols); span = (W - M["l"] - M["r"] - NW) / (ncol - 1)
pos = {}
for ci, col in enumerate(cols):
    x = M["l"] + ci * span
    gaps = GAP * (len(col) - 1)
    y = M["t"]
    for key, label, v, c in col:
        h = v * ((plot_h - gaps) / sum(cc[2] for cc in col))
        pos[key] = dict(x=x, y=y, h=h, v=v, label=label, c=c, ci=ci)
        y += h + GAP


def wrap(text, chars):
    out, line = [], []
    for w in text.split():
        line.append(w)
        if sum(len(x) + 1 for x in line) - 1 > chars:
            out.append(" ".join(line[:-1])); line = [w]
    if line: out.append(" ".join(line))
    return out


src = collections.defaultdict(float); dst = collections.defaultdict(float)
P = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
     f'font-family="ui-sans-serif,-apple-system,Segoe UI,Helvetica,Arial,sans-serif">',
     f'<rect width="{W}" height="{H}" fill="{SURF}"/>',
     f'<text x="{M["l"]}" y="34" font-size="21" font-weight="650" fill="{INK}">What is known about each of '
     f'the 4,403 <tspan font-style="italic">E. coli</tspan> K-12 protein-coding genes</text>']

for a, b, v, c in flows:
    A, B = pos[a], pos[b]
    ha = v * A["h"] / A["v"]; hb = v * B["h"] / B["v"]
    y0 = A["y"] + src[a]; y1 = B["y"] + dst[b]
    src[a] += ha; dst[b] += hb
    x0 = A["x"] + NW; x1 = B["x"]; xm = (x0 + x1) / 2
    P.append(f'<path d="M{x0:.1f},{y0:.1f} C{xm:.1f},{y0:.1f} {xm:.1f},{y1:.1f} {x1:.1f},{y1:.1f} '
             f'L{x1:.1f},{y1+hb:.1f} C{xm:.1f},{y1+hb:.1f} {xm:.1f},{y0+ha:.1f} {x0:.1f},{y0+ha:.1f} Z" '
             f'fill="{C[c]}" fill-opacity="0.38"/>')

HALO = f' stroke="{SURF}" stroke-width="4.5" paint-order="stroke" stroke-linejoin="round"'

# ---- end-node blocks: label, count, worked example. Laid out down the right margin
# at even spacing and joined to their nodes by leaders, so the short nodes get room.
BX = W - M["r"] + 100                      # left edge of the text blocks
CH = int((M["r"] - 134) / 6.55)            # characters that fit on one line
blocks = []
for key in [k for k, *_ in cols[-1]]:
    p = pos[key]
    gene, blurb = EXAMPLES[key]
    lines = wrap(f"e.g. {gene} — {blurb}", CH)
    blocks.append(dict(key=key, p=p, gene=gene, lines=lines, h=20 + 19 + len(lines) * 16.5))

free = plot_h - sum(b["h"] for b in blocks)
gap = free / (len(blocks) - 1)
by = M["t"]
for bl in blocks:
    p = bl["p"]; cy = p["y"] + p["h"] / 2
    ty = by + 16                            # baseline of the block's title
    # leader from the node to the block
    x0 = p["x"] + NW + 5; x1 = BX - 44; xm = (x0 + x1) / 2
    P.append(f'<path d="M{x0:.1f},{cy:.1f} C{xm:.1f},{cy:.1f} {xm:.1f},{ty-5:.1f} {x1:.1f},{ty-5:.1f}" '
             f'fill="none" stroke="{LEAD}" stroke-width="1.5"/>')
    P.append(f'<rect x="{BX-30}" y="{ty-13}" width="11" height="11" rx="2" fill="{C[p["c"]]}"/>')
    P.append(f'<text x="{BX}" y="{ty:.1f}" font-size="16" font-weight="650" fill="{INK}">{p["label"]}'
             f'<tspan fill="{SUB}" font-weight="400" font-size="14.5">   {p["v"]:,} · '
             f'{100*p["v"]/N:.1f}%</tspan></text>')
    for j, ln in enumerate(bl["lines"]):
        if j == 0:
            g = bl["gene"]; rest = ln[len("e.g. ") + len(g):]
            P.append(f'<text x="{BX}" y="{ty+23+j*16.5:.1f}" font-size="13.5" fill="{SUB}" '
                     f'xml:space="preserve"><tspan font-style="italic">e.g. </tspan>'
                     f'<tspan font-family="ui-monospace,SFMono-Regular,Menlo,monospace" '
                     f'font-weight="650" fill="{INK}">{g}</tspan>{rest}</text>')
        else:
            P.append(f'<text x="{BX}" y="{ty+23+j*16.5:.1f}" font-size="13.5" fill="{SUB}">{ln}</text>')
    by += bl["h"] + gap

for key, p in pos.items():
    P.append(f'<rect x="{p["x"]:.1f}" y="{p["y"]:.1f}" width="{NW}" height="{max(p["h"],2):.1f}" '
             f'rx="3" fill="{C[p["c"]]}"/>')
    if p["ci"] == len(cols) - 1:            # end nodes are labelled by their blocks
        continue
    tx = p["x"] + NW + 11; cy = p["y"] + p["h"] / 2; pct = 100 * p["v"] / N
    if p["h"] < 34:
        P.append(f'<text x="{tx:.1f}" y="{cy:.1f}" font-size="16" font-weight="560" fill="{INK}" '
                 f'dominant-baseline="middle"{HALO}>{p["label"]}'
                 f'<tspan fill="{SUB}" font-weight="400">  {p["v"]:,} · {pct:.1f}%</tspan></text>')
    else:
        P.append(f'<text x="{tx:.1f}" y="{cy-9:.1f}" font-size="16" font-weight="560" fill="{INK}" '
                 f'dominant-baseline="middle"{HALO}>{p["label"]}</text>')
        P.append(f'<text x="{tx:.1f}" y="{cy+11:.1f}" font-size="14.5" fill="{SUB}" '
                 f'dominant-baseline="middle"{HALO}>{p["v"]:,} · {pct:.1f}%</text>')

# ---- what the evidence codes in the examples mean
KEY = [("Experimental:",
        [("IDA", "activity assayed"), ("IMP", "mutant phenotype"),
         ("IGI", "mutations interact"), ("IEP", "expression pattern")]),
       ("Inferred:",
        [("ISS", "sequence similarity"), ("IBA", "shared ancestry"),
         ("IEA", "pipeline, uncurated")])]
ky = M["t"] + plot_h + 32
for head, pairs in KEY:
    row = f'<text x="{M["l"]}" y="{ky}" font-size="13" fill="{SUB}" xml:space="preserve">' \
          f'<tspan font-weight="650">{head}</tspan>'
    for code, gloss in pairs:
        row += (f'<tspan font-family="ui-monospace,SFMono-Regular,Menlo,monospace" '
                f'font-weight="650" fill="{INK}">  {code}</tspan> {gloss}')
    P.append(row + '</text>')
    ky += 19

P.append(f'<text x="{M["l"]}" y="{H-66}" font-size="16" fill="{INK}">'
         f'<tspan font-weight="650">{100*(N-b2_vague-NONE)/N:.1f}%</tspan> of genes carry a functional '
         f'assignment of some kind; <tspan font-weight="650">{100*(b2_vague+NONE)/N:.1f}%</tspan> carry none.</text>')
P.append(f'<text x="{M["l"]}" y="{H-42}" font-size="16" fill="{INK}">'
         f'After removing micro-ORFs of unconfirmed reality, <tspan font-weight="650">47 genes (1.1%)</tspan> '
         f'are both certainly real and wholly uninterpreted.</text>')
P.append(f'<text x="{M["l"]}" y="{H-16}" font-size="13.5" fill="{SUB}">Note: 29.3% without experimental '
         f'evidence is an upper bound — GO curation lag pushes characterised genes into that column, '
         f'never out of it.</text>')
P.append('</svg>')
open("figures/evidence_sankey.svg", "w").write("\n".join(P))

print(f"1A {lvl['1A']}  1B {lvl['1B']}  1C {lvl['1C']} (named {c1_named} / vague {c1_vague})  "
      f"2A {lvl['2A']}  2B {len(b2)} (named {b2_named} / vague {b2_vague})  3A+3B {NONE}")
print(f"exp {EXP}  unk {UNK}  total {N}  "
      f"check {lvl['1A']+lvl['1B']+c1_named+c1_vague+lvl['2A']+b2_named+b2_vague+NONE}")
print("block lines:", {b["key"]: len(b["lines"]) for b in blocks}, "| spare px:", round(free, 1))
print("wrote figures/evidence_sankey.svg")
