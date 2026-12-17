#!/usr/bin/env python3
"""Summarise the AFDB50 / Swiss-Prot / CATH50 search of the no-hit dark proteins."""
import csv, glob, os, re, sys, collections

D = os.path.join(os.path.dirname(__file__), "..")
COLS = ["gene","db","target","fident","alnlen","qstart","qend","tstart","tend",
        "prob","evalue","score","qlen","tlen","taxid","taxname"]

plddt = {r["gene"]: float(r["mean_plddt"])
         for r in csv.DictReader(open(f"{D}/data/plddt.tsv"), delimiter="\t")}
dark = {r["gene"]: r for r in csv.DictReader(open(f"{D}/data/dark_set_v2.tsv"), delimiter="\t")}

UNINFORMATIVE = re.compile(
    r"uncharacteri[sz]ed|hypothetical|DUF\d+|putative protein|protein of unknown|"
    r"^unnamed|ORF|predicted protein", re.I)

rows = []
for f in sorted(glob.glob(f"{D}/afdb50/*.m8")):
    for line in open(f):
        p = line.rstrip("\n").split("\t")
        if len(p) < len(COLS):
            continue
        rows.append(dict(zip(COLS, p)))

by_gene = collections.defaultdict(list)
for r in rows:
    r["evalue"] = float(r["evalue"]); r["fident"] = float(r["fident"])
    r["qcov"] = (int(r["qend"]) - int(r["qstart"]) + 1) / max(1, int(r["qlen"]))
    r["tcov"] = (int(r["tend"]) - int(r["tstart"]) + 1) / max(1, int(r["tlen"]))
    r["desc"] = r["target"].split(" ", 1)[1] if " " in r["target"] else ""
    m = re.match(r"AF-([A-Z0-9]+)-F\d", r["target"])
    r["tacc"] = m.group(1) if m else ""
    if r["tacc"] and r["tacc"] == dark.get(r["gene"], {}).get("acc"):
        continue   # self-hit (the query's own AlphaFold entry in Swiss-Prot)
    r["informative"] = bool(r["desc"]) and not UNINFORMATIVE.search(r["desc"])
    by_gene[r["gene"]].append(r)

out = open(f"{D}/data/afdb50_summary.tsv", "w", newline="")
w = csv.writer(out, delimiter="\t")
w.writerow(["gene","plddt","len","n_hits","n_informative","best_e","best_informative_e",
            "best_informative_desc","best_informative_db","best_informative_fident",
            "best_informative_qcov","best_informative_tax","n_taxa","call"])

genes = sorted(set(dark) & (set(by_gene) | set()))
for g in sorted(dark):
    hs = by_gene.get(g, [])
    if g not in by_gene and g not in {x["gene"] for x in rows}:
        continue
    hs.sort(key=lambda r: r["evalue"])
    inf = [r for r in hs if r["informative"] and r["evalue"] < 1e-3]
    taxa = {r["taxname"] for r in hs}
    best = hs[0] if hs else None
    bi = inf[0] if inf else None
    pl = plddt.get(g, float("nan"))
    # call
    if not hs:
        call = "no_hit"
    elif bi and bi["evalue"] < 1e-10 and bi["qcov"] > 0.5:
        call = "STRONG" if pl >= 70 else "STRONG_lowconf_model"
    elif bi and bi["evalue"] < 1e-3:
        call = "weak_functional"
    elif pl < 50:
        call = "low_confidence_model"
    else:
        call = "dark_family_only"   # homologues exist, none annotated
    w.writerow([g, f"{pl:.1f}", dark[g]["length"], len(hs), len(inf),
                f"{best['evalue']:.2e}" if best else "",
                f"{bi['evalue']:.2e}" if bi else "",
                bi["desc"] if bi else "", bi["db"] if bi else "",
                f"{bi['fident']:.1f}" if bi else "",
                f"{bi['qcov']:.2f}" if bi else "",
                bi["taxname"] if bi else "",
                len(taxa), call])
out.close()
print(open(f"{D}/data/afdb50_summary.tsv").read())
