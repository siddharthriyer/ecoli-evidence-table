#!/usr/bin/env python3
"""Merge every per-gene result into one JSON array for the web table.

Writes site/genes.json: one record per line so the file stays diffable.
Run from the project root:  python3 -I scripts/build_table_data.py
"""
import csv, json, os, re

D = "data/"


def rows(path, key=None):
    with open(D + path, newline="") as fh:
        r = list(csv.DictReader(fh, delimiter="\t"))
    return {x[key]: x for x in r} if key else r


ann = rows("ecoli_genes_annotated.tsv", "acc")
ladder = rows("evidence_ladder.tsv")
afdb = rows("afdb50_summary.tsv", "gene")
plddt = rows("plddt.tsv", "gene")
fold = {}
for r in rows("foldseek_hits.tsv"):                 # keep the best call per gene
    rank = {"STRONG": 3, "MODERATE": 2, "WEAK": 1}
    if rank.get(r["call"], 0) > rank.get(fold.get(r["gene"], {}).get("call"), 0):
        fold[r["gene"]] = r
operon = rows("operon_context_hypotheses.tsv", "b")

PE = {"Evidence at protein level": "protein",
      "Evidence at transcript level": "transcript",
      "Inferred from homology": "homology",
      "Predicted": "predicted",
      "Uncertain": "uncertain"}

VAGUE = re.compile(r"DUF\d+|UPF\d+|uncharacteri[sz]ed|hypothetical", re.I)


def family(a):
    """The UniProt SIMILARITY line, stripped of ECO evidence tags."""
    s = a.get("similarity", "") or ""
    s = re.sub(r"\{ECO:[^}]*\}", "", s)
    s = re.sub(r"^SIMILARITY:\s*", "", s).strip()
    return re.sub(r"\s+", " ", s)


out = []
for L in ladder:
    acc = L["acc"]
    a = ann.get(acc, {})
    g = L["gene"]
    name = a.get("name", "")
    lvl = L["evidence_level"]
    fam = family(a)
    dbs = [d for d in (a.get("domain_dbs") or "").split(",") if d]

    # the verdict column: what this gene's evidence actually amounts to
    if lvl in ("1A", "1B"):
        verdict = "Molecular function known"
    elif lvl == "1C":
        # process shown by experiment; split on whether the protein has a real name
        verdict = ("Role shown, protein unnamed" if VAGUE.search(name)
                   else "Role shown, protein named")
    elif lvl == "2A" or (lvl == "2B" and not VAGUE.search(name)):
        verdict = "Inferred, never tested"
    elif lvl == "2B":
        verdict = "Family only, no function"
    else:
        verdict = "Nothing at all"

    rec = {
        "b": L["b"], "g": g, "acc": acc, "n": name, "len": int(L["length"]),
        "lv": lvl, "lvl": L["level_label"], "v": verdict,
        "pe": PE.get(a.get("pe", ""), ""),
        "ec": a.get("exp_codes", ""), "ngo": int(a.get("n_go") or 0),
        "cat": a.get("catalytic") == "True", "tm": a.get("tm") == "True",
        "pf": a.get("pfam", ""), "db": dbs, "fam": fam,
        "dark": L["in_dark_set"] == "True",
    }

    if g in plddt:
        rec["pl"] = round(float(plddt[g]["mean_plddt"]), 1)
    if g in fold:
        f = fold[g]
        rec["fs"] = {"call": f["call"], "pdb": f["pdb"], "desc": f["desc"],
                     "e": f["evalue"], "tm": f["tm"]}
    if g in afdb:
        x = afdb[g]
        rec["af"] = {"call": x["call"], "nsig": int(x["n_sig"] or 0),
                     "gen": int(x["n_genera"] or 0),
                     "out": int(x["n_outside_entero"] or 0),
                     "e": x["best_e"], "ann": x["annotations"]}
    if L["b"] in operon:
        o = operon[L["b"]]
        rec["op"] = {"l": o["left_gene"], "lf": o["left_function"],
                     "r": o["right_gene"], "rf": o["right_function"]}

    out.append(rec)

os.makedirs("site", exist_ok=True)
with open("site/genes.json", "w") as fh:
    fh.write("[\n")
    fh.write(",\n".join(json.dumps(r, separators=(",", ":")) for r in out))
    fh.write("\n]\n")

print(f"{len(out)} genes -> site/genes.json "
      f"({os.path.getsize('site/genes.json')/1e6:.2f} MB)")
for k in ("fs", "af", "op", "pl"):
    print(f"  with {k}: {sum(1 for r in out if k in r)}")
