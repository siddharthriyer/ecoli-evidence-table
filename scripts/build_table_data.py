#!/usr/bin/env python3
"""Merge every per-gene result into one JSON array for the web table.

Writes docs/genes.json: one record per line so the file stays diffable.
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
coords = rows("genome_coords.tsv", "b")


def sequences(path="data/proteome.fasta"):
    """UniProt FASTA -> {accession: sequence}."""
    seqs, acc, buf = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if acc:
                seqs[acc] = "".join(buf)
            acc = line.split("|")[1] if "|" in line else line[1:].split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if acc:
        seqs[acc] = "".join(buf)
    return seqs


seqs = sequences()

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
    if L["b"] in coords:
        c = coords[L["b"]]
        rec["loc"] = [int(c["start"]), int(c["end"]), c["strand"]]
    if L["b"] in operon:
        o = operon[L["b"]]
        rec["op"] = {"l": o["left_gene"], "lf": o["left_function"],
                     "r": o["right_gene"], "rf": o["right_function"]}

    out.append(rec)

os.makedirs("docs", exist_ok=True)
with open("docs/genes.json", "w") as fh:
    fh.write("[\n")
    fh.write(",\n".join(json.dumps(r, separators=(",", ":")) for r in out))
    fh.write("\n]\n")

# every locus on the chromosome, in genome order, for the neighbourhood map:
# protein-coding genes plus the tRNA, rRNA, ncRNA and pseudogene neighbours that
# genes.json does not carry.
loci = sorted(coords.values(), key=lambda c: int(c["start"]))
KIND = {"protein_coding": "cds", "pseudogene": "pseudo", "tRNA": "tRNA",
        "rRNA": "rRNA", "ncRNA": "ncRNA", "other": "other"}
with open("docs/loci.json", "w") as fh:
    json.dump([[c["b"], c["name"], int(c["start"]), int(c["end"]), c["strand"],
                KIND.get(c["biotype"], "other")] for c in loci],
              fh, separators=(",", ":"))

with open("docs/seqs.json", "w") as fh:
    json.dump({r["acc"]: seqs[r["acc"]] for r in out if r["acc"] in seqs},
              fh, separators=(",", ":"))

print(f"{len(loci)} loci -> docs/loci.json "
      f"({os.path.getsize('docs/loci.json')/1e6:.2f} MB)")
print(f"{sum(1 for r in out if r['acc'] in seqs)} sequences -> docs/seqs.json "
      f"({os.path.getsize('docs/seqs.json')/1e6:.2f} MB)")
print(f"  genes with coordinates: {sum(1 for r in out if 'loc' in r)} of {len(out)}")

print(f"{len(out)} genes -> docs/genes.json "
      f"({os.path.getsize('docs/genes.json')/1e6:.2f} MB)")
for k in ("fs", "af", "op", "pl"):
    print(f"  with {k}: {sum(1 for r in out if k in r)}")
