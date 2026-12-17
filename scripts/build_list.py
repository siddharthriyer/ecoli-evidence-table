import csv, re, gzip, json
from collections import defaultdict

D="/private/tmp/claude-501/s/435587083624/scratchpad/ecoli/"

EXP_CODES={"EXP","IDA","IMP","IGI","IEP","IPI","HTP","HDA","HEP","HGI","HMP"}

# --- GAF: collect experimental functional evidence per gene symbol ---
exp=defaultdict(set); allgo=defaultdict(set); codes=defaultdict(set)
with open(D+"ecocyc.gaf") as f:
    for line in f:
        if line.startswith("!"): continue
        c=line.rstrip("\n").split("\t")
        if len(c)<15: continue
        sym=c[2].strip().lower(); code=c[6]; aspect=c[8]
        if not sym: continue
        allgo[sym].add(c[4]); codes[sym].add(code)
        if code in EXP_CODES and aspect in ("F","P"):
            exp[sym].add((c[4],code,aspect))

# --- UniProt universe ---
rows=[]
with open(D+"uniprot_ecoli_k12.tsv") as f:
    r=csv.DictReader(f,delimiter="\t")
    for row in r: rows.append(row)

def bnum(names):
    m=re.findall(r'\bb\d{4}\b',names or "")
    return m[0] if m else ""

out=[]
for row in rows:
    prim=(row.get("Gene Names (primary)") or "").strip()
    names=(row.get("Gene Names") or "")
    syms={s.lower() for s in names.split() if s} | ({prim.lower()} if prim else set())
    hits=set()
    for s in syms: hits|=exp.get(s,set())
    gos=set()
    for s in syms: gos|=allgo.get(s,set())
    out.append(dict(
        acc=row["Entry"], gene=prim or bnum(names) or row["Entry"],
        b=bnum(names),
        name=row.get("Protein names",""),
        pe=row.get("Protein existence",""),
        length=int(row.get("Length") or 0),
        has_func_text=bool((row.get("Function [CC]") or "").strip()),
        similarity=(row.get("Sequence similarities") or "").strip(),
        pfam=(row.get("Pfam") or "").strip().strip(";"),
        tm=bool((row.get("Transmembrane") or "").strip()),
        catalytic=bool((row.get("Catalytic activity") or "").strip()),
        n_exp=len(hits), n_go=len(gos),
        exp_codes=",".join(sorted({c for _,c,_ in hits})),
    ))

print("universe:",len(out))
unk=[o for o in out if o["n_exp"]==0]
print("no experimental F/P GO evidence:",len(unk),f"({100*len(unk)/len(out):.1f}%)")

# tiers of ignorance
def tier(o):
    if not o["pfam"] and not o["similarity"] and not o["has_func_text"]: return "4_total_unknown"
    if not o["pfam"] and not o["similarity"]: return "3_no_domain_no_family"
    if not o["has_func_text"]: return "2_domain_only"
    return "1_homology_inferred"
from collections import Counter
t=Counter(tier(o) for o in unk)
for k in sorted(t): print(" ",k,t[k])

for o in out: o["tier"]=tier(o) if o["n_exp"]==0 else "0_experimental"

with open(D+"ecoli_genes_annotated.tsv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(out[0].keys()),delimiter="\t")
    w.writeheader(); w.writerows(out)
with open(D+"ecoli_no_experimental_evidence.tsv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(out[0].keys()),delimiter="\t")
    w.writeheader(); w.writerows(sorted(unk,key=lambda o:(o["tier"],o["b"] or o["gene"]),reverse=True))
print("\nwrote ecoli_genes_annotated.tsv and ecoli_no_experimental_evidence.tsv")

# y-named fraction
yn=[o for o in unk if re.match(r'^y',o["gene"])]
print(f"\ny-named among unknowns: {len(yn)} ({100*len(yn)/len(unk):.1f}%)")
ally=[o for o in out if re.match(r'^y',o["gene"])]
print(f"all y-named genes: {len(ally)}; of those WITH exp evidence: {sum(1 for o in ally if o['n_exp']>0)}")
