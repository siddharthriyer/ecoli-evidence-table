import csv,re
from collections import defaultdict,Counter
D="/private/tmp/claude-501/s/435587083624/scratchpad/ecoli/"
EXP={"EXP","IDA","IMP","IGI","IEP","IPI","HTP","HDA","HEP","HGI","HMP"}

# GAF keyed by EcoCyc object id (col2) AND symbol (col3)
exp_by_obj=defaultdict(set); exp_by_sym=defaultdict(set)
for line in open(D+"ecocyc.gaf"):
    if line.startswith("!"): continue
    c=line.rstrip("\n").split("\t")
    if len(c)<9: continue
    if c[6] in EXP and c[8] in ("F","P"):
        exp_by_obj[c[1].strip()].add((c[4],c[6]))
        exp_by_sym[c[2].strip().lower()].add((c[4],c[6]))

xref={}
for r in csv.DictReader(open(D+"xref.tsv"),delimiter="\t"):
    ids=set()
    for tok in (r["BioCyc"] or "").split(";"):
        tok=tok.strip()
        if tok.startswith("EcoCyc:"): ids.add(tok.split(":",1)[1])
    xref[r["Entry"]]=ids

rows=list(csv.DictReader(open(D+"ecoli_genes_annotated.tsv"),delimiter="\t"))
rescued=0
for r in rows:
    hits=set()
    for oid in xref.get(r["acc"],()): hits|=exp_by_obj.get(oid,set())
    sym=r["gene"].lower()
    hits|=exp_by_sym.get(sym,set())
    old=int(r["n_exp"])
    r["n_exp"]=len(hits)
    if old==0 and hits: rescued+=1
print(f"rescued by stable-ID join: {rescued} genes that symbol-matching missed")

def tier(o):
    if o["n_exp"]: return "0_experimental"
    if not o["pfam"] and not o["similarity"] and o["has_func_text"]!="True": return "4_total_unknown"
    if not o["pfam"] and not o["similarity"]: return "3_no_domain_no_family"
    if o["has_func_text"]!="True": return "2_domain_only"
    return "1_homology_inferred"
for r in rows: r["tier"]=tier(r)

unk=[r for r in rows if r["tier"]!="0_experimental"]
print(f"\nFINAL: {len(unk)} of {len(rows)} genes lack experimental evidence of function ({100*len(unk)/len(rows):.1f}%)")
for k,v in sorted(Counter(r["tier"] for r in unk).items()): print(f"   {k:24s} {v:5d}")

# sanity checks
print("\nsanity check (should all now be '0_experimental'):")
for g in ["mrcB","recA","lacZ","dnaA","ftsZ","rpoA"]:
    m=[r for r in rows if r["gene"]==g]
    print(f"   {g:7s} -> {m[0]['tier'] if m else 'NOT FOUND'}")

with open(D+"ecoli_no_experimental_evidence.tsv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0].keys()),delimiter="\t")
    w.writeheader(); w.writerows(sorted(unk,key=lambda r:(r["tier"],r["b"]),reverse=True))
with open(D+"ecoli_genes_annotated.tsv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0].keys()),delimiter="\t")
    w.writeheader(); w.writerows(rows)
print(f"\nwrote {D}ecoli_no_experimental_evidence.tsv")
