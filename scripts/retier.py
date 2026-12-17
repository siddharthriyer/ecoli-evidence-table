import csv
from collections import Counter
D="./"
dom={r["Entry"]:r for r in csv.DictReader(open(D+"domains.tsv"),delimiter="\t")}
DBS=["Pfam","InterPro","SUPFAM","Gene3D","PROSITE","PANTHER","CDD","SMART","NCBIfam"]
rows=list(csv.DictReader(open(D+"data/ecoli_genes_annotated.tsv"),delimiter="\t"))

def dbs_hit(acc):
    d=dom.get(acc,{})
    return [k for k in DBS if (d.get(k) or "").strip()]

for r in rows:
    hits=dbs_hit(r["acc"])
    r["domain_dbs"]=",".join(hits)
    r["n_domain_db"]=len(hits)

def tier(r):
    if int(r["n_exp"]): return "0_experimental"
    has_dom = int(r["n_domain_db"])>0
    has_fam = r["similarity"]=="True" or (r["similarity"] not in ("","False"))
    if not has_dom and not has_fam and r["has_func_text"]!="True": return "4_total_unknown"
    if not has_dom and not has_fam: return "3_no_domain_no_family"
    if r["has_func_text"]!="True": return "2_domain_only"
    return "1_homology_inferred"

old=Counter(r["tier"] for r in rows)
for r in rows: r["tier_pfam_only"]=r["tier"]; r["tier"]=tier(r)
new=Counter(r["tier"] for r in rows)

print(f"{'tier':26s} {'Pfam-only':>10s} {'all-DBs':>9s}  change")
for t in sorted(set(old)|set(new)):
    o,n=old.get(t,0),new.get(t,0)
    print(f"  {t:24s} {o:10d} {n:9d}  {n-o:+d}")

unk=[r for r in rows if r["tier"]!="0_experimental"]
print(f"\nno experimental evidence: {len(unk)} ({100*len(unk)/len(rows):.1f}%)  [unchanged - GO-based]")

dark_old=[r for r in rows if r["tier_pfam_only"] in ("3_no_domain_no_family","4_total_unknown")]
dark_new=[r for r in rows if r["tier"] in ("3_no_domain_no_family","4_total_unknown")]
print(f"\ndark matter (no domain, no family):")
print(f"  old (Pfam only): {len(dark_old)}   of which >=50aa: {sum(1 for r in dark_old if int(r['length'])>=50)}")
print(f"  new (all DBs):   {len(dark_new)}   of which >=50aa: {sum(1 for r in dark_new if int(r['length'])>=50)}")

with open(D+"data/ecoli_genes_annotated.tsv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0].keys()),delimiter="\t"); w.writeheader(); w.writerows(rows)
with open(D+"data/ecoli_no_experimental_evidence.tsv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0].keys()),delimiter="\t"); w.writeheader()
    w.writerows(sorted(unk,key=lambda r:(r["tier"],r["b"])))
ds=sorted([r for r in dark_new if int(r["length"])>=50],key=lambda r:-int(r["length"]))
with open(D+"data/dark_set_v2.tsv","w",newline="") as f:
    f.write("acc\tgene\tb\tlength\ttier\tpe\ttm\n")
    for r in ds: f.write(f"{r['acc']}\t{r['gene']}\t{r['b']}\t{r['length']}\t{r['tier']}\t{r['pe']}\t{r['tm']}\n")
print(f"\nwrote data/dark_set_v2.tsv ({len(ds)} proteins)")
