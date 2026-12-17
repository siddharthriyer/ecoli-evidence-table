import csv,re
from collections import Counter
D="/private/tmp/claude-501/s/435587083624/scratchpad/ecoli/"
rows=list(csv.DictReader(open(D+"ecoli_genes_annotated.tsv"),delimiter="\t"))

# b-numbers <= b4500 are the original genome-ordered set; b47xx/b48xx are later small-ORF additions
def bn(r):
    return int(r["b"][1:]) if r["b"] else None
ordered=sorted([r for r in rows if bn(r) is not None and bn(r)<=4500],key=bn)
print(f"genome-ordered genes (b0001-b4500): {len(ordered)}")

dark=[r for r in rows if r["tier"] in ("3_no_domain_no_family","4_total_unknown")]
small=[r for r in dark if int(r["length"])<50]
real=[r for r in dark if int(r["length"])>=50]
print(f"dark matter: {len(dark)}  -> micro-ORFs <50aa: {len(small)}   substantial >=50aa: {len(real)}")
print(f"  micro-ORFs with late b-numbers (b>4500, recent small-ORF annotations): {sum(1 for r in small if bn(r) and bn(r)>4500)}")
print()
print("=== Substantial dark proteins (>=50aa, no domain/family/function) ===")
real.sort(key=lambda r:-int(r["length"]))
for r in real[:20]:
    print(f"  {r['gene']:9s} {r['b']:6s} {r['length']:>4s}aa  TM={r['tm']:<5s} PE={r['pe'][:20]:<20s}")
print(f"  ... {len(real)-20} more" if len(real)>20 else "")

# --- guilt by association: neighbours of no-evidence genes ---
idx={id(r):i for i,r in enumerate(ordered)}
print()
print("=== Operon-context hypotheses: unknown genes flanked by 2 characterized genes ===")
hits=[]
for i,r in enumerate(ordered):
    if r["tier"]=="0_experimental": continue
    L=ordered[i-1] if i>0 else None
    R=ordered[i+1] if i+1<len(ordered) else None
    if L and R and L["tier"]=="0_experimental" and R["tier"]=="0_experimental":
        # same-ish locus: consecutive b-numbers
        if bn(R)-bn(L)<=3:
            hits.append((r,L,R))
print(f"  {len(hits)} unknown genes sit between two experimentally characterized neighbours")
print()
for r,L,R in hits[:18]:
    def short(x): return re.sub(r'\s*\(EC [^)]*\)','',x["name"]).split("(")[0].strip()[:34]
    print(f"  {r['gene']:8s} ({r['b']})  between  {L['gene']:7s}[{short(L)}]  |  {R['gene']:7s}[{short(R)}]")
print(f"\n  ... {len(hits)-18} more written to file")
with open(D+"operon_context_hypotheses.tsv","w") as f:
    f.write("unknown_gene\tb\tlength\ttier\tleft_gene\tleft_function\tright_gene\tright_function\n")
    for r,L,R in hits:
        f.write(f"{r['gene']}\t{r['b']}\t{r['length']}\t{r['tier']}\t{L['gene']}\t{L['name']}\t{R['gene']}\t{R['name']}\n")
