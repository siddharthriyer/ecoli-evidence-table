import csv,re,statistics as st
from collections import Counter
D="/private/tmp/claude-501/s/435587083624/scratchpad/ecoli/"
seqs={};acc=None
for line in open(D+"ecoli.fasta"):
    if line.startswith(">"):
        acc=line.split("|")[1]; seqs[acc]=[]
    else: seqs[acc].append(line.strip())
seqs={k:"".join(v) for k,v in seqs.items()}

rows=list(csv.DictReader(open(D+"ecoli_genes_annotated.tsv"),delimiter="\t"))
known=[r for r in rows if r["tier"]=="0_experimental"]
unk=[r for r in rows if r["tier"]!="0_experimental"]
dark=[r for r in rows if r["tier"] in ("3_no_domain_no_family","4_total_unknown")]

def prof(g,label):
    L=[int(r["length"]) for r in g]
    tm=sum(1 for r in g if r["tm"]=="True")/len(g)
    cat=sum(1 for r in g if r["catalytic"]=="True")/len(g)
    kr=[]
    for r in g:
        s=seqs.get(r["acc"],"")
        if s: kr.append(100*sum(s.count(c) for c in "KR")/len(s))
    print(f"{label:30s} n={len(g):5d}  med_len={st.median(L):5.0f}  <100aa={100*sum(1 for x in L if x<100)/len(L):4.1f}%  TM={100*tm:4.1f}%  catalytic={100*cat:4.1f}%  K+R={st.median(kr):4.1f}%")

print()
prof(known,"experimental evidence")
prof(unk,"NO experimental evidence")
prof(dark,"  of which: dark matter")
print()
print("=== 'total unknown' genes: no Pfam, no family, no function text ===")
tot=[r for r in rows if r["tier"]=="4_total_unknown"]
tot.sort(key=lambda r:int(r["length"]))
for r in tot[:25]:
    print(f"  {r['gene']:9s} {r['b']:6s} {r['length']:>4s}aa  TM={r['tm']:<5s} PE={r['pe'][:22]:<22s} {r['name'][:40]}")
print(f"  ... and {len(tot)-25} more")
print()
print("=== PE tier breakdown of the no-evidence set ===")
for k,v in Counter(r["pe"] for r in unk).most_common(): print(f"  {k:28s} {v:5d}")
print()
print("=== How many unknowns are actually DETECTED proteins (PE1) ? ===")
pe1=[r for r in unk if r["pe"]=="Evidence at protein level"]
print(f"  {len(pe1)} of {len(unk)} ({100*len(pe1)/len(unk):.0f}%) are expressed & detected, but function untested")
