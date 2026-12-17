#!/usr/bin/env python3
"""Cross-check our evidence ladder against Tantoso et al. 2023 literature (FPE) scores."""
import csv,sys,collections,statistics
fpe_path=sys.argv[1]
fpe={}
for r in csv.DictReader(open(fpe_path),delimiter="\t"):
    try: fpe[r["GeneID"].strip()]=float(r["Aggregated_FPE_Score"])
    except: pass
lad=list(csv.DictReader(open("data/evidence_ladder.tsv"),delimiter="\t"))
dark={r["gene"] for r in csv.DictReader(open("data/dark_set_v2.tsv"),delimiter="\t")}
matched=[r for r in lad if r["b"] in fpe]
print(f"our genes: {len(lad)}; matched to a literature score by b-number: {len(matched)}\n")
ORDER=["1A","1B","1C","2A","2B","3A","3B"]
LBL={"1A":"Function + process (expt)","1B":"Molecular function (expt)","1C":"Process only (expt)",
     "2A":"Homology-inferred","2B":"Domain/family only","3A":"No domain, no family","3B":"Nothing at all"}
print(f"{'level':28}{'n':>5}{'median FPE':>12}{'mean FPE':>10}{'FPE=0':>8}{'FPE<1':>8}")
print("-"*74)
for k in ORDER:
    s=[r for r in matched if r["evidence_level"]==k]
    v=[fpe[r["b"]] for r in s]
    if not v: continue
    print(f"{LBL[k]:28}{len(s):5}{statistics.median(v):12.1f}{statistics.mean(v):10.1f}"
          f"{sum(1 for x in v if x==0):8}{sum(1 for x in v if x<1):8}")
print()
zero={r["b"] for r in matched if fpe[r["b"]]==0}
print(f"genes with ZERO literature score: {len(zero)}")
by=collections.Counter(r["evidence_level"] for r in matched if fpe[r["b"]]==0)
print("  their level in our ladder:",dict(sorted(by.items())))
unk={r["b"] for r in matched if r["evidence_level"] in ("2A","2B","3A","3B")}
print(f"  of those, in our 'no experimental evidence' set: {len(zero&unk)} / {len(zero)}")
d47=[r for r in matched if r["gene"] in dark and int(r["length"])>=50
     and not (r["b"][1:].isdigit() and int(r["b"][1:])>=4500)]
print(f"\nour 47 'genuinely nothing' genes matched: {len(d47)}")
v=[fpe[r["b"]] for r in d47]
print(f"  median FPE {statistics.median(v):.2f}; zero-literature {sum(1 for x in v if x==0)}; FPE<1 {sum(1 for x in v if x<1)}")
print("  highest-literature members (these are NOT unstudied):")
for r in sorted(d47,key=lambda r:-fpe[r["b"]])[:8]:
    print(f"    {r['gene']:7}{r['b']:7}FPE={fpe[r['b']]:7.1f}")
