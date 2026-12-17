#!/usr/bin/env python3
"""Full partition of the E. coli K-12 proteome by strength of functional evidence."""
import csv, collections
D="/private/tmp/claude-501/s/435587083624/scratchpad/ecoli/"
P="/Users/abacus/Documents/Personal/ecoli-unknown-function/"

LOW ={"EXP","IDA","IMP","IGI","IEP","IPI"}      # low-throughput experiment
HIGH={"HTP","HDA","HEP","HGI","HMP"}            # high-throughput / screen
EXP = LOW|HIGH

# --- GAF: record (aspect, code) per EcoCyc object id and per symbol -----------
by_obj=collections.defaultdict(set); by_sym=collections.defaultdict(set)
for line in open(D+"ecocyc.gaf"):
    if line.startswith("!"): continue
    c=line.rstrip("\n").split("\t")
    if len(c)<9: continue
    if c[6] in EXP and c[8] in ("F","P"):
        by_obj[c[1].strip()].add((c[8],c[6]))
        by_sym[c[2].strip().lower()].add((c[8],c[6]))

# fallback: EcoCyc symbols like "CheA(L)" / "DnaX-tau" match no UniProt gene symbol
# and those genes (cheA, dnaX) carry no BioCyc xref, so neither primary join reaches them.
import re as _re
def _norm(x):
    return _re.sub(r"[^a-z0-9]","",_re.split(r"[(\-_]",x.strip().lower())[0])
by_norm=collections.defaultdict(set)
for line in open(D+"ecocyc.gaf"):
    if line.startswith("!"): continue
    c=line.rstrip("\n").split("\t")
    if len(c)<9 or c[0]!="EcoCyc": continue   # exclude ComplexPortal: complexes != gene products
    if c[6] in EXP and c[8] in ("F","P"):
        by_norm[_norm(c[2])].add((c[8],c[6]))

xref={}
for r in csv.DictReader(open(D+"xref.tsv"),delimiter="\t"):
    xref[r["Entry"]]={t.strip().split(":",1)[1]
                      for t in (r["BioCyc"] or "").split(";")
                      if t.strip().startswith("EcoCyc:")}

rows=list(csv.DictReader(open(P+"data/ecoli_genes_annotated.tsv"),delimiter="\t"))
dark={r["gene"] for r in csv.DictReader(open(P+"data/dark_set_v2.tsv"),delimiter="\t")}

def classify(r):
    ev=set()
    for oid in xref.get(r["acc"],()): ev|=by_obj.get(oid,set())
    ev|=by_sym.get(r["gene"].lower(),set())
    ev|=by_norm.get(_norm(r["gene"]),set())
    if ev:
        F_low = any(a=="F" and c in LOW  for a,c in ev)
        P_low = any(a=="P" and c in LOW  for a,c in ev)
        any_low = any(c in LOW for a,c in ev)
        if F_low and P_low: return "1A"
        if F_low:           return "1B"
        if P_low:           return "1C"
        if not any_low:     return "1D"
        return "1C"
    # no experimental evidence -> structural/homology tiers
    t=r["tier"]
    return {"1_homology_inferred":"2A","2_domain_only":"2B",
            "3_no_domain_no_family":"3A","4_total_unknown":"3B"}.get(t,"?")

LAB={
 "1A":("Function + process, direct experiment","molecular activity AND biological role, low-throughput"),
 "1B":("Molecular function, direct experiment","what the protein does; role in the cell less clear"),
 "1C":("Process only, direct experiment","known biological role, molecular activity unproven"),
 "1D":("High-throughput evidence only","'characterized' resting on screens alone"),
 "2A":("Homology-inferred function","no experiment; characterized relative + function statement"),
 "2B":("Domain/family hit only","assigned to a family, no function attributed"),
 "3A":("No domain, no family","function text only, nothing structural"),
 "3B":("Nothing at all","no evidence of any kind"),
}
ORDER=["1A","1B","1C","1D","2A","2B","3A","3B"]

cls={r["gene"]:classify(r) for r in rows}
cnt=collections.Counter(cls.values())
N=len(rows)

def prof(sel):
    if not sel: return ("—","—","—","—")
    L=sorted(int(r["length"]) for r in sel)
    med=L[len(L)//2]
    return (f"{med}",
            f"{100*sum(1 for r in sel if int(r['length'])<100)/len(sel):.0f}%",
            f"{100*sum(1 for r in sel if r['tm']=='True')/len(sel):.0f}%",
            f"{100*sum(1 for r in sel if r['catalytic']=='True')/len(sel):.0f}%")

print(f"{'':4} {'level':42}{'n':>6}{'%':>7}  {'med aa':>7}{'<100aa':>7}{'TM':>6}{'cat':>6}")
print("-"*96)
run=0
for k in ORDER:
    sel=[r for r in rows if cls[r["gene"]]==k]
    run+=len(sel); m=prof(sel)
    print(f"{k:4} {LAB[k][0]:42}{len(sel):6}{100*len(sel)/N:6.1f}%  {m[0]:>7}{m[1]:>7}{m[2]:>6}{m[3]:>6}")
    if k=="1D":
        print(f"{'':4} {'— subtotal: ANY experimental evidence':42}{run:6}{100*run/N:6.1f}%")
    if k=="3B":
        print(f"{'':4} {'— subtotal: NO experimental evidence':42}{N-sum(cnt[x] for x in ['1A','1B','1C','1D']):6}"
              f"{100*(N-sum(cnt[x] for x in ['1A','1B','1C','1D']))/N:6.1f}%")
print("-"*96)
print(f"{'':4} {'TOTAL protein-coding':42}{N:6}{100.0:6.1f}%")

print("\nstructural dark set (>=50 aa, no domain in any of 9 DBs) by level:")
for k in ORDER:
    n=sum(1 for r in rows if cls[r["gene"]]==k and r["gene"] in dark and int(r["length"])>=50)
    if n: print(f"   {k} {LAB[k][0]:42}{n:5}")

print("\nexamples:")
for k in ORDER:
    ex=[r["gene"] for r in rows if cls[r["gene"]]==k][:0]
    sel=[r for r in rows if cls[r["gene"]]==k]
    known=[r["gene"] for r in sel if r["gene"] in
           {"recA","lacZ","dnaA","ftsZ","rpoA","mrcB","fliC","cheY","ompA","lamB","narG",
            "yieE","ykgH","yhcE","yfjW","yciW","yegI","arpB","mbiA","ymfR","gfcA","tnaA",
            "malE","secA","groL","nusA","rpoS","crp","fur","soxS","marA"}]
    print(f"   {k}: {', '.join((known or [r['gene'] for r in sel])[:6])}")

with open(P+"data/evidence_ladder.tsv","w",newline="") as fh:
    w=csv.writer(fh,delimiter="\t")
    w.writerow(["acc","gene","b","length","evidence_level","level_label","tier","in_dark_set"])
    for r in rows:
        k=cls[r["gene"]]
        w.writerow([r["acc"],r["gene"],r["b"],r["length"],k,LAB[k][0],r["tier"],
                    r["gene"] in dark])
print("\nwrote data/evidence_ladder.tsv")
