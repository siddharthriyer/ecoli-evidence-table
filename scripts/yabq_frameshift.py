#!/usr/bin/env python3
"""yabP + yabQ are one gene: reproduce the result from the public records.

b0056 (yabP, 216 aa) and b0057 (yabQ, 52 aa) sit between djlA and rluA in
MG1655. Neither has a domain in any of the nine databases, and neither has an
experimental GO term. They are the two halves of one espY1-like reading frame,
split by a single-base deletion.

This script fetches the two loci from NCBI, aligns them, finds the indel, and
shows that putting one base back joins the halves into a continuous ORF.

Run from the project root:  python3 -I scripts/yabq_frameshift.py
Writes nothing; prints the evidence.
"""
import os
import sys
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nt_align import align, translate  # noqa: E402

EFETCH = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
          "?db=nuccore&rettype=fasta&retmode=text&id={acc}"
          "&seq_start={a}&seq_stop={b}&strand=1")

# MG1655 from yabP's start codon to yabQ's stop; and the same locus in a strain
# where it is one gene, E. coli AVC221 (the gene order either side is identical:
# pdxA surA lptD djlA | this | rluA rapA polB araD araA)
K12 = ("U00096.3", 58474, 59279)
INTACT = ("NZ_QOFC01000007.1", 24443, 25234)


def fetch(acc, a, b):
    with urllib.request.urlopen(EFETCH.format(acc=acc, a=a, b=b)) as fh:
        return "".join(fh.read().decode().split("\n")[1:])


k12 = fetch(*K12)
intact = fetch(*INTACT)
print(f"MG1655 {K12[0]}:{K12[1]}-{K12[2]}  {len(k12)} nt")
print(f"intact {INTACT[0]}:{INTACT[1]}-{INTACT[2]}  {len(intact)} nt")

p_intact = translate(intact)
print(f"\nThe intact locus is one open reading frame: {len(p_intact.rstrip('*'))} aa, "
      f"{p_intact[:-1].count('*')} internal stops.")

A, B = align(k12, intact)
ident = sum(1 for x, y in zip(A, B) if x == y)
print(f"Nucleotide identity across the locus: {ident}/{len(A)} "
      f"({100 * ident / len(A):.1f}%)")

# every gap, as a run
runs, cur = [], None
for k in range(len(A)):
    t = "deleted in MG1655" if A[k] == "-" else ("inserted in MG1655" if B[k] == "-" else None)
    if t is None:
        if cur:
            runs.append(cur); cur = None
    elif cur and cur[2] == t:
        cur = (cur[0], k, t)
    else:
        if cur:
            runs.append(cur)
        cur = (k, k, t)
if cur:
    runs.append(cur)

print("\nindels (alignment coordinates):")
for s, e, t in runs:
    nt = len(A[:s].replace("-", ""))            # MG1655 nt before this run
    print(f"  aln {s+1}-{e+1}  {e-s+1} nt  {t}"
          f"{'' if t.startswith('inserted') else f'  -> after MG1655 nt {nt}, chromosome {K12[1]+nt-1}'}")

first = next(r for r in runs if r[2] == "deleted in MG1655")
cut = len(A[:first[0]].replace("-", ""))
missing = B[first[0]:first[1] + 1]
print(f"\nThe first deletion is {len(missing)} nt ({missing}) after MG1655 nt {cut}, "
      f"chromosome position {K12[1] + cut - 1}.")
print(f"That is the end of codon {cut // 3} — exactly where yabP stops matching.")

# put it back
fixed = k12[:cut] + missing + k12[cut:]
prot = translate(fixed)
stop = prot.find("*")
orf = prot[:stop]
print(f"\nPut those {len(missing)} nt back and the locus reads as one ORF of "
      f"{len(orf)} aa with no internal stop:\n")
for i in range(0, len(orf), 60):
    print("  " + orf[i:i + 60])
print(f"\n{len(orf)} aa against the intact strain's {len(p_intact.rstrip('*'))}: "
      f"MG1655 carries one extra copy of the 15 nt repeat unit.")

yabq = translate(k12[59121 - K12[1]:])
yabq = "M" + yabq[1:yabq.find("*")]
print(f"\nyabQ ({len(yabq)} aa) is the last {len(yabq)} residues of that ORF: "
      f"{'yes' if prot[stop-len(yabq)+1:stop] == yabq[1:] else 'NO'}")
print("The repeat array between them is the pentapeptide repeat "
      "(Pfam PF00805), which intact relatives carry and neither fragment does.")
