#!/usr/bin/env python3
"""yddK + yddJ are one gene, by the same test used on yabP/yabQ.

b1471 (yddK, 318 aa) and b1470 (yddJ, 111 aa) sit head to tail on the minus
strand between narU and yddL in MG1655, 38 nt apart. UniProt says yddK is
"missing about 125 C-terminal residues compared to orthologs" and that yddJ
"could be the product of a pseudogene, it is missing about 320 N-terminal
residues" -- two notes that describe the two ends of the same protein and that
neither record connects to the other. E. coli E24377A carries the locus as one
443 aa leucine-rich repeat protein.

Fetches both loci, aligns them, finds the indel, and puts it back.

Run from the project root:  python3 -I scripts/yddk_frameshift.py
Writes nothing; prints the evidence.
"""
import os
import sys
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from nt_align import align, translate  # noqa: E402

EFETCH = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
          "?db=nuccore&rettype=fasta&retmode=text&id={acc}"
          "&seq_start={a}&seq_stop={b}&strand={s}")

# both loci are on the minus strand, so strand=2 returns them already read 5'->3'
K12 = ("U00096.3", 1544384, 1545714, 2)        # yddK start codon .. yddJ stop
INTACT = ("CP000800.1", 1647821, 1649152, 2)   # E24377A, the same gene unbroken


def fetch(acc, a, b, s):
    with urllib.request.urlopen(EFETCH.format(acc=acc, a=a, b=b, s=s)) as fh:
        return "".join(fh.read().decode().split("\n")[1:])


k12 = fetch(*K12)
intact = fetch(*INTACT)
print(f"MG1655 {K12[0]}:{K12[1]}-{K12[2]} (-)  {len(k12)} nt")
print(f"intact {INTACT[0]}:{INTACT[1]}-{INTACT[2]} (-)  {len(intact)} nt")

p_intact = translate(intact)
print(f"\nThe intact locus is one open reading frame: {len(p_intact.rstrip('*'))} aa, "
      f"{p_intact[:-1].count('*')} internal stops.")

A, B = align(k12, intact)
ident = sum(1 for x, y in zip(A, B) if x == y)
print(f"Nucleotide identity across the locus: {ident}/{len(A)} "
      f"({100 * ident / len(A):.1f}%)")

runs, cur = [], None
for k in range(len(A)):
    t = ("deleted in MG1655" if A[k] == "-"
         else "inserted in MG1655" if B[k] == "-" else None)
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
    nt = len(A[:s].replace("-", ""))
    # the locus is read on the minus strand, so chromosome coordinates descend
    print(f"  aln {s+1}-{e+1}  {e-s+1} nt  {t}"
          f"{'' if t.startswith('inserted') else f'  -> after MG1655 nt {nt}, chromosome {K12[2]-nt+1}'}")

dels = [r for r in runs if r[2] == "deleted in MG1655"]
if not dels:
    raise SystemExit("no deletion found; the two loci differ some other way")
first = dels[0]
cut = len(A[:first[0]].replace("-", ""))
missing = B[first[0]:first[1] + 1]
print(f"\nThe first deletion is {len(missing)} nt ({missing}) after MG1655 nt {cut}, "
      f"chromosome position {K12[2] - cut + 1}.")
print(f"That is codon {cut // 3 + 1} of yddK, which is 318 codons long.")

fixed = k12[:cut] + missing + k12[cut:]
prot = translate(fixed)
stop = prot.find("*")
orf = prot[:stop]
print(f"\nPut those {len(missing)} nt back and the locus reads as one ORF of "
      f"{len(orf)} aa with no internal stop:\n")
for i in range(0, len(orf), 60):
    print("  " + orf[i:i + 60])

# yddJ as annotated: 111 aa ending at the same stop
yddj = translate(k12[len(k12) - 111 * 3 - 3:])
yddj = yddj[:yddj.find("*")] if "*" in yddj else yddj
print(f"\nyddJ's annotated {len(yddj)} residues are the tail of that ORF: "
      f"{'yes' if orf.endswith(yddj[1:]) else 'NO'}")
