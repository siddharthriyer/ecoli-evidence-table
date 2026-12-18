#!/usr/bin/env python3
"""Smith-Waterman local alignment with BLOSUM62, no dependencies.

Usage: python3 -I scripts/sw_align.py query.fasta target.fasta
Prints the best local alignment for every query/target pair.
"""
import sys

B62 = """A R N D C Q E G H I L K M F P S T W Y V
A  4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0
R -1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3
N -2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3
D -2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3
C  0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
Q -1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2
E -1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2
G  0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3
H -2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3
I -1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3
L -1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1
K -1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2
M -1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1
F -2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1
P -1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2
S  1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2
T  0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0
W -3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3
Y -2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1
V  0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4"""

lines = B62.strip().split("\n")
cols = lines[0].split()
S = {}
for ln in lines[1:]:
    f = ln.split()
    for c, v in zip(cols, f[1:]):
        S[(f[0], c)] = int(v)
sc = lambda a, b: S.get((a, b), -4)

GO, GE = 11, 1                                   # BLAST's default affine gaps


def smith_waterman(q, t):
    n, m = len(q), len(t)
    H = [[0] * (m + 1) for _ in range(n + 1)]
    E = [[-10**6] * (m + 1) for _ in range(n + 1)]
    F = [[-10**6] * (m + 1) for _ in range(n + 1)]
    best, bi, bj = 0, 0, 0
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            E[i][j] = max(E[i][j - 1] - GE, H[i][j - 1] - GO)
            F[i][j] = max(F[i - 1][j] - GE, H[i - 1][j] - GO)
            H[i][j] = max(0, H[i - 1][j - 1] + sc(q[i - 1], t[j - 1]),
                          E[i][j], F[i][j])
            if H[i][j] > best:
                best, bi, bj = H[i][j], i, j
    # traceback
    aq, am, at = [], [], []
    i, j = bi, bj
    while i > 0 and j > 0 and H[i][j] > 0:
        if H[i][j] == H[i - 1][j - 1] + sc(q[i - 1], t[j - 1]):
            a, b = q[i - 1], t[j - 1]
            aq.append(a); at.append(b)
            am.append(a if a == b else ("+" if sc(a, b) > 0 else " "))
            i -= 1; j -= 1
        elif H[i][j] == E[i][j]:
            aq.append("-"); at.append(t[j - 1]); am.append(" "); j -= 1
        else:
            aq.append(q[i - 1]); at.append("-"); am.append(" "); i -= 1
    return (best, i + 1, bi, j + 1, bj,
            "".join(reversed(aq)), "".join(reversed(am)), "".join(reversed(at)))


def read_fasta(path):
    out, name, buf = [], None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                out.append((name, "".join(buf)))
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name:
        out.append((name, "".join(buf)))
    return out


if __name__ == "__main__":
    qs, ts = read_fasta(sys.argv[1]), read_fasta(sys.argv[2])
    for qn, q in qs:
        for tn, t in ts:
            s, qs0, qs1, ts0, ts1, A, M, T = smith_waterman(q, t)
            ident = sum(1 for c in M if c not in " +")
            n = len(A)
            print(f"\n=== {qn} ({len(q)} aa) vs {tn} ({len(t)} aa)")
            print(f"score {s}  identity {ident}/{n} ({100*ident/n:.0f}%)  "
                  f"query {qs0}-{qs1}  target {ts0}-{ts1}")
            for k in range(0, n, 60):
                print(f"  q {qs0+k:>4} {A[k:k+60]}")
                print(f"         {M[k:k+60]}")
                print(f"  t {ts0+k:>4} {T[k:k+60]}\n")
