"""Shared by the frameshift scripts: the bacterial code table, a translator,
and a dependency-free global aligner with affine gaps."""

CODON = {}
for i, aa in enumerate("KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF"):
    CODON["ACGT"[i // 16] + "ACGT"[i // 4 % 4] + "ACGT"[i % 4]] = aa


def translate(s):
    return "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def align(a, b, match=5, mis=-4, gap=10, ext=1):
    """Global (Needleman-Wunsch) alignment with affine gaps."""
    n, m = len(a), len(b)
    NEG = -10 ** 7
    H = [[0] * (m + 1) for _ in range(n + 1)]
    P = [[0] * (m + 1) for _ in range(n + 1)]
    E = [[NEG] * (m + 1) for _ in range(n + 1)]
    F = [[NEG] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        P[i][0] = 2
    for j in range(1, m + 1):
        P[0][j] = 1
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            E[i][j] = max(E[i][j - 1] - ext, H[i][j - 1] - gap)
            F[i][j] = max(F[i - 1][j] - ext, H[i - 1][j] - gap)
            d = H[i - 1][j - 1] + (match if a[i - 1] == b[j - 1] else mis)
            H[i][j], P[i][j] = max((d, 0), (E[i][j], 1), (F[i][j], 2))
    i, j, A, B = n, m, [], []
    while i > 0 or j > 0:
        p = P[i][j] if i and j else (1 if i == 0 else 2)
        if p == 0:
            A.append(a[i - 1]); B.append(b[j - 1]); i -= 1; j -= 1
        elif p == 1:
            A.append("-"); B.append(b[j - 1]); j -= 1
        else:
            A.append(a[i - 1]); B.append("-"); i -= 1
    return "".join(reversed(A)), "".join(reversed(B))
