"""Independent check of the Common weights lemma (shells.tex) and its Example.

a_j(z) = #{(v,w) in Z^{2h} : v + A w = z mod B, ||v||^2 + ||w||^2 = j}
Lemma: with H = floor(h*N0^2/12), N0 = 4B, B = A^2+1, there are rationals
c_0..c_H with sum_j c_j a_j(z) = 1 for every residue label z.
"""
import itertools
from fractions import Fraction

def counts(A, h, H):
    B = A * A + 1
    lim = int(H ** 0.5)
    rng = range(-lim, lim + 1)
    a = {}                                   # a[z][j]
    for v in itertools.product(rng, repeat=h):
        nv = sum(t * t for t in v)
        if nv > H: continue
        for w in itertools.product(rng, repeat=h):
            j = nv + sum(t * t for t in w)
            if j > H: continue
            z = tuple((v[i] + A * w[i]) % B for i in range(h))
            a.setdefault(z, [0] * (H + 1))[j] += 1
    return B, a

def solve(rows, rhs):
    """Exact rational least-structure solve of rows * c = rhs; returns c or None."""
    m, n = len(rows), len(rows[0])
    M = [[Fraction(x) for x in rows[i]] + [Fraction(rhs[i])] for i in range(m)]
    piv = []
    r = 0
    for c in range(n):
        p = next((i for i in range(r, m) if M[i][c]), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        inv = M[r][c]
        M[r] = [x / inv for x in M[r]]
        for i in range(m):
            if i != r and M[i][c]:
                f = M[i][c]; M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
        if r == m: break
    for i in range(r, m):
        if all(x == 0 for x in M[i][:n]) and M[i][n] != 0: return None   # inconsistent
    c = [Fraction(0)] * n
    for i, cc in enumerate(piv): c[cc] = M[i][n]
    return c

print("=== the paper's Example: A=2, h=2 ===")
A, h = 2, 2
N0 = 4 * (A * A + 1); H = h * N0 * N0 // 12
B, a = counts(A, h, H)
print(f"  B = {B}, N0 = {N0}, H = {H}  (paper: B=5, H=66)")
zero, other = a[(0, 0)], None
for z, row in a.items():
    if z != (0, 0): other = row; break
print(f"  zero label  (a_0, a_2, a_66) = ({zero[0]}, {zero[2]}, {zero[66]})   paper: (1, 0, 0)")
print(f"  other label (a_0, a_2, a_66) = ({other[0]}, {other[2]}, {other[66]})   paper: (0, 1, 48)")
same = all((a[z][0], a[z][2], a[z][66]) == (other[0], other[2], other[66]) for z in a if z != (0, 0))
print(f"  all 24 nonzero labels identical: {same}")
c = {0: Fraction(1), 2: Fraction(-15), 66: Fraction(1, 3)}
vals = {sum(c[j] * a[z][j] for j in c) for z in a}
print(f"  sum_j c_j a_j(z) over all labels: {sorted(vals)}   (lemma wants exactly {{1}})")
print(f"  labels seen: {len(a)} of {B**h}")

print("\n=== does the lemma hold for other parameters? (solved from scratch) ===")
for A, h in [(2, 1), (2, 2), (4, 1), (2, 3)]:
    N0 = 4 * (A * A + 1); H = h * N0 * N0 // 12
    if H > 400 or (2 * int(H ** .5) + 1) ** (2 * h) > 4_000_000:
        print(f"  A={A} h={h}: skipped, enumeration too large (H={H})"); continue
    B, a = counts(A, h, H)
    zs = sorted(a)
    rows = [[a[z][j] for j in range(H + 1)] for z in zs]
    sol = solve(rows, [1] * len(zs))
    ok = sol is not None and all(sum(Fraction(a[z][j]) * sol[j] for j in range(H + 1)) == 1 for z in zs)
    nz = [(j, sol[j]) for j in range(H + 1) if sol and sol[j]] if sol else []
    print(f"  A={A} h={h} B={B} H={H}: labels {len(zs)}/{B**h}, weights exist: {ok}, nonzero weights: {len(nz)}")
