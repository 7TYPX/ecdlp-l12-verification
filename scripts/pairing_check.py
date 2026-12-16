"""Own verification of the pairing (tate.tex eq:reflection) for the nu = 0 part.

Claim: pairing (l, k) <-> (1-l, k + b(2l-1)) on terms with both geometric indices
non-negative is an involution that preserves the t-exponent and the Laurent index
and flips the sign, so those terms cancel; what remains is exactly
      l = -j,  j >= 0,  0 <= k < b(2j+1).

T_m = m(m-1)/2, the convention recovered from the triple product.
"""
T = lambda m: m * (m - 1) // 2

def check(b, LMAX, KMAX):
    # the nu = 0 terms carry sign (-1)^l, exponent T_l, Laurent index b l + k, and need k >= 0
    terms = [(l, k) for l in range(-LMAX, LMAX + 1) for k in range(0, KMAX + 1)]
    involution = preserved = flipped = 0
    unpaired = []
    for (l, k) in terms:
        l2, k2 = 1 - l, k + b * (2 * l - 1)
        geom_ok = k >= 0 and k2 >= 0                 # "both geometric indices are nonnegative"
        if not geom_ok:
            unpaired.append((l, k)); continue
        # involution?
        l3, k3 = 1 - l2, k2 + b * (2 * l2 - 1)
        if (l3, k3) == (l, k): involution += 1
        if T(l) == T(l2) and b * l + k == b * l2 + k2: preserved += 1
        if (-1) ** (l % 2) == -(-1) ** (l2 % 2): flipped += 1
    n = len(terms) - len(unpaired)
    print(f"  b={b}: paired terms {n:6}  involution {involution:6}  exponent+index preserved {preserved:6}  sign flipped {flipped:6}")
    # the residue: the paper says l = -j, j >= 0 and 0 <= k < b(2j+1)
    pred = {(l, k) for (l, k) in terms if l <= 0 and 0 <= k < b * (2 * (-l) + 1)}
    got = set(unpaired)
    inside = {(l, k) for (l, k) in got if -LMAX + 2 < l < LMAX - 2 and k < KMAX - 2 * b * LMAX}
    pred_in = {(l, k) for (l, k) in pred if -LMAX + 2 < l < LMAX - 2 and k < KMAX - 2 * b * LMAX}
    print(f"        unpaired set matches 'l=-j, 0<=k<b(2j+1)' away from the window edge: {inside == pred_in}"
          f"   ({len(inside)} terms)")

print("pairing (l,k) <-> (1-l, k+b(2l-1)) on the nu=0 part")
for b in (1, 2, 3, 5, 7):
    check(b, 12, 220)
