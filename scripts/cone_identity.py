"""Own derivation and verification of the central expansion identity (tate.tex eq:cone):

    Lambda(t) * H_b(Z,t) = sum_{l,nu,k in Z} (-1)^{l+nu} chi(nu,k) t^{T_l + T_{nu+1} + nu k} Z^{b l + k}

with   Theta(Z,t) = sum_l (-1)^l t^{T_l} Z^l,   Lambda(t) = prod_{a>=1} (1-t^a)^3,
       H_b(Z,t) = Theta(Z^b,t)/Theta(Z,t),      chi(nu,k) = [nu>=0] - [k<0],
       T_m = m(m-1)/2 as the paper defines it.

Both sides are built here from their definitions and compared coefficient by
coefficient. The left side uses the triple product J(Z,t) = Theta(Z,t)/(1-Z);
the right side is summed directly over the lattice of indices.

Support remark, derived not quoted: chi is nonzero only when nu and k share a
sign, so nu*k >= 0 there and every exponent of t is non-negative.
"""
from collections import defaultdict

def mul(A, B, N):
    """A, B: dict t_power -> dict z_power -> coeff. Truncate at t^N."""
    C = defaultdict(lambda: defaultdict(int))
    for ta, az in A.items():
        if ta > N: continue
        for tb, bz in B.items():
            if ta + tb > N: continue
            row = C[ta + tb]
            for za, ca in az.items():
                for zb, cb in bz.items():
                    row[za + zb] += ca * cb
    return {t: {z: c for z, c in row.items() if c} for t, row in C.items()}

def one():  return {0: {0: 1}}

def J(b, N):
    """J(Z^b, t) = prod_{a>=1} (1-t^a)(1-t^a Z^b)(1-t^a Z^-b), truncated at t^N."""
    R = one()
    for a in range(1, N + 1):
        for zp in (0, b, -b):
            R = mul(R, {0: {0: 1}, a: {zp: -1}}, N)
    return R

def inv(A, N):
    """Inverse of a series with constant term 1."""
    R = one()
    for _ in range(N + 1):                       # Newton-free: iterate R <- R(2 - A R)
        R = mul(R, {t: {z: (2 if (t, z) == (0, 0) else 0) - c for z, c in row.items()}
                    for t, row in mul(A, R, N).items()}, N)
        R = {t: {z: c for z, c in row.items() if c} for t, row in R.items()}
    return R

def Lam(N):
    R = one()
    for a in range(1, N + 1):
        for _ in range(3): R = mul(R, {0: {0: 1}, a: {0: -1}}, N)
    return R

T = lambda m: m * (m - 1) // 2      # as defined in the paper; also what the pairing requires

def rhs(b, N, W):
    """Right-hand side, Z-exponents restricted to [-W, W]. For each (l, nu, z) the
    index k is determined by z = b l + k, so every cell has finitely many terms."""
    out = defaultdict(lambda: defaultdict(int))
    L = [l for l in range(-3 * N - 5, 3 * N + 6) if T(l) <= N]
    V = [v for v in range(-3 * N - 5, 3 * N + 6) if T(v + 1) <= N]
    for l in L:
        for nu in V:
            e0 = T(l) + T(nu + 1)
            if e0 > N: continue
            for z in range(-W, W + 1):
                k = z - b * l
                chi = (1 if nu >= 0 else 0) - (1 if k < 0 else 0)
                if chi == 0: continue
                e = e0 + nu * k
                if e < 0 or e > N: continue
                out[e][z] += chi * (-1) ** ((l + nu) % 2)
    return {t: {z: c for z, c in row.items() if c} for t, row in out.items()}

N, W = 8, 10
print(f"truncation: t^{N}, Z exponents in [-{W}, {W}]")
for b in (1, 2, 3, 5):
    L = mul(mul(Lam(N), {0: {i: 1 for i in range(b)}}, N), mul(J(b, N), inv(J(1, N), N), N), N)
    R = rhs(b, N, W)
    diff = 0
    for t in range(N + 1):
        lz, rz = L.get(t, {}), R.get(t, {})
        for z in range(-W, W + 1):
            if lz.get(z, 0) != rz.get(z, 0): diff += 1
    print(f"  b={b}: coefficients compared {(N+1)*(2*W+1):5}, mismatches {diff}")
