"""Independent check of the doubling identity in gaussian.tex, eq. (double).

  S_{h,a} = F Z^r + h + F a / 2,     d_{h,a} = min_{x in S} ||x||_G^2
  M_tau(h,a) = sum_{x in S} exp(-pi tau (||x||_G^2 - d_{h,a}))
  Z_tau(h,a) = same, with the phase e(xi^t x)
  w_b = exp(-2 pi tau (d_{h,a xor b} + d_{0,b} - d_{h,a}))

Claim:  M_tau(h,a)^2        = sum_b w_b M_{2tau}(h,a^b) M_{2tau}(0,b)
        M_tau(h,a) Z_tau(h,a) = sum_b w_b Z_{2tau}(h,a^b) Z_{2tau}(0,b)

This is the recursion the whole speed argument rests on. Everything is summed
directly here, so the test is of the identity, not of the author's algorithm.
"""
import cmath, itertools, math, random

def build(F, G, r):
    def norm2(x): return sum(G[i][j] * x[i] * x[j] for i in range(r) for j in range(r))
    def pts(h, a, box):
        out = []
        for n in itertools.product(range(-box, box + 1), repeat=r):
            x = [sum(F[i][j] * n[j] for j in range(r)) + h[i] + sum(F[i][j] * a[j] for j in range(r)) / 2
                 for i in range(r)]
            out.append(x)
        return out
    return norm2, pts

def MZ(h, a, tau, norm2, pts, xi, box, d=None):
    P = pts(h, a, box)
    ns = [norm2(x) for x in P]
    dd = min(ns) if d is None else d
    M = sum(math.exp(-math.pi * tau * (n - dd)) for n in ns)
    Z = sum(cmath.exp(-math.pi * tau * (n - dd)) * cmath.exp(2j * math.pi * sum(xi[i] * x[i] for i in range(len(x))))
            for x, n in zip(P, ns))
    return M, Z, dd

random.seed(11)
worst_M = worst_Z = 0.0
cases = 0
for r in (1, 2):
    for trial in range(6):
        F = [[random.choice([1, 2, 3, -1]) if i == j else random.choice([0, 1, -1]) for j in range(r)] for i in range(r)]
        det = F[0][0] if r == 1 else F[0][0] * F[1][1] - F[0][1] * F[1][0]
        if det == 0: continue
        Gd = [[0.0] * r for _ in range(r)]                      # G = L L^t + eps I, positive definite
        L = [[random.uniform(0.4, 1.3) if i >= j else 0.0 for j in range(r)] for i in range(r)]
        for i in range(r):
            for j in range(r):
                Gd[i][j] = sum(L[i][k] * L[j][k] for k in range(r)) + (0.35 if i == j else 0.0)
        c = [random.uniform(-1, 1) for _ in range(r)]
        xi = [random.uniform(-0.7, 0.7) for _ in range(r)]
        norm2, pts = build(F, Gd, r)
        box = 14
        for h in ([0.0] * r, c):
            for a in itertools.product((0, 1), repeat=r):
                tau = random.choice([1.0, 1.5, 2.0])
                M, Z, d_ha = MZ(h, list(a), tau, norm2, pts, xi, box)
                lhsM, lhsZ = M * M, M * Z
                rhsM = 0.0; rhsZ = 0j
                for b in itertools.product((0, 1), repeat=r):
                    ab = [a[i] ^ b[i] for i in range(r)]
                    M1, Z1, d1 = MZ(h, ab, 2 * tau, norm2, pts, xi, box)
                    M2, Z2, d2 = MZ([0.0] * r, list(b), 2 * tau, norm2, pts, xi, box)
                    w = math.exp(-2 * math.pi * tau * (d1 + d2 - d_ha))
                    rhsM += w * M1 * M2
                    rhsZ += w * Z1 * Z2
                cases += 1
                worst_M = max(worst_M, abs(lhsM - rhsM) / max(1.0, abs(lhsM)))
                worst_Z = max(worst_Z, abs(lhsZ - rhsZ) / max(1.0, abs(lhsZ)))
print(f"cases tested: {cases}")
print(f"worst relative error, M identity: {worst_M:.3e}")
print(f"worst relative error, Z identity: {worst_Z:.3e}")
print("(direct summation; anything near machine precision means the identity holds)")
