"""Independent check of the sqrt(12) constant. The definitions are retyped from
RateSqrtTwelve.lean (d, a, g, k, A, B, Y, outerOps, scan, nodes, nodeTime) and
ECIdentity/Rate.lean (scale, profile, twoCosts). Nothing is imported from the
author's archive. Large quantities are kept as base-2 logarithms."""
import math

def clog2(n): return 0 if n <= 1 else (n - 1).bit_length()   # Nat.clog 2 n
def ceil(x): return math.ceil(x - 1e-12)

def log2_work(n):
    d  = ceil(math.sqrt(12) * math.sqrt(n / clog2(n)))
    a  = ceil(math.sqrt(n))
    g  = ceil(a / d)
    k  = ceil(n / (2 * a))
    log2B = math.log2(2.0 ** (2 * k) + 1) if k < 500 else 2 * k   # B = A^2+1, A = 2^k
    log2Y = g * log2B                                             # Y = B^g
    outer = 10 * log2Y                                   # outerOps*scan  = Y^8 * Y^2
    node  = 6 * log2Y + (d / 2) * math.log2(n)           # nodes*nodeTime = Y^2 * Y^4 * n^(d/2)
    hi, lo = max(outer, node), min(outer, node)
    return hi + math.log2(1 + 2.0 ** (lo - hi)), d

print("1. The optimisation, independently")
f = lambda t: max(6 / t + t / 2, 10 / t)
lo, hi = 0.5, 20.0
for _ in range(200):                       # ternary search on a convex max of two convex pieces
    m1, m2 = lo + (hi - lo) / 3, hi - (hi - lo) / 3
    if f(m1) < f(m2): hi = m2
    else: lo = m1
t_star = (lo + hi) / 2
print(f"   min over t of max(6/t + t/2, 10/t) = {f(t_star):.8f} at t = {t_star:.8f}")
print(f"   sqrt(12)                           = {math.sqrt(12):.8f}")
print(f"   at t = sqrt(12): branch one = {6/math.sqrt(12)+math.sqrt(12)/2:.8f}, branch two = {10/math.sqrt(12):.8f}")
print("   exact: d/dt (6/t + t/2) = 0 at t^2 = 12, value 6/sqrt12 + sqrt12/2 = sqrt(3)+sqrt(3) = sqrt(12)")

print("\n2. The limit log2(work)/scale -> sqrt(12), with the integer definitions")
print(f"   {'n (bits of input)':>20} {'log2(work)/scale':>18}")
for n in [10**4, 10**6, 10**8, 10**10, 10**13, 10**16, 10**20, 10**25, 10**30, 10**40]:
    w, d = log2_work(n)
    print(f"   {n:>20.0e} {w/math.sqrt(n*math.log2(n)):>18.5f}")
print(f"   {'target sqrt(12)':>20} {math.sqrt(12):>18.5f}")
