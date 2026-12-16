"""What the author's own cost model gives at the sizes of real curves.
n = 3 + ceil(log2 q) is the input length in bits, as defined in the paper."""
import math
def clog2(n): return 0 if n <= 1 else (n - 1).bit_length()
def ceil(x): return math.ceil(x - 1e-12)
def model(n):
    d = ceil(math.sqrt(12) * math.sqrt(n / clog2(n)))
    a = ceil(math.sqrt(n)); g = ceil(a / d); k = ceil(n / (2 * a))
    log2B = math.log2(2.0**(2*k) + 1) if k < 500 else 2*k
    log2Y = g * log2B
    outer = 10 * log2Y
    node  = 6 * log2Y + (d / 2) * math.log2(n)
    hi, lo = max(outer, node), min(outer, node)
    return hi + math.log2(1 + 2.0**(lo - hi)), d, log2Y

print(f"{'curve':14} {'q bits':>7} {'n':>5} {'author model log2 T':>21} {'Pollard rho':>12} {'slower by':>12}")
for name, qb in [("secp256k1",256),("Curve25519",253),("P-384",384),("P-521",521),("P-256",256)]:
    n = 3 + qb
    w, d, lY = model(n)
    rho = qb / 2
    print(f"{name:14} {qb:>7} {n:>5} {w:>19.1f} b {rho:>10.1f} b {w-rho:>+10.1f} b")
print("\nFor comparison, the bare asymptotic formula L_q[1/2,sqrt12] with the o(1) dropped:")
for name, qb in [("secp256k1",256),("P-521",521)]:
    lnq = qb*math.log(2)
    print(f"  {name:12} {math.sqrt(12)*math.sqrt(lnq*math.log(lnq))/math.log(2):8.1f} bits")
