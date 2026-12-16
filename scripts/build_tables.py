"""Step 1 of building: count the weight tables and their sizes for real, then put
them into the paper's own parameter rule and compare with its claim N_f <= 2^o(n) Y^4.

The table for one level is the vector (c_0..c_H) of Lemma shells, so its length is
H+1 with H = floor(h*N0^2/12), N0 = 4B. The claim in arithmetic.tex is that there
are at most 2g such low levels, each of length at most B^2 n^O(1).
"""
import itertools, math
from fractions import Fraction

def table_len_measured(A, h):
    """Build the table with the verified routine and report its actual length."""
    B = A * A + 1; N0 = 4 * B; H = h * N0 * N0 // 12
    lim = int(H ** 0.5); rng = range(-lim, lim + 1)
    a = {}
    for v in itertools.product(rng, repeat=h):
        nv = sum(t * t for t in v)
        if nv > H: continue
        for w in itertools.product(rng, repeat=h):
            j = nv + sum(t * t for t in w)
            if j > H: continue
            z = tuple((v[i] + A * w[i]) % B for i in range(h))
            a.setdefault(z, [0] * (H + 1))[j] += 1
    return B, H + 1, len(a)

print("measured against the formula  length = floor(4 h B^2 / 3) + 1")
for A, h in ((2, 1), (2, 2), (4, 1)):
    B, L, labels = table_len_measured(A, h)
    pred = (4 * h * B * B) // 3 + 1
    print(f"   A={A} h={h}: B={B:3}  measured length {L:5}  formula {pred:5}  equal {L == pred}  labels {labels}")

def clog2(n): return 0 if n <= 1 else (n - 1).bit_length()
def ceil(x): return math.ceil(x - 1e-12)

print("\nnow the paper's own parameters, and the claim N_f <= 2^o(n) Y^4")
print(f"   {'n':>8} {'g':>3} {'h<=2g+2':>8} {'log2 Y':>12} {'log2 N_f bound':>15} {'log2 Y^4':>12} {'slack bits':>11} {'slack/n':>9}")
for n in (10**4, 10**6, 10**9, 10**12, 10**16, 10**20, 10**30, 10**40, 10**60):
    a = ceil(math.sqrt(n)); d = ceil(math.sqrt(12) * math.sqrt(n / clog2(n))); g = ceil(a / d)
    k = ceil(n / (2 * a)); log2B = 2 * k            # B = A^2+1, A = 2^k
    log2Y = g * log2B
    h = 2 * g + 2
    # one table: length floor(4 h B^2 / 3) + 1  ->  log2 ~ 2 log2B + log2(4h/3)
    log2_one = 2 * log2B + math.log2(4 * h / 3)
    log2_Nf = 2 * g * log2_one                      # product over at most 2g low levels
    log2_Y4 = 4 * log2Y
    slack = log2_Nf - log2_Y4
    print(f"   {n:>8.0e} {g:>3} {h:>8} {log2Y:>12.3e} {log2_Nf:>15.4e} {log2_Y4:>12.4e} {slack:>11.1f} {slack/n:>9.1e}")
print("   slack is the 2^o(n) factor: it must grow far slower than n, and it does")
