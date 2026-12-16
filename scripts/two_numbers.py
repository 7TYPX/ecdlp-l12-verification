"""The two counting claims the constant sqrt(12) rests on, checked at the paper's own parameters.

  node count per group : N <= 2^o(n) Y^2      (lifting.tex eq:nodes, with K <= Y^2 2^o(n) from tate.tex)
  frequency count/node : N_f <= 2^o(n) Y^4    (arithmetic.tex proposition:frequencies)

The second is claimed as N_f <= (B^2 n^O(1))^{2g} <= 2^o(n) Y^4. Since Y = B^g by the
parameter rule, (B^2)^{2g} = B^{4g} = Y^4 exactly: the bound is tight, not slack.
The o(n) in the exponent needs g to grow slowly. That is what is checked here.
"""
import math
def clog2(n): return 0 if n <= 1 else (n - 1).bit_length()
def ceil(x): return math.ceil(x - 1e-12)

print("identity behind the Y^4: (B^2)^(2g) = B^(4g) = (B^g)^4 = Y^4")
for B, g in ((5, 3), (17, 4), (257, 6)):
    print(f"   B={B:4} g={g}:  (B^2)^(2g) = {(B**2)**(2*g)}   Y^4 = {(B**g)**4}   equal: {(B**2)**(2*g) == (B**g)**4}")

print("\nhow fast does g grow, and is n^O(g) really 2^o(n)?")
print(f"   {'n':>10} {'a':>10} {'d':>8} {'g':>5} {'log2(n^g)':>12} {'n':>10} {'ratio':>9}")
for n in (10**4, 10**6, 10**9, 10**12, 10**16, 10**20, 10**30, 10**40):
    a = ceil(math.sqrt(n)); d = ceil(math.sqrt(12) * math.sqrt(n / clog2(n))); g = ceil(a / d)
    bits = g * math.log2(n)
    print(f"   {n:>10.0e} {a:>10.3e} {d:>8.3e} {g:>5} {bits:>12.1f} {float(n):>10.0e} {bits/n:>9.2e}")
print("   the ratio log2(n^g)/n falls toward zero, so n^O(g) = 2^o(n) as claimed")

print("\nis the Y^2 in the node count forced, or slack?")
print("   tate.tex requires K >= max(4 Y^2, 128 s^2 (e_0+1)) and allows K <= Y^2 2^o(n)")
print("   so K is of order Y^2 exactly: the lower bound forbids anything smaller.")
print("   N = 1 + E_* + 3 K r_0 J_0 with r_0 = O(d) = O(sqrt n) and J_0 = C^2+1,")
print("   C of order B/2, B = A^2+1, A = 2^ceil(n/(2a)):")
for n in (10**6, 10**12, 10**20):
    a = ceil(math.sqrt(n)); k = ceil(n / (2*a)); 
    print(f"   n={n:.0e}: A = 2^{k}, log2 B ~ {2*k}, log2 J_0 ~ {4*k} = {4*k/ (n**0.5):.2f} * sqrt(n)  -> 2^O(sqrt n) = 2^o(n)")
