"""Closing the cost chain: every bound traced to the parameter rule, checked numerically.

  search.tex : h_0 <= 4d-1 nets, h_1 <= d quotients, b_nu <= Y, H_W <= Y 2^o(n), H_C <= 2^o(n)
  tate.tex   : e_0 = h_0 H_W^2 + (H_C+2)^2 sum b_nu^2
               K must satisfy  K >= max(4 Y^2, 128 s^2 (e_0+1))  and  K <= Y^2 2^o(n)
  tate.tex   : after pairing, 0 <= k < b(2j+1) with l = -j, and T_l <= K gives j <= sqrt(2K)
               hence k < Y (2 sqrt(2K) + 1) = O(Y^2 2^o(n))        <- the claim in shells.tex
  shells.tex : on the support |nu||k+1/2| <= T_{nu+1} + nu k <= E <= K
  lifting.tex: therefore E_* <= K <= Y^2 2^o(n)

The question: can K satisfy both of its bounds at the paper's own parameters?
Everything is kept as base-2 logarithms.
"""
import math
def clog2(n): return 0 if n <= 1 else (n - 1).bit_length()
def ceil(x): return math.ceil(x - 1e-12)

print(f"{'n':>8} {'log2 Y':>12} {'log2 e0':>12} {'log2 Kmin':>12} {'log2 Kmax=2log2Y+o(n)':>22} {'K fits':>7} {'log2 k bound':>13} {'excess over 2log2Y':>19}")
for n in (10**4, 10**6, 10**9, 10**12, 10**16, 10**20, 10**30, 10**40):
    a = ceil(math.sqrt(n)); d = ceil(math.sqrt(12) * math.sqrt(n / clog2(n))); g = ceil(a / d)
    kk = ceil(n / (2 * a)); log2B = 2 * kk; log2Y = g * log2B
    s = a                                        # s = O(sqrt n)
    # e_0 = h_0 H_W^2 + (H_C+2)^2 sum b_nu^2 ;  h_0 <= 4d, H_W <= Y*2^o(n), h_1 <= d, b <= Y
    log2_e0 = math.log2(4 * d) + 2 * log2Y       # the first term dominates; second is log2(d)+2log2Y
    log2_e0 = max(log2_e0, math.log2(d) + 2 * log2Y)
    log2_Kmin = max(2 + 2 * log2Y, 7 + 2 * math.log2(s) + log2_e0)
    # the o(n) room available in K <= Y^2 2^o(n): take 2^o(n) = 2^(sqrt(n)) as a generous stand-in
    room = math.sqrt(n)
    log2_Kmax = 2 * log2Y + room
    fits = log2_Kmin <= log2_Kmax
    log2_k = log2Y + 1 + 0.5 * (1 + log2_Kmin)   # k < Y(2 sqrt(2K)+1)
    print(f"{n:>8.0e} {log2Y:>12.4e} {log2_e0:>12.4e} {log2_Kmin:>12.4e} {log2_Kmax:>22.4e} {str(fits):>7} {log2_k:>13.4e} {log2_k - 2*log2Y:>19.1f}")
print("\nreading:")
print("  'K fits'  = the two requirements on K are simultaneously satisfiable")
print("  'excess'  = how far the bound on k sits above Y^2, in bits; it must stay o(n), not grow with n")
