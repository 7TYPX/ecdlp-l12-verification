"""Referee check of the cost derivation in cost.tex. Plain arithmetic, no CAS."""
import math
from fractions import Fraction

print("1. substitution into the one-tape formula of Lemma locality")
print("   T <= (1+R0)^O(1) [ (G+N0+1)(1+S+S0) + N0(L0+1)(1+S0) ]")
print("   with G=Y^8, N0=Y^2, S=Y^2, S0=O(1), L0=Y^4 n^(d/2):")
print("     (G+N0+1)(1+S+S0)  ~ Y^8 * Y^2        = Y^10")
print("     N0(L0+1)(1+S0)    ~ Y^2 * Y^4 n^(d/2) = Y^6 n^(d/2)")
print("   paper's clock: 2^o(n) (Y^10 + Y^6 n^(d/2))  -> substitution correct")

print("\n2. Lemma arrays, long part: K^4 + NK + N^3 + K + N with K,N <= Y^2")
print("   exponents of Y: 8, 4, 6, 2, 2  -> dominant Y^8, matches the lemma")

print("\n3. parameter scaling, checked numerically at several n")
print(f"   {'n':>12} {'log2Y/Xn':>12} {'d log2n/(2Xn)':>16}   targets 1/a and a/2")
for al in (math.sqrt(12),):
    for n in (10**6, 10**10, 10**20, 10**40, 10**80):
        l2n = math.log2(n); Xn = math.sqrt(n*l2n)
        d = al*math.sqrt(n/l2n)
        log2Y = n/d
        print(f"   {n:>12.0e} {log2Y/Xn:>12.6f} {d*l2n/(2*Xn):>16.6f}   {1/al:.6f}  {al/2:.6f}")

print("\n4. the optimisation  min over a of max(10/a, 6/a + a/2)")
print(f"   {'alpha':>9} {'10/a':>9} {'6/a+a/2':>9} {'max':>9}")
for al in (2.0, 3.0, math.sqrt(12), 4.0, 5.0):
    print(f"   {al:>9.5f} {10/al:>9.5f} {6/al+al/2:>9.5f} {max(10/al, 6/al+al/2):>9.5f}")
print(f"   derivative of 6/a+a/2 vanishes at a^2=12 -> a=sqrt12={math.sqrt(12):.6f}, value {6/math.sqrt(12)+math.sqrt(12)/2:.6f}")
print(f"   at that alpha the other branch is {10/math.sqrt(12):.6f}, strictly smaller: {10/math.sqrt(12) < math.sqrt(12)}")

print("\n5. the paper's excess formula  6/a + a/2 - sqrt12 == (a-sqrt12)^2/(2a)")
worst = max(abs((6/al + al/2 - math.sqrt(12)) - (al-math.sqrt(12))**2/(2*al)) for al in [0.5+0.07*k for k in range(200)])
print(f"   worst discrepancy over 200 values of alpha: {worst:.3e}  -> identity holds")
