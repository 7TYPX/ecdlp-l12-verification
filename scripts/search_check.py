"""End-to-end test of the search mechanism from search.tex, rank one.

The paper's gate: candidates are i = C + sum_j B^j x_j on a sphere ||x||^2 = J.
A nonzero sum of weights on a sphere yields a witness. The Isolation lemma is
supposed to guarantee that on the shortest sphere carrying a solution exactly
one term survives, so the sum cannot cancel to zero.

Here: take the known order r of P, choose a centre C near it, enumerate spheres
by increasing J, and check
  (1) the first sphere whose weight sum is nonzero actually contains a solution;
  (2) on that sphere exactly one candidate is a solution;
  (3) no sphere with no solution ever gives a nonzero sum (no false witness).
"""
import itertools
exec(open("omega_check.py").read().split("print(\"sanity")[0])   # reuse the verified machinery

r = 9                                   # order of P on the paper's curve
def omega(i): return sum(omega_terms(i)) % p

false_witness = 0; missed = 0; tested = 0; firsts = []
for base in (3, 5, 7):
    for k0 in (1, 2):
        for Cc in range(0, 3 * r + 1):
            best = None
            for J in range(0, 4 * ((base - 1) // 2) ** 2 * k0 + 1):
                sphere = [x for x in itertools.product(range(-(base - 1) // 2 - 1, (base - 1) // 2 + 2), repeat=k0)
                          if sum(c * c for c in x) == J]
                if not sphere: continue
                cand = [(x, Cc + sum(c * base ** j for j, c in enumerate(x))) for x in sphere]
                sols = [i for _, i in cand if i % r == 0 and i >= 0]
                s = sum(omega(i) for _, i in cand if i >= 0) % p
                tested += 1
                if s != 0 and not sols: false_witness += 1
                if s != 0 and best is None:
                    best = (J, sols, len(sols))
                    firsts.append((base, k0, Cc, J, len(sols)))
            if best and not best[1]: missed += 1
print(f"spheres evaluated: {tested}")
print(f"nonzero sum with no solution on the sphere (false witness): {false_witness}")
print(f"first nonzero sphere contained no solution: {missed}")
mult = [f for f in firsts if f[4] != 1]
print(f"first nonzero sphere carried a single solution: {len(firsts) - len(mult)} of {len(firsts)}")
for f in mult[:5]: print("   more than one solution:", f)
