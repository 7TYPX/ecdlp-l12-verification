"""The one outlier: is it a counterexample, or did the test leave the paper's regime?

search.tex requires each family at one centre to span an interval of width < r
("Each family at one center spans an interval of width at most sqrt(a)(B^{k0}-1) < r").
Re-run with that precondition enforced.
"""
import itertools
exec(open("omega_check.py").read().split("print(\"sanity")[0])
r = 9
def omega(i): return sum(omega_terms(i)) % p

for enforce in (False, True):
    bad = 0; first_multi = 0; firsts = 0; skipped = 0
    for base in (3, 5, 7):
        for k0 in (1, 2):
            span = (base ** k0 - 1)                      # widest reach of the digit family
            if enforce and span >= r: skipped += 1; continue
            for Cc in range(0, 3 * r + 1):
                best = None
                for J in range(0, 4 * ((base - 1) // 2) ** 2 * k0 + 1):
                    sph = [x for x in itertools.product(range(-(base - 1) // 2 - 1, (base - 1) // 2 + 2), repeat=k0)
                           if sum(c * c for c in x) == J]
                    if not sph: continue
                    cand = [Cc + sum(c * base ** j for j, c in enumerate(x)) for x in sph]
                    sols = [i for i in cand if i >= 0 and i % r == 0]
                    s = sum(omega(i) for i in cand if i >= 0) % p
                    if s != 0 and not sols: bad += 1
                    if s != 0 and best is None:
                        best = True; firsts += 1
                        if len(sols) != 1: first_multi += 1
    tag = "with the paper's width condition" if enforce else "without it"
    print(f"{tag:34} families skipped {skipped:2}  first-nonzero spheres {firsts:4}  "
          f"with more than one solution {first_multi}  false witnesses {bad}")
