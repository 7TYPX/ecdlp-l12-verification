"""Brute-force test of the preprint's Isolation lemma (search.tex).

Claim: for i with |i - C| <= (B^k - 1)/2, among all integer representations
  i = C + sum_{j<k} B^j x_j
the balanced expansion (|x_j| <= (B-1)/2) is the unique shortest in Euclidean
norm, and every other representation has squared norm larger by at least two.
B is odd in the paper's parameter choice.
"""
import itertools

def balanced(d, B, k):
    """balanced base-B digits of d, |x_j| <= (B-1)/2"""
    xs, h = [], (B - 1) // 2
    for _ in range(k):
        r = d % B
        if r > h: r -= B
        xs.append(r); d = (d - r) // B
    return xs, d

fails = []
tested = 0
for B in (3, 5, 7, 9, 11, 13):          # odd, as in the paper
    for k in (1, 2, 3):
        lim = (B ** k - 1) // 2
        R = (B - 1) // 2 + 2            # search a window wider than balanced digits
        for d in range(-lim, lim + 1):
            xs, carry = balanced(d, B, k)
            if carry != 0: continue
            best = sum(x * x for x in xs)
            tested += 1
            second = None
            for cand in itertools.product(range(-R, R + 1), repeat=k):
                if sum(c * B ** j for j, c in enumerate(cand)) != d: continue
                n = sum(c * c for c in cand)
                if list(cand) == xs: continue
                if second is None or n < second: second = n
            if second is not None and second < best + 2:
                fails.append((B, k, d, xs, best, second))
print(f"values tested: {tested}")
print(f"violations of 'unique shortest, gap at least 2': {len(fails)}")
for f in fails[:5]: print("   ", f)
