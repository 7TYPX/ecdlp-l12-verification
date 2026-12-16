"""Own verification of the branch interpolation (tate.tex eq:branch).

Setup in the paper: after clearing, the quantity is multilinear in the ordinates,
  G = sum_{I subset {1..s}} F_I prod_{i in I} y_i,
and H_eps is the same expression with y_i replaced by the branch value Y_i^{eps_i}.
Claim:  G = sum_eps W_eps H_eps   with
  W_eps = prod_{i=1}^s (y_i - Y_i^{-eps_i}) / (Y_i^{eps_i} - Y_i^{-eps_i})
(the factor D^{e_0} is a common clearing constant and cancels in the check).

This is multilinear interpolation at two points per variable. Verified here on
random multilinear forms with random branch values, exactly over the rationals.
"""
import itertools, random
from fractions import Fraction as F

random.seed(5)
worst = 0
cases = 0
for s in (1, 2, 3, 4, 5):
    for trial in range(40):
        coef = {I: F(random.randint(-9, 9)) for r in range(s + 1) for I in itertools.combinations(range(s), r)}
        Yp = [F(random.randint(-9, 9), random.randint(1, 5)) for _ in range(s)]
        Ym = [F(random.randint(-9, 9), random.randint(1, 5)) for _ in range(s)]
        if any(Yp[i] == Ym[i] for i in range(s)): continue          # the difference must be a unit
        y = [F(random.randint(-9, 9), random.randint(1, 4)) for _ in range(s)]
        def val(vals):
            tot = F(0)
            for I, c in coef.items():
                prod = F(1)
                for i in I: prod *= vals[i]
                tot += c * prod
            return tot
        G = val(y)
        tot = F(0)
        for eps in itertools.product((1, -1), repeat=s):
            br = [Yp[i] if eps[i] == 1 else Ym[i] for i in range(s)]
            ot = [Ym[i] if eps[i] == 1 else Yp[i] for i in range(s)]
            W = F(1)
            for i in range(s): W *= (y[i] - ot[i]) / (br[i] - ot[i])
            tot += W * val(br)
        cases += 1
        worst = max(worst, abs(G - tot))
print(f"random multilinear forms tested: {cases}")
print(f"worst exact discrepancy  G - sum_eps W_eps H_eps : {worst}")
print("(exact rational arithmetic; zero means the interpolation identity holds)")
