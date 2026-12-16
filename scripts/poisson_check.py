"""Check of the Poisson identity in windows.tex (half-integer frequencies):

  (1/D) sum_{j in Z} e^{-pi (j+1/2)^2 / D^2} e((j+1/2) u / D)
        = sum_{k in Z} (-1)^k e^{-pi (u - k D)^2}

Both sides summed directly to convergence. Nothing from the author's archive.
"""
import cmath, math

def lhs(D, u, N):
    s = 0j
    for j in range(-N, N):
        t = j + 0.5
        s += math.exp(-math.pi * t * t / (D * D)) * cmath.exp(2j * math.pi * t * u / D)
    return s / D

def rhs(D, u, K):
    s = 0.0
    for k in range(-K, K + 1):
        s += (-1) ** k * math.exp(-math.pi * (u - k * D) ** 2)
    return s

worst = 0.0; n = 0
for D in (2.0, 3.0, 4.5, 7.0, 11.0):
    N = int(12 * D * D) + 60
    for u in (0.0, 0.3, 1.0, 1.7, 2.5, -0.8, -2.2, D / 2, D / 3):
        a, b = lhs(D, u, N), rhs(D, u, 40)
        worst = max(worst, abs(a - b)); n += 1
print(f"points tested: {n}")
print(f"worst absolute difference: {worst:.3e}")
print("(both sides summed directly; machine-precision agreement means the identity holds)")
