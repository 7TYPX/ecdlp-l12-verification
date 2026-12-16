"""Independent implementation of the preprint's weight function Omega (nets.tex)
and a test of its Proposition: Omega(v) != 0 exactly when R_v = O.

Nothing is taken from the author's archive. Division polynomials are built from
the recurrences printed in the paper, the quotient C_{b,v} from eq. (regular),
and Omega from eq. (weight). The paper's own Example over F_13 is reproduced.
"""
# ---- integer polynomial helpers (ascending coefficients) -------------------
def padd(A, B):
    n = max(len(A), len(B)); return [ (A[i] if i < len(A) else 0) + (B[i] if i < len(B) else 0) for i in range(n) ]
def psub(A, B):
    n = max(len(A), len(B)); return [ (A[i] if i < len(A) else 0) - (B[i] if i < len(B) else 0) for i in range(n) ]
def pmul(A, B):
    out = [0] * (len(A) + len(B) - 1)
    for i, x in enumerate(A):
        if x:
            for j, y in enumerate(B): out[i + j] += x * y
    return out
def ppow(A, k):
    r = [1]
    for _ in range(k): r = pmul(r, A)
    return r
def peval(A, x, p): 
    s = 0
    for c in reversed(A): s = (s * x + c) % p
    return s

# ---- curve y^2 = x^3 + a4 x + a6 -------------------------------------------
a1 = a2 = a3 = 0
a4, a6 = 1, 1
p, x1, y1 = 13, 4, 2                       # the paper's example: F_13, P = (4,2)
b2 = a1*a1 + 4*a2
b4 = 2*a4 + a1*a3
b6 = a3*a3 + 4*a6
b8 = a1*a1*a6 + 4*a2*a6 - a1*a3*a4 + a2*a3*a3 - a4*a4
F  = [b6, b4, b2, 4]                       # Z^2 = 4x^3 + b2 x^2 + 2b4 x + b6 ... see check below
F  = [4*a6, 4*a4, 0, 4]                    # Z = 2y, Z^2 = 4(x^3 + a4 x + a6)

P = {1: [1], 2: [1],
     3: [b8, 3*b6, 3*b4, b2, 3],
     4: [b4*b8 - b6*b6, b2*b8 - b4*b6, 10*b8, 10*b6, 5*b4, b2, 2]}
def Ppoly(n):
    """P_n(x) with psi_n = Z^[2|n] P_n(x), by the recurrences printed in nets.tex."""
    if n in P: return P[n]
    if n % 2:
        k = (n - 1) // 2; eps = 1 - (k % 2)          # eps = [2 | k]
        r = psub(pmul(ppow(F, 2*eps), pmul(Ppoly(k+2), ppow(Ppoly(k), 3))),
                 pmul(ppow(F, 2*(1-eps)), pmul(Ppoly(k-1), ppow(Ppoly(k+1), 3))))
    else:
        k = n // 2
        r = pmul(Ppoly(k), psub(pmul(Ppoly(k+2), ppow(Ppoly(k-1), 2)),
                                pmul(Ppoly(k-2), ppow(Ppoly(k+1), 2))))
    P[n] = [c % p for c in r]; return P[n]

# ---- the rank-one net W_n = psi_n(P), by the numeric recurrence, mod p -------
_W = {0: 0, 1: 1, 2: 2 * y1 % p,
      3: (3*x1**4 + 6*a4*x1*x1 + 12*a6*x1 - a4*a4) % p,
      4: (4*y1*(x1**6 + 5*a4*x1**4 + 20*a6*x1**3 - 5*a4*a4*x1*x1
                - 4*a4*a6*x1 - 8*a6*a6 - a4**3)) % p}
_inv2y = pow(_W[2], -1, p)
def W(n):
    if n < 0: return (-W(-n)) % p
    if n in _W: return _W[n]
    m = n // 2
    if n % 2: r = (W(m+2) * pow(W(m), 3, p) - W(m-1) * pow(W(m+1), 3, p)) % p
    else:     r = (W(m) * (W(m+2) * W(m-1)**2 - W(m-2) * W(m+1)**2) % p) * _inv2y % p
    _W[n] = r; return r

# ---- point arithmetic, to know when [i]P = O --------------------------------
def add(A, B):
    if A is None: return B
    if B is None: return A
    (xa, ya), (xb, yb) = A, B
    if xa == xb and (ya + yb) % p == 0: return None
    lam = ((3*xa*xa + a4) * pow(2*ya, -1, p) if A == B else (yb - ya) * pow(xb - xa, -1, p)) % p
    xc = (lam*lam - xa - xb) % p
    return (xc, (lam*(xa - xc) - ya) % p)
def mul(k):
    R, Q, k = None, (x1, y1), k % 9
    while k:
        if k & 1: R = add(R, Q)
        Q = add(Q, Q); k >>= 1
    return R

# ---- C_{b,v} from eq. (regular) ---------------------------------------------
def X(v): return (x1 * W(v)**2 - W(v+1) * W(v-1)) % p
def C(b, v):
    c = Ppoly(b)                       # psi_b as a polynomial in x, for odd b
    lb = (b*b - 1) // 2
    assert len(c) - 1 <= lb
    Xv, Wv2 = X(v), W(v)**2 % p
    return sum((c[j] if j < len(c) else 0) * pow(Xv, j, p) * pow(Wv2, lb - j, p) for j in range(lb + 1)) % p

# ---- Omega from eq. (weight) ------------------------------------------------
A = [0, 1, 4, 9]                       # the paper's chain; t = 3, b_j odd
t = len(A) - 1
B = [A[j+1] - A[j] for j in range(t)]
def omega_terms(i):
    out = []
    for j in range(t):
        term = C(B[j], i) * W((A[j+1] + A[j]) * i + 2) % p
        for h in range(t + 1):
            if h not in (j, j + 1): term = term * pow(W(A[h] * i + 1), 2, p) % p
        out.append(term)
    return out

print("sanity: P_3(4) mod 13 =", peval(Ppoly(3), x1, p), " W_3 =", W(3), " (must match)")
print("sanity: W_1..W_10 =", [W(n) for n in range(1, 11)])
print("chain endpoints", A, " odd differences", B, " order of P =", 9)
print("\nthe paper's table (last column is the sum):")
print(f"{'i':>3} {'b0=1':>6} {'b1=3':>6} {'b2=5':>6} {'Omega':>7}   paper")
paper = {0: ([4, 12, 7], 10), 1: ([12, 9, 5], 0), 8: ([9, 4, 0], 0), 9: ([12, 10, 8], 4)}
ok = True
for i in (0, 1, 8, 9):
    ts = omega_terms(i); om = sum(ts) % p
    exp_t, exp_o = paper[i]
    match = (ts == exp_t and om == exp_o)
    ok &= match
    print(f"{i:>3} {ts[0]:>6} {ts[1]:>6} {ts[2]:>6} {om:>7}   {exp_t} {exp_o}  {'match' if match else 'DIFFERS'}")
print("\nexample reproduced:", ok)

print("\nProposition: Omega(i) != 0 exactly when [i]P = O")
bad = []
for i in range(0, 46):
    om = sum(omega_terms(i)) % p
    if (om != 0) != (mul(i) is None): bad.append((i, om, mul(i) is None))
print(f"  i = 0..45 tested, violations: {len(bad)}")
for b_ in bad[:6]: print("   ", b_)
