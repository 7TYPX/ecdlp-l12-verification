"""Independent check of the two identities the preprint's construction rests on.
Nothing is taken from the author's archive: division polynomials, point arithmetic
and both identities are implemented here from the classical definitions and tested
over several small curves.

  (a) W_n = 0  <=>  [n]P = O                                   (support of the net)
  (b) Ward:  W_{m+n}W_{m-n}W_r^2 + W_{n+r}W_{n-r}W_m^2 + W_{r+m}W_{r-m}W_n^2 = 0
  (c) polar: W_{u+v}W_{u-v} = (x([v]P) - x([u]P)) * W_u^2 * W_v^2
"""
import itertools

def curve_points(p, a, b):
    """y^2 = x^3 + ax + b over F_p; returns the group order of a point later."""
    assert (4 * a**3 + 27 * b**2) % p != 0, "singular curve"
    return p, a, b

def add(P, Q, p, a):
    if P is None: return Q
    if Q is None: return P
    (x1, y1), (x2, y2) = P, Q
    if x1 == x2 and (y1 + y2) % p == 0: return None
    if P == Q: lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:      lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)

def mul(k, P, p, a):
    R, Q = None, P
    while k:
        if k & 1: R = add(R, Q, p, a)
        Q = add(Q, Q, p, a); k >>= 1
    return R

def order_of(P, p, a):
    n, Q = 1, P
    while Q is not None:
        Q = add(Q, P, p, a); n += 1
        if n > 4 * p: raise RuntimeError("no order found")
    return n

def psi(N, P, p, a, b):
    """Division polynomials evaluated at P, indices -N..N. Classical recurrences."""
    x, y = P
    W = {0: 0, 1: 1, 2: 2 * y % p,
         3: (3 * x**4 + 6 * a * x * x + 12 * b * x - a * a) % p,
         4: (4 * y * (x**6 + 5 * a * x**4 + 20 * b * x**3
                      - 5 * a * a * x * x - 4 * a * b * x - 8 * b * b - a**3)) % p}
    inv2y = pow(W[2], -1, p) if W[2] % p else None
    for n in range(5, N + 3):
        m = n // 2
        if n % 2:                                    # n = 2m+1
            W[n] = (W[m + 2] * pow(W[m], 3, p) - W[m - 1] * pow(W[m + 1], 3, p)) % p
        else:                                        # n = 2m
            if inv2y is None: return None
            W[n] = (W[m] * (W[m + 2] * W[m - 1]**2 - W[m - 2] * W[m + 1]**2) % p) * inv2y % p
    for n in list(W): W[-n] = (-W[n]) % p
    return W

CURVES = [(13, 1, 1), (17, 2, 2), (23, 1, 4), (31, 3, 5), (97, 2, 3), (101, 7, 11), (211, 5, 9)]
tot = {"support": [0, 0], "ward": [0, 0], "polar": [0, 0]}
examples = []
for p, a, b in CURVES:
    pts = [(x, y) for x in range(p) for y in range(p) if (y * y - x**3 - a * x - b) % p == 0]
    for P in pts[:6]:
        if P[1] == 0: continue                        # 2-torsion: W_2 = 0, recurrence needs 1/W_2
        r = order_of(P, p, a)
        if r < 7: continue
        N = min(r + 4, 40)
        W = psi(N, P, p, a, b)
        if W is None: continue
        examples.append((p, a, b, P, r))
        for n in range(1, N + 1):                     # (a) support
            zero, ident = W[n] % p == 0, mul(n, P, p, a) is None
            tot["support"][zero == ident] += 1
        hi = max(W) - 1
        rng = range(1, min(hi // 2, 14))
        for m, n, q in itertools.combinations(rng, 3):   # (b) Ward
            s = (W[m + n] * W[m - n] * W[q] ** 2
                 + W[n + q] * W[n - q] * W[m] ** 2
                 + W[q + m] * W[q - m] * W[n] ** 2) % p
            tot["ward"][s == 0] += 1
        for u, v in itertools.combinations(rng, 2):      # (c) polar
            U, V = mul(u, P, p, a), mul(v, P, p, a)
            if U is None or V is None or U[0] == V[0]: continue
            lhs = W[u + v] * W[u - v] % p
            rhs = (V[0] - U[0]) * W[u] ** 2 * W[v] ** 2 % p
            tot["polar"][lhs == rhs] += 1

print(f"curves and points tested: {len(examples)}")
for k, (bad, good) in tot.items():
    print(f"  {k:8} passed {good:6}   failed {bad}")
print("\nthe paper's example, checked independently:")
p, a, b = 13, 1, 1
P = (4, 2)
print(f"  y^2 = x^3 + x + 1 over F_13, P = {P}: on curve = {(P[1]**2 - P[0]**3 - a*P[0] - b) % p == 0}, order = {order_of(P, p, a)}")
W = psi(12, P, p, a, b)
print(f"  W_1..W_10 = {[W[i] for i in range(1, 11)]}")
print(f"  W_9 = {W[9]} (zero exactly when [9]P = O: {mul(9, P, p, a) is None})")
