"""Does the preprint's Proposition hold beyond its own example?

For many curves, points and chains:
  (1) Omega(v) != 0  exactly when  R_v = O
  (2) the regular identity  Omega(v) = C_{M,v} W_{Mv+2e} prod_{h=1..t-1} W_{A_h v+e}^2
      holds even when a partial product vanishes.
Built from the paper's definitions; nothing from the author's archive.
"""
import itertools, random

def mkcurve(p, a4, a6):
    assert (4*a4**3 + 27*a6**2) % p != 0
    return p, a4, a6

def pts(p, a4, a6):
    return [(x, y) for x in range(p) for y in range(p) if (y*y - x**3 - a4*x - a6) % p == 0]

def make(p, a4, a6, Pt):
    x1, y1 = Pt
    W = {0: 0, 1: 1, 2: 2*y1 % p,
         3: (3*x1**4 + 6*a4*x1*x1 + 12*a6*x1 - a4*a4) % p,
         4: (4*y1*(x1**6 + 5*a4*x1**4 + 20*a6*x1**3 - 5*a4*a4*x1*x1
                   - 4*a4*a6*x1 - 8*a6*a6 - a4**3)) % p}
    if W[2] == 0: return None
    inv = pow(W[2], -1, p)
    def Wn(n):
        if n < 0: return (-Wn(-n)) % p
        if n in W: return W[n]
        m = n // 2
        if n % 2: r = (Wn(m+2)*pow(Wn(m), 3, p) - Wn(m-1)*pow(Wn(m+1), 3, p)) % p
        else:     r = (Wn(m)*(Wn(m+2)*Wn(m-1)**2 - Wn(m-2)*Wn(m+1)**2) % p)*inv % p
        W[n] = r; return r
    # psi_b as a polynomial in x, mod p, for odd b (needed for C_{b,v})
    b2, b4c, b6c, b8 = 0, 2*a4, 4*a6, -a4*a4
    F = [4*a6 % p, 4*a4 % p, 0, 4]
    PP = {1: [1], 2: [1],
          3: [b8 % p, 3*b6c % p, 3*b4c % p, b2 % p, 3],
          4: [(b4c*b8 - b6c*b6c) % p, (b2*b8 - b4c*b6c) % p, 10*b8 % p, 10*b6c % p,
              5*b4c % p, b2 % p, 2]}
    def pmul(A, B):
        o = [0]*(len(A)+len(B)-1)
        for i, u in enumerate(A):
            if u:
                for j, v in enumerate(B): o[i+j] = (o[i+j] + u*v) % p
        return o
    def ppow(A, k):
        r = [1]
        for _ in range(k): r = pmul(r, A)
        return r
    def psub(A, B):
        n = max(len(A), len(B)); return [((A[i] if i < len(A) else 0) - (B[i] if i < len(B) else 0)) % p for i in range(n)]
    def Ppoly(n):
        if n in PP: return PP[n]
        if n % 2:
            k = (n-1)//2; e = 1 - (k % 2)
            r = psub(pmul(ppow(F, 2*e), pmul(Ppoly(k+2), ppow(Ppoly(k), 3))),
                     pmul(ppow(F, 2*(1-e)), pmul(Ppoly(k-1), ppow(Ppoly(k+1), 3))))
        else:
            k = n//2
            r = pmul(Ppoly(k), psub(pmul(Ppoly(k+2), ppow(Ppoly(k-1), 2)),
                                    pmul(Ppoly(k-2), ppow(Ppoly(k+1), 2))))
        PP[n] = r; return r
    def X(v): return (x1*Wn(v)**2 - Wn(v+1)*Wn(v-1)) % p
    def C(b, v):
        c = Ppoly(b); lb = (b*b-1)//2
        Xv, Wv2 = X(v), Wn(v)**2 % p
        return sum((c[j] if j < len(c) else 0)*pow(Xv, j, p)*pow(Wv2, lb-j, p) for j in range(lb+1)) % p
    return Wn, C, X

def add(A, B, p, a4):
    if A is None: return B
    if B is None: return A
    (xa, ya), (xb, yb) = A, B
    if xa == xb and (ya+yb) % p == 0: return None
    lam = ((3*xa*xa+a4)*pow(2*ya, -1, p) if A == B else (yb-ya)*pow(xb-xa, -1, p)) % p
    xc = (lam*lam-xa-xb) % p
    return (xc, (lam*(xa-xc)-ya) % p)

def order(Pt, p, a4):
    n, Q = 1, Pt
    while Q is not None:
        Q = add(Q, Pt, p, a4); n += 1
    return n

def chains(M, limit=6):
    """0 = A_0 < ... < A_t = M, all differences odd. t must be odd for odd M."""
    out = []
    for t in (3, 5):
        for cut in itertools.combinations(range(1, M), t-1):
            A = [0, *cut, M]
            B = [A[i+1]-A[i] for i in range(t)]
            if all(d > 0 and d % 2 for d in B): out.append(A)
            if len(out) >= limit: return out
    return out

random.seed(7)
stat = {"prop": [0, 0], "ident": [0, 0]}
cases = 0
for p, a4, a6 in [(13, 1, 1), (17, 2, 2), (19, 1, 3), (23, 1, 4), (29, 3, 1), (31, 3, 5)]:
    for Pt in pts(p, a4, a6):
        if Pt[1] == 0: continue
        M = order(Pt, p, a4)
        if M % 2 == 0 or M < 7 or M % p == 0 or M > 25: continue
        mk = make(p, a4, a6, Pt)
        if mk is None: continue
        Wn, C, X = mk
        if Wn(1) == 0 or Wn(2) == 0: continue
        for A in chains(M):
            t = len(A)-1; B = [A[j+1]-A[j] for j in range(t)]
            if max(B) > 9: continue                 # keep psi_b polynomials small
            cases += 1
            for i in range(0, 3*M+1):
                terms = []
                for j in range(t):
                    term = C(B[j], i)*Wn((A[j+1]+A[j])*i+2) % p
                    for h in range(t+1):
                        if h not in (j, j+1): term = term*pow(Wn(A[h]*i+1), 2, p) % p
                    terms.append(term)
                om = sum(terms) % p
                Q = None
                for _ in range(i % M): Q = add(Q, Pt, p, a4)
                isO = (i % M == 0)
                stat["prop"][(om != 0) == isO] += 1
                rhs = C(M, i)*Wn(M*i+2) % p if M <= 9 else None
                if rhs is not None:
                    for h in range(1, t): rhs = rhs*pow(Wn(A[h]*i+1), 2, p) % p
                    stat["ident"][om == rhs] += 1
print(f"curve/point/chain cases: {cases}")
for k, (bad, good) in stat.items():
    print(f"  {k:6} passed {good:6}   failed {bad}")
