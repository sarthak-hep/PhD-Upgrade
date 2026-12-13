"""
Fast exact construction of Dbar functions (integer weights) from Dbar_{1111} = P/(z-zb),
P = 2Li2(z) - 2Li2(zb) + log(z zb) log((1-z)/(1-zb)),
using python-flint fmpz_mpoly numerators over a structured common denominator
   z^e0 zb^e1 (1-z)^e2 (1-zb)^e3 (z-zb)^e4.
Basis of transcendental functions: '1', 'lu'=log(z zb), 'lv'=log((1-z)(1-zb)), 'P'.
Raising operators (from the Mellin representation; see s1 docstring):
 R1: (D1+1,D2+1,D3,D4)   = -d_u
 R2: (D1,D2+1,D3+1,D4)   = -d_v
 R3: (D1,D2,D3+1,D4+1)   = (D3+D4-Sigma) - u d_u
 R4: (D1+1,D2,D3,D4+1)   = (D1+D4-Sigma) - v d_v
 R5: (D1,D2+1,D3,D4+1)   = D2 + u d_u + v d_v
 R6: (D1+1,D2,D3+1,D4)   = (Sigma-D4) + u d_u + v d_v
"""
import flint, pickle, time

ctx = flint.fmpz_mpoly_ctx.get(('z', 'zb'), 'lex')
Z, ZB = ctx.gens()
ONE = ctx.from_dict({(0, 0): 1})
FACT = [Z, ZB, ONE - Z, ONE - ZB, Z - ZB]
BASIS = ['1', 'lu', 'lv', 'P']
ZEROP = ctx.from_dict({})

class Expr:
    def __init__(self, num, E):
        self.num = {k: v for k, v in num.items() if not v.is_zero()}
        self.E = list(E)

    def copy(self):
        return Expr(dict(self.num), list(self.E))

    def lift(self, E):
        """rewrite over larger exponents E"""
        num = {}
        for k, v in self.num.items():
            m = v
            for i in range(5):
                d = E[i] - self.E[i]
                assert d >= 0
                if d:
                    m = m*FACT[i]**d
            num[k] = m
        return Expr(num, E)

    def __add__(self, other):
        E = [max(a, b) for a, b in zip(self.E, other.E)]
        A, B = self.lift(E), other.lift(E)
        num = dict(A.num)
        for k, v in B.num.items():
            num[k] = num.get(k, ZEROP) + v
        return Expr(num, E).reduce()

    def mulpoly(self, p):
        return Expr({k: v*p for k, v in self.num.items()}, self.E)

    def divfact(self, i, n=1):
        E = list(self.E); E[i] += n
        return Expr(dict(self.num), E)

    def reduce(self):
        if not self.num:
            return Expr({}, [0]*5)
        num = dict(self.num); E = list(self.E)
        for i in range(5):
            while E[i] > 0:
                ok = True
                new = {}
                for k, v in num.items():
                    q, rmd = divmod(v, FACT[i])
                    if not rmd.is_zero():
                        ok = False; break
                    new[k] = q
                if not ok:
                    break
                num = new; E[i] -= 1
        return Expr(num, E)

def _d(F, var):
    """derivative wrt z (var=0) or zb (var=1). Result over E + (z or zb) + (1-z or 1-zb) + (z-zb)."""
    e = F.E
    if var == 0:
        x, omx, ix, iomx, sgn = Z, ONE - Z, 0, 2, 1      # d(z-zb)/dz = +1
    else:
        x, omx, ix, iomx, sgn = ZB, ONE - ZB, 1, 3, -1   # d(z-zb)/dzb = -1
    D = Z - ZB
    W = x*omx*D  # extra denominator
    num = {}
    def acc(k, v):
        num[k] = num.get(k, ZEROP) + v
    for k, N in F.num.items():
        Nx = N.derivative(var)
        # d(N/Dn) = (1/Dn)[N_x - e_x N/x + e_omx N/(1-x) - sgn e_d N/(z-zb)]
        term = Nx*W - e[ix]*N*omx*D + e[iomx]*N*x*D - sgn*e[4]*N*x*omx
        acc(k, term)
        if k == 'lu':      # d log(z zb) = 1/x
            acc('1', N*omx*D)
        elif k == 'lv':    # d log((1-z)(1-zb)) = -1/(1-x)
            acc('1', -N*x*D)
        elif k == 'P':
            if var == 0:   # dP/dz = -lv/z - lu/(1-z)
                acc('lv', -N*omx*D)
                acc('lu', -N*x*D)
            else:          # dP/dzb = +lv/zb + lu/(1-zb)
                acc('lv', N*omx*D)
                acc('lu', N*x*D)
    E = list(e); E[ix] += 1; E[iomx] += 1; E[4] += 1
    return Expr(num, E).reduce()

def du(F):
    # d_u = -[(1-z) d_z - (1-zb) d_zb]/(z - zb)
    A = _d(F, 0).mulpoly(ONE - Z)
    B = _d(F, 1).mulpoly(-(ONE - ZB))
    return (A + B).mulpoly(-ONE).divfact(4).reduce()

def dv(F):
    # d_v = -[z d_z - zb d_zb]/(z - zb)
    A = _d(F, 0).mulpoly(Z)
    B = _d(F, 1).mulpoly(-ZB)
    return (A + B).mulpoly(-ONE).divfact(4).reduce()

UP = Z*ZB
VP = (ONE - Z)*(ONE - ZB)

def raise_op(F, D, op):
    D1, D2, D3, D4 = D
    S2 = D1 + D2 + D3 + D4
    assert S2 % 2 == 0
    Sig = S2//2
    if op == 1:
        return du(F).mulpoly(-ONE), (D1+1, D2+1, D3, D4)
    if op == 2:
        return dv(F).mulpoly(-ONE), (D1, D2+1, D3+1, D4)
    if op == 3:
        return F.mulpoly(ONE*(D3+D4-Sig)) + du(F).mulpoly(-UP), (D1, D2, D3+1, D4+1)
    if op == 4:
        return F.mulpoly(ONE*(D1+D4-Sig)) + dv(F).mulpoly(-VP), (D1+1, D2, D3, D4+1)
    if op == 5:
        return F.mulpoly(ONE*D2) + du(F).mulpoly(UP) + dv(F).mulpoly(VP), (D1, D2+1, D3, D4+1)
    if op == 6:
        return F.mulpoly(ONE*(Sig-D4)) + du(F).mulpoly(UP) + dv(F).mulpoly(VP), (D1+1, D2, D3+1, D4)
    raise ValueError

def find_path(target):
    d = [x-1 for x in target]
    best = None
    rng = range(0, max(d)+1)
    for x1 in rng:
        for x2 in rng:
            for x5 in rng:
                if x1 + x2 + x5 != d[1]:
                    continue
                for x6 in rng:
                    x4 = d[0] - x1 - x6
                    x3 = d[2] - x2 - x6
                    if x4 < 0 or x3 < 0 or x5 + x3 + x4 != d[3]:
                        continue
                    cost = x3 + x4 + x5 + x6
                    if best is None or cost < best[0]:
                        best = (cost, [1]*x1 + [2]*x2 + [3]*x3 + [4]*x4 + [5]*x5 + [6]*x6)
    return best[1]

DBAR1111 = Expr({'P': ONE}, [0, 0, 0, 0, 1])

def dbar(target, path=None):
    path = path or find_path(target)
    F, D = DBAR1111, (1, 1, 1, 1)
    for op in path:
        F, D = raise_op(F, D, op)
    assert D == tuple(target)
    return F

def B_ab(a, b):
    n, m = a+b+2, a+3*b+4
    F = dbar((n, m, n, n))
    pref = UP**(b+2)*VP**(b+1)*(ONE + UP + VP)**a
    return F.mulpoly(pref).reduce()

def to_store(F):
    return {'E': F.E, 'num': {k: {tuple(m): int(c) for m, c in v.to_dict().items()} for k, v in F.num.items()}}

if __name__ == '__main__':
    import sys
    out = {}
    # independent check of path-independence on a small case: Dbar_2422 by two different paths
    p1 = find_path((2, 4, 2, 2))
    alt = [5, 1, 2]  # R5 then R1 then R2: (1,1,1,1)->(1,2,1,2)->(2,3,1,2)->(2,4,2,2)
    A = dbar((2, 4, 2, 2), p1); Bx = dbar((2, 4, 2, 2), alt)
    diff = A + Bx.mulpoly(-ONE)
    print("path-independence check Dbar_2422 (paths", p1, alt, "): difference is zero:", len(diff.num) == 0)
    # also check Dbar_3533 two paths
    p1 = find_path((3, 5, 3, 3)); alt = [6, 5, 5, 1, 1, 2][:]
    try:
        Bx = dbar((3, 5, 3, 3), alt)
        diff = dbar((3, 5, 3, 3), p1) + Bx.mulpoly(-ONE)
        print("path-independence check Dbar_3533 (paths", p1, alt, "): difference is zero:", len(diff.num) == 0)
    except AssertionError:
        print("alt path wrong")
    for (a, b) in [(0,0),(1,0),(0,1),(2,0),(1,1),(3,0),(0,2)]:
        t0 = time.time()
        n, m = a+b+2, a+3*b+4
        F = B_ab(a, b)
        out[(a, b)] = to_store(F)
        print(f"B{a}{b}: Dbar_({n},{m},{n},{n}) path={find_path((n,m,n,n))}; denominator exps (z,zb,1-z,1-zb,z-zb)={F.E}; "
              f"terms={ {k: len(v.to_dict()) for k, v in F.num.items()} }; {time.time()-t0:.1f}s", flush=True)
    with open('/home/claude/scripts/B_explicit.pkl', 'wb') as fh:
        pickle.dump(out, fh)
    print("saved")
