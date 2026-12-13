"""
Symbolic construction of Dbar functions with integer weights from Dbar_{1111} = Phi.
A function is represented as a dict {basis: coeff}, basis in {'1','lu','lv','P'},
  lu = log(z zb), lv = log((1-z)(1-zb)),
  P  = 2Li2(z) - 2Li2(zb) + log(z zb) log((1-z)/(1-zb))   (so Dbar_1111 = P/(z-zb)),
coeffs are sympy rational functions of z, zb.
Raising operators (derived from the Mellin representation, see s1 docstring):
 R1: (D1+1,D2+1,D3,D4)   = -d_u
 R2: (D1,D2+1,D3+1,D4)   = -d_v
 R3: (D1,D2,D3+1,D4+1)   = (D3+D4-Sigma) - u d_u
 R4: (D1+1,D2,D3,D4+1)   = (D1+D4-Sigma) - v d_v
 R5: (D1,D2+1,D3,D4+1)   = D2 + u d_u + v d_v
 R6: (D1+1,D2,D3+1,D4)   = (Sigma-D4) + u d_u + v d_v
"""
from pathlib import Path
import sympy as sp
import itertools, pickle, os, time

z, zb = sp.symbols('z zb')
U = z*zb
V = (1-z)*(1-zb)
BASIS = ['1', 'lu', 'lv', 'P']

def clean(F):
    return {k: sp.cancel(v) for k, v in F.items() if sp.cancel(v) != 0}

def add(F, G, cf=1, cg=1):
    H = {}
    for k in BASIS:
        val = cf*F.get(k, 0) + cg*G.get(k, 0)
        if val != 0:
            H[k] = val
    return H

def scal(F, c):
    return {k: c*v for k, v in F.items()}

def dz(F):
    H = {}
    def acc(k, v):
        H[k] = H.get(k, 0) + v
    for k, c in F.items():
        acc(k, sp.diff(c, z))
        if k == 'lu':
            acc('1', c/z)
        elif k == 'lv':
            acc('1', -c/(1-z))
        elif k == 'P':
            acc('lv', -c/z)
            acc('lu', -c/(1-z))
    return H

def dzb(F):
    H = {}
    def acc(k, v):
        H[k] = H.get(k, 0) + v
    for k, c in F.items():
        acc(k, sp.diff(c, zb))
        if k == 'lu':
            acc('1', c/zb)
        elif k == 'lv':
            acc('1', -c/(1-zb))
        elif k == 'P':
            acc('lv', c/zb)
            acc('lu', c/(1-zb))
    return H

def du(F):
    # d_u = [(1-z) d_z - (1-zb) d_zb]/(zb - z)
    return clean(add(scal(dz(F), (1-z)/(zb-z)), scal(dzb(F), -(1-zb)/(zb-z))))

def dv(F):
    # d_v = [z d_z - zb d_zb]/(zb - z)
    return clean(add(scal(dz(F), z/(zb-z)), scal(dzb(F), -zb/(zb-z))))

def raise_op(F, D, op):
    D1, D2, D3, D4 = D
    Sig = sp.Rational(D1+D2+D3+D4, 2)
    if op == 1:
        return clean(scal(du(F), -1)), (D1+1, D2+1, D3, D4)
    if op == 2:
        return clean(scal(dv(F), -1)), (D1, D2+1, D3+1, D4)
    if op == 3:
        return clean(add(scal(F, D3+D4-Sig), scal(du(F), -U))), (D1, D2, D3+1, D4+1)
    if op == 4:
        return clean(add(scal(F, D1+D4-Sig), scal(dv(F), -V))), (D1+1, D2, D3, D4+1)
    if op == 5:
        return clean(add(add(scal(F, D2), scal(du(F), U)), scal(dv(F), V))), (D1, D2+1, D3, D4+1)
    if op == 6:
        return clean(add(add(scal(F, Sig-D4), scal(du(F), U)), scal(dv(F), V))), (D1+1, D2, D3+1, D4)
    raise ValueError

INC = {1: (1,1,0,0), 2: (0,1,1,0), 3: (0,0,1,1), 4: (1,0,0,1), 5: (0,1,0,1), 6: (1,0,1,0)}

def find_path(target):
    """non-negative integer combination of raising ops reaching target from (1,1,1,1); prefer
    derivative-only ops (R1,R2) since they are cheapest."""
    d = [x-1 for x in target]
    best = None
    rng = range(0, max(d)+1)
    for x1 in rng:
        for x2 in rng:
            for x5 in rng:
                # D2: x1 + x2 + x5 = d2
                if x1 + x2 + x5 != d[1]:
                    continue
                # remaining: D1: x1+x4+x6 = d0 ; D3: x2+x3+x6 = d2' ; D4: x5+x3+x4 = d3
                for x6 in rng:
                    x4 = d[0] - x1 - x6
                    x3 = d[2] - x2 - x6
                    if x4 < 0 or x3 < 0:
                        continue
                    if x5 + x3 + x4 != d[3]:
                        continue
                    cost = x3 + x4 + x5 + x6
                    if best is None or cost < best[0]:
                        best = (cost, [1]*x1 + [2]*x2 + [3]*x3 + [4]*x4 + [5]*x5 + [6]*x6)
    return best[1]

DBAR1111 = {'P': 1/(z - zb)}

def dbar(target, cache={}):
    if target in cache:
        return cache[target]
    path = find_path(target)
    F, D = DBAR1111, (1,1,1,1)
    for op in path:
        F, D = raise_op(F, D, op)
    assert D == tuple(target), (D, target)
    cache[target] = F
    return F

def B_ab(a, b):
    n, m = a+b+2, a+3*b+4
    F = dbar((n, m, n, n))
    pref = U**(b+2)*V**(b+1)*(1+U+V)**a
    return clean(scal(F, pref))

if __name__ == '__main__':
    out = {}
    for (a, b) in [(0,0),(1,0),(0,1),(2,0),(1,1),(3,0),(0,2)]:
        t0 = time.time()
        n, m = a+b+2, a+3*b+4
        print(f"B{a}{b}: Dbar_{n},{m},{n},{n}  path={find_path((n,m,n,n))}", flush=True)
        F = B_ab(a, b)
        # store numerator/denominator polynomials with integer coefficients
        store = {}
        for k, c in F.items():
            num, den = sp.fraction(sp.cancel(sp.together(c)))
            pn = sp.Poly(num, z, zb)
            pd = sp.Poly(den, z, zb)
            cn, pn = pn.clear_denoms()
            cd, pd = pd.clear_denoms()
            # c = (pn/cn)/(pd/cd) = (cd*pn)/(cn*pd)
            pn = pn*cd
            pd = pd*cn
            store[k] = (pn.as_dict(), pd.as_dict())
        out[(a, b)] = store
        sizes = {k: (len(v[0]), len(v[1])) for k, v in store.items()}
        print(f"   done in {time.time()-t0:.1f}s; terms (num,den) per basis: {sizes}", flush=True)
    with open(Path(__file__).resolve().parent / 'B_symbolic.pkl', 'wb') as fh:
        pickle.dump(out, fh)
    print("saved")
