"""Coefficient c in (D1.D2) g12^gamma = c (X12^{-1} k1) g12^gamma from the theta = 0 components only.
Uniqueness of the one-index two-point structure (covariance) makes this sufficient; g12 is truncated
at theta-degree 2, which is exact for the theta = 0 components after one theta-derivative at each point."""
import sys, random
import bk
from grassmann import G, mmul, msub, madd, join, zeros, eye
from ws_local import WS
from tensors import T, contract_first
from superlinalg import sdet, sinv, gpow
from pair2pt import Dscalar

def trunc(g, d=2):
    return G({m: c for m, c in g.t.items() if len(m) <= d})

def run(n, gams):
    W1 = WS(n, seed=1, tag='1'); W2 = WS(n, seed=2, tag='2')
    S1, S2 = W1.S, W2.S; k = S1.k
    X12 = msub(S1.X, S2.X)
    # sdet to theta-degree 2:  sdet X = det(x + th y^{-1} th^T)/det y   (X = (x, th; -th^T, y))
    e = 2
    xb = [r[:e] for r in X12[:e]]; thb = [r[e:] for r in X12[:e]]; yb = [r[e:] for r in X12[e:]]
    import sympy
    ybody = sympy.Matrix([[sympy.sympify(str(c.body())) for c in r] for r in yb])
    yinv = ybody.inv()
    yinvG = [[G(bk.sympify(str(sympy.simplify(yinv[i, j])))) for j in range(n)] for i in range(n)]
    thT = [[thb[a][i] for a in range(e)] for i in range(n)]
    xd = madd(xb, mmul(mmul(thb, yinvG), thT))
    from superlinalg import det_even
    sd = trunc((det_even(xd) * G(1 / bk.sympify(str(ybody.det())))).expand())
    rng = random.Random(9)
    syms = [S1.t, S2.t] + S1.ysyms + S2.ysyms
    pts = [{s: bk.Rational(rng.randint(1, 9), rng.randint(1, 4)) * (1 if i % 2 else -1) for i, s in enumerate(syms)} for _ in range(3)]
    # comparison structure only needed at theta = 0: invert the body of X12
    import sympy as _sp
    Xb = _sp.Matrix([[_sp.sympify(str(c.body())) for c in r] for r in X12])
    Xbi = Xb.inv()
    N = [[G(bk.sympify(str(_sp.simplify(Xbi[i, j] * (1 if S1.p[j] == 0 else -1))))) for j in range(k)] for i in range(k)]
    K = join(zeros(k, k), S1.k1, eye(k), zeros(k, k))
    for gam in gams:
        g12 = trunc(gpow(sd, -gam, nmax=1))
        G2 = Dscalar(W2, T([], {(): g12}), gam).map(trunc)
        G12 = Dscalar(W1, G2, gam).permute((0, 2, 1, 3))
        pair = {}
        for (A, B, b1, b2), v in G12.c.items():
            if K[A][B].t:
                pair[(b1, b2)] = pair.get((b1, b2), G()) + K[A][B] * v
        ratios = set(); nonzero = 0
        for pt in pts:
            for b1 in range(k):
                for b2 in range(k):
                    if (S1.p[b1] + S1.p[b2]) % 2: continue
                    pv = bk.expand(bk.sympify(pair.get((b1, b2), G()).body()).subs(pt))
                    cv = bk.expand(bk.sympify((N[b1][b2] * g12).expand().body()).subs(pt))
                    if cv == 0 and pv == 0: continue
                    nonzero += 1
                    ratios.add(bk.expand(pv / cv) if cv != 0 else 'inf')
        print(f"n={n} gamma={gam}: theta=0 ratios over {nonzero} nonzero components = {ratios}", flush=True)

if __name__ == "__main__":
    run(int(sys.argv[1]), [int(x) for x in sys.argv[2:]] or [2, 3])
