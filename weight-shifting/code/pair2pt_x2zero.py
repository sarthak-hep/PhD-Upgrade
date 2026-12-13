"""(D1.D2) g12^gamma at X2 = 0, using d/dX2 = -d/dX1 on functions of X1 - X2 (g12 = sdet(X12)^{-gamma}).
G2(X1) = shat k1 g + s(0) (1/gamma)(-frakD g) k1, then D1 acts at X1 = X.  Compare theta = 0 components
with (X^{-1} k1) g; g truncated at theta-degree 2 (exact for theta = 0 components)."""
import sys, random
import sympy
import bk
from grassmann import G, mmul, madd, join, zeros, eye
from ws_local import WS
from tensors import T, contract_first
from superlinalg import det_even, gpow

def trunc(g, d=2):
    return G({m: c for m, c in g.t.items() if len(m) <= d})

def run(n, gams, m=1):
    W = WS(n, seed=4, m=m); S = W.S; k = S.k; e = S.e
    X = S.X
    xb = [r[:e] for r in X[:e]]; thb = [r[e:] for r in X[:e]]; yb = [r[e:] for r in X[e:]]
    ybody = sympy.Matrix([[sympy.sympify(str(c.body())) for c in r] for r in yb]) if n else sympy.eye(0)
    yinv = ybody.inv() if n else sympy.eye(0)
    yinvG = [[G(bk.sympify(str(sympy.simplify(yinv[i, j])))) for j in range(n)] for i in range(n)]
    thT = [[thb[a][i] for a in range(e)] for i in range(n)]
    sd = trunc((det_even(madd(xb, mmul(mmul(thb, yinvG), thT)) if n else xb) * G(1 / bk.sympify(str(ybody.det() if n else 1)))).expand())
    s0 = [[G(1) if i == j else G() for j in range(k)] for i in range(k)] + [[G() for j in range(k)] for i in range(k)]
    Xb = sympy.Matrix([[sympy.sympify(str(c.body())) for c in r] for r in X])
    Xbi = Xb.inv()
    N = [[bk.sympify(str(sympy.simplify(Xbi[i, j] * (1 if S.p[j] == 0 else -1)))) for j in range(k)] for i in range(k)]
    K = join(zeros(k, k), S.k1, eye(k), zeros(k, k))
    rng = random.Random(3)
    syms = S.xsyms + S.ysyms
    pts = []
    dets = [sympy.sympify(str(ybody.det() if n else 1)), sympy.sympify(str(Xb.det()))]
    while len(pts) < 3:
        cand_pt = {s: bk.Rational(rng.randint(1, 13), rng.randint(1, 5)) * rng.choice([1, -1]) for s in syms}
        sp_pt = {sympy.Symbol(str(k_)): sympy.Rational(str(v_)) for k_, v_ in cand_pt.items()}
        if all(d.subs(sp_pt) != 0 for d in dets):
            pts.append(cand_pt)
    for gam in gams:
        g = trunc(gpow(sd, -gam, nmax=1))
        F = T([], {(): g})
        U2 = W.sigma_slot(W.Dtensor(F), 1).scale(bk.Rational(-1, gam))
        G2 = (contract_first(W.shat, W.kappaF(F), W.P2) + contract_first(s0, U2, W.P2)).expand().map(trunc)
        U1 = W.sigma_slot(W.Dtensor(G2), 1).scale(bk.Rational(1, gam))
        G12 = (contract_first(W.shat, W.kappaF(G2), W.P2) + contract_first(W.s, U1, W.P2)).permute((0, 2, 1, 3))
        pair = {}
        for (A, B, b1, b2), v in G12.c.items():
            if K[A][B].t:
                pair[(b1, b2)] = pair.get((b1, b2), G()) + K[A][B] * v
        ratios = set(); cnt = 0
        for pt in pts:
            gb = bk.expand(bk.sympify(g.body()).subs(pt))
            for b1 in range(k):
                for b2 in range(k):
                    if (S.p[b1] + S.p[b2]) % 2: continue
                    pv = bk.expand(bk.sympify(pair.get((b1, b2), G()).body()).subs(pt))
                    cv = bk.expand(N[b1][b2].subs(pt) * gb)
                    if pv == 0 and cv == 0: continue
                    cnt += 1
                    ratios.add(bk.expand(pv / cv) if cv != 0 else 'inf')
        print(f"m={m} n={n} gamma={gam} [prediction (2g+1-sdimU)/(2g) = {bk.Rational(2*gam + 1 - (2*m - n), 2*gam)}]: theta=0 ratios over {cnt} nonzero components = {ratios}", flush=True)

if __name__ == "__main__":
    m = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    run(n, [int(x) for x in sys.argv[3:]] or [2, 3], m=m)
