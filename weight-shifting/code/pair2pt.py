"""Invariant pair (D_1 . D_2) acting on g12^gamma = sdet(X1 - X2)^{-gamma}; compare with the
two-point structure (X12^{-1} k1) g12^gamma of one-index fields (exact evaluation at random rational points)."""
import sys, random
import bk
from grassmann import G, mmul, msub, madd, st, join, zeros, eye, mexpand
from ws_local import WS
from tensors import T, contract_first
from superlinalg import sdet, sinv, gpow

def numeval(g, pt):
    return G({m: bk.expand(bk.sympify(c).subs(pt)) for m, c in g.t.items()})

def Dscalar(W, Fld, gam):
    U0 = W.sigma_slot(W.Dtensor(Fld), 1)
    return (contract_first(W.shat, W.kappaF(Fld), W.P2) + contract_first(W.s, U0.scale(bk.Rational(1, gam)), W.P2)).expand()

def run(n, gams=(2, 3, 4)):
    W1 = WS(n, seed=1, tag='1'); W2 = WS(n, seed=2, tag='2')
    S1, S2 = W1.S, W2.S
    k = S1.k
    X12 = msub(S1.X, S2.X)
    rng = random.Random(5)
    syms = [S1.t, S2.t] + S1.ysyms + S2.ysyms
    pts = [{s: bk.Rational(rng.randint(1, 9), rng.randint(1, 4)) * (1 if i % 2 else -1) for i, s in enumerate(syms)} for _ in range(2)]
    out = {}
    for gam in gams:
        g12 = gpow(sdet(X12, 2), -gam)
        F = T([], {(): g12})
        G2 = Dscalar(W2, F, gam)
        G12 = Dscalar(W1, G2, gam)
        Tm = G12.permute((0, 2, 1, 3))
        K = join(zeros(k, k), S1.k1, eye(k), zeros(k, k))
        pair = {}
        for (A, B, b1, b2), v in Tm.c.items():
            kk = K[A][B]
            if kk.t:
                pair[(b1, b2)] = pair.get((b1, b2), G()) + kk * v
        N = mmul(sinv(X12, 2), S1.k1)
        found = []
        for name, cand in (('(X12^-1 k1)[b2][b1]', lambda b1, b2: N[b2][b1]), ('(X12^-1 k1)[b1][b2]', lambda b1, b2: N[b1][b2])):
            ratios = set(); ok = True
            for pt in pts:
                for b1 in range(k):
                    for b2 in range(k):
                        P = numeval(pair.get((b1, b2), G()), pt)
                        C = numeval((cand(b1, b2) * g12).expand(), pt)
                        mons = set(P.t) | set(C.t)
                        for mo in mons:
                            pv, cv = P.t.get(mo, 0), C.t.get(mo, 0)
                            if cv == 0 and pv == 0: continue
                            if cv == 0: ok = False; break
                            ratios.add(bk.expand(pv / cv))
            if ok and len(ratios) == 1:
                found.append((name, ratios.pop()))
        out[gam] = found
        print(f"n={n} gamma={gam}: (D1.D2) g12^gamma = c * structure:", found, flush=True)
    return out

if __name__ == "__main__":
    run(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
