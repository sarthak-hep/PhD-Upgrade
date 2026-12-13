import random, itertools, sys
import sympy
import bk
from ws_local import WS, nullspace_coeffs
from tensors import T, contract_first
from check_ws import equations
from fit_box import proj

def perm_sign(p):
    s = 1
    p = list(p)
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]: s = -s
    return s

def A3(Tn):
    acc = None
    for p in itertools.permutations(range(3)):
        term = Tn.permute(p).scale(perm_sign(p))
        acc = term if acc is None else acc + term
    return acc.scale(bk.Rational(1, 6))

def run(n, gvals):
    W = WS(n, seed=5); rng = random.Random(7)
    F1 = W.rand_field(1)
    for si, iname in ((+1, 'sym'), (-1, 'anti')):
        def bV(F): return proj(contract_first(W.shat, W.kappaF(F), W.P2), (1, 2), si)
        def bU(F): return proj(contract_first(W.s, W.sigma_slot(W.Dtensor(F), 1), W.P2), (1, 2), si)
        def bA(F): return proj(contract_first(W.s, A3(W.sigma_slot(W.Dtensor(F), 1)), W.P2), (1, 2), si)
        bl = [bV, bU, bA] if si == -1 else [bV, bU]
        for gv in gvals:
            Es = equations(W, bl, F1, ['U'], ['W', 'U', 'U'], gv)
            ns, rk = nullspace_coeffs(Es, rng)
            sols = [list((v / v[0]).T) for v in ns]
            print(f"n={n} target={iname:4s} gamma={gv}: [V, x(U0), z(A3 U0)] = {sols}", flush=True)

if __name__ == "__main__":
    for n in (0, 1, 2):
        run(n, [3, 5, bk.Rational(9, 2)])
