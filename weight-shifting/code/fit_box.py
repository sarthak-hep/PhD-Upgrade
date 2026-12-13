import random, time, sys
import sympy
import bk
from ws_local import WS, nullspace_coeffs
from tensors import T, contract_first
from check_ws import equations

def proj(Tn, slots, sign):
    """graded (anti)symmetriser on two slots (i<j): (1 + sign*P_ij)/2"""
    i, j = slots
    perm = list(range(len(Tn.pars))); perm[i], perm[j] = perm[j], perm[i]
    return (Tn + Tn.permute(perm).scale(sign)).scale(bk.Rational(1, 2))

def run(n, gvals, seed=5):
    W = WS(n, seed=seed); rng = random.Random(7)
    F1 = W.rand_field(1)
    res = {}
    for si, iname in ((+1, 'sym'), (-1, 'anti')):           # target: box b added in row (sym) or column (anti)
        def bV(F): return proj(contract_first(W.shat, W.kappaF(F), W.P2), (1, 2), si)
        def bU(F, sj):
            U0 = W.sigma_slot(W.Dtensor(F), 1)                  # slots (c, b, a)
            return proj(contract_first(W.s, proj(U0, (0, 2), sj), W.P2), (1, 2), si)
        bl = [bV, lambda F: bU(F, +1), lambda F: bU(F, -1)]
        for gv in gvals:
            Es = equations(W, bl, F1, ['U'], ['W', 'U', 'U'], gv)
            ns, rk = nullspace_coeffs(Es, rng)
            sols = [list((v / v[0]).T) if v[0] != 0 else list(v.T) for v in ns]
            res[(iname, gv)] = sols
            print(f"n={n} target={iname:4s} gamma={gv}: solutions [V, c_sym, c_anti] = {sols}", flush=True)
    return res

if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    run(n, [3, 5, bk.Rational(9, 2)])
