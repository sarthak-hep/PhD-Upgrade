import random, itertools, time
import sympy
import bk
from ws_local import WS, nullspace_coeffs
from tensors import T, contract_first
from check_ws import equations

def builders(W):
    bl, names = [], []
    for perm in itertools.permutations(range(3)):
        def bu(F, perm=perm): return contract_first(W.s, W.sigma_slot(W.Dtensor(F), 1).permute(perm), W.P2)
        def bv(F, perm=perm): return contract_first(W.shat, W.kappaF(F).permute(perm), W.P2)
        bl += [bu, bv]; names += [f"U{perm}", f"V{perm}"]
    return bl, names

def structure_relations(W, bl, F, rng):
    """linear relations sum x_k B_k(F) == 0 holding identically"""
    Gs = [Bf(F).expand() for Bf in bl]
    ns, rk = nullspace_coeffs(Gs, rng)
    return ns

def run(n, gvals):
    W = WS(n, seed=5)
    rng = random.Random(3)
    F1 = W.rand_field(1)
    bl, names = builders(W)
    rel = structure_relations(W, bl, F1, rng)
    print(f"n={n}: {len(bl)} structures, {len(rel)} identically-vanishing relations")
    for gv in gvals:
        Es = equations(W, bl, F1, ['U'], ['W', 'U', 'U'], gv)
        ns, rk = nullspace_coeffs(Es, rng)
        # quotient by identical relations
        Mrel = sympy.Matrix.hstack(*rel) if rel else sympy.zeros(len(bl), 0)
        Mns = sympy.Matrix.hstack(*ns)
        print(f"  gamma={gv}: dim nullspace={len(ns)}, genuine = {sympy.Matrix.hstack(Mrel, Mns).rank() - Mrel.rank()}")
        yield gv, ns, rel, names, W, bl, F1

if __name__ == "__main__":
    for n in (1,):
        for gv, ns, rel, names, W, bl, F1 in run(n, [3, 5]):
            pass
