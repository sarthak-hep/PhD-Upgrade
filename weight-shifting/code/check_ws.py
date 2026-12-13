import random, sys, time
import sympy
import bk
from ws_local import WS, nullspace_coeffs
from tensors import T, contract_first

def equations(W, builders, F, slots_in, slots_out, gam, nh=2):
    """For each structure builder B (linear in F), E_B(h) = pi_out(h) B(F) - B(pi_in(h) F)."""
    Es = [None] * len(builders)
    for _ in range(nh):
        h = W.S.lie_element(eps=[W.eps])
        piF = W.pi(h, F, slots_in, gam)
        for i, Bf in enumerate(builders):
            GF = Bf(F)
            E = (W.pi(h, GF, slots_out, gam) - Bf(piF)).expand()
            # tag rows per h by keeping separate tensors: concatenate via key augmentation
            E2 = T(E.pars, {k + (('h', _),): v for k, v in E.c.items()})
            Es[i] = E2 if Es[i] is None else Es[i] + E2
    return Es

def run(n):
    W = WS(n)
    rng = random.Random(11)
    out = {}
    # ---- (M) on one-index field, symbolic gamma
    g = bk.Symbol('gamma')
    F1 = W.rand_field(1)
    h = W.S.lie_element(eps=[W.eps])
    lhs = W.pi(h, W.M_op(F1), ['W'], g)
    rhs = W.M_op(W.pi(h, F1, ['U'], g))
    out['M on box (symbolic gamma)'] = (lhs - rhs).expand().is_zero()
    # ---- (D) on scalar: ansatz with 4 structures, numeric gamma
    F0 = W.rand_field(0)
    def b1(F): return contract_first(W.s, W.sigma_slot(W.Dtensor(F), 1), W.P2)
    def b2(F): return contract_first(W.s, W.sigma_slot(W.Dtensor(F), 1).swap(0), W.P2)
    def b3(F): return contract_first(W.shat, W.kappaF(F), W.P2)
    def b4(F): return contract_first(W.shat, W.kappaF(F).swap(0), W.P2)
    for gv in (3, bk.Rational(7, 2)):
        Es = equations(W, [b1, b2, b3, b4], F0, [], ['W', 'U'], gv)
        ns, rk = nullspace_coeffs(Es, rng)
        out[f'D on scalar, gamma={gv}: nullspace'] = [list(v.T) for v in ns]
    return out

if __name__ == "__main__":
  for n in (1, 2):
      t0 = time.time()
      res = run(n)
      print(f"--- n={n} ({time.time()-t0:.1f}s)")
      for k, v in res.items():
          print(" ", k, ":", v)
