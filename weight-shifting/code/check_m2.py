import sys, time, random
import bk
from ws_local import WS
from tensors import T, contract_first
from fit_box import proj
import check_ws_general as cg

def scalar_D(W, F, gam):
    U0 = W.sigma_slot(W.Dtensor(F), 1)
    return (contract_first(W.shat, W.kappaF(F), W.P2) + contract_first(W.s, U0.scale(1 / bk.sympify(gam)), W.P2)).expand()

def box_D(W, F, gam, target):
    U0 = W.sigma_slot(W.Dtensor(F), 1)                     # (c,b,a); Omega eigen on mixed [2,1] -> 1, [1,1,1] -> -2
    U = cg.apply_poly_inverse(U0, 1, gam, [1, -2] if W.S.k >= 3 else [1])
    G = contract_first(W.shat, W.kappaF(F), W.P2) + contract_first(W.s, U, W.P2)
    return proj(G, (1, 2), +1 if target == 'sym' else -1).expand()

def covariant(W, op, F, sin, sout, gam):
    ok = True
    for _ in range(2):
        h = W.S.lie_element(eps=[W.eps])
        ok &= (W.pi(h, op(F), sout, gam) - op(W.pi(h, F, sin, gam))).expand().is_zero()
    return ok

m, n = int(sys.argv[1]), int(sys.argv[2])
W = WS(n, seed=4, m=m)
gam = bk.Rational(5, 3)
t0 = time.time()
F0 = W.rand_field(0, deg=1)
print(f"m={m} n={n}: scalar D covariant:", covariant(W, lambda F: scalar_D(W, F, gam), F0, [], ['W', 'U'], gam), f"{time.time()-t0:.0f}s", flush=True)
F1 = W.rand_field(1, deg=1)
for tg in ('sym', 'anti'):
    t0 = time.time()
    print(f"m={m} n={n}: box D -> {tg} covariant:", covariant(W, lambda F: box_D(W, F, gam, tg), F1, ['U'], ['W', 'U', 'U'], gam), f"{time.time()-t0:.0f}s", flush=True)
