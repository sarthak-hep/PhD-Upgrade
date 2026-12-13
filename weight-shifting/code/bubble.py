"""Bubble: X_A K^{AB} D_B composite at one point, i.e. remove (with the multiplication operator)
the box just added by D and contract the two W indices with the osp form.  Normalisation: D = shat k1^{-1} F + ...
Computed as  sum_b (-1)^{|b|} (s^st K D F)_b^b  (supertrace contraction of the removed/added box)."""
import bk
from grassmann import G, mmul, st, join, zeros, eye
from ws_local import WS
from tensors import T, contract_first
from fit_box import proj
import check_ws_general as cg

def bubble_scalar(n, m=1):
    W = WS(n, m=m); S = W.S; k = S.k
    F = W.rand_field(0)
    gam = bk.Rational(7, 3)
    U0 = W.sigma_slot(W.Dtensor(F), 1)
    G_ = contract_first(W.shat, W.kappaF(F), W.P2) + contract_first(W.s, U0.scale(1 / gam), W.P2)
    K = join(zeros(k, k), S.k1, eye(k), zeros(k, k))
    sTK = mmul(st(W.s, W.P2, S.p), K)          # (2|n) x (4|2n)
    H = contract_first(sTK, G_, S.p)          # slots (c, b)
    tr = G()
    for b in range(k):
        tr = tr + ((-1) ** S.p[b]) * H.get((b, b))
    ratio = None
    f = F.get(())
    return (tr - f * (2 * m - n)).expand().is_zero(), (tr - f * (2 * m + n)).expand().is_zero()

for n in (0, 1, 2):
    print(f"n={n}: scalar bubble = sdim U * F ? {bubble_scalar(n)[0]};  = dim U * F ? {bubble_scalar(n)[1]}")
