"""(i) bubble on a one-index field; (ii) invariant pair D1.D2 = (D1 O)^st K (D2 O) acting on the
two-point function g12^gamma = sdet(X12)^{-gamma}, compared with the structure (X12^{-1} k1) g12^gamma."""
import bk
from grassmann import G, odd, mmul, madd, msub, st, join, zeros, eye, mexpand, strace
from ws_local import WS
from tensors import T, contract_first
from fit_box import proj
import check_ws_general as cg
from numzero import is_zero_num

def bubble_box(n):
    W = WS(n, seed=2); S = W.S; k = S.k
    F = W.rand_field(1); gam = bk.Rational(7, 3)
    out = {}
    for sgn, name in ((+1, 'sym'), (-1, 'anti')):
        U0 = W.sigma_slot(W.Dtensor(F), 1)
        U = cg.apply_poly_inverse(U0, 1, gam, [1, -2])
        Gt = proj(contract_first(W.shat, W.kappaF(F), W.P2) + contract_first(W.s, U, W.P2), (1, 2), sgn)  # slots (A,b,a)
        K = join(zeros(k, k), S.k1, eye(k), zeros(k, k))
        sTK = mmul(st(W.s, W.P2, S.p), K)
        H = contract_first(sTK, Gt, S.p)          # slots (c, b, a): c from s^st K
        # remove box b with X (contract c with b, supertrace)
        res = T([S.p], {})
        for a in range(k):
            acc = G()
            for b in range(k):
                acc = acc + ((-1) ** S.p[b]) * H.get((b, b, a))
            res.c[(a,)] = acc
        sd = 2 - n
        out[name] = [r for r in (sd + 1, sd - 1, bk.Rational(sd + 1, 2), bk.Rational(sd - 1, 2))
                     if (res - F.scale(r)).expand().is_zero()]
    return out

for n in (1, 2):
    print(f"n={n}: one-index bubble coefficient (candidates matched):", bubble_box(n))
