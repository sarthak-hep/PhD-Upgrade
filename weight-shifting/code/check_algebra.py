"""Step 1: osp(4|2n) Lie algebra on the report's superspace; homomorphism property of
pi(h) F = gamma str(a+bX) F - deltaX.dF on scalar superfields."""
import sys, time
import bk as sp
from grassmann import G, odd, mmul, msub, madd, strace, mexpand
from osp_local import OspSpace

def run(n, gam):
    S = OspSpace(n, seed=7)
    e1, e2 = odd('e1'), odd('e2')
    ok = True
    for trial in range(3):
        h1 = S.lie_element(eps=[e1]); h2 = S.lie_element(eps=[e2])
        assert S.check_osp(h1) and S.check_osp(h2), "osp condition fails"
        # commutator [h1,h2] blockwise via full matrices
        from grassmann import join, blocks
        H1, H2 = join(*h1), join(*h2)
        Hc = msub(mmul(H1, H2), mmul(H2, H1))
        hc = blocks(mexpand(Hc), S.k)
        assert S.check_osp(hc)
        def pi(h):
            a, b, c, d = h
            w = strace(madd(a, mmul(b, S.X)), S.p).expand()
            vf = S.vecfield(h)
            return lambda F: (gam * w * F - vf(F)).expand()
        F = S.random_superfield(parity=0, deg=2)
        lhs = (pi(h1)(pi(h2)(F)) - pi(h2)(pi(h1)(F))).expand()
        rhs = pi(hc)(F)
        ok &= (lhs - rhs).is_zero()
    return ok

for n in (1, 2):
    t0 = time.time()
    print(f"n={n}: homomorphism [pi(h1),pi(h2)] = pi([h1,h2]) :", run(n, sp.Symbol('gamma')), f"({time.time()-t0:.1f}s)")
