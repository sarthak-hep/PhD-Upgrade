"""pi_1(h) + pi_2(h) annihilate sdet(X_12)^{-gamma} for generic h in osp(4|2) (n=1), with
pi(h)F = gamma str(a+bX) F - deltaX.dF, i.e. F'(X') = sdet(A+BX)^{+gamma} F(X)."""
import bk
from grassmann import G, odd, mmul, madd, strace, mexpand
from osp_local import OspSpace
from numzero import is_zero_num
exec(open('check_report_generators.py').read().split('def report_gens')[0])   # builds twopt, points
k = bk.Symbol('k')
S2 = OspSpace(1, seed=1)
# rename point-2 objects in S2 to t2,y2,u0,u1 by substitution-free approach: build a second space object by hand
class P2: pass
def pi_point(h, F, t, y, th, Xmat):
    a, b, c, d = h
    M = mexpand(madd(a, mmul(b, Xmat)))
    w = strace(M, [0, 0, 1]).expand()
    dX = mexpand([[x for x in r] for r in
         __import__('grassmann').msub(__import__('grassmann').msub(madd(c, mmul(d, Xmat)), mmul(Xmat, a)), mmul(mmul(Xmat, b), Xmat))])
    r = k * w * F
    r = r - dX[0][1] * F.diff(t) - dX[2][2] * F.diff(y)
    for al in range(2):
        r = r - dX[al][2] * F.dodd(th[al])
    return r.expand()
X1 = S1.X
X2 = S1.coord_matrix(t2, {(0, 0): y2}, [[th2[0]], [th2[1]]])
e = odd('e')
ok = True
for trial in range(3):
    h = S1.lie_element(eps=[e])
    tot = pi_point(h, twopt, t1, y1, th1, X1) + pi_point(h, twopt, t2, y2, th2, X2)
    ok &= is_zero_num(tot.expand(), extra={'k': [2, 3, 5]})
print("pi_1 + pi_2 annihilate sdet(X12)^{-gamma}:", ok)
