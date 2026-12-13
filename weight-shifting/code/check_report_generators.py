"""Check the report's differential generators (4.21) (n=1) against the two-point invariant
(12)^k = sdet(X_12)^{-k}, and compare with J_h = -pi(h) from the osp Lie algebra used here."""
import bk
from grassmann import G, odd, mat, zeros, mmul, madd, msub, strace, mexpand
from osp_local import OspSpace

k = bk.Symbol('k')
S1 = OspSpace(1, seed=1)
# second point
t2, y2 = bk.Symbol('t2'), bk.Symbol('y2')
th2 = [odd('u0'), odd('u1')]
t1, y1 = S1.t, S1.y[(0, 0)]
th1 = [S1.th[0][0], S1.th[1][0]]

def gpow(g, p, nmax=6):
    """(body + nil)^p as Grassmann element"""
    b = g.body()
    nil = g - G(b)
    acc = G(1); term = G(1); coef = 1
    for j in range(1, nmax + 1):
        term = (term * nil).expand()
        if not term.t: break
        coef = coef * (p - j + 1) / j
        acc = acc + (term * (coef / b ** j))
    return (acc * (b ** p)).expand()

# X12 = X1 - X2 ; sdet = det(A - B D^{-1} C)/D for (2|1)
dt = t1 - t2; dy = y1 - y2; dth = [G.lift(th1[i]) - G.lift(th2[i]) for i in range(2)]
A = [[G(), G(dt)], [G(-dt), G()]]
Bv = [dth[0], dth[1]]
Cv = [-dth[0], -dth[1]]
Dinv = 1 / dy
M = [[A[i][j] - Bv[i] * Cv[j] * Dinv for j in range(2)] for i in range(2)]
det = (M[0][0] * M[1][1] - M[0][1] * M[1][0]).expand()
sdet = (det * Dinv).expand()
twopt = gpow(sdet, -k)

def report_gens(t, y, th, which):
    """Report eq. (4.21), n=1; eps_{12}=+1, eps^{12}=-1 (report (3.8)); theta^2 = eps_{ab} th^a th^b."""
    e_lo = [[0, 1], [-1, 0]]; e_up = [[0, -1], [1, 0]]
    th2sq = G()
    for a in range(2):
        for b in range(2):
            if e_lo[a][b]: th2sq = th2sq + e_lo[a][b] * (G.lift(th[a]) * G.lift(th[b]))
    def op(F):
        d_t = F.diff(t); d_y = F.diff(y); d_th = [F.dodd(th[a]) for a in range(2)]
        if which == 'P': return d_t
        if which == 'D': return (-t * d_t - bk.Rational(1, 2) * sum((th[a] * d_th[a] for a in range(2)), G()) - k * F)
        if which == 'K': return (t * t * d_t + t * sum((th[a] * d_th[a] for a in range(2)), G()) + th2sq * d_y + 2 * k * t * F)
        if which == 'R+': return d_y
        if which == 'R0': return (sum((th[a] * d_th[a] for a in range(2)), G()) + 2 * y * d_y - k * F) * bk.Rational(-1, 2)
        if which == 'R-': return (2 * y * y * d_y - th2sq * d_t + 2 * y * sum((th[a] * d_th[a] for a in range(2)), G()) - 2 * k * y * F) * bk.Rational(-1, 2)
        if which.startswith('Q'):  a = int(which[1]); return d_th[a]
        if which.startswith('Qt'): pass
        raise ValueError
    def opf(F):
        d_t = F.diff(t); d_y = F.diff(y); d_th = [F.dodd(th[a]) for a in range(2)]
        a = int(which[-1])
        if which.startswith('Qt'):   # Qt_a = y d_th_a - eps_{ab} th^b d_t
            return y * d_th[a] - sum((e_lo[a][b] * (th[b] * d_t) for b in range(2)), G())
        if which.startswith('St'):   # St^a = -2 th^a d_y - t eps^{ab} d_th_b
            return -2 * (th[a] * d_y) - t * sum((e_up[a][b] * d_th[b] for b in range(2)), G())
        if which.startswith('S'):    # S^a = -th^a t d_t + 2 y th^a d_y + t y eps^{ab} d_th_b - th^b th^a d_th_b - 2k th^a
            r = -t * (th[a] * d_t) + 2 * y * (th[a] * d_y) + t * y * sum((e_up[a][b] * d_th[b] for b in range(2)), G())
            for b in range(2):
                r = r - (G.lift(th[b]) * G.lift(th[a])) * d_th[b]
            return r - 2 * k * (th[a] * F)
    return opf if which[:2] in ('Qt', 'St') or which.startswith('S') else op

res = {}
for w in ['P', 'D', 'K', 'R+', 'R0', 'R-', 'Q0', 'Q1', 'Qt0', 'Qt1', 'St0', 'St1', 'S0', 'S1']:
    g1 = report_gens(t1, y1, th1, w); g2 = report_gens(t2, y2, th2, w)
    tot = (g1(twopt) + g2(twopt)).expand()
    res[w] = tot.is_zero()
print("report (4.21) generators annihilate sdet(X12)^{-k}:", res)

if __name__ == "__main__":
    g1 = report_gens(t1, y1, th1, 'D'); g2 = report_gens(t2, y2, th2, 'D')
    tot = (g1(twopt) + g2(twopt)).expand()
    for mon, c in tot.t.items():
        print(mon, bk.expand(c))
    print("body of twopt:", twopt.body())
