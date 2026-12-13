"""Quantum numbers of the components of O^gamma_box at X=0 (superprimary = lowest dilatation weight).
Levi action at the origin: rho_*(a) = gamma str(a) + a (index).  Report's generators are J = -pi:
D = J for a = diag(1/2,1/2|0..), R0 = J for a = diag(0,0|1/2,0..) (n=1), R-Cartans for n=2: a = diag(0,0|1,0),(0,0|0,1)."""
import bk
from grassmann import G, zeros
def comps(n, gam):
    k = 2 + n; p = [0, 0] + [1] * n
    out = []
    for idx in range(k):
        D = -(gam * (bk.Rational(1, 2) * 2) + (bk.Rational(1, 2) if p[idx] == 0 else 0))  # J = -pi on component at origin
        # R-Cartan weights: a = E_jj on odd j  -> str(a) = -1, index weight +1 if idx == that odd index
        Rw = [-(gam * (-1) + (1 if idx == 2 + j else 0)) for j in range(n)]
        out.append((idx, 'even' if p[idx] == 0 else 'odd', D, Rw))
    return out
for n in (1, 2):
    print(f"n={n}: scalar O^g:  D-eigen=-gamma, R-weights={[ 'gamma' ]*n}")
    for c in comps(n, bk.Symbol('g')):
        print("   box component", c)
