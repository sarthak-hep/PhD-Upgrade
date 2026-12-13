"""
Step 2 checks:
 (a) Dbar_1111 Mellin-Barnes integral  ==  P/(z - zb)    (normalisation of the Dbar Mellin rep)
 (b) B_{a,b} explicit (built from Phi by raising operators)  ==  reduced-Mellin integral with
     Mhat_{a,b} from s1 (user's convention, eq. 10 of Witten_diagrams_1)
 (c) crossing symmetry of each explicit B_{a,b}:  f(1-chi) = (V/U) f(chi),  f(1/chi) = f(chi)/U
MB integrals by trapezoid rule on Re = const lines (exponentially convergent for analytic integrands).
"""
import numpy as np
from scipy.special import loggamma
import sympy as sp
import sys
sys.path.insert(0, '/home/claude/scripts')
from beval import eval_all
from s1_mellin_and_functional import Mhat_B, s, r, t

def mb_dbar1111(U, V, c=-1/3, L=14.0, h=0.04):
    y = np.arange(-L, L+h/2, h)
    Y1, Y2 = np.meshgrid(y, y, indexing='ij')
    S = c + 1j*Y1; T = c + 1j*Y2
    lg = 2*loggamma(-S) + 2*loggamma(-T) + 2*loggamma(1+S+T) + S*np.log(U) + T*np.log(V)
    return (np.exp(lg).sum()*h*h/(2*np.pi)**2)

def mb_reduced(U, V, Mfunc, c=1/3, L=14.0, h=0.04):
    y = np.arange(-L, L+h/2, h)
    Y1, Y2 = np.meshgrid(y, y, indexing='ij')
    S = c + 1j*Y1; R = c + 1j*Y2; T = 1 - S - R
    lg = (loggamma(S) + loggamma(S+1) + loggamma(T) + loggamma(T+1) + loggamma(R) + loggamma(R+1)
          + (1-S)*np.log(U) - R*np.log(V))
    return (np.exp(lg)*Mfunc(S, T, R)).sum()*h*h/(2*np.pi)**2

if __name__ == '__main__':
    pts = [(0.3, 0.4), (-0.7, 1.3), (1.8, 0.25)]
    print("(a) Dbar_1111: MB vs explicit Phi")
    from flint import acb, arb
    for (x, y) in pts:
        z = acb(x, y); zb = acb(x, -y)
        P = 2*z.polylog(2) - 2*zb.polylog(2) + (z*zb).log()*((1-z).log() - (1-zb).log())
        phi = (P/(z - zb)).real
        U = x*x + y*y; V = (1-x)**2 + y*y
        mb = mb_dbar1111(U, V)
        print(f"  chi={x}+{y}i  Phi={float(phi.mid()):.15f}  MB={mb.real:.15f}  (imag {mb.imag:.1e})  rel.diff={abs(mb.real/float(phi.mid())-1):.1e}")
    print("(b) B_ab explicit vs reduced-Mellin integral with Mhat_ab")
    for key in [(0,0),(1,0),(0,1),(2,0),(1,1),(3,0),(0,2)]:
        M = Mhat_B(*key)
        Mf = sp.lambdify((s, t, r), M, 'numpy')
        for (x, y) in pts[:2]:
            U = x*x + y*y; V = (1-x)**2 + y*y
            ex = eval_all(x, y, prec=400, keys=[key])[key]
            mb = mb_reduced(U, V, Mf)
            exr = float(ex.real.mid())
            print(f"  B{key[0]}{key[1]} chi={x}+{y}i explicit={exr:.14f} (im {float(ex.imag.mid()):.1e})  MB={mb.real:.14f}  rel.diff={abs(mb.real/exr-1):.1e}")
    print("(c) crossing symmetry of explicit B_ab (relative violations)")
    from flint import acb
    for (x, y) in [(0.3, 0.4), (-0.7, 1.3)]:
        z = complex(x, y)
        U = abs(z)**2; V = abs(1-z)**2
        f0 = eval_all(x, y, prec=400)
        w = 1 - z
        f1 = eval_all(w.real, w.imag, prec=400)
        w = 1/z
        f2 = eval_all(w.real, w.imag, prec=400)
        for key in f0:
            a0 = float(f0[key].real.mid()); a1 = float(f1[key].real.mid()); a2 = float(f2[key].real.mid())
            print(f"  B{key[0]}{key[1]} chi={x}+{y}i: f(1-chi)/[(V/U)f] - 1 = {a1/((V/U)*a0)-1:.1e};  f(1/chi)/[f/U] - 1 = {a2/(a0/U)-1:.1e}")
