"""
Step 4: numerical checks of the Mellin-space form of the anomaly functional.
 (a) Kernel identity: int d^2chi (chi-chibar)^2 U^{-1-s} V^{-1-r} = -2 pi Gamma(1-s)Gamma(1-r)Gamma(1-t)/(Gamma(1+s)Gamma(1+r)Gamma(1+t)),
     t = 1-s-r, tested at real (s, r) inside 0<s,r,t<1 by direct 2d quadrature (scipy, polar coords, double precision).
 (b) <M> := int ds dr/(2 pi i)^2 Gamma(s)Gamma(1-s)Gamma(r)Gamma(1-r)Gamma(t)Gamma(1-t) M(s,t,r)
     on Re s = Re r = 1/3 by trapezoid rule, vs the Barnes-lemma closed form (s1).
"""
import numpy as np
from scipy import integrate
from scipy.special import gamma, loggamma
import sympy as sp
import sys
sys.path.insert(0, '/home/claude/scripts')
from s1_mellin_and_functional import bracket, s, r, t

def kernel_numeric(sh, rh):
    # integrand in polar coords about 0: chi = rho e^{i th}; d^2chi = rho drho dth
    def g(th, rho):
        x, y = rho*np.cos(th), rho*np.sin(th)
        U = x*x + y*y; V = (1-x)**2 + y*y
        return rho*(-4*y*y)*U**(-1-sh)*V**(-1-rh)
    tot = 0.0; err = 0.0
    # split radial range at 1 (singular point chi=1 at rho=1, th=0), and angular range near 0
    for (a, b) in [(0, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, np.inf)]:
        for (c, d) in [(0, 0.3), (0.3, np.pi)]:
            val, e = integrate.dblquad(g, a, b, c, d, epsabs=1e-12, epsrel=1e-11)
            tot += val; err += e
    return 2*tot, 2*err   # lower half plane by symmetry

def kernel_closed(sh, rh):
    th = 1 - sh - rh
    return -2*np.pi*gamma(1-sh)*gamma(1-rh)*gamma(1-th)/(gamma(1+sh)*gamma(1+rh)*gamma(1+th))

def bracket_numeric(Mf, c=1/3, L=14.0, h=0.04):
    y = np.arange(-L, L+h/2, h)
    Y1, Y2 = np.meshgrid(y, y, indexing='ij')
    S = c + 1j*Y1; R = c + 1j*Y2; T = 1 - S - R
    lg = (loggamma(S) + loggamma(1-S) + loggamma(R) + loggamma(1-R) + loggamma(T) + loggamma(1-T))
    return (np.exp(lg)*Mf(S, T, R)).sum()*h*h/(2*np.pi)**2

if __name__ == '__main__':
    print("(a) kernel identity")
    for (sh, rh) in [(1/3, 1/3), (0.2, 0.5), (0.6, 0.15)]:
        num, err = kernel_numeric(sh, rh)
        cl = kernel_closed(sh, rh)
        print(f"  s={sh:.3f} r={rh:.3f}: numeric={num:.12f} (+-{err:.1e})  closed={cl:.12f}  rel.diff={abs(num/cl-1):.1e}")
    print("(b) <M> numeric (trapezoid) vs Barnes closed form")
    sig2 = s*r + r*t + t*s; sig3 = s*r*t
    for name, M in [('1', sp.Integer(1)), ('sigma2', sig2), ('sigma3', sig3), ('sigma2^2', sig2**2),
                    ('sigma2*sigma3', sig2*sig3), ('sigma2^3', sig2**3), ('sigma3^2', sig3**2),
                    ('s^2 r', s**2*r)]:
        Mf = sp.lambdify((s, t, r), M + 0*s, 'numpy')
        num = bracket_numeric(Mf)
        ex = bracket(M)
        print(f"  <{name}>: numeric={num.real:.14f} (imag {num.imag:.1e})  exact={ex} = {float(ex):.14f}  diff={abs(num.real-float(ex)):.1e}")
