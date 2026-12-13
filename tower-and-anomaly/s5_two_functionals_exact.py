"""
Exact (sympy, rational arithmetic) evaluation of the two linear functionals on the tower B_{a,b} and on the H's:
  anomaly functional  L[f]/pi = -2 <M>,      <(s)_p (r)_q (t)_n> = p! q! n! / ((N+1)(N+2)),  N = p+q+n
  chi chibar coeff    c[f]    = sum over s-free terms,  c[(s)_p (r)_q (t)_n] = delta_{p0} 2 (q+n)! (q+1)! (n+1)! / (q+n+3)!
                               (= lambda_{D2,D2}/9 by eqs. (1)-(2) of the Regge-growth report)
Both from Barnes' first lemma applied to the reduced Mellin representation, eq. (10) of the Witten-diagrams report.
M_{B_{a,b}} = sum_{i+j+k=a} a!/(i!j!k!) (s)_j (s+1)_{j+b} (r)_k (r+1)_{k+b} (t)_i (t+1)_{i+b}.
"""
import sympy as sp
from math import factorial as F
x = sp.Symbol('x')

def poch_coeffs(poly):
    """expand a univariate polynomial in x into the rising-factorial basis (x)_p; returns {p: coeff}"""
    poly = sp.Poly(sp.expand(poly), x); out = {}
    while not poly.is_zero:
        d = poly.degree(); lc = poly.LC()
        out[d] = out.get(d, 0) + lc
        poly = poly - sp.Poly(lc*sp.rf(x, d), x)
        poly = sp.Poly(sp.expand(poly.as_expr()), x)
    return out

def factor_terms(a, b):
    """list of (coef, Ps, Pr, Pt) with M = sum coef * Ps(s) Pr(r) Pt(t)"""
    terms = []
    for i in range(a+1):
        for j in range(a+1-i):
            k = a-i-j
            coef = sp.Rational(F(a), F(i)*F(j)*F(k))
            Pj = sp.rf(x, j)*sp.rf(x+1, j+b); Pk = sp.rf(x, k)*sp.rf(x+1, k+b); Pi = sp.rf(x, i)*sp.rf(x+1, i+b)
            terms.append((coef, poch_coeffs(Pj), poch_coeffs(Pk), poch_coeffs(Pi)))
    return terms

def L_over_pi(a, b):
    tot = 0
    for coef, cs, cr, ct in factor_terms(a, b):
        for p, u in cs.items():
            for q, v in cr.items():
                for n, w in ct.items():
                    N = p+q+n
                    tot += coef*u*v*w*sp.Rational(F(p)*F(q)*F(n), (N+1)*(N+2))
    return -2*tot

def c_coeff(a, b):
    tot = 0
    for coef, cs, cr, ct in factor_terms(a, b):
        u = cs.get(0, 0)
        if u == 0: continue
        for q, v in cr.items():
            for n, w in ct.items():
                tot += coef*u*v*w*sp.Rational(2*F(q+n)*F(q+1)*F(n+1), F(q+n+3))
    return tot

KEYS = [(0,0),(1,0),(0,1),(2,0),(1,1),(3,0),(0,2)]
Lv = {k: L_over_pi(*k) for k in KEYS}; cv = {k: c_coeff(*k) for k in KEYS}
for k in KEYS:
    print(f"B{k[0]}{k[1]}:  L/pi = {Lv[k]},   c = {cv[k]}")
H = {'H11': {(0,0):-6,(1,0):5}, 'H13': {(0,0):-18,(1,0):5,(0,1):5}, 'H15': {(0,0):132,(1,0):-230,(2,0):35},
     'H17': {(0,0):-162,(1,0):-15,(1,1):35}, 'H19(1)': {(0,0):1632,(1,0):-2160,(3,0):35}, 'H19(2)': {(0,0):-1788,(1,0):590,(0,2):35}}
for n, c in H.items():
    print(f"{n}:  L/pi = {sum(cc*Lv[k] for k,cc in c.items())},   c = {sum(cc*cv[k] for k,cc in c.items())}")
