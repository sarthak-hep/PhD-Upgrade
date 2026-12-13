"""Check: (P1.P2) acting on the 1d four-point block with external (D1,D2,D3,D4) and exchange D equals
(D1+D2-D)(D1+D2+D-1) times the block with (D1+1/2, D2+1/2, D3, D4) and the same exchange D."""
import sympy as sp, mpmath as mp
a = sp.symbols('a1:5'); b = sp.symbols('b1:5')
def br(i, j): return a[i]*b[j] - b[i]*a[j]
epsU = {(0, 1): 1, (1, 0): -1}
def P1P2(f):
    v = [a, b]
    return sum(c * sp.diff(sp.diff(f, v[al][0]), v[be][1]) for (al, be), c in epsU.items())
def block(d1, d2, d3, d4, d):
    d12, d34 = d1 - d2, d3 - d4
    chi = br(0, 1)*br(2, 3)/(br(0, 2)*br(1, 3))
    pref = (br(1, 3)/br(0, 3))**d12 * (br(0, 3)/br(0, 2))**d34 / (br(0, 1)**(d1 + d2) * br(2, 3)**(d3 + d4))
    return pref * chi**d * sp.hyper([d - d12, d + d34], [2*d], chi)
h = sp.Rational(1, 2)
for (d1, d2, d3, d4, d) in [(sp.Rational(7, 5), sp.Rational(3, 4), sp.Rational(6, 5), sp.Rational(9, 10), sp.Rational(23, 10)),
                            (sp.Rational(1, 1), sp.Rational(1, 1), sp.Rational(1, 1), sp.Rational(1, 1), sp.Rational(7, 2))]:
    lhs = P1P2(block(d1, d2, d3, d4, d))
    rhs = (d1 + d2 - d)*(d1 + d2 + d - 1) * block(d1 + h, d2 + h, d3, d4, d)
    xs = [sp.Rational(9, 1), sp.Rational(6, 1), sp.Rational(5, 2), sp.Rational(1, 3)]   # x1>x2>x3>x4: chi in (0,1)
    sub = {a[i]: xs[i] for i in range(4)}; sub.update({b[i]: 1 for i in range(4)})
    L = sp.N(lhs.subs(sub), 30); Rr = sp.N(rhs.subs(sub), 30)
    print("Deltas", (d1,d2,d3,d4), "exchange", d, " lhs =", sp.N(L,20), " rhs =", sp.N(Rr,20), " rel.diff =", sp.N(abs(L-Rr)/abs(Rr), 3))
