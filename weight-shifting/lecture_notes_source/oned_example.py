"""1d SL(2,R) weight-shifting operators in spinor embedding space (lecture-notes worked example).
Conventions: chi_i = (a_i, b_i), <ij> = eps_{ab} chi_i^a chi_j^b with eps_{12} = +1, so for chi = (x, 1): <ij> = x_i - x_j.
Fields: O(lam chi) = lam^{-2 Delta} O(chi).  Operators (spinor W):  X^a = chi^a  (Delta -> Delta - 1/2),
P_a = d/dchi^a (Delta -> Delta + 1/2).  Pairs: (chi1.chi2) = <12>,  (P1.P2) = eps^{ab} d_{1a} d_{2b}, eps^{12} = +1 chosen so that
(P1.P2) is the dual pairing (eps^{ab} eps_{ab} = 2)."""
import sympy as sp
a = sp.symbols('a1:5'); b = sp.symbols('b1:5')
D, D1, D2, D3, D4, Dx = sp.symbols('Delta Delta1 Delta2 Delta3 Delta4 Delta_x')
def br(i, j): return a[i]*b[j] - b[i]*a[j]
epsU = {(0, 1): 1, (1, 0): -1}
def P1P2(f, i=0, j=1):
    v = [a, b]
    return sum(c * sp.diff(sp.diff(f, v[al][i]), v[be][j]) for (al, be), c in epsU.items())
def chiP(f, i=0):          # bubble: chi^a d_a = Euler operator
    return a[i]*sp.diff(f, a[i]) + b[i]*sp.diff(f, b[i])
out = {}
# two-point
f2 = br(0, 1)**(-2*D)
c2 = sp.simplify(P1P2(f2) / br(0, 1)**(-2*D - 1))
# three-point
def three(d1, d2, d3):
    return br(0, 1)**(-(d1 + d2 - d3)) * br(0, 2)**(-(d1 + d3 - d2)) * br(1, 2)**(-(d2 + d3 - d1))
f3 = three(D1, D2, D3)
c3 = sp.simplify(sp.powsimp(P1P2(f3) / three(D1 + sp.Rational(1, 2), D2 + sp.Rational(1, 2), D3), force=True))
# bubble
out['bubble chi.d on O_Delta'] = sp.simplify(chiP(f2) / f2)
for k, v in out.items(): print(k, '=', v)

import random
def ratio_at(expr_num, expr_den, pts=2, seed=1):
    rng = random.Random(seed); vals = []
    for _ in range(pts):
        sub = {s: sp.Rational(rng.randint(1, 9), rng.randint(1, 5)) for s in list(a) + list(b)}
        # keep <12>, <13>, <23> positive-ish: rational powers of positives
        r = sp.nsimplify(sp.simplify(sp.powsimp((expr_num / expr_den).subs(sub), force=True)))
        vals.append(sp.factor(sp.expand(r)))
    return vals
# exact evaluation at points with all brackets positive (avoids branch factors (-1)^{2 Delta})
def at_pos(expr, xs):
    sub = {}
    for i, xv in enumerate(xs): sub[a[i]] = xv; sub[b[i]] = 1
    return sp.factor(sp.simplify(sp.powsimp(expr.subs(sub), force=True)))
print('two-point c2 =', [at_pos(P1P2(f2) / br(0, 1)**(-2*D - 1), xs) for xs in [(3, 1), (7, 2)]])
print('three-point c3 =', [at_pos(P1P2(f3) / three(D1 + sp.Rational(1, 2), D2 + sp.Rational(1, 2), D3), xs) for xs in [(5, 2, 1), (9, 4, 3)]])

# Exercise 2.1: (X1.P2) = chi_1^alpha d/dchi_2^alpha annihilates the two-point function
XP = a[0]*sp.diff(f2, a[1]) + b[0]*sp.diff(f2, b[1])
print('Exercise 2.1: (X1.P2)<12>^{-2D} =', sp.simplify(XP))

# Local form of the derivative operator: O(chi) = (chi^2)^(-2D) f(chi^1/chi^2), evaluated at chi = (x, 1)
x, D_ = sp.symbols('x Delta')
c1, c2 = sp.symbols('c1 c2', positive=True)
fF = sp.Function('f')
Ochi = c2**(-2*D_)*fF(c1/c2)
dO = [sp.diff(Ochi, c1).subs({c1: x, c2: 1}).doit(), sp.diff(Ochi, c2).subs({c1: x, c2: 1}).doit()]
shat = [0, 1]; sframe = [1, -x]          # s_alpha = eps_{alpha beta} chi^beta with chi = (x,1)
pred = [-2*D_*(shat[i]*fF(x) - sp.Rational(1, 1)/(2*D_)*sframe[i]*sp.diff(fF(x), x)) for i in range(2)]
print('local form d_alpha O = -2D [shat f - (1/2D) s f\']:', [sp.simplify(dO[i] - pred[i]) for i in range(2)])
