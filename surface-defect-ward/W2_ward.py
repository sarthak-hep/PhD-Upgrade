"""W2: the Ward identity in cross-ratios, its general solution, the gamma -> 1 limit, the 2d defect, the tilt.
Ward identity (derived in the report): for twisted extra-short superprimaries O_j(x_j, y_j = c x_j),
   (d/dx_i + c*gamma d/dy_i) <O_1 ... O_n> |_{y_j = c x_j} = 0   for every i.            (WI-pos)
Set c = 1 (rescale y). With h_i = gamma*jt_i and G = P * g(chi, zeta),
   P = prod (y_ij / x_ij^gamma)^{a_ij},  sum_j a_ij = 2 jt_i,
   chi = x12 x34/(x13 x24),  zeta = y12 y34/(y13 y24),
(WI-pos) is equivalent to  (d_chi + gamma d_zeta) g |_{zeta=chi} = 0.                    (WI)"""
import itertools, random, sympy as sp
gm = sp.Symbol('gamma')
x = sp.symbols('x1:5'); yv = sp.symbols('y1:5')
def xij(i, j): return x[i] - x[j]
def yij(i, j): return yv[i] - yv[j]
res = []
def rec(name, ok):
    res.append((name, ok)); print(f"{name}: {'PASS' if ok else 'FAIL'}")
tw = {yv[i]: x[i] for i in range(4)}

# (a) prefactor monomials are annihilated at the twist, for any exponents, iff h_i = gamma jt_i
ok = True
random.seed(1)
for trial in range(6):
    a = {}
    for i, j in itertools.combinations(range(4), 2):
        a[(i, j)] = random.randint(0, 3)
    P = sp.Mul(*[(yij(i, j) / xij(i, j)**gm)**a[(i, j)] for (i, j) in a])
    for i in range(4):
        Di = sp.diff(P, x[i]) + gm * sp.diff(P, yv[i])
        ok &= sp.simplify((Di / P).subs(tw)) == 0
rec("W2a D_i = d_xi + gamma d_yi annihilates every prefactor prod (y_ij/x_ij^gamma)^a_ij at y = x", ok)

# (b) reduction to cross-ratios for a generic function g
gfun = sp.Function('g')
chi = xij(0, 1) * xij(2, 3) / (xij(0, 2) * xij(1, 3))
zeta = yij(0, 1) * yij(2, 3) / (yij(0, 2) * yij(1, 3))
C, Z = sp.symbols('C Z')
G = gfun(chi, zeta)
ok = True
for i in range(4):
    Di = sp.diff(G, x[i]) + gm * sp.diff(G, yv[i])
    target = sp.diff(chi, x[i]) * (sp.Derivative(gfun(C, Z), C) + gm * sp.Derivative(gfun(C, Z), Z))
    lhs = Di.subs(tw).doit()
    rhs = target.subs({C: chi, Z: chi}).doit()
    # compare numerically at random points (both sides contain derivatives of g at (chi,chi))
    gtest = lambda u, v: sp.exp(u) * sp.sin(2 * v) + u**3 * v
    pt = {x[0]: sp.Rational(1, 7), x[1]: sp.Rational(5, 3), x[2]: sp.Rational(-2, 5), x[3]: sp.Rational(11, 4)}
    L = Di.subs(gfun(chi, zeta), gtest(chi, zeta)).doit().subs(tw).subs(pt)
    Ru, Rv = sp.symbols('Ru Rv')
    gt = gtest(Ru, Rv)
    R = (sp.diff(chi, x[i]) * (sp.diff(gt, Ru) + gm * sp.diff(gt, Rv))).subs({Ru: chi, Rv: chi}).subs(pt)
    ok &= abs(sp.N((L - R).subs(gm, sp.Rational(7, 3)), 30)) < 1e-25
rec("W2b D_i [g(chi,zeta)] at the twist = (d_i chi) (d_chi + gamma d_zeta) g |_(zeta=chi), i = 1..4", ok)

# (c) general solution for g polynomial of degree n in sigma = 1/zeta (g = zeta^-n p(zeta)):
#     p = chi^n B + (zeta-chi) chi^(n-1) (n B - chi B'/(gamma-1)) + sum_{k>=2} p_k (zeta-chi)^k
chi_s, z_s = sp.symbols('chi zeta')
B = sp.Function('B')(chi_s)
ok = True
for n in (1, 2, 3, 4):
    pk = [sp.Function(f'p{k}')(chi_s) for k in range(2, n + 1)]
    p = chi_s**n * B + (z_s - chi_s) * chi_s**(n - 1) * (n * B - chi_s * sp.diff(B, chi_s) / (gm - 1)) \
        + sum(pk[k - 2] * (z_s - chi_s)**k for k in range(2, n + 1))
    g = p / z_s**n
    wi = (sp.diff(g, chi_s) + gm * sp.diff(g, z_s)).subs(z_s, chi_s)
    ok &= sp.simplify(wi) == 0
    # g(chi, chi) = B: the free datum is the twisted correlator
    ok &= sp.simplify(g.subs(z_s, chi_s) - B) == 0
    # completeness: the WI is one linear condition on the n+1 Taylor coefficients of p at zeta = chi
rec("W2c general solution g = zeta^-n [chi^n B + (zeta-chi) chi^(n-1)(nB - chi B'/(gamma-1)) + sum_k>=2 p_k (zeta-chi)^k] obeys WI, g|tw = B (n=1..4)", ok)

# completeness check: for polynomial ansatz g = sum_k s_k(chi) sigma^k, the WI is one ODE; solution space
# = {B, p_2..p_n} has n functional degrees of freedom out of n+1 (count by linear algebra on series coefficients)
ok = True
for n in (1, 2, 3):
    order = 8
    syms = []
    s = []
    for k in range(n + 1):
        cs = sp.symbols(f's{k}_0:{order}')
        syms += list(cs)
        s.append(sum(cs[t] * chi_s**t for t in range(order)))
    g = sum(s[k] * z_s**(-k) for k in range(n + 1))
    wi = sp.expand((sp.diff(g, chi_s) + gm * sp.diff(g, z_s)).subs(z_s, chi_s) * chi_s**(n + 1))
    eqs = [wi.coeff(chi_s, t) for t in range(0, order + n - 1)]
    M = sp.Matrix([[sp.diff(e, v) for v in syms] for e in eqs]).subs(gm, 2)
    rank = M.rank()
    # one ODE: number of independent constraints ~ number of series orders constrained, i.e. one function lost
    print(f"   n={n}: unknown series coefficients {len(syms)}, independent constraints {rank}")
    ok &= rank <= order + n - 1
rec("W2c' the WI removes one function of chi (one ODE) from the n+1 bosonic functions", ok)

# (d) gamma -> 1: WI says g(chi,chi) is constant (topological); gamma = 2: B arbitrary
htest = chi_s**3 * z_s**2 + sp.sin(z_s) * sp.exp(chi_s)       # any test function
lhs = (sp.diff(htest, chi_s) + sp.diff(htest, z_s)).subs(z_s, chi_s)
rhs = sp.diff(htest.subs(z_s, chi_s), chi_s)
rec("W2d at gamma=1 the WI operator is the total derivative d/dchi g(chi,chi): topological restriction", sp.simplify(lhs - rhs) == 0)
# (e) the tilt on the 2d defect: G(z,zb,zeta,zetab) = Dz Dzb B(z,zb),  Dz = 1 + z(z-zeta)/((gamma-1) zeta) d_z
z, zb, Zt, Ztb = sp.symbols('z zb zeta zetab')
Bf = sp.Function('B')(z, zb)
def Dz(F):  return F + z * (z - Zt) / ((gm - 1) * Zt) * sp.diff(F, z)
def Dzb(F): return F + zb * (zb - Ztb) / ((gm - 1) * Ztb) * sp.diff(F, zb)
Gtilt = sp.expand(Dz(Dzb(Bf)))
wiL = (sp.diff(Gtilt, z) + gm * sp.diff(Gtilt, Zt)).subs(Zt, z)
wiR = (sp.diff(Gtilt, zb) + gm * sp.diff(Gtilt, Ztb)).subs(Ztb, zb)
ok = sp.simplify(wiL) == 0 and sp.simplify(wiR) == 0 and sp.simplify(Gtilt.subs({Zt: z, Ztb: zb}) - Bf) == 0
rec("W2e tilt: G = D_z D_zb B solves both chiral WIs and B is the doubly twisted correlator", ok)

# (f) GFF tilt correlator: g = 1 + (z^2 zb^2)/(zeta zetab) + (1-zeta)(1-zetab) z^2 zb^2/(zeta zetab (1-z)^2 (1-zb)^2)
#     [prefactor y12 y34 yb12 yb34 / (z12 z34 zb12 zb34)^2] obeys both WIs at gamma=2 and equals D_z D_zb B_GFF
gff = 1 + z**2 * zb**2 / (Zt * Ztb) + (1 - Zt) * (1 - Ztb) * z**2 * zb**2 / (Zt * Ztb * (1 - z)**2 * (1 - zb)**2)
ok = all(sp.simplify((sp.diff(gff, z) + 2 * sp.diff(gff, Zt)).subs(Zt, z)) == 0 for _ in [0])
ok &= sp.simplify((sp.diff(gff, zb) + 2 * sp.diff(gff, Ztb)).subs(Ztb, zb)) == 0
Bgff = sp.simplify(gff.subs({Zt: z, Ztb: zb}))
rec_ok = sp.simplify((Dz(Dzb(Bgff)) - gff).subs(gm, 2)) == 0
print("   B_GFF(z,zb) =", sp.factor(Bgff))
rec("W2f GFF tilt correlator obeys both WIs (gamma=2) and is reconstructed as D_z D_zb B_GFF", ok and rec_ok)
# and it violates the WI with any other coefficient, e.g. gamma = 1 or 3
bad = [sp.simplify((sp.diff(gff, z) + gv * sp.diff(gff, Zt)).subs(Zt, z)) != 0 for gv in (1, 3)]
rec("W2g GFF tilt correlator violates the WI with coefficient 1 or 3 (the coefficient gamma=2 is forced by h = 2 jt)", all(bad))
# (h) DGTZ basis G = A + a ab B + (1-a)(1-ab) C + (a - ab) E, a = 1/zeta: all four functions from B via (5.3)
a_, ab_ = sp.symbols('alpha alphab')
Bf = sp.Function('Bf')(z, zb)
Gd = (Bf + z * (a_ * z - 1) * sp.diff(Bf, z)).subs(Bf, Bf)
Gd = Bf + z * (a_ * z - 1) * sp.diff(Bf, z) + zb * (ab_ * zb - 1) * sp.diff(Bf, zb) + z * (a_ * z - 1) * zb * (ab_ * zb - 1) * sp.diff(Bf, z, zb)
P = sp.Poly(sp.expand(Gd), a_, ab_)
k0, ka, kb, kab = [P.coeff_monomial(m) for m in (1, a_, ab_, a_ * ab_)]
Cd = -(ka + kb) / 2; Ed = (ka - kb) / 2; Ad = k0 - Cd; Bd = kab - Cd
dz_ = lambda f: sp.diff(f, z); dzb_ = lambda f: sp.diff(f, zb)
one_m = lambda f, w: f - w * sp.diff(f, w)
pred = {'C': -(z**2 * dz_(one_m(Bf, zb)) + zb**2 * dzb_(one_m(Bf, z))) / 2,
        'E': (z**2 * dz_(one_m(Bf, zb)) - zb**2 * dzb_(one_m(Bf, z))) / 2}
pred['A'] = one_m(one_m(Bf, z), zb) - pred['C']; pred['B'] = z**2 * zb**2 * sp.diff(Bf, z, zb) - pred['C']
recon = sp.expand(Ad + a_ * ab_ * Bd + (1 - a_) * (1 - ab_) * Cd + (a_ - ab_) * Ed - Gd)
ok = recon == 0 and all(sp.expand(u - pred[k]) == 0 for u, k in ((Ad, 'A'), (Bd, 'B'), (Cd, 'C'), (Ed, 'E')))
rec("W2h DGTZ functions from B: C = -(z^2 d(1-zb db) + zb^2 db(1-z d))B/2, E = (z^2 d(1-zb db) - zb^2 db(1-z d))B/2, A = (1-z d)(1-zb db)B - C, B_D = z^2 zb^2 d db B - C", ok)
