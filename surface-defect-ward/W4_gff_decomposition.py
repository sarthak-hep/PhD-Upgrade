"""W4: (a) threshold: (h0-1) * Long(h0;0;0) -> -1/2 * E_1 as h0 -> 1 (long -> short + extra-short splitting);
(b) chiral GFF factors f2 = chi^2/zeta, f3 = (1-zeta) chi^2/(zeta (1-chi)^2) decompose into
    E_1 (h=2) and Long(h0;0;0) blocks with h0 = 2,3,4,...; coefficients found order by order, the
    over-determined system (two R-channels per level) must close;
(c) 2d GFF tilt correlator 1 + f2 f2bar + f3 f3bar: a_MN = c_M c_N + d_M d_N. Bose symmetry of the identical
    tilt pair under 1<->2 requires a_MN = 0 unless (-1)^(h_M - h_N) eps_M eps_N = +1, with eps = +1 for an R-triplet
    superprimary (E_1) and -1 for an R-singlet one (Long(h0;0;0)). Equivalent to d_M = pi_M c_M with pi_M = (-1)^h_M eps_M.
    (Positivity of a_MN is NOT a valid test: the relative normalisation of the chiral blocks is a convention.)"""
import sympy as sp
chi, zeta, h0 = sp.symbols('chi zeta h0')
N = 14
def G(h, n=N):
    return sum(sp.rf(h, k)**2 / (sp.rf(2 * h, k) * sp.factorial(k)) * chi**(h + k) for k in range(n))
Y0, Y1 = sp.Integer(1), 2 / zeta - 1
def long_block(h, n=N):
    a1 = -h / (2 * (h - 1)); a2 = h * (h + 1) * (h + 2) / (4 * (h - 1) * (2 * h + 1) * (2 * h + 3))
    return G(h, n) * Y0 + a1 * G(h + 1, n) * Y1 + a2 * G(h + 2, n) * Y0
def E1_block(n=N):
    return G(2, n) * Y1 - sp.Rational(1, 5) * G(3, n) * Y0
res = []
def rec(name, ok):
    res.append((name, ok)); print(f"{name}: {'PASS' if ok else 'FAIL'}")

# (a) threshold limit, compared as series
eps = sp.Symbol('eps')
lim = sp.limit(((h0 - 1) * (-h0 / (2 * (h0 - 1)))), h0, 1), sp.limit((h0 - 1) * h0 * (h0 + 1) * (h0 + 2) / (4 * (h0 - 1) * (2 * h0 + 1) * (2 * h0 + 3)), h0, 1)
rec("W4a (h0-1) Long(h0;0;0) -> (0, -1/2, 1/10) = -1/2 x E_1 block as h0 -> 1", lim == (-sp.Rational(1, 2), sp.Rational(1, 10)))

# (b) decomposition of f2 and f3
def decompose(f, hmax=11):
    """f = cE * E1 + sum_{n=2}^{hmax} cL[n] Long(n). Solve from the R-singlet and R-triplet channels."""
    unknowns = sp.symbols('cE') , sp.symbols(f'cL2:{hmax + 1}')
    cE = unknowns[0]; cL = list(unknowns[1])
    ans = cE * E1_block() + sum(cL[n - 2] * long_block(sp.Integer(n)) for n in range(2, hmax + 1))
    # (f - ans)*zeta is linear in zeta: impose it at two values of zeta (equivalent to both R-channels)
    eqs = []
    for zv in (1, 2):
        dk = sp.together(((f - ans) * zeta).subs(zeta, zv))
        ser = sp.series(dk, chi, 0, hmax + 1).removeO()
        for p in range(0, hmax + 1):
            eqs.append(sp.expand(ser.coeff(chi, p)))
    sol = sp.solve(eqs, [cE] + cL, dict=True)
    return sol, eqs, [cE] + cL
f2 = chi**2 / zeta
f3 = (1 - zeta) * chi**2 / (zeta * (1 - chi)**2)
s2, e2, v2 = decompose(f2)
s3, e3, v3 = decompose(f3)
print("   f2 coefficients:", s2)
print("   f3 coefficients:", s3)
rec("W4b chiral GFF factors f2, f3 decompose into E_1 + Long(n;0;0) blocks (over-determined system closes)", len(s2) == 1 and len(s3) == 1)
# (c) 2d coefficients
names = ['E1'] + [f'L{n}' for n in range(2, 12)]
c = [s2[0][v] for v in v2]; d = [s3[0][v] for v in v3]
# Bose-symmetry selection rule: d_M = pi_M c_M, pi(E1) = (-1)^2 (+1) = +1, pi(L_n) = (-1)^n (-1) = (-1)^(n+1)
pi = [1] + [(-1)**(n + 1) for n in range(2, 12)]
bad = [(names[i], c[i], d[i]) for i in range(len(names) - 2) if sp.simplify(d[i] - pi[i] * c[i]) != 0]
print("   2d coefficients a_MN (first entries):", [(names[i], names[j], sp.nsimplify(c[i] * c[j] + d[i] * d[j])) for i in range(3) for j in range(3)])
rec("W4c 2d GFF tilt correlator obeys the Bose selection rule a_MN = c_M c_N (1 + pi_M pi_N), pi_M = (-1)^h_M eps_M, up to h0 = 9", not bad)
if bad: print("   violations:", bad[:6])
# (d) closed form of the chiral GFF coefficients, fitted on n = 2..6 and checked on n = 2..11
cf = lambda n: (-1)**n * (n**2 - 1) * sp.gamma(n) * sp.gamma(n + 1) / (2 * sp.gamma(2 * n))
okd = all(sp.simplify(c[n - 1] - cf(n)) == 0 and sp.simplify(d[n - 1] + abs(cf(n))) == 0 for n in range(2, 12)) and c[0] == d[0] == sp.Rational(1, 2)
rec("W4d c_E = d_E = 1/2, c_Ln = (-1)^n (n^2-1) Gamma(n)Gamma(n+1)/(2 Gamma(2n)), d_Ln = -|c_Ln| (n = 2..11)", okd)
