"""W6c: decompose the log(chi) part of the doubly twisted tree correlator B_tree into products of twisted
chiral superblocks, B1 = sum_{M,N} X_MN B_M(chi) B_N(chibar), X_MN = a_MN * delta_MN (delta = shift of each chiral weight).
(a) Bose selection rule at tree level: X_MN = 0 when pi_M != pi_N (e.g. L2 x L3);
(b) superconformal anomalous dimensions gamma_MN = Delta shift = 2 X_MN / a_MN for L2xL2, L2xL4, L3xL3, L4xL4, L3xL5, ...;
(c) bosonic (1,1)-channel average at (h,hbar) = (4,8) in DGTZ units: gamma_DGTZ = 4 * [log-chi coeff] / C0, compared with -48/(35N)."""
import sympy as sp, mpmath as mp
mp.mp.dps = 40
z, zb, Lz, Lzb, x = sp.symbols('z zb Lz Lzb x')
def dz(f):  return sp.diff(f, z) + sp.diff(f, Lz) / z
def dzb(f): return sp.diff(f, zb) + sp.diff(f, Lzb) / zb
U = z * zb; V = (1 - z) * (1 - zb)
def dU(f): return ((1 - z) * dz(f) - (1 - zb) * dzb(f)) / (zb - z)
def dV(f): return (z * dz(f) - zb * dzb(f)) / (zb - z)
Phi = ((Lz + Lzb) * (sp.log(1 - z) - sp.log(1 - zb)) + 2 * sp.polylog(2, z) - 2 * sp.polylog(2, zb)) / (z - zb)
D2211 = -dU(Phi); D2312 = 2 * D2211 + U * dU(D2211) + V * dV(D2211); D2422 = -dV(D2312)
Btree = -48 / sp.pi**4 * U**2 * V * D2422          # N = 1
B1 = sp.diff(Btree, Lz)
f1 = sp.lambdify((z, zb), B1, 'mpmath')
MM = 7
r1, r2, Nq = mp.mpf('0.05'), mp.mpf('0.083'), 28
vals = {(j, k): f1(r1 * mp.expjpi(2 * mp.mpf(j) / Nq), r2 * mp.expjpi(2 * mp.mpf(k) / Nq)) for j in range(Nq) for k in range(Nq)}
C = {}
for m in range(MM + 1):
    for n in range(MM + 1):
        s = sum(v * mp.expjpi(-2 * mp.mpf(m * j + n * k) / Nq) for (j, k), v in vals.items())
        C[(m, n)] = mp.re(s / (Nq * Nq) / (r1**m * r2**n))
# twisted chiral superblocks (zeta = chi): Y0 = 1, Y1 = 2/x - 1
def G(h, n=MM + 3):
    return sum(sp.rf(h, k)**2 / (sp.rf(2 * h, k) * sp.factorial(k)) * x**(h + k) for k in range(n))
Y1 = 2 / x - 1
def BL(h):
    h = sp.Integer(h)
    return sp.expand(G(h) - h / (2 * (h - 1)) * G(h + 1) * Y1 + h * (h + 1) * (h + 2) / (4 * (h - 1) * (2 * h + 1) * (2 * h + 3)) * G(h + 2))
BE1 = sp.expand(G(2) * Y1 - sp.Rational(1, 5) * G(3))
names = ['E1'] + [f'L{n}' for n in range(2, MM + 1)]
blocks = [BE1] + [BL(n) for n in range(2, MM + 1)]
lead = [1] + list(range(2, MM + 1))           # leading power of each twisted block
bm = [[sp.Rational(sp.expand(b).coeff(x, m)) for m in range(MM + 1)] for b in blocks]
# triangular solve: C[m][n] = sum_{M,N} X[M][N] bm[M][m] bm[N][n]
K = len(names)
Bmat = mp.matrix(MM + 1, K)
for M in range(K):
    for m in range(MM + 1):
        Bmat[m, M] = mp.mpf(bm[M][m].p) / bm[M][m].q
rows = list(range(1, MM + 1))                 # powers 1..MM match the K blocks (E1 at 1, L_n at n)
Bsq = mp.matrix([[Bmat[m, M] for M in range(K)] for m in rows])
Cm = mp.matrix([[C[(m, n)] for n in rows] for m in rows])
Binv = Bsq**-1
X = Binv * Cm * Binv.T
pi_ = {'E1': 1}; pi_.update({f'L{n}': (-1)**(n + 1) for n in range(2, MM + 1)})
cf = lambda n: (-1)**n * (n**2 - 1) * mp.gamma(n) * mp.gamma(n + 1) / (2 * mp.gamma(2 * n))
cM = {'E1': mp.mpf(1) / 2}; cM.update({f'L{n}': cf(n) for n in range(2, MM + 1)})
a = lambda P, Q: 16 / mp.pi**4 * cM[P] * cM[Q] * (1 + pi_[P] * pi_[Q])
res = []
def rec(name, ok): res.append((name, ok)); print(f"{name}: {'PASS' if ok else 'FAIL'}")
print("   X_MN * pi^4 (log-chi coefficients of twisted superblock products, N = 1):")
for i in range(K - 2):
    print("    ", names[i], [mp.nstr(X[i, j] * mp.pi**4, 10) for j in range(K - 2)])
odd = max(abs(X[i, j]) for i in range(K - 2) for j in range(K - 2) if pi_[names[i]] != pi_[names[j]])
e1 = max(abs(X[0, j]) for j in range(K - 2))
rec("W6c-a tree level: X_MN = 0 for pi_M != pi_N (Bose) and X_(E1,N) = 0 (protected)", odd < mp.mpf('1e-18') and e1 < mp.mpf('1e-18'))
print("   superconformal anomalous dimensions gamma_MN = 2 X_MN / a_MN (Delta shift, units 1/N):")
gam = {}
for i in range(1, K - 2):
    for j in range(i, K - 2):
        P, Q = names[i], names[j]
        if pi_[P] == pi_[Q]:
            gam[(P, Q)] = 2 * X[i, j] / a(P, Q)
            print(f"     {P} x {Q}: {mp.nstr(gam[(P, Q)], 12)}  ~ {sp.nsimplify(float(gam[(P, Q)]), rational=True, tolerance=1e-9)}")
rec("W6c-b gamma_(L2 x L2) = -12/5 (Delta shift, units 1/N), as in W6/W6b", abs(gam[('L2', 'L2')] + mp.mpf(12) / 5) < mp.mpf('1e-15'))
# (c) bosonic average at weights (2,4), R singlet x singlet: C0 = a22 * a2(2) + a24, log coeff = X22 * a2(2) + X24
a2_2 = mp.mpf(6) / 35
C0 = a('L2', 'L2') * a2_2 + a('L2', 'L4'); Lc = X[1, 1] * a2_2 + X[1, 3]
gD = 4 * Lc / C0
print("   bosonic (1,1) channel, (h,hbar) = (4,8):  C0 =", mp.nstr(C0 * mp.pi**4, 10), "/pi^4 N^2 (expect 4.8); gamma_DGTZ =", mp.nstr(gD, 12), "/N")
rec("W6c-c bosonic (4,8) singlet average reproduces DGTZ (4.36) gamma = -48/(35N) in the DGTZ normalisation of (4.33)", abs(gD + mp.mpf(48) / 35) < mp.mpf('1e-12'))
# (d) closed form for the diagonal superconformal anomalous dimensions, n = 2..7 (all exact in the truncation)
gn = lambda n: -mp.mpf((n - 1) * n * (n + 1) * (n + 2)) / (2 * (2 * n + 1))
devs = []
for n in range(2, MM + 1):
    i = names.index(f'L{n}')
    g = 2 * X[i, i] / a(f'L{n}', f'L{n}')
    devs.append(abs(g / gn(n) - 1)); print(f"     L{n} x L{n}: gamma = {mp.nstr(g, 14)}   closed form {mp.nstr(gn(n), 14)}")
offd = max(abs(X[i, j]) for i in range(1, K) for j in range(1, K) if i != j)
rec("W6c-d gamma_(Ln x Ln) = -(n-1)n(n+1)(n+2)/(2(2n+1)N) for n = 2..7; all L_m x L_n (m != n) unrenormalised", max(devs) < mp.mpf('1e-15') and offd < mp.mpf('1e-15'))
