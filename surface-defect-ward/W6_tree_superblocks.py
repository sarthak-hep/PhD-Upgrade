"""W6: superblock content of the M2 tree-level tilt correlator via its doubly twisted part
   B_tree = -(48 N/pi^4) U^2 V Dbar_2422   (W5d).
Twisted chiral superblocks: B_M(chi) = G_M(chi, zeta=chi):  B_E1 = 2 chi + ...,  B_L(h0) = -chi^h0/(h0-1) + ...
(a) every operator E1 x X (or X x E1) has h (or hbar) fixed by shortening, hence spin and Delta fixed:
    the log U coefficient B1 = dB_tree/dlog(chi) must have no chi^1 and no chibar^1 terms;
(b) the chi^2 chibar^2 log coefficient comes only from L(2) x L(2): with a0 = (16N^2/pi^4)*(1/2) (W4),
    gamma_{L2 L2} = 2*c22/a0, where c22 = coefficient of log(chi) chi^2 chibar^2 in B_tree."""
import sympy as sp, mpmath as mp
mp.mp.dps = 50
z, zb, Lz, Lzb = sp.symbols('z zb Lz Lzb')
def dz(f):  return sp.diff(f, z) + sp.diff(f, Lz) / z
def dzb(f): return sp.diff(f, zb) + sp.diff(f, Lzb) / zb
U = z * zb; V = (1 - z) * (1 - zb)
def dU(f): return ((1 - z) * dz(f) - (1 - zb) * dzb(f)) / (zb - z)
def dV(f): return (z * dz(f) - zb * dzb(f)) / (zb - z)
Phi = ((Lz + Lzb) * (sp.log(1 - z) - sp.log(1 - zb)) + 2 * sp.polylog(2, z) - 2 * sp.polylog(2, zb)) / (z - zb)
D2211 = -dU(Phi)
D2312 = 2 * D2211 + U * dU(D2211) + V * dV(D2211)
D2422 = -dV(D2312)
Btree = -48 / sp.pi**4 * U**2 * V * D2422          # N = 1
B1 = sp.diff(Btree, Lz)                              # coefficient of log z
B1b = sp.diff(Btree, Lzb)
assert sp.diff(B1, Lz) == 0 and sp.diff(B1, Lzb) == 0   # single log only
f1 = sp.lambdify((z, zb), B1, 'mpmath'); f1b = sp.lambdify((z, zb), B1b, 'mpmath')
# 2D Cauchy coefficients on |z| = r1, |zb| = r2 (r1 != r2 avoids the removable z = zb points)
r1, r2, Nq = mp.mpf('0.05'), mp.mpf('0.083'), 24
def coeffs(f, mmax=4):
    vals = {}
    for j in range(Nq):
        for k in range(Nq):
            vals[(j, k)] = f(r1 * mp.expjpi(2 * mp.mpf(j) / Nq), r2 * mp.expjpi(2 * mp.mpf(k) / Nq))
    C = {}
    for m in range(0, mmax + 1):
        for n in range(0, mmax + 1):
            s = 0
            for (j, k), v in vals.items():
                s += v * mp.expjpi(-2 * mp.mpf(m * j + n * k) / Nq)
            C[(m, n)] = s / (Nq * Nq) / (r1**m * r2**n)
    return C
C = coeffs(f1); Cb = coeffs(f1b)
print("   Taylor coefficients of the log(chi) part B1 (N=1, units 1/pi^4 removed):")
for m in range(0, 5):
    print("    ", [mp.nstr(mp.re(C[(m, n)] * mp.pi**4), 8) for n in range(0, 5)])
lowc = max(abs(C[(m, n)]) for m in range(0, 5) for n in range(0, 5) if m <= 1 or n <= 1)
sym = max(abs(C[(m, n)] - Cb[(m, n)]) for m in range(5) for n in range(5))
print("   max |coefficient| with m<=1 or n<=1:", mp.nstr(lowc, 5), "; log z vs log zb coefficient symmetry:", mp.nstr(sym, 5))
ok_a = lowc < mp.mpf('1e-25')
print(f"W6a no log terms at chi^0,1 or chibar^0,1: E1 x X operators are unrenormalised at tree level: {'PASS' if ok_a else 'FAIL'}")
c22 = mp.re(C[(2, 2)])                     # times N, with B_tree in units where G_disc = (16N^2/pi^4)(...)
a0 = 16 / mp.pi**4 * mp.mpf(1) / 2         # times N^2
gam = 2 * c22 / a0                         # times 1/N
print("   c22 =", mp.nstr(c22 * mp.pi**4, 15), "/pi^4 * N;  gamma_{L2 x L2} =", mp.nstr(gam, 15), "/ N  (=", sp.nsimplify(float(gam), rational=True, tolerance=1e-12), "/N)")
