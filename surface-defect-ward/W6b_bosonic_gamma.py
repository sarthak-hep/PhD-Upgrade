"""W6b: independent (bosonic-block) extraction of the Delta = 4 singlet anomalous dimension from the full
(untwisted) DGTZ tree correlator. R-singlet x R-singlet projection with Y0 = 1, Y1 = 2 alpha - 1 per chirality:
   G = A + alpha alphab B + (1-alpha)(1-alphab) C + (alpha - alphab) E  ->  S = A + (B + C)/4   (E drops out).
GFF: S_disc = (16N^2/pi^4)[1 + (U^2 + U^2/V^2)/4]  ->  a0(chi^2 chibar^2) = (16N^2/pi^4) * 1/2.
gamma = 2 c22 / a0, c22 = coefficient of log(chi) chi^2 chibar^2 in S_tree (only the lowest singlet block contributes)."""
import sympy as sp, mpmath as mp
mp.mp.dps = 50
z, zb, Lz, Lzb = sp.symbols('z zb Lz Lzb')
def dz(f):  return sp.diff(f, z) + sp.diff(f, Lz) / z
def dzb(f): return sp.diff(f, zb) + sp.diff(f, Lzb) / zb
U = z * zb; V = (1 - z) * (1 - zb)
def dU(f): return ((1 - z) * dz(f) - (1 - zb) * dzb(f)) / (zb - z)
def dV(f): return (z * dz(f) - zb * dzb(f)) / (zb - z)
Phi = ((Lz + Lzb) * (sp.log(1 - z) - sp.log(1 - zb)) + 2 * sp.polylog(2, z) - 2 * sp.polylog(2, zb)) / (z - zb)
D = {}
D['2211'] = -dU(Phi)
D['2222'] = -D['2211'] - U * dU(D['2211'])
D['3322'] = -dU(D['2222'])
D['3232'] = 2 * D['2222'] + U * dU(D['2222']) + V * dV(D['2222'])
D['3223'] = -(V * dV(D['2222']))
D['3333'] = -D['3322'] - U * dU(D['3322'])
pref = -96 / sp.pi**4
A = pref * U**2 * ((U - 1 - V) * D['3333'] - U * D['3322'] + D['2222'])
B = pref * U**2 * ((1 - U - V) * D['3333'] - D['3232'] + D['2222'])
C = pref * U**2 * ((V - 1 - U) * D['3333'] - D['3223'] + D['2222'])
Stree = A + (B + C) / 4
S1 = sp.diff(Stree, Lz)
f1 = sp.lambdify((z, zb), S1, 'mpmath')
r1, r2, Nq = mp.mpf('0.05'), mp.mpf('0.083'), 24
def coeff(f, m, n):
    s = 0
    for j in range(Nq):
        for k in range(Nq):
            s += f(r1 * mp.expjpi(2 * mp.mpf(j) / Nq), r2 * mp.expjpi(2 * mp.mpf(k) / Nq)) * mp.expjpi(-2 * mp.mpf(m * j + n * k) / Nq)
    return s / (Nq * Nq) / (r1**m * r2**n)
c22 = mp.re(coeff(f1, 2, 2)); c11 = coeff(f1, 1, 1); c12 = coeff(f1, 1, 2)
a0 = 16 / mp.pi**4 / 2
gam = 2 * c22 / a0
print("   singlet-channel log coefficients: c11 =", mp.nstr(c11, 5), " c12 =", mp.nstr(c12, 5), " c22 =", mp.nstr(c22 * mp.pi**4, 15), "/pi^4")
print("   gamma (bosonic route) =", mp.nstr(gam, 15), "/N")
ok = abs(gam + mp.mpf(12) / 5) < mp.mpf('1e-20')
print(f"W6b bosonic route reproduces gamma_(Delta=4 singlet) = -12/(5N) from the superblock route: {'PASS' if ok else 'FAIL'}")
