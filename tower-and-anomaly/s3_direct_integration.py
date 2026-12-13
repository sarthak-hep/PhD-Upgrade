"""
Step 3: direct numerical evaluation over the complex chi-plane of
   L[f] = int_C d^2chi (chi-chibar)^2/(chi^2 chibar^2 (1-chi)(1-chibar)) f(chi,chibar)   (d^2chi = dx dy)
for the explicit B_{a,b} (no Mellin input), and (item 4) of the ORIGINAL form
   W[f] = int_C d^2chi K(chi,chibar) h(chi,chibar)/U^2,  K = (chi-chibar) Dbar_1111 = P,
   h = 1/2 (chi^2 d_chi - chibar^2 d_chibar - chi chibar (chi-chibar) d_chi d_chibar) f
for f = B00; the massaged identity claims W[f] = L[f]/2.

Integration: integrand is even under chi <-> chibar, so int_C = 2 * (upper half plane).
UHP split into
  A: |chi|<1/2  (polar about 0),  B: |chi-1|<1/2 (polar about 1),  C: |chi|>2 (sigma = 1/|chi|),
  D: 1/2<=|chi|<=2 minus B (polar about 0; angular range [theta_min(rho), pi]).
Angular integrals in A, B, C (and D for rho>3/2) use the trapezoid rule (integrand is smooth, even and
2pi-periodic in the angle, vanishing on the real axis) -> spectral convergence. Radial integrals use
Gauss-Legendre after the grading rho = rho_max * w^3 (endpoint log singularities at 0,1,inf).
D for 1/2<rho<3/2: rho = 1 - cos(pi u)/2 and Gauss-Legendre in u and theta.
f evaluated in arb ball arithmetic with precision chosen from |chi - chibar| (explicit Dbar's have
(chi-chibar)^-19 denominators); ball radii are checked.
"""
import numpy as np
import sys, time, pickle
sys.path.insert(0, '/home/claude/scripts')
import flint
from flint import acb, arb, ctx
import beval
import dbar_flint as DF

# ---------- build h for B00 exactly (flint), store in beval format ----------
def build_h(a, b):
    F = DF.B_ab(a, b)
    Fz = DF._d(F, 0)
    Fzb = DF._d(F, 1)
    Fzzb = DF._d(Fz, 1)
    Z, ZB, ONE = DF.Z, DF.ZB, DF.ONE
    h = Fz.mulpoly(Z*Z) + Fzb.mulpoly(-(ZB*ZB)) + Fzzb.mulpoly(-(Z*ZB*(Z-ZB)))
    # factor 1/2 applied numerically
    return DF.to_store(h.reduce())

H00 = beval._prep(build_h(0, 0))

def eval_store(P, z, zb, bv):
    tot = acb(0)
    for k, rows in P['num'].items():
        s = acb(0)
        for i, lst in rows.items():
            inner = acb(0)
            for j, c in lst:
                inner += c*zb**j
            s += z**i*inner
        tot += s*bv[k]
    E = P['E']
    return tot/((z**E[0])*(zb**E[1])*((1-z)**E[2])*((1-zb)**E[3])*((z-zb)**E[4]))

KEYS = [(0,0),(1,0),(0,1),(2,0),(1,1),(3,0),(0,2)]

def integrand(x, y):
    """returns np.array: [G_L for each B in KEYS] + [G_W for B00], where G is the d^2chi integrand"""
    dist = 2*abs(y)
    need = 19*max(0.0, -np.log2(dist)) + 200
    prec = int(need*1.15) + 64
    for attempt in range(4):
        ctx.prec = prec
        z = acb(arb(x), arb(y)); zb = acb(arb(x), -arb(y))
        bv = beval.basis_values(z, zb)
        vals = beval.eval_all(x, y, prec=prec)
        hv = eval_store(H00, z, zb, bv)/2
        U = z*zb; V = (1-z)*(1-zb)
        wL = (z-zb)**2/(U*U*V)
        out = [wL*vals[k] for k in KEYS] + [bv['P']*hv/(U*U)]
        ok = all(float(o.real.rad()) < 1e-20*abs(float(o.real.mid())) + 1e-300 for o in out)
        if ok:
            ctx.prec = 53
            return np.array([float(o.real.mid()) for o in out]), max(abs(float(o.imag.mid())) for o in out)
        prec *= 2
    raise RuntimeError(f"precision failure at {x},{y}")

def gl(n, a, b):
    xg, wg = np.polynomial.legendre.leggauss(n)
    return 0.5*(b-a)*xg + 0.5*(b+a), 0.5*(b-a)*wg

def run(Nr, Nth):
    nk = len(KEYS) + 1
    tot = np.zeros(nk)
    maxim = 0.0
    parts = {}
    # trapezoid angles in (0, pi): theta_k = pi k / Nth, k=1..Nth-1, weight pi/Nth (endpoints vanish)
    th = np.pi*np.arange(1, Nth)/Nth; wth = np.pi/Nth
    w, ww = gl(Nr, 0.0, 1.0)
    # A: rho = 0.5 w^3, d rho = 1.5 w^2 dw ; integrand rho*G
    acc = np.zeros(nk)
    for wi, wwi in zip(w, ww):
        rho = 0.5*wi**3; jac = 1.5*wi**2*wwi
        for t in th:
            g, im = integrand(rho*np.cos(t), rho*np.sin(t)); maxim = max(maxim, im)
            acc += jac*wth*rho*g
    parts['A'] = acc.copy(); tot += acc
    # B: chi = 1 + R e^{i phi}, R = 0.5 w^3 ; integrand R*G
    acc = np.zeros(nk)
    for wi, wwi in zip(w, ww):
        R = 0.5*wi**3; jac = 1.5*wi**2*wwi
        for t in th:
            g, im = integrand(1 + R*np.cos(t), R*np.sin(t)); maxim = max(maxim, im)
            acc += jac*wth*R*g
    parts['B'] = acc.copy(); tot += acc
    # C: chi = e^{i th}/sig, sig = 0.5 w^3 ; integrand G/sig^3
    acc = np.zeros(nk)
    for wi, wwi in zip(w, ww):
        sg = 0.5*wi**3; jac = 1.5*wi**2*wwi
        for t in th:
            g, im = integrand(np.cos(t)/sg, np.sin(t)/sg); maxim = max(maxim, im)
            acc += jac*wth*g/sg**3
    parts['C'] = acc.copy(); tot += acc
    # D1: rho in [3/2, 2], full angular range, trapezoid in theta, GL in rho
    acc = np.zeros(nk)
    rr, wr = gl(Nr//2, 1.5, 2.0)
    for rho, wrho in zip(rr, wr):
        for t in th:
            g, im = integrand(rho*np.cos(t), rho*np.sin(t)); maxim = max(maxim, im)
            acc += wrho*wth*rho*g
    parts['D1'] = acc.copy(); tot += acc
    # D2: rho in [1/2, 3/2] with theta in [theta_min(rho), pi]; rho = 1 - cos(pi u)/2
    acc = np.zeros(nk)
    uu, wu = gl(Nr, 0.0, 1.0)
    for u, wui in zip(uu, wu):
        rho = 1 - np.cos(np.pi*u)/2; jac = 0.5*np.pi*np.sin(np.pi*u)*wui
        cmin = min(1.0, (rho*rho + 0.75)/(2*rho))
        tmin = np.arccos(cmin)
        tt, wt = gl(Nth//2 + 8, tmin, np.pi)
        for t, wti in zip(tt, wt):
            g, im = integrand(rho*np.cos(t), rho*np.sin(t)); maxim = max(maxim, im)
            acc += jac*wti*rho*g
    parts['D2'] = acc.copy(); tot += acc
    return 2*tot, parts, maxim

if __name__ == '__main__':
    results = {}
    for (Nr, Nth) in [(int(sys.argv[1]), int(sys.argv[2]))] if len(sys.argv) > 2 else [(24, 32), (36, 48)]:
        t0 = time.time()
        tot, parts, maxim = run(Nr, Nth)
        results[(Nr, Nth)] = tot
        print(f"\n=== Nr={Nr}, Nth={Nth}  ({time.time()-t0:.0f}s), max |imag part| of integrand = {maxim:.1e}")
        for i, k in enumerate(KEYS):
            print(f"  L[B{k[0]}{k[1]}]/pi = {tot[i]/np.pi: .13f}")
        print(f"  W[B00]/pi (original form, eq. 7 integral) = {tot[-1]/np.pi: .13f}   (claim: L[B00]/(2 pi) = {tot[0]/(2*np.pi): .13f})")
        sys.stdout.flush()
    with open(f'/home/claude/scripts/s3_results_{Nr}_{Nth}.pkl', 'wb') as fh:
        pickle.dump(results, fh)
