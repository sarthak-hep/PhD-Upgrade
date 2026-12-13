"""
DKS (Drukker-Kong-Sakkas, arXiv:2203.17157, eq. 37) surface kernel applied to each B_{a,b}:
  I_X[B] = int_{|chi|<1} d^2chi  log|chi| / |chi|^2  X[B],   d^2chi = dx dy,   X in {P0, P2, S}
  h0 - h2 = P0 - P2.
Integration over the upper half of the unit disc (x2 by conjugation symmetry), split into
  A : |chi| < 1/2                    polar about 0, midpoint rule in theta (spectral), graded GL in rho
  B : |chi-1| < 1/2, |chi| < 1      polar about 1, graded GL in R, GL in phi on [arccos(-R/2), pi]
  D : 1/2 <= |chi| <= 1 minus B      rho = 1/2 + u^2/2, GL in u and theta on [theta_min, pi]
"""
from pathlib import Path
import sys, pickle, time
import numpy as np
import flint
from flint import acb, arb, ctx
import beval

with open(Path(__file__).resolve().parent / 'dks_store.pkl', 'rb') as fh:
    RAW = pickle.load(fh)
KEYS = [(0,0),(1,0),(0,1),(2,0),(1,1),(3,0),(0,2)]
COMP = ['P0', 'P2', 'S']
PREP = {(k, c): beval._prep(RAW[k][c]) for k in KEYS for c in COMP}
ORDER = [(k, c) for k in KEYS for c in COMP]

def eval_store(P, z, zb, bv, zp, zbp):
    tot = acb(0)
    for k, rows in P['num'].items():
        s = acb(0)
        for i, lst in rows.items():
            inner = acb(0)
            for j, c in lst:
                inner += c*zbp[j]
            s += zp[i]*inner
        tot += s*bv[k]
    E = P['E']
    return tot/((z**E[0])*(zb**E[1])*((1-z)**E[2])*((1-zb)**E[3])*((z-zb)**E[4]))

MAXDEG = max(max(max(i, j) for d in P['num'].values() for i, lst in d.items() for j, _ in lst) for P in PREP.values())

def integrand(x, y):
    dist = 2*abs(y)
    need = 23*max(0.0, -np.log2(dist)) + 200
    prec = int(need*1.15) + 64
    for attempt in range(4):
        ctx.prec = prec
        z = acb(arb(x), arb(y)); zb = acb(arb(x), -arb(y))
        bv = beval.basis_values(z, zb)
        zp = [acb(1)]; zbp = [acb(1)]
        for _ in range(MAXDEG):
            zp.append(zp[-1]*z); zbp.append(zbp[-1]*zb)
        U = z*zb
        w = U.log()/(2*U)          # log|chi| / |chi|^2
        out = [w*eval_store(PREP[o], z, zb, bv, zp, zbp) for o in ORDER]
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
    nk = len(ORDER); tot = np.zeros(nk); maxim = 0.0
    w, ww = gl(Nr, 0.0, 1.0)
    # A
    th = np.pi*(np.arange(1, Nth+1) - 0.5)/Nth; wth = np.pi/Nth
    for wi, wwi in zip(w, ww):
        rho = 0.5*wi**3; jac = 1.5*wi**2*wwi
        for t in th:
            g, im = integrand(rho*np.cos(t), rho*np.sin(t)); maxim = max(maxim, im)
            tot += jac*wth*rho*g
    # B
    for wi, wwi in zip(w, ww):
        R = 0.5*wi**3; jac = 1.5*wi**2*wwi
        pmin = np.arccos(-R/2)
        pp, wp = gl(Nth, pmin, np.pi)
        for p, wpi in zip(pp, wp):
            g, im = integrand(1 + R*np.cos(p), R*np.sin(p)); maxim = max(maxim, im)
            tot += jac*wpi*R*g
    # D
    for ui, wui in zip(w, ww):
        rho = 0.5 + 0.5*ui**2; jac = ui*wui
        cmin = min(1.0, (rho*rho + 0.75)/(2*rho)); tmin = np.arccos(cmin)
        tt, wt = gl(Nth, tmin, np.pi)
        for t, wti in zip(tt, wt):
            g, im = integrand(rho*np.cos(t), rho*np.sin(t)); maxim = max(maxim, im)
            tot += jac*wti*rho*g
    return 2*tot, maxim

if __name__ == '__main__':
    Nr, Nth = int(sys.argv[1]), int(sys.argv[2])
    t0 = time.time()
    tot, maxim = run(Nr, Nth)
    res = {o: tot[i] for i, o in enumerate(ORDER)}
    with open(Path(__file__).resolve().parent / f'dks_{Nr}_{Nth}.pkl', 'wb') as fh:
        pickle.dump(res, fh)
    print(f"Nr={Nr} Nth={Nth} time={time.time()-t0:.0f}s max|im|={maxim:.1e}")
    for k in KEYS:
        P0, P2, S = res[(k,'P0')], res[(k,'P2')], res[(k,'S')]
        print(f"B{k[0]}{k[1]}:  I[h0-h2]/pi = {(P0-P2)/np.pi: .12f}   I[P0]/pi={P0/np.pi: .10f}  I[P2]/pi={P2/np.pi: .10f}  I[h1]/pi={-S/2/np.pi: .10f}")
