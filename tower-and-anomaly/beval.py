"""
Arbitrary-precision (arb ball arithmetic, python-flint) evaluation of the explicit B_{a,b}(chi, chibar)
built in dbar_flint.py (stored in B_explicit.pkl). chibar = conj(chi) (Euclidean section).
"""
from pathlib import Path
import pickle
import flint
from flint import acb, arb, ctx

with open(Path(__file__).resolve().parent / 'B_explicit.pkl', 'rb') as fh:
    STORE = pickle.load(fh)

def _prep(store):
    # group terms by power of z for Horner-in-z evaluation
    out = {'E': store['E'], 'num': {}}
    for k, d in store['num'].items():
        rows = {}
        for (i, j), c in d.items():
            rows.setdefault(i, []).append((j, c))
        out['num'][k] = rows
    return out

PREP = {k: _prep(v) for k, v in STORE.items()}
MAXDEG = 0
for v in STORE.values():
    for d in v['num'].values():
        for (i, j) in d:
            MAXDEG = max(MAXDEG, i, j)

def basis_values(z, zb):
    lu = (z*zb).log()
    lv = ((1-z)*(1-zb)).log()
    P = 2*z.polylog(2) - 2*zb.polylog(2) + (z*zb).log()*((1-z).log() - (1-zb).log())
    return {'1': acb(1), 'lu': lu, 'lv': lv, 'P': P}

def eval_all(x, y, prec=600, keys=None):
    """returns dict (a,b) -> acb value of B_ab at chi = x + i y (x, y python floats or strings)"""
    old = ctx.prec
    ctx.prec = prec
    try:
        z = acb(arb(x), arb(y))
        zb = acb(arb(x), -arb(y))
        bv = basis_values(z, zb)
        zp = [acb(1)]
        zbp = [acb(1)]
        for _ in range(MAXDEG):
            zp.append(zp[-1]*z)
            zbp.append(zbp[-1]*zb)
        res = {}
        for key, P in PREP.items():
            if keys is not None and key not in keys:
                continue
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
            den = (z**E[0])*(zb**E[1])*((1-z)**E[2])*((1-zb)**E[3])*((z-zb)**E[4])
            res[key] = tot/den
        return res
    finally:
        ctx.prec = old

def eval_all_complex(z0, zb0, prec=600):
    """evaluate at independent complex z, zb (used for derivative checks)"""
    old = ctx.prec
    ctx.prec = prec
    try:
        z, zb = acb(z0), acb(zb0)
        bv = basis_values(z, zb)
        res = {}
        for key, P in PREP.items():
            tot = acb(0)
            for k, rows in P['num'].items():
                for i, lst in rows.items():
                    for j, c in lst:
                        tot += c*z**i*zb**j*bv[k]
            E = P['E']
            res[key] = tot/((z**E[0])*(zb**E[1])*((1-z)**E[2])*((1-zb)**E[3])*((z-zb)**E[4]))
        return res
    finally:
        ctx.prec = old
