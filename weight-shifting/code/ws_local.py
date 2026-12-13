"""
Weight-shifting operators for osp(4|2n) on the report's analytic superspace (m=1).

Conventions (see osp_local.py):  frame s(X) = (1; X)  [(4|2n) x (2|n)],  complement shat = (0; 1),
fields F transform as F'(X') = sdet(h)^gamma h^{(x)p} F(X),  h = A + B X, with p UPPER U-indices
(these correspond to the LOWER indices of Hansen-Heslop-Puerta Ramisa).  W-valued fields transform
with g on the W index.  Lie action:  pi(h) T = gamma str(M) T + sum_slots M_slot T - deltaX.dT,
M = a + bX on U-slots and the full h on W-slots.
"""
import random
import sympy
import bk
from grassmann import G, odd, zeros, eye, mmul, madd, strace, mexpand, join
from osp_local import OspSpace
from tensors import T, contract_first

R = bk.Rational


class WS:
    def __init__(self, n, seed=3, m=1, tag=''):
        self.S = S = OspSpace(n, seed=seed, m=m, tag=tag)
        self.p = S.p
        self.P2 = S.p + S.p
        k = S.k
        self.s = [[G(1) if i == j else G() for j in range(k)] for i in range(k)] + [row[:] for row in S.X]
        self.shat = zeros(k, k) + eye(k)
        self.sig = [1 if S.p[i] == 0 else -1 for i in range(k)]      # k1^{-1} = diag(sig)
        self.eps = odd('eps' + tag)

    # ------------------------------------------------------------------ actions
    def pi(self, h, Tn, slots, gam):
        """slots: list of 'U' or 'W' for each slot of Tn."""
        S = self.S
        a, b, c, d = h
        M = mexpand(madd(a, mmul(b, S.X)))
        H = join(a, b, c, d)
        w = strace(M, S.p).expand()
        vf = S.vecfield(h)
        out = Tn.lmul(gam * w)
        for i, ty in enumerate(slots):
            out = out + Tn.act(M if ty == 'U' else H, i)
        out = out - Tn.map(vf)
        return out.expand()

    def rand_field(self, nslots, deg=1):
        S = self.S
        if nslots == 0:
            return T([], {(): S.random_superfield(0, deg)})
        pars = [S.p] * nslots
        tmp = T(pars)
        for key in tmp.keys():
            par = sum(S.p[i] for i in key) % 2
            tmp.c[tuple(key)] = S.random_superfield(par, deg)
        return tmp

    # --------------------------------------------------------------- operators
    def M_op(self, F):
        """multiplication: G^{A rest} = s^A_c F^{c rest}"""
        return contract_first(self.s, F, self.P2)

    def Dtensor(self, F, split=None):
        """(frakD F)^{c d rest} = (frakD F^{rest})_{cd}   [slots: c, d, rest...]"""
        S = self.S
        pars = [S.p, S.p] + F.pars
        out = T(pars)
        for key, v in F.c.items():
            Dm = S.Dmatrix(v) if split is None else S.Dmatrix(v, split)
            for c in range(S.k):
                for d in range(S.k):
                    if Dm[c][d].t:
                        out.c[(c, d) + tuple(key)] = Dm[c][d]
        return out

    def sigma_slot(self, Tn, slot):
        """multiply component by sig[index in slot] (i.e. contract with k1^{-1} = diag(sig))."""
        return T(Tn.pars, {k: self.sig[k[slot]] * v for k, v in Tn.c.items()})

    def kappaF(self, F):
        """(k1^{-1})^{c b} F^{rest}  with slots (c, b, rest...)"""
        S = self.S
        out = T([S.p, S.p] + F.pars)
        for key, v in F.c.items():
            for c in range(S.k):
                out.c[(c, c) + tuple(key)] = self.sig[c] * v
        return out


def nullspace_coeffs(E_list, rng, npts=3):
    """Given equation tensors E_k (linear in unknowns x_k: sum_k x_k E_k = 0), build numeric rows by
    evaluating all bosonic coordinates at random rationals; return sympy nullspace."""
    # gather all (component key, odd monomial) labels
    rows = {}
    syms = set()
    for E in E_list:
        for key, g in E.c.items():
            for mon, coef in g.t.items():
                syms |= set(bk.sympify(coef).free_symbols)
    syms = sorted(syms, key=str)
    pts = [{s: bk.Rational(rng.randint(-7, 7) or 1, rng.randint(1, 4)) for s in syms} for _ in range(npts)]
    cols = len(E_list)
    allrows = []
    labels = set()
    for E in E_list:
        for key, g in E.c.items():
            for mon in g.t:
                labels.add((key, mon))
    for pt in pts:
        for lab in labels:
            row = []
            for E in E_list:
                g = E.c.get(lab[0])
                coef = g.t.get(lab[1], 0) if g is not None else 0
                val = bk.sympify(coef).subs(pt) if coef != 0 else 0
                row.append(sympy.Rational(str(val)) if val != 0 else 0)
            if any(r != 0 for r in row):
                allrows.append(row)
    Mx = sympy.Matrix(allrows)
    return Mx.nullspace(), Mx.rank()
