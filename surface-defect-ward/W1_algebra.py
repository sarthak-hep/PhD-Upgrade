"""W1: algebraic ingredients of the Ward identity (conventions of arXiv:2612.11904).
Q'(c) = G^{m+}_{-1/2} + c G^{m-}_{+1/2}  (equivariant supercharge; c = -1 is DGTZ's Q^{2m} - S^{1m} up to normalisation)
 (a) commutators used: [Jt_-, G^{a+}_A] = G^{a-}_A, [L_{-1}, G_{1/2}] = -G_{-1/2}, [L_1, G_{-1/2}] = G_{1/2}
 (b) e^{y Jt_-} G^{a+} e^{-y Jt_-} = G^{a+} + y G^{a-}  (series terminates)
 (c) {Q'(c), G^{-m,-}_{-1/2}} = eps^{m,-m} (L_{-1} + c*gamma*Jt_-): exact twisted translation, R/conf ratio c*gamma
 (d) {Q'(c), Q'(c)} = 2c(gamma-1) T^{mm}: a transverse rotation (nilpotent only on perp singlets)
 (e) extra-short superprimary (h = gamma jt, j = 0): the rotated state (G^{m+}_{-1/2} + y G^{m-}_{-1/2}) e^{y Jt_-}|hw>
     has zero norm for all y exactly at h = gamma*jt (checked for jt = 1/2, 1, 3/2 via the level-1/2 Gram matrix)."""
import sympy as sp
import d21a as D
from helpers import spin_mats

gm, c, y, yb, h = sp.symbols('gamma c y ybar h')
D.set_gamma(gm)
res = []
def rec(name, ok):
    res.append((name, ok)); print(f"{name}: {'PASS' if ok else 'FAIL'}")

ok = all(D.br(D.el('Km'), D.G(A2, a, 1)) == D.G(A2, a, -1) for A2 in (1, -1) for a in (1, -1))
ok &= all(D.br(D.el('Lm1'), D.G(1, a, at)) == D.G(-1, a, at, -1) for a in (1, -1) for at in (1, -1))
ok &= all(D.br(D.el('L1'), D.G(-1, a, at)) == D.G(1, a, at) for a in (1, -1) for at in (1, -1))
rec("W1a commutators [Jt-,G^{a+}]=G^{a-}, [L-1,G_1/2]=-G_-1/2, [L1,G_-1/2]=G_1/2", ok)

ok = True
for A2 in (1, -1):
    for a in (1, -1):
        Gp = D.G(A2, a, 1)
        ad1 = D.br(D.el('Km', y), Gp)
        ad2 = D.br(D.el('Km', y), ad1)
        ok &= (D.add(Gp, ad1) == D.add(D.G(A2, a, 1), D.G(A2, a, -1, y))) and ad2 == {}
rec("W1b e^{y Jt-} G^{a+} e^{-y Jt-} = G^{a+} + y G^{a-}", ok)

ok = True
for m in (1, -1):
    Qp = D.add(D.G(-1, m, 1), D.G(1, m, -1, c))
    X = D.G(-1, -m, -1)
    lhs = D.br(Qp, X)
    rhs = D.scal(D.eps(m, -m), {'Lm1': 1, 'Km': c * gm})
    ok &= D.add(lhs, D.scal(-1, rhs)) == {}
    sq = D.br(Qp, Qp)
    Tmm = D.T(m, m, 'J')
    ok2 = D.add(sq, D.scal(-2 * c * (gm - 1), Tmm)) == {}
    print(f"   m={m:+d}: {{Q',X}} = {lhs};  {{Q',Q'}} = {sq}")
rec("W1c {Q'(c), G^{-m,-}_{-1/2}} = eps^{m,-m}(L_{-1} + c gamma Jt_-)", ok)
rec("W1d {Q'(c), Q'(c)} = 2c(gamma-1) T^{mm} (transverse rotation)", ok2)

# (e) zero-norm of the rotated annihilator on extra-short superprimaries
def level_half_state_norm(jt, gv, m=1):
    """|v> = (G^{m+}_{-1/2} + y G^{m-}_{-1/2}) e^{y Jt_-} |h; j=0, mt=jt>.  Return <v|v> as polynomial in y, ybar, h."""
    D.set_gamma(gv)
    SK, mk = spin_mats(jt)
    nK = len(mk)
    # vector e^{y Jt_-}|hw> in the spin-jt basis (index 0 = highest weight)
    hw = sp.zeros(nK, 1); hw[0] = 1
    Km = SK['m']
    expv = sp.zeros(nK, 1); term = hw
    for k in range(nK):
        expv += term / sp.factorial(k)
        term = y * Km * term
    expvb = expv.subs(y, yb)   # complex conjugate coefficients (y -> ybar)
    # Gram: <h; mt'| (G^{b bt}_{-1/2})^dag G^{a at}_{-1/2} |h; mt> = <mt'| op |mt>, op = b*bt {G^{-b,-bt}_{1/2}, G^{a at}_{-1/2}}
    def op(b, bt, a, at):
        e = D.scal(b * bt, D.br(D.G(1, -b, -bt), D.G(-1, a, at)))
        M = sp.zeros(nK)
        for k, v in e.items():
            if k == 'L0': M += v * h * sp.eye(nK)
            elif k == 'J3': M += v * 0 * sp.eye(nK)          # j = 0: J acts trivially on the primary
            elif k in ('Jp', 'Jm'): pass
            elif k == 'K3': M += v * SK['3']
            elif k == 'Kp': M += v * SK['p']
            elif k == 'Km': M += v * SK['m']
            else: raise ValueError(k)
        return M
    # J acts on the G index only; on the j=0 primary J_i = 0, but {G,G} contains J which acts trivially on |primary>
    coeffs = {1: 1, -1: y}          # G^{m+} + y G^{m-}
    coeffsb = {1: 1, -1: yb}
    norm = 0
    for bt in (1, -1):
        for at in (1, -1):
            norm += coeffsb[bt] * coeffs[at] * (expvb.T * op(m, bt, m, at) * expv)[0]
    return sp.factor(sp.expand(norm))
ok = True
for jt in (sp.Rational(1, 2), 1, sp.Rational(3, 2)):
    nrm = level_half_state_norm(jt, 2)
    at_bps = sp.simplify(nrm.subs(h, 2 * jt))
    print(f"   jt={jt}: <v|v> = {nrm};  at h=2jt: {at_bps}")
    ok &= at_bps == 0 and sp.simplify(nrm.subs(h, 2 * jt + 1)) != 0
rec("W1e rotated annihilator kills the extra-short superprimary iff h = gamma*jt (gamma=2; jt=1/2,1,3/2)", ok)
