"""D(2,1;alpha) superalgebra in the conventions of arXiv:2612.11904, Sec. 2.1.

Elements are dicts {label: sympy coefficient}. Labels:
  even: 'Lm1','L0','L1','Jp','Jm','J3','Kp','Km','K3'   (K = J tilde)
  odd : ('G', A2, a, at) with A2 = 2A in {+1,-1}, a, at in {+1,-1}
The parameter gamma is a module-level sympy symbol unless overridden via set_gamma().
"""
import itertools
import sympy as sp

g = sp.Symbol('gamma')
_GAMMA = [g]
COLUMN_CONVENTION = [True]   # reading of eq. (2.6); see conventions.md


def set_gamma(val):
    _GAMMA[0] = val


def gam():
    return _GAMMA[0]


EVEN = ['Lm1', 'L0', 'L1', 'Jp', 'Jm', 'J3', 'Kp', 'Km', 'K3']
ODD = [('G', A2, a, at) for A2 in (1, -1) for a in (1, -1) for at in (1, -1)]
BASIS = EVEN + ODD
LIDX = {-1: 'Lm1', 0: 'L0', 1: 'L1'}


def par(x):
    return 1 if isinstance(x, tuple) else 0


def eps(a, b):
    if a == 1 and b == -1:
        return 1
    if a == -1 and b == 1:
        return -1
    return 0


def add(*els):
    out = {}
    for e in els:
        for k, v in e.items():
            out[k] = out.get(k, 0) + v
    return {k: sp.simplify(v) for k, v in out.items() if sp.simplify(v) != 0}


def scal(c, e):
    return {k: c * v for k, v in e.items()}


def T(a, b, kind='J'):
    """T^{ab} of eq. (2.9) for J (kind='J') or J tilde (kind='K')."""
    p, m, t = ('Jp', 'Jm', 'J3') if kind == 'J' else ('Kp', 'Km', 'K3')
    if a == 1 and b == 1:
        return {p: -1}
    if a == -1 and b == -1:
        return {m: 1}
    return {t: 1}


def _sl2_action(gen, idx):
    """Action of J3/Jp/Jm on a doublet index idx. Returns list of (coef, new_idx)."""
    if gen.endswith('3'):
        return [(sp.Rational(idx, 2), idx)]
    col = COLUMN_CONVENTION[0]
    if gen.endswith('p'):
        # sigma_+ = [[0,1],[0,0]]: column convention -> J_+ G^- = G^+
        if col:
            return [(1, 1)] if idx == -1 else []
        return [(1, -1)] if idx == 1 else []
    if gen.endswith('m'):
        if col:
            return [(1, -1)] if idx == 1 else []
        return [(1, 1)] if idx == -1 else []
    raise ValueError(gen)


def _br_basis(x, y):
    """Bracket of two basis labels, defined for all ordered pairs."""
    gm = gam()
    px, py = par(x), par(y)
    if px == 0 and py == 0:
        Lm = {'Lm1': -1, 'L0': 0, 'L1': 1}
        if x in Lm and y in Lm:
            m, n = Lm[x], Lm[y]
            if abs(m + n) <= 1 and m != n:
                return {LIDX[m + n]: m - n}
            return {}
        for grp in (('Jp', 'Jm', 'J3'), ('Kp', 'Km', 'K3')):
            if x in grp and y in grp:
                p, m, t = grp
                tab = {(t, p): {p: 1}, (t, m): {m: -1}, (p, m): {t: 2}}
                if (x, y) in tab:
                    return tab[(x, y)]
                if (y, x) in tab:
                    return scal(-1, tab[(y, x)])
                return {}
        return {}
    if px == 0 and py == 1:
        _, A2, a, at = y
        if x in ('Lm1', 'L0', 'L1'):
            m = {'Lm1': -1, 'L0': 0, 'L1': 1}[x]
            coef = sp.Rational(1, 2) * (m - sp.Rational(A2, 1))  # (m - 2A)/2 with 2A = A2
            newA2 = 2 * m + A2
            if coef == 0 or abs(newA2) != 1:
                return {}
            return {('G', newA2, a, at): coef}
        if x in ('Jp', 'Jm', 'J3'):
            return {('G', A2, na, at): c for c, na in _sl2_action(x, a)}
        if x in ('Kp', 'Km', 'K3'):
            return {('G', A2, a, nat): c for c, nat in _sl2_action(x, at)}
        raise ValueError(x)
    if px == 1 and py == 0:
        return scal(-1, _br_basis(y, x))
    # odd-odd: symmetric
    _, A2, a, at = x
    _, B2, b, bt = y
    if A2 == B2:
        c = eps(a, b) * eps(at, bt)
        return {LIDX[A2]: c} if c != 0 else {}
    if A2 == 1 and B2 == -1:
        return add({'L0': eps(a, b) * eps(at, bt)},
                   scal((1 - gm) * eps(at, bt), T(a, b, 'J')),
                   scal(gm * eps(a, b), T(at, bt, 'K')))
    return _br_basis(y, x)


def br(X, Y):
    """Graded bracket of two elements (dicts). Elements must be homogeneous or the
    bracket is taken term by term (bilinear extension of the basis bracket)."""
    out = {}
    for kx, cx in X.items():
        for ky, cy in Y.items():
            for k, v in _br_basis(kx, ky).items():
                out[k] = out.get(k, 0) + cx * cy * v
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}


def el(label, c=1):
    return {label: c}


def G(A2, a, at, c=1):
    return {('G', A2, a, at): c}


def super_jacobi_violations():
    bad = []
    for x, y, z in itertools.product(BASIS, repeat=3):
        X, Y, Z = el(x), el(y), el(z)
        s1 = (-1) ** (par(x) * par(z))
        s2 = (-1) ** (par(y) * par(x))
        s3 = (-1) ** (par(z) * par(y))
        tot = add(scal(s1, br(X, br(Y, Z))), scal(s2, br(Y, br(Z, X))), scal(s3, br(Z, br(X, Y))))
        if tot:
            bad.append((x, y, z, tot))
    return bad


def graded_antisymmetry_violations():
    bad = []
    for x, y in itertools.product(BASIS, repeat=2):
        lhs = br(el(x), el(y))
        rhs = scal(-(-1) ** (par(x) * par(y)), br(el(y), el(x)))
        if add(lhs, scal(-1, rhs)):
            bad.append((x, y))
    return bad
