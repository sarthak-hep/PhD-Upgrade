"""
Minimal Grassmann-algebra engine for checking superconformal differential operators.

An element is a dict {tuple_of_sorted_odd_generator_indices: sympy_coefficient}.
Odd generators are identified by integers; their names are kept in a registry.
Products carry the sign of the permutation needed to sort the merged index tuple.
Derivatives with respect to odd generators are LEFT derivatives.
"""
import bk as sp

_odd_names = []
_CLEAN = False


def odd(name):
    """Register a new odd generator and return it as a Grassmann element."""
    _odd_names.append(name)
    return G({(len(_odd_names) - 1,): sp.Integer(1)})


def _merge(a, b):
    """Return (sign, merged) for the product of monomials a*b, or (0, None) if it vanishes."""
    if set(a) & set(b):
        return 0, None
    lst = list(a) + list(b)
    # sign of the permutation sorting lst (count inversions)
    inv = 0
    for i in range(len(lst)):
        for j in range(i + 1, len(lst)):
            if lst[i] > lst[j]:
                inv += 1
    return (-1) ** inv, tuple(sorted(lst))


class G:
    __slots__ = ("t",)

    def __init__(self, t=None):
        if t is None:
            t = {}
        elif not isinstance(t, dict):
            t = {(): sp.sympify(t)} if not (isinstance(t,(int,)) and t == 0) else {}
        self.t = {k: v for k, v in t.items() if not sp.iszero(v)} if _CLEAN else {k: v for k, v in t.items() if v != 0}

    # ---- basic algebra
    @staticmethod
    def lift(x):
        return x if isinstance(x, G) else G(x)

    def __add__(self, o):
        o = G.lift(o)
        r = dict(self.t)
        for k, v in o.t.items():
            r[k] = r.get(k, 0) + v
        return G(r)

    __radd__ = __add__

    def __neg__(self):
        return G({k: -v for k, v in self.t.items()})

    def __sub__(self, o):
        return self + (-G.lift(o))

    def __rsub__(self, o):
        return G.lift(o) - self

    def __mul__(self, o):
        o = G.lift(o)
        r = {}
        for ka, va in self.t.items():
            for kb, vb in o.t.items():
                s, k = _merge(ka, kb)
                if s:
                    r[k] = r.get(k, 0) + s * va * vb
        return G(r)

    def __rmul__(self, o):
        return G.lift(o) * self

    def __truediv__(self, x):
        return G({k: v / x for k, v in self.t.items()})

    # ---- utilities
    def expand(self):
        return G({k: sp.expand(v) for k, v in self.t.items()})

    def simplify(self):
        return self.expand()

    def is_zero(self):
        return all(sp.iszero(v) for v in self.t.values())

    def body(self):
        return self.t.get((), sp.Integer(0))

    def subs(self, *a, **kw):
        return G({k: sp.sympify(v).subs(*a, **kw) for k, v in self.t.items()})

    def diff(self, x):
        """Derivative with respect to a bosonic sympy symbol."""
        return G({k: sp.diff(v, x) for k, v in self.t.items()})

    def dodd(self, g):
        """Left derivative with respect to the odd generator g (a G with one index)."""
        (idx,), = g.t.keys()
        r = {}
        for k, v in self.t.items():
            if idx in k:
                p = k.index(idx)
                nk = k[:p] + k[p + 1:]
                r[nk] = r.get(nk, 0) + (-1) ** p * v
        return G(r)

    def parity_parts(self):
        ev = G({k: v for k, v in self.t.items() if len(k) % 2 == 0})
        od = G({k: v for k, v in self.t.items() if len(k) % 2 == 1})
        return ev, od

    def __repr__(self):
        if not self.t:
            return "0"
        parts = []
        for k, v in sorted(self.t.items(), key=lambda kv: (len(kv[0]), kv[0])):
            mon = "*".join(_odd_names[i] for i in k)
            parts.append(f"({v})" + ("*" + mon if mon else ""))
        return " + ".join(parts)


ZERO = G()
ONE = G(1)


# ---------------------------------------------------------------- matrices of G
def mat(rows):
    return [[G.lift(x) for x in r] for r in rows]


def zeros(n, m):
    return [[G() for _ in range(m)] for _ in range(n)]


def eye(n):
    return [[G(1) if i == j else G() for j in range(n)] for i in range(n)]


def mmul(A, B):
    n, k, m = len(A), len(B), len(B[0])
    R = zeros(n, m)
    for i in range(n):
        for j in range(m):
            acc = G()
            for l in range(k):
                if A[i][l].t and B[l][j].t:
                    acc = acc + A[i][l] * B[l][j]
            R[i][j] = acc
    return R


def madd(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def msub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mscale(c, A):
    return [[G.lift(c) * A[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mneg(A):
    return [[-x for x in r] for r in A]


def st(M, prow, pcol):
    """Supertranspose of an even supermatrix with row parities prow and column parities pcol.
    (M^st)_{ji} = (-1)^{(p_i+q_j) q_j} M_{ij};  for square blocks: (A B; C D)^st = (A^T C^T; -B^T D^T)."""
    n, m = len(M), len(M[0])
    R = zeros(m, n)
    for i in range(n):
        for j in range(m):
            s = (-1) ** (((prow[i] + pcol[j]) * pcol[j]) % 2)
            R[j][i] = s * M[i][j]
    return R


def strace(M, p):
    acc = G()
    for i in range(len(M)):
        acc = acc + ((-1) ** p[i]) * M[i][i]
    return acc


def mexpand(M):
    return [[x.expand() for x in r] for r in M]


def mis_zero(M):
    return all(x.is_zero() for r in M for x in r)


def blocks(M, k):
    """Split a 2k x 2k matrix into k x k blocks (A,B,C,D)."""
    A = [r[:k] for r in M[:k]]
    B = [r[k:] for r in M[:k]]
    C = [r[:k] for r in M[k:]]
    D = [r[k:] for r in M[k:]]
    return A, B, C, D


def join(A, B, C, D):
    return [ra + rb for ra, rb in zip(A, B)] + [rc + rd for rc, rd in zip(C, D)]
