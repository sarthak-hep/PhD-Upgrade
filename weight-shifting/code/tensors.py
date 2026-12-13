"""Super-tensor fields: dict {index tuple: Grassmann element}, with graded slot permutations
and the action of even supermatrices on individual slots."""
import itertools
from grassmann import G


class T:
    def __init__(self, pars, comps=None):
        self.pars = pars            # list of parity vectors, one per slot
        self.c = comps if comps is not None else {}

    def keys(self):
        return itertools.product(*[range(len(p)) for p in self.pars])

    def get(self, key):
        return self.c.get(tuple(key), G())

    def copy(self):
        return T(list(self.pars), dict(self.c))

    def __add__(self, o):
        r = dict(self.c)
        for k, v in o.c.items():
            r[k] = r.get(k, G()) + v
        return T(self.pars, r)

    def __sub__(self, o):
        r = dict(self.c)
        for k, v in o.c.items():
            r[k] = r.get(k, G()) - v
        return T(self.pars, r)

    def scale(self, x):
        return T(self.pars, {k: G.lift(x) * v for k, v in self.c.items()})

    def lmul(self, g):
        """multiply every component on the left by a Grassmann element (even)."""
        return T(self.pars, {k: g * v for k, v in self.c.items()})

    def map(self, f):
        return T(self.pars, {k: f(v) for k, v in self.c.items()})

    def expand(self):
        return T(self.pars, {k: v.expand() for k, v in self.c.items() if v.t})

    def is_zero(self):
        return all(v.is_zero() for v in self.c.values())

    def swap(self, i):
        """graded swap of adjacent slots i, i+1:  (P T)^{..a b..} = (-1)^{|a||b|} T^{..b a..}"""
        pars = list(self.pars)
        pars[i], pars[i + 1] = pars[i + 1], pars[i]
        r = {}
        for k, v in self.c.items():
            k2 = list(k)
            a, b = k2[i], k2[i + 1]
            pa, pb = self.pars[i][a], self.pars[i + 1][b]
            k2[i], k2[i + 1] = b, a
            r[tuple(k2)] = ((-1) ** (pa * pb)) * v
        return T(pars, r)

    def permute(self, perm):
        """Return tensor whose slot j holds old slot perm[j] (graded signs via adjacent swaps)."""
        cur = self.copy()
        order = list(range(len(self.pars)))
        target = list(perm)
        # bubble sort order -> target
        for pos in range(len(target)):
            idx = order.index(target[pos])
            while idx > pos:
                cur = cur.swap(idx - 1)
                order[idx - 1], order[idx] = order[idx], order[idx - 1]
                idx -= 1
        return cur

    def act(self, M, slot):
        """(M_slot T)^{..a..} = sum_b sign * M[a][b] T^{..b..},  sign = (-1)^{(|a|+|b|) * sum_{j<slot}|a_j|}"""
        r = {}
        par = self.pars[slot]
        for k, v in self.c.items():
            pre = sum(self.pars[j][k[j]] for j in range(slot)) % 2
            b = k[slot]
            for a in range(len(par)):
                m = M[a][b]
                if not m.t:
                    continue
                s = (-1) ** (((par[a] + par[b]) * pre) % 2)
                k2 = list(k); k2[slot] = a
                k2 = tuple(k2)
                r[k2] = r.get(k2, G()) + s * (m * v)
        return T(self.pars, r)


def contract_first(Mat, Tn, rowpar):
    """(Mat T)^{A rest} = sum_c Mat[A][c] T^{c rest}  (contract first slot of T with columns of Mat)."""
    r = {}
    for k, v in Tn.c.items():
        c = k[0]
        for A in range(len(Mat)):
            m = Mat[A][c]
            if not m.t:
                continue
            k2 = (A,) + tuple(k[1:])
            r[k2] = r.get(k2, G()) + m * v
    return T([rowpar] + Tn.pars[1:], r)
