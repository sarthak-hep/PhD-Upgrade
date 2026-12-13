"""
osp(4*|2n) analytic superspace (m=1) in the conventions of the upgrade report (Talukdar, eq. (4.15), App. A, B):

    X = ( t*eps    theta  )      eps = [[0,1],[-1,0]],  theta: 2 x n odd,  y: n x n symmetric
        ( -theta^T   y    )

Superspace isotropy:  k1 X + X^st k2 = 0  with  k1 = diag(1,1|-1,...,-1),  k2 = 1,
i.e. Sigma X = X^st with Sigma = -k1 (report App. A).
Group action  X -> (C + D X)(A + B X)^{-1};  Lie algebra h = (a b; c d) with
    c^st = -k1 c,   d = -k1^{-1} a^st k1,   b = -b^st k1.
Infinitesimal  delta X = c + d X - X a - X b X   (report (B.1)).

Fields F valued in a GL(2|n) representation rho transform as F'(X') = rho(A + B X) F(X).
Lie-algebra action (a homomorphism):  pi(h) F = rho_*(a + b X) F - deltaX . d F.
"""
import itertools, random
import bk as sp
from grassmann import (G, odd, mat, zeros, eye, mmul, madd, msub, mscale, mneg, st,
                       strace, mexpand, mis_zero, blocks, join)

R = sp.Rational


class OspSpace:
    def __init__(self, n, seed=1, m=1, tag=''):
        self.tag = tag
        self.n = n
        self.m = m
        self.e = 2 * m                     # even size of U
        self.k = 2 * m + n                 # size of U = C^{2m|n}
        self.p = [0] * (2 * m) + [1] * n   # parities of U indices
        self.t = sp.Symbol('t' + tag)
        # even block: antisymmetric 2m x 2m; for m=1 it is t*eps
        self.x = {}
        for i in range(2 * m):
            for j in range(i + 1, 2 * m):
                s_ = self.t if (m == 1) else sp.Symbol(f'x{i}{j}' + tag)
                self.x[(i, j)] = s_
        self.xsyms = sorted(set(self.x.values()), key=str)
        self.y = {}
        for i in range(n):
            for j in range(i, n):
                s = sp.Symbol(f'y{i}{j}' + tag)
                self.y[(i, j)] = s
                self.y[(j, i)] = s
        self.ysyms = sorted(set(self.y.values()), key=str)
        self.th = [[odd(f'th{a}{i}' + tag) for i in range(n)] for a in range(2 * m)]
        self.thlist = [self.th[a][i] for a in range(2 * m) for i in range(n)]
        self.k1 = [[G(1) if (i == j and self.p[i] == 0) else (G(-1) if i == j else G()) for j in range(self.k)]
                   for i in range(self.k)]
        self.k1inv = self.k1
        self.X = self.coord_matrix(self.x, self.y, self.th)
        self.rng = random.Random(seed)

    # ------------------------------------------------------------------ helpers
    def coord_matrix(self, x, y, th):
        n, k, e = self.n, self.k, self.e
        M = zeros(k, k)
        if not isinstance(x, dict):
            x = {(0, 1): x}
        for (i, j), v in x.items():
            M[i][j] = G.lift(v)
            M[j][i] = -G.lift(v)
        for a in range(e):
            for i in range(n):
                M[a][e + i] = G.lift(th[a][i])
                M[e + i][a] = -G.lift(th[a][i])
        for i in range(n):
            for j in range(n):
                M[e + i][e + j] = G.lift(y[(i, j)])
        return M

    def rnd(self):
        return R(self.rng.randint(-9, 9), self.rng.randint(1, 5))

    # ---------------------------------------------------------- Lie superalgebra
    def lie_element(self, eps=None, even=True, odd_=True):
        """Random element h=(a b; c d) of osp(4|2n). Odd entries multiply odd parameters eps (list)."""
        n, k, p = self.n, self.k, self.p
        def oddcoef():
            if not odd_ or eps is None:
                return G()
            acc = G()
            for e in eps:
                acc = acc + self.rnd() * e
            return acc
        def evcoef():
            return G(self.rnd()) if even else G()
        # a: arbitrary gl(2|n)
        a = [[evcoef() if p[i] == p[j] else oddcoef() for j in range(k)] for i in range(k)]
        # c: same type as X
        e = self.e
        ct = {(i, j): evcoef() for i in range(e) for j in range(i + 1, e)}
        cth = [[oddcoef() for i in range(n)] for _ in range(e)]
        cy = {}
        for i in range(n):
            for j in range(i, n):
                cy[(i, j)] = cy[(j, i)] = evcoef()
        c = self.coord_matrix(ct, cy, cth)
        # b = [[s eps, beta],[beta^T, sigma]] (sigma symmetric)
        b = zeros(k, k)
        for i0 in range(e):
            for j0 in range(i0 + 1, e):
                s = evcoef(); b[i0][j0] = s; b[j0][i0] = -s
        for al in range(e):
            for i in range(n):
                v = oddcoef(); b[al][e + i] = v; b[e + i][al] = v
        for i in range(n):
            for j in range(i, n):
                v = evcoef(); b[e + i][e + j] = v; b[e + j][e + i] = v
        d = mneg(mmul(self.k1inv, mmul(st(a, p, p), self.k1)))
        return a, b, c, d

    def check_osp(self, h):
        a, b, c, d = h
        p = self.p
        K = join(zeros(self.k, self.k), self.k1, eye(self.k), zeros(self.k, self.k))
        H = join(a, b, c, d)
        P2 = p + p
        lhs = madd(mmul(st(H, P2, P2), K), mmul(K, H))
        return mis_zero(mexpand(lhs))

    def deltaX(self, h):
        a, b, c, d = h
        X = self.X
        return mexpand(msub(msub(madd(c, mmul(d, X)), mmul(X, a)), mmul(mmul(X, b), X)))

    def coord_variations(self, h):
        dX = self.deltaX(h)
        e = self.e
        dx = {(i, j): dX[i][j] for (i, j) in self.x}
        dth = [[dX[a][e + i] for i in range(self.n)] for a in range(e)]
        dy = {(i, j): dX[e + i][e + j] for i in range(self.n) for j in range(self.n)}
        return dx, dth, dy, dX

    def vecfield(self, h):
        """Return a function F -> deltaX . dF (F a Grassmann element)."""
        dx, dth, dy, dX = self.coord_variations(h)
        n = self.n
        def act(F):
            r = G()
            for key, v in self.x.items():
                r = r + dx[key] * F.diff(v)
            for i in range(n):
                for j in range(i, n):
                    r = r + dy[(i, j)] * F.diff(self.y[(i, j)])
            for a in range(self.e):
                for i in range(n):
                    r = r + dth[a][i] * F.dodd(self.th[a][i])
            return r.expand()
        return act

    # ------------------------------------------------------------ test superfields
    def random_superfield(self, parity=0, deg=2):
        """Random polynomial superfield of definite Grassmann parity in the coordinates."""
        mons = []
        for r in range(len(self.thlist) + 1):
            if r % 2 != parity:
                continue
            for comb in itertools.combinations(self.thlist, r):
                mons.append(comb)
        bos = self.xsyms + self.ysyms
        F = G()
        for comb in mons:
            poly = 0
            for powers in itertools.product(range(deg + 1), repeat=len(bos)):
                if sum(powers) <= deg:
                    term = self.rnd()
                    for v, e in zip(bos, powers):
                        term *= v ** e
                    poly += term
            mon = G(1)
            for g in comb:
                mon = mon * g
            F = F + poly * mon
        return F.expand()

    # ------------------------------------------------------------ derivative matrix
    def Dmatrix(self, F, split=(R(1, 2), R(1, 2))):
        """Matrix-valued derivative frakD F with  dF = str(dX . frakD F):
             frakD = [[ -1/2 eps d_t ,  q d_theta ], [ r d_theta^T , S ]],  q + r = 1,
             S_ii = -d_{y_ii},  S_ij = -1/2 d_{y_ij} (i != j)."""
        q, r_ = split
        k, n, e = self.k, self.n, self.e
        M = zeros(k, k)
        for (i, j), v in self.x.items():
            Fx = F.diff(v)
            M[i][j] = Fx * R(-1, 2)
            M[j][i] = Fx * R(1, 2)
        for a in range(e):
            for i in range(n):
                Fd = F.dodd(self.th[a][i])
                M[a][e + i] = Fd * q
                M[e + i][a] = Fd * r_
        for i in range(n):
            for j in range(n):
                Fd = F.diff(self.y[(i, j)])
                M[e + i][e + j] = -Fd if i == j else Fd * R(-1, 2)
        return M
