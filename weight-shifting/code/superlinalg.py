"""Super linear algebra with Grassmann entries: inverse and superdeterminant of even supermatrices."""
import bk
from grassmann import G, mmul, msub, madd, mneg, zeros

def gpow(g, p, nmax=12):
    b = g.body()
    nil = (g - G(b)).expand()
    acc = G(1); term = G(1); coef = bk.Integer(1)
    for j in range(1, nmax + 1):
        term = (term * nil).expand()
        if not term.t: break
        coef = coef * (p - j + 1) / j
        acc = acc + term * (coef / b ** j)
    return (acc * (b ** p)).expand()

def det_even(M):
    n = len(M)
    if n == 0: return G(1)
    if n == 1: return M[0][0]
    if n == 2: return (M[0][0] * M[1][1] - M[0][1] * M[1][0]).expand()
    acc = G()
    for j in range(n):
        minor = [row[:j] + row[j + 1:] for row in M[1:]]
        acc = acc + ((-1) ** j) * (M[0][j] * det_even(minor))
    return acc.expand()

def inv_even(M):
    """inverse of a purely even (all entries even Grassmann) square matrix via adjugate"""
    n = len(M)
    d = det_even(M); dinv = gpow(d, -1)
    if n == 1: return [[dinv]]
    adj = zeros(n, n)
    for i in range(n):
        for j in range(n):
            minor = [row[:j] + row[j + 1:] for k_, row in enumerate(M) if k_ != i]
            adj[j][i] = ((-1) ** (i + j)) * det_even(minor)
    return [[(adj[i][j] * dinv).expand() for j in range(n)] for i in range(n)]

def split(M, e):
    A = [r[:e] for r in M[:e]]; B = [r[e:] for r in M[:e]]
    C = [r[:e] for r in M[e:]]; D = [r[e:] for r in M[e:]]
    return A, B, C, D

def sdet(M, e):
    A, B, C, D = split(M, e)
    Di = inv_even(D) if D else []
    S = msub(A, mmul(mmul(B, Di), C)) if D else A
    return (det_even(S) * gpow(det_even(D), -1)).expand() if D else det_even(S)

def sinv(M, e):
    A, B, C, D = split(M, e)
    if not D: return inv_even(A)
    Di = inv_even(D)
    Si = inv_even(msub(A, mmul(mmul(B, Di), C)))
    TL = Si
    TR = mneg(mmul(mmul(Si, B), Di))
    BL = mneg(mmul(mmul(Di, C), Si))
    BR = madd(Di, mmul(mmul(mmul(mmul(Di, C), Si), B), Di))
    return [ra + rb for ra, rb in zip(TL, TR)] + [rc + rd for rc, rd in zip(BL, BR)]
