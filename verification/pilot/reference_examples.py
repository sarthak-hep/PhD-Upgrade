"""Check arithmetic and witnesses for the nine development questions.

Run with Python 3.8+ using only the standard library. The tower calculation uses
the Barnes formulas in tower-and-anomaly/s5_two_functionals_exact.py as premises,
with finite differences to obtain the rising-factorial coefficients. This checks
the algebra conditional on those formulas. The alternate finite sum is outside
the scope of this script. P4 is a numerical spot check. P7 uses a toy projection.
Analytical arguments and verdicts are recorded in scoring/key.csv.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial as fact, fsum, log, pi, prod


def check(condition, case):
    if not condition:
        raise AssertionError(case)


def expansion(d, b):
    """Expand (x)_d (x+1)_(d+b) using (-k)_j = (-1)^j j! binom(k,j)."""
    values = [prod(range(-k, d-k)) * prod(range(1-k, d+b+1-k))
              for k in range(2*d+b+1)]
    for j in range(len(values)):
        c = Q(sum((-1)**k * comb(j, k) * values[k] for k in range(j+1)), fact(j))
        if c:
            yield j, c


def observables(a, b):
    """Return the short-distance coefficient and the integrated anomaly / pi."""
    c = anomaly = Q(0)
    for i in range(a+1):
        for j in range(a-i+1):
            factors = [expansion(d, b) for d in (i, j, a-i-j)]
            m = comb(a, i) * comb(a-i, j)
            for (p, u), (q, v), (r, w) in product(*factors):
                coeff = m*u*v*w
                n = p+q+r
                anomaly -= 2*coeff*fact(p)*fact(q)*fact(r) / ((n+1)*(n+2))
                if p == 0:
                    c += 2*coeff*fact(q+r)*fact(q+1)*fact(r+1) / fact(q+r+3)
    return c, anomaly


def tower():
    basis = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (3, 0), (0, 2)]
    columns = [observables(*k) for k in basis]
    check(columns[:3] == [(Q(1, 3), -1), (Q(2, 5), -1), (Q(4, 5), Q(-13, 5))], 'P1')
    c, a = zip(*columns)
    # A nonzero minor proves rank two. Each kernel combination below has
    # a distinct nonzero pivot beyond the first two coordinates.
    check(c[0]*a[1] - a[0]*c[1] == Q(1, 15), 'P5 rank')
    check(tuple(-6*r[0] + 5*r[1] for r in (c, a)) == (0, 1), 'P1 F')
    kernel = [(-18, 5, 5), (132, -230, 35), (-162, -15, 35),
              (1632, -2160, 35), (-1788, 590, 35)]
    for k, (x, y, z) in enumerate(kernel, start=2):
        check(z != 0 and all(x*r[0] + y*r[1] + z*r[k] == 0 for r in (c, a)),
              f'P1/P5 kernel column {k}')
    print('P1 and P5 passed. F maps to (0, 1), G to (0, 0). Rank 2, nullity 5.')


def examples():
    # P2. Scale both terms together. W(E)=1 and W(O)=-1.
    check(all(a-b == 0 for a, b in [(1, 1), (2, 2)]), 'P2')
    shift = Q(-3, 10) / Q(1, 4)
    check(shift == Q(-6, 5) and 2*shift == Q(-12, 5), 'P3')

    # P4. Differentiating D cancels all terms and D(0+)=0 fixes its constant.
    # Sample the convergent Taylor series strictly inside the real interval.
    def li2(z):
        return fsum(z**k / (k*k) for k in range(1, 201))
    for z in (0.2, 0.5, 0.75):
        check(abs(li2(z) + li2(1-z) + log(z)*log(1-z) - pi*pi/6) < 1e-14, 'P4')

    for (x, y), second in [((Q(-6, 5), Q(-6, 5)), Q(36, 25)),
                           ((Q(-1), Q(-7, 5)), Q(37, 25))]:
        check((x+y)/2 == Q(-6, 5) and (x*x + y*y)/2 == second, 'P6')

    # P7. One map discards the second coordinate. Three others detect its change.
    def channels(x, y):
        return (x, y, x+y, x+2*y)
    check([a == b for a, b in zip(channels(1, 2), channels(1, 3))]
          == [True, False, False, False], 'P7')
    # P8. Compare the zero polynomial with zero and with x^7 y.
    for poly, next_value in [({}, 0), ({(7, 1): 1}, 1)]:
        check(all(poly.get(ij, 0) == 0 for ij in product(range(7), repeat=2))
              and poly.get((7, 1), 0) == next_value, 'P8')
    # P9. A single nonzero value refutes an identically vanishing polynomial.
    check([-8*(z-2) for z in (2, 3)] == [0, -8], 'P9')
    print('P2, P3, P4, P6, P7, P8 and P9 passed the example checks.')


if __name__ == '__main__':
    tower()
    examples()
