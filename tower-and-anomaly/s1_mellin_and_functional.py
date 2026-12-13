"""
Step 1: reduced Mellin amplitudes of B_{a,b} and of the H's; sigma-basis decomposition;
exact anomaly functional L via the Barnes-lemma closed form; the user's eq. (16) as printed.

Conventions (user's Witten_diagrams_1 eq. 10):
 f(U,V) = int ds dr/(2pi i)^2 U^{1-s} V^{-r} G(s)G(s+1)G(t)G(t+1)G(r)G(r+1) Mhat(s,t,r),  s+t+r=1.
Dbar Mellin rep (derived from Symanzik star formula; checked numerically in s2):
 Dbar_{D1D2D3D4}(u,v) = int ds dt/(2pi i)^2 u^s v^t G(-s)G(-s+A)G(-t)G(-t+B)G(C+s+t)G(D+s+t)
 A=(D3+D4-D1-D2)/2, B=(D1+D4-D2-D3)/2, C=Sigma-D4, D=D2.
Derived: B_{a,b} <-> Mhat = sum_{i+j+k=a} a!/(i!j!k!) (s)_j (s+1)_{j+b} (r)_k (r+1)_{k+b} (t)_i (t+1)_{i+b}
Functional: L[f] = -2 pi <Mhat>,  <(s)_p (r)_q (t)_n> = p! q! n! /((N+1)(N+2)), N=p+q+n.
"""
import sympy as sp
from fractions import Fraction
from math import factorial, comb
import itertools

s, r, t = sp.symbols('s r t')
s2, s3 = sp.symbols('sigma2 sigma3')

def poch(x, n):
    return sp.rf(x, n)

def Mhat_B(a, b):
    M = 0
    for i in range(a+1):
        for j in range(a+1-i):
            k = a - i - j
            mult = sp.factorial(a)/(sp.factorial(i)*sp.factorial(j)*sp.factorial(k))
            M += mult*poch(s, j)*poch(s+1, j+b)*poch(r, k)*poch(r+1, k+b)*poch(t, i)*poch(t+1, i+b)
    return sp.expand(M)

def to_sigma(M):
    """express a symmetric polynomial in s,r,t (with s+r+t=1) via sigma2, sigma3"""
    Mt = sp.expand(M.subs(t, 1 - s - r))
    deg = sp.Poly(Mt, s, r).total_degree()
    # ansatz
    coeffs = []
    ans = 0
    for i in range(deg//2 + 1):
        for j in range(deg//3 + 1):
            if 2*i + 3*j <= deg:
                c = sp.Symbol(f'c_{i}_{j}')
                coeffs.append(c)
                ans += c*s2**i*s3**j
    sig2 = s*r + r*t + t*s
    sig3 = s*r*t
    ans_sub = sp.expand(ans.subs({s2: sig2, s3: sig3}).subs(t, 1 - s - r))
    eqs = sp.Poly(ans_sub - Mt, s, r).coeffs()
    sol = sp.solve(eqs, coeffs, dict=True)
    assert len(sol) == 1, sol
    return sp.expand(ans.subs(sol[0]))

def is_symmetric(M):
    Mt = lambda expr: sp.expand(expr.subs(t, 1 - s - r))
    base = Mt(M)
    perms = [{s: r, r: s}, {s: t, t: s}, {r: t, t: r}]
    return all(sp.expand(Mt(M.subs(p, simultaneous=True)) - base) == 0 for p in perms)

# ---- functional on polynomials: expand in rising-factorial basis (s)_p (r)_q (t)_n ----
def bracket(M):
    """<M> = int ds dr/(2pi i)^2 Gamma(s)Gamma(1-s)Gamma(r)Gamma(1-r)Gamma(t)Gamma(1-t) M; returns exact Rational"""
    P = sp.Poly(sp.expand(M), s, r, t)
    total = sp.Integer(0)
    # convert monomial x^n to rising factorials: x^n = sum_k (-1)^{n-k} S(n,k) (x)_k  (Stirling numbers of 2nd kind, signed)
    from sympy.functions.combinatorial.numbers import stirling
    def mono_to_rf(n):
        return {k: (-1)**(n-k)*stirling(n, k) for k in range(n+1)}
    for (ps, pr, pt), c in P.terms():
        ds, dr, dt = mono_to_rf(ps), mono_to_rf(pr), mono_to_rf(pt)
        for p, cp in ds.items():
            for q, cq in dr.items():
                for n, cn in dt.items():
                    if cp == 0 or cq == 0 or cn == 0:
                        continue
                    N = p + q + n
                    total += c*cp*cq*cn*sp.factorial(p)*sp.factorial(q)*sp.factorial(n)/((N+1)*(N+2))
    return sp.nsimplify(total)

def L_of(M):
    """L[f] in units of pi"""
    return -2*bracket(M)

# ---- user's eq. (16) as printed ----
def binom(n, k):
    if k < 0 or k > n or n < 0:
        return 0
    return comb(n, k)

def beta(x, y):
    # Euler beta for positive integers
    assert x > 0 and y > 0, (x, y)
    return Fraction(factorial(x-1)*factorial(y-1), factorial(x+y-1))

def eq16(a, b):
    """returns L[B_ab]/pi according to eq. (16) of Regge_Growth report, as printed"""
    tot = Fraction(0)
    for i in range(a+1):
        for j in range(a-i+1):
            p, rr = b + i, b + j
            mult = Fraction(factorial(a), factorial(i)*factorial(j)*factorial(a-i-j))
            inner_m = Fraction(0)
            for m in range(1, p + rr + 2):
                pref = factorial(m)*factorial(a + 2*b + 1 - m)*beta(a+1, a + 3*b + 3 - m)
                inner_uv = Fraction(0)
                for u in range(p+1):
                    for v in range(p+1):
                        br = binom(rr, m-2-u)*binom(rr, m-v) - binom(rr, m-1-u)*binom(rr, m-1-v)
                        if br == 0:
                            continue
                        inner_uv += comb(p, u)*comb(p, v)*br*beta(m - b + 2*p - u - v, 2*rr - b - m + u + v + 2)
                inner_m += pref*inner_uv
            tot += mult*inner_m
    return 2*factorial(a+b+1)*tot

if __name__ == '__main__':
    pairs = [(0,0),(1,0),(0,1),(2,0),(1,1),(3,0),(0,2)]
    MB = {}
    print("=== reduced Mellin amplitudes of B_{a,b} ===")
    for (a, b) in pairs:
        M = Mhat_B(a, b)
        MB[(a,b)] = M
        sym = is_symmetric(M)
        print(f"B{a}{b}: degree {2*a+3*b}, totally symmetric: {sym}")
        print("   Mhat =", to_sigma(M))
    H = {
        'H11': {(0,0): -6, (1,0): 5},
        'H13': {(0,0): -18, (1,0): 5, (0,1): 5},
        'H15': {(0,0): 132, (1,0): -230, (2,0): 35},
        'H17': {(0,0): -162, (1,0): -15, (1,1): 35},
        'H19_1': {(0,0): 1632, (1,0): -2160, (3,0): 35},
        'H19_2': {(0,0): -1788, (1,0): 590, (0,2): 35},
    }
    MH = {}
    print("\n=== reduced Mellin amplitudes of the H's ===")
    for name, comb_ in H.items():
        M = sum(c*MB[k] for k, c in comb_.items())
        MH[name] = sp.expand(M)
        print(f"{name}: Mhat = {sp.factor(to_sigma(M))}   = {to_sigma(M)}")
    print("\n=== anomaly functional, Mellin/Barnes closed form, L/pi ===")
    LB = {}
    for k in pairs:
        LB[k] = L_of(MB[k])
        print(f"L[B{k[0]}{k[1]}]/pi = {LB[k]}    eq.(16) as printed: {eq16(*k)}")
    print()
    for name, comb_ in H.items():
        val = sum(c*LB[k] for k, c in comb_.items())
        val16 = sum(c*eq16(*k) for k, c in comb_.items())
        print(f"L[{name}]/pi = {val}    (eq.16: {val16})")
    print("\n=== functional on sigma monomials, <.> and L/pi = -2<.> ===")
    sig2 = s*r + r*t + t*s
    sig3 = s*r*t
    for (i, j) in [(0,0),(1,0),(0,1),(2,0),(1,1),(3,0),(0,2),(2,1),(4,0),(1,2)]:
        M = sig2**i*sig3**j
        print(f"sigma2^{i} sigma3^{j}: <.> = {bracket(M)},  L/pi = {L_of(M)}")
    # sanity: < s + r + t > must equal <1>
    print("\ncheck <s+r+t> =", bracket(s+r+t), " vs <1> =", bracket(sp.Integer(1)))
    print("check <(s+r+t)*sigma2> =", bracket((s+r+t)*sig2), " vs <sigma2> =", bracket(sig2))
