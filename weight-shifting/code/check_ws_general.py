"""Test the conjectured general derivative weight-shifting operator on fields with p=2 upper indices:
   D F = Pi_{lambda'}[ shat k1^{-1} (x) F + 2 s (2 gamma + Omega)^{-1} (frakD F) k1^{-1} ],
   Omega = sum_i [ (c a_i) + (b a_i) ] graded transpositions; eigenvalue on mu = C1 + C2 + 1."""
import random, itertools, sys, time
import sympy
import bk
from ws_local import WS, nullspace_coeffs
from tensors import T, contract_first
from check_ws import equations
from fit_box import proj

def transp(Tn, i, j):
    perm = list(range(len(Tn.pars))); perm[i], perm[j] = perm[j], perm[i]
    return Tn.permute(perm)

def Omega(Tn, p):
    """slots: (c, b, a1..ap)"""
    acc = None
    for i in range(p):
        for s in (0, 1):
            term = transp(Tn, s, 2 + i)
            acc = term if acc is None else acc + term
    return acc

def apply_poly_inverse(U0, p, gam, eigs):
    """sum_mu 2/(2gam+w_mu) P_mu U0 with Lagrange projectors in Omega (eigs: list of distinct eigenvalues)."""
    total = None
    for w in eigs:
        Pw = U0
        for v in eigs:
            if v == w: continue
            Pw = (Omega(Pw, p) - Pw.scale(v)).scale(bk.Rational(1, w - v))
        term = Pw.scale(bk.Integer(2) / (2 * gam + w))
        total = term if total is None else total + term
    return total

def sym3(Tn, slots, sign):
    acc = None
    for perm3 in itertools.permutations(range(3)):
        s = 1
        for i in range(3):
            for j in range(i + 1, 3):
                if perm3[i] > perm3[j]: s = -s
        perm = list(range(len(Tn.pars)))
        for k in range(3): perm[slots[k]] = slots[perm3[k]]
        term = Tn.permute(perm).scale(s if sign < 0 else 1)
        acc = term if acc is None else acc + term
    return acc.scale(bk.Rational(1, 6))

def check(n, lam, gv):
    W = WS(n, seed=9)
    F = W.rand_field(2)
    sF = +1 if lam == '[2]' else -1
    F = proj(F, (0, 1), sF).expand()
    eigs = [2, -2] if lam == '[2]' else [2, 0, -4]
    # targets: output slots (A, b, a1, a2)
    if lam == '[2]':
        targets = {'[3]': lambda G: sym3(G, (1, 2, 3), +1),
                   '[2,1]': lambda G: G - sym3(G, (1, 2, 3), +1)}
    else:
        targets = {'[1,1,1]': lambda G: sym3(G, (1, 2, 3), -1),
                   '[2,1]': lambda G: G - sym3(G, (1, 2, 3), -1)}
    results = {}
    for tname, Pt in targets.items():
        def Dop(Fin):
            U0 = W.sigma_slot(W.Dtensor(Fin), 1)                     # (c, b, a1, a2)
            U = apply_poly_inverse(U0, 2, gv, eigs)
            G = contract_first(W.shat, W.kappaF(Fin), W.P2) + contract_first(W.s, U, W.P2)
            return Pt(G).expand()
        ok = True
        for _ in range(2):
            h = W.S.lie_element(eps=[W.eps])
            lhs = W.pi(h, Dop(F), ['W', 'U', 'U', 'U'], gv)
            rhs = Dop(W.pi(h, F, ['U', 'U'], gv))
            ok &= (lhs - rhs).expand().is_zero()
        nonzero = not Dop(F).is_zero()
        results[tname] = (ok, nonzero)
    return results

if __name__ == "__main__":
    for n in (1, 2) if len(sys.argv) < 2 else (int(sys.argv[1]),):
        for lam in ('[2]', '[1,1]'):
            for gv in (bk.Rational(7, 3), 5):
                t0 = time.time()
                print(f"n={n} lambda={lam} gamma={gv}: (covariant, nonzero) =", check(n, lam, gv), f"{time.time()-t0:.0f}s", flush=True)
