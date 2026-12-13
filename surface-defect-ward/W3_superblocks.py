"""W3: chiral superconformal blocks for E_1/2 x E_1/2 -> X at gamma = 2, fixed by the Ward identity
   (d_chi + 2 d_zeta) g |_{zeta=chi} = 0,   g = sum_c a_c G_{h_c}(chi) Y_{jt_c}(zeta),
   G_h = chi^h 2F1(h,h;2h;chi),  Y_0 = 1,  Y_1 = 2/zeta - 1  (prefactor y12 y34/(x12 x34)^2).
Exchanged components must be transverse singlets (j' = 0) with jt' in {0,1}. Multiplet content from
arXiv:2612.11904 eqs. (2.16)-(2.17) (long, with the j=0 truncation), (2.26) (short, gamma>1), Table 4/(2.28)
by su(2) exchange (extra-short, gamma>1). For each candidate multiplet we ask whether the WI has a solution
inside the span of its own components, and whether it is unique."""
import sympy as sp
chi, zeta, h0 = sp.symbols('chi zeta h0')
NSER = 10
half = sp.Rational(1, 2)

def Gser(h, N=NSER):
    """chi^(-h0) * G_h(chi) as a truncated series (h = h0 + offset)."""
    s = 0
    for k in range(N):
        s += sp.rf(h, k)**2 / (sp.rf(2 * h, k) * sp.factorial(k)) * chi**k
    return s
Y = {0: sp.Integer(1), 1: 2 / zeta - 1}

def content(kind, j0, jt0):
    """list of (level, jt') for j'=0, jt' in {0,1} components of the multiplet."""
    comps = []
    if kind == 'long':
        if j0 == 0:
            cand = [(0, jt0), (1, jt0 + 1), (1, jt0 - 1), (2, jt0)]
            if jt0 >= half:            # the single surviving (0,jt0) copy at level 1 (absent when j=jt=0)
                cand.append((1, jt0))
        elif j0 == half:
            cand = [(half, jt0 + half), (half, jt0 - half), (3 * half, jt0 + half), (3 * half, jt0 - half)]
        elif j0 == 1:
            cand = [(1, jt0)]
        else:
            cand = []
    elif kind == 'short':              # gamma > 1, eq. (2.26)
        if j0 == 0 and jt0 == 0:
            cand = [(0, 0)]            # content (0,0)+(1/2,1/2)+(1,0)
        elif j0 == 0:
            cand = [(0, jt0), (1, jt0), (1, jt0 - 1)]
        elif j0 == half:
            cand = [(half, jt0 - half)]
        else:
            cand = []
    elif kind == 'extra':              # gamma > 1, j = 0
        cand = [(0, jt0), (1, jt0 - 1)]
    elif kind == 'id':
        cand = [(0, 0)]
    for lev, jtp in cand:
        if jtp in (0, 1) and jtp >= 0:
            comps.append((sp.nsimplify(lev), jtp))
    return comps

def solve_block(comps, hval=h0, N=NSER):
    """Return the space of solutions {a_c} of the WI within the given components."""
    a = sp.symbols(f'a0:{len(comps)}')
    # chi^{-hval} * (WI expression) with zeta -> chi; separate the integer/half-integer power classes
    expr = 0
    for ac, (lev, jtp) in zip(a, comps):
        h = hval + lev
        Gs = chi**lev * Gser(h, N)                    # chi^{-hval} G_h
        g_c = Gs * Y[jtp]
        # derivative: d/dchi [chi^hval * Gs] = chi^hval (hval/chi * Gs + Gs')
        dchi = hval / chi * Gs + sp.diff(Gs, chi)
        wi = (dchi * Y[jtp] + 2 * Gs * sp.diff(Y[jtp], zeta)).subs(zeta, chi)
        expr += ac * wi
    expr = sp.expand(expr * chi**2)
    # collect coefficients of powers of t = sqrt(chi) (levels may be half-integer)
    t = sp.Symbol('t', positive=True)
    et = sp.expand(expr.subs(chi, t**2))
    P = sp.Poly(et, t)
    eqs = []
    maxsafe = 2 * (N - 2)
    for (e,), cf in P.terms():
        if e <= maxsafe:
            eqs.append(sp.together(cf))
    M = sp.Matrix([[sp.diff(eq, ac) for ac in a] for eq in eqs])
    ns = M.nullspace(simplify=True)
    return a, ns

def show(kind, j0, jt0, hval=h0):
    comps = content(kind, j0, jt0)
    if not comps:
        return None
    a, ns = solve_block(comps, hval)
    return comps, ns

if __name__ == '__main__':
    cands = [('id', 0, 0, sp.Integer(0)), ('extra', 0, half, 1), ('extra', 0, 1, 2), ('extra', 0, 3 * half, 3),
             ('short', 0, 0, 1), ('short', 0, half, 2), ('short', 0, 1, 3), ('short', 0, 3 * half, 4), ('short', 0, 2, 5),
             ('short', half, half, sp.Rational(5, 2)), ('short', half, 3 * half, sp.Rational(9, 2)),
             ('long', 0, 0, h0), ('long', 0, half, h0), ('long', 0, 1, h0), ('long', 0, 3 * half, h0), ('long', 0, 2, h0),
             ('long', half, half, h0), ('long', half, 3 * half, h0), ('long', 1, 0, h0), ('long', 1, 1, h0)]
    results = {}
    print("multiplet (kind; j0; jt0; h0) : j'=0 components (level, jt') -> WI solutions")
    for kind, j0, jt0, hv in cands:
        if kind == 'long' and j0 != 0:
            print(f"  {kind:6s} j0={j0} jt0={jt0}: symbolic h0 too slow here; tested at numeric h0 in W3b_remaining.py")
            continue
        comps = content(kind, j0, jt0)
        if not comps:
            print(f"  {kind:6s} j0={j0} jt0={jt0}: no components exchangeable in E1/2 x E1/2")
            continue
        a, ns = solve_block(comps, hv)
        sol = [sp.simplify(v / v[0]) if v[0] != 0 else v for v in ns]
        results[(kind, j0, jt0)] = (comps, hv, sol)
        print(f"  {kind:6s} j0={j0} jt0={jt0} h0={hv}: comps {comps} -> {len(ns)} solution(s)")
        for v in sol:
            print("        coefficients:", [sp.factor(x) for x in v])
    import pickle
    pickle.dump({k: (v[0], str(v[1]), [list(map(str, s)) for s in v[2]]) for k, v in results.items()}, open('W3_blocks.pkl', 'wb'))
