"""W3b: remaining candidates (j0 = 1/2 and j0 = 1 long multiplets) at sample rational h0 values,
plus a symbolic-h0 recheck of the long (h0;0;0) and extra-short E_1 blocks with a deeper series."""
import sympy as sp
import W3_superblocks as W   # reuses content() and solve_block(); importing runs nothing heavy except definitions
half = sp.Rational(1, 2)
samples = [sp.Rational(37, 7), sp.Rational(53, 9), sp.Rational(71, 11)]
for kind, j0, jt0 in [('long', half, half), ('long', half, 3 * half), ('long', 1, 0), ('long', 1, 1)]:
    comps = W.content(kind, j0, jt0)
    dims = []
    for hv in samples:
        a, ns = W.solve_block(comps, hv, N=12)
        dims.append(len(ns))
    print(f"  {kind} j0={j0} jt0={jt0}: comps {comps} -> solutions at h0 = {samples}: {dims}")
# deeper symbolic recheck of the two blocks that exist
for kind, j0, jt0, hv in [('long', 0, 0, W.h0), ('extra', 0, 1, 2)]:
    comps = W.content(kind, j0, jt0)
    a, ns = W.solve_block(comps, hv, N=16)
    print(f"  recheck N=16 {kind} j0={j0} jt0={jt0}: {len(ns)} solution(s):", [sp.factor(x / ns[0][0]) for x in ns[0]])
