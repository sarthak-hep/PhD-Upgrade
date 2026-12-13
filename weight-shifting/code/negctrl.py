import bk, check_ws_general as cg
orig = cg.apply_poly_inverse
def wrong(U0, p, gam, eigs):
    # perturb: use eigenvalue+1 in the denominator of the first component only
    total = None
    for idx, w in enumerate(eigs):
        Pw = U0
        for v in eigs:
            if v == w: continue
            Pw = (cg.Omega(Pw, p) - Pw.scale(v)).scale(bk.Rational(1, w - v))
        den = 2 * gam + w + (1 if idx == 0 else 0)
        term = Pw.scale(bk.Integer(2) / den)
        total = term if total is None else total + term
    return total
cg.apply_poly_inverse = wrong
for lam in ('[2]', '[1,1]'):
    print("NEGATIVE CONTROL n=1", lam, cg.check(1, lam, bk.Rational(7, 3)))
