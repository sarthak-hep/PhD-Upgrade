"""W5: tests on the M2-brane tree-level tilt four-point function of DGTZ (arXiv:2004.04562, eqs. (4.12)-(4.17)),
transcribed in the research notes (dgtz_lib.py builds bivariate Taylor series of the Dbar functions around a point).
   G(chi,chib,alpha,alphab) = A + alpha alphab B + (1-alpha)(1-alphab) C + (alpha-alphab) E      [alpha = 1/zeta]
 (T1) our Ward identity (d_chi + 2 d_zeta) G |_{zeta=chi} = 0 (and the antiholomorphic one) on G_tree = G1 + G2;
      the parity-even (Nambu-Goto) and parity-odd (Wess-Zumino) parts fail separately.
 (T2) reconstruction: G(chi,chib,alpha,alphab) = D_chi D_chib B(chi,chib),  D_chi = 1 + chi(alpha chi - 1) d_chi
      [= 1 + chi(chi-zeta)/((gamma-1) zeta) d_chi at gamma=2], B = G at alpha = 1/chi, alphab = 1/chib,
      for G_disc and G_tree, at random (alpha, alphab).
 (T3) the doubly twisted tree correlator B_tree = -(48 N/pi^4) U^2 V Dbar_2422."""
import mpmath as mp
from dgtz_lib import S, build, pieces, pi4
mp.mp.dps = 40
res = []
def rec(name, ok):
    res.append((name, ok)); print(f"{name}: {'PASS' if ok else 'FAIL'}")

def Gval(P, al, alb, cE=1, cEv=1):
    A, B, C, E = P
    return cEv * (A + al * alb * B + (1 - al) * (1 - alb) * C) + cE * (al - alb) * E   # series object

def WI_ours(P, x0, alb, cE=1, cEv=1):
    """(d_chi + 2 d_zeta) G at zeta = chi, i.e. alpha = 1/chi; d_zeta = -alpha^2 d_alpha."""
    A, B, C, E = P
    al = 1 / x0
    G_dchi = cEv * (A.dx().val() + al * alb * B.dx().val() + (1 - al) * (1 - alb) * C.dx().val()) + cE * (al - alb) * E.dx().val()
    G_dal = cEv * (alb * B.val() - (1 - alb) * C.val()) + cE * E.val()
    return G_dchi + 2 * (-al**2) * G_dal

def WI_ours_bar(P, xb0, al, cE=1, cEv=1):
    A, B, C, E = P
    alb = 1 / xb0
    G_d = cEv * (A.dxb().val() + al * alb * B.dxb().val() + (1 - al) * (1 - alb) * C.dxb().val()) + cE * (al - alb) * E.dxb().val()
    G_dalb = cEv * (al * B.val() - (1 - al) * C.val()) - cE * E.val()
    return G_d + 2 * (-alb**2) * G_dalb

pts = [(mp.mpf('0.31'), mp.mpf('0.67')), (mp.mpf('0.12'), mp.mpf('0.85')), (mp.mpc('0.4', '0.3'), mp.mpc('0.4', '-0.3'))]
t1, t1sep, t2, t3 = [], [], [], []
for (x0, xb0) in pts:
    X, XB, U, V, D, P, Pd = pieces(x0, xb0)
    scale = abs((16 / pi4))
    for alb in (mp.mpf('0.37'), mp.mpf('1.9')):
        t1.append(abs(WI_ours(P, x0, alb)) / scale)
        t1sep.append((abs(WI_ours(P, x0, alb, 0, 1)) / scale, abs(WI_ours(P, x0, alb, 1, 0)) / scale))
    for al in (mp.mpf('-0.8'), mp.mpf('0.15')):
        t1.append(abs(WI_ours_bar(P, xb0, al)) / scale)
    # (T2) doubly twisted function as a bivariate series in (chi, chib): alpha = 1/X, alphab = 1/XB
    for PP, lab in ((P, 'tree'), (Pd, 'disc')):
        A, B, C, E = PP
        iX, iXB = 1 / X, 1 / XB
        Bser = A + iX * iXB * B + (1 - iX) * (1 - iXB) * C + (iX - iXB) * E
        for (al, alb) in ((mp.mpf('0.37'), mp.mpf('1.9')), (mp.mpc('0.2', '0.7'), mp.mpf('-1.3'))):
            # D_chi D_chib B at the base point with fixed external alpha, alphab
            f1 = X * (al * X - 1); f2 = XB * (alb * XB - 1)
            DB = Bser + f1 * Bser.dx() + f2 * Bser.dxb() + f1 * f2 * Bser.dx().dxb()
            Gfull = Gval(PP, al, alb).val()
            t2.append(abs(DB.val() - Gfull) / max(abs(Gfull), 1e-30))
    # (T3)
    A, B, C, E = P
    al, alb = 1 / x0, 1 / xb0
    Bt = A.val() + al * alb * B.val() + (1 - al) * (1 - alb) * C.val() + (al - alb) * E.val()
    ref = -48 / pi4 * (U * U * V * D['2422a']).val()
    t3.append(abs(Bt / ref - 1))
print("   T1 max |WI| on G_tree:", mp.nstr(max(t1), 5), "; NG-only and WZ-only (min over points):",
      mp.nstr(min(a for a, b in t1sep), 5), mp.nstr(min(b for a, b in t1sep), 5))
rec("W5a (T1) our WI (d_chi + 2 d_zeta) at zeta=chi holds on the DGTZ tree correlator G1+G2 (|WI| < 1e-30)", max(t1) < 1e-30)
rec("W5b (T1) the NG and WZ parts violate it separately (the WI fixes the WZ/NG ratio)", min(min(a, b) for a, b in t1sep) > 1e-6)
print("   T2 max relative error of G = D_chi D_chib B:", mp.nstr(max(t2), 5))
rec("W5c (T2) the full tree and GFF correlators equal D_chi D_chib B(chi,chib), B = doubly twisted correlator", max(t2) < 1e-30)
print("   T3 max |B_tree/(-(48N/pi^4)U^2 V Dbar2422) - 1|:", mp.nstr(max(t3), 5))
rec("W5d (T3) B_tree = -(48 N/pi^4) U^2 V Dbar_2422", max(t3) < 1e-30)
