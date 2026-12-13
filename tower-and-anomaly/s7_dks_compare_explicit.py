"""Compare DKS's explicit leading-order h0 - h2 (DKS 2203.17157, h_i = (6/N) U^2[...]) with P0 - P2 built from B00."""
import sys, pickle
sys.path.insert(0, '/home/claude/scripts'); 
import dbar_flint as DF, beval
from flint import acb, arb, ctx
import s7_dks_kernel_integrate as DI
st = {}
for D in [(3,3,3,3),(3,3,2,2),(3,2,3,2),(3,2,2,3),(2,2,2,2)]:
    st[D] = beval._prep(DF.to_store(DF.dbar(D)))
def ev(P, x, y, prec=800):
    ctx.prec = prec
    z = acb(arb(x), arb(y)); zb = acb(arb(x), -arb(y)); bv = beval.basis_values(z, zb)
    zp=[acb(1)]; zbp=[acb(1)]
    for _ in range(40): zp.append(zp[-1]*z); zbp.append(zbp[-1]*zb)
    return DI.eval_store(P, z, zb, bv, zp, zbp), z, zb
for (x, y) in [(0.3, 0.4), (-0.6, 0.2), (0.7, 0.55)]:
    d3333, z, zb = ev(st[(3,3,3,3)], x, y); d3322,_,_ = ev(st[(3,3,2,2)], x, y); d3232,_,_ = ev(st[(3,2,3,2)], x, y)
    d3223,_,_ = ev(st[(3,2,2,3)], x, y); d2222,_,_ = ev(st[(2,2,2,2)], x, y)
    U = z*zb; V = (1-z)*(1-zb)
    h0 = 6*U**2*((V-U+1)*d3333 + U*d3322 - d2222)
    h2 = 6*U**2*((U+V-1)*d3333 + d3232 - d2222)
    h1 = 6*U**2*((U-V+1)*d3333 + d3223 - d2222)
    p0,_,_ = ev(DI.PREP[((0,0),'P0')], x, y); p2,_,_ = ev(DI.PREP[((0,0),'P2')], x, y); s,_,_ = ev(DI.PREP[((0,0),'S')], x, y)
    print((x,y), 'DKS (h0-h2)/(B00: P0-P2) =', (h0-h2)/(p0-p2), ' h1 ratio =', h1/(-s/2), ' h0 ratio=', h0/(p0+s/2))
