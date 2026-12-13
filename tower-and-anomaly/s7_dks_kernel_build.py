"""
Build, exactly (python-flint), the R-symmetry channel combinations entering the Drukker-Kong-Sakkas
curvature identity for each B_{a,b}:
  G = (1 - z d + a z^2 d)(1 - zb db + ab zb^2 db) f,  a = 1/zeta,
  G = h0 + (1-a)(1-ab) h1 + a ab h2 + (a - ab) h     (user's decomposition, Regge report eq. 4-5)
  =>  P0 := (1 - z d)(1 - zb db) f = h0 + h1
      P2 := z^2 zb^2 d db f        = h1 + h2
      h1  = -(A + Ab)/2,  A = z^2 d (1 - zb db) f,  Ab = zb^2 db (1 - z d) f
"""
import sys, pickle, time
sys.path.insert(0, '/home/claude/scripts')
import dbar_flint as DF
Z, ZB, ONE = DF.Z, DF.ZB, DF.ONE

def neg(F):
    return F.mulpoly(-ONE)

def build(a, b):
    F = DF.B_ab(a, b)
    Fz = DF._d(F, 0); Fzb = DF._d(F, 1); Fzzb = DF._d(Fz, 1)
    # P0 = F - z Fz - zb Fzb + z zb Fzzb
    P0 = F + Fz.mulpoly(-Z) + Fzb.mulpoly(-ZB) + Fzzb.mulpoly(Z*ZB)
    P2 = Fzzb.mulpoly(Z*Z*ZB*ZB)
    # A = z^2 (Fz - zb Fzzb); Ab = zb^2 (Fzb - z Fzzb)
    A = Fz.mulpoly(Z*Z) + Fzzb.mulpoly(-(Z*Z*ZB))
    Ab = Fzb.mulpoly(ZB*ZB) + Fzzb.mulpoly(-(ZB*ZB*Z))
    S = (A + Ab)          # h1 = -S/2
    return {'P0': DF.to_store(P0.reduce()), 'P2': DF.to_store(P2.reduce()), 'S': DF.to_store(S.reduce())}

if __name__ == '__main__':
    out = {}
    for ab in [(0,0),(1,0),(0,1),(2,0),(1,1),(3,0),(0,2)]:
        t0 = time.time()
        out[ab] = build(*ab)
        print(ab, {k: v['E'] for k, v in out[ab].items()}, f"{time.time()-t0:.1f}s", flush=True)
    with open('/home/claude/scripts/dks_store.pkl', 'wb') as fh:
        pickle.dump(out, fh)
