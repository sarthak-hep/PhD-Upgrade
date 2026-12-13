# Library part of the DGTZ check script (research notes); bivariate Taylor series of Dbar functions.
# Fast numerical checks of DGTZ (arXiv:2004.04562) formulas via bivariate truncated Taylor series.
import mpmath as mp
mp.mp.dps = 40
M = 7
class S:
    def __init__(s, c=None):
        s.c = c if c is not None else [[mp.mpf(0)]*(M+1) for _ in range(M+1)]
    @staticmethod
    def const(v):
        r = S(); r.c[0][0] = mp.mpmathify(v); return r
    def __add__(s,o):
        o = o if isinstance(o,S) else S.const(o)
        r = S(); 
        for i in range(M+1):
            for j in range(M+1-i): r.c[i][j] = s.c[i][j]+o.c[i][j]
        return r
    __radd__ = __add__
    def __neg__(s): return s*(-1)
    def __sub__(s,o): return s + (-1)*(o if isinstance(o,S) else S.const(o))
    def __rsub__(s,o): return (-1)*s + o
    def __mul__(s,o):
        if not isinstance(o,S):
            r = S()
            for i in range(M+1):
                for j in range(M+1-i): r.c[i][j] = s.c[i][j]*o
            return r
        r = S()
        for i1 in range(M+1):
            for j1 in range(M+1-i1):
                a = s.c[i1][j1]
                if a == 0: continue
                for i2 in range(M+1-i1-j1):
                    for j2 in range(M+1-i1-j1-i2):
                        r.c[i1+i2][j1+j2] += a*o.c[i2][j2]
        return r
    __rmul__ = __mul__
    def inv(s):
        # 1/(c0 + h) = sum (-h)^n / c0^{n+1}
        c0 = s.c[0][0]; h = s - c0
        r = S.const(0); p = S.const(1)
        for n in range(M+1):
            r = r + p*(1/c0**(n+1))*((-1)**n)
            p = p*h
        return r
    def __truediv__(s,o):
        if not isinstance(o,S): return s*(1/mp.mpmathify(o))
        return s*o.inv()
    def __rtruediv__(s,o): return s.inv()*o
    def dx(s):
        r = S()
        for i in range(M):
            for j in range(M-i): r.c[i][j] = (i+1)*s.c[i+1][j]
        return r
    def dxb(s):
        r = S()
        for i in range(M):
            for j in range(M-i): r.c[i][j] = (j+1)*s.c[i][j+1]
        return r
    def val(s): return s.c[0][0]

def uni(coeffs, var):
    r = S()
    for n,cn in enumerate(coeffs[:M+1]):
        if var==0: r.c[n][0] = cn
        else: r.c[0][n] = cn
    return r
def logser(z0): return [mp.log(z0)] + [(-1)**(n-1)/(n*z0**n) for n in range(1,M+1)]
def log1mser(z0): return [mp.log(1-z0)] + [-1/(n*(1-z0)**n) for n in range(1,M+1)]
def li2ser(z0):
    A = [-c for c in log1mser(z0)]           # -log(1-z)
    B = [(-1)**n/z0**(n+1) for n in range(M+1)]  # 1/z
    g = [sum(A[k]*B[n-k] for k in range(n+1)) for n in range(M+1)]
    return [mp.polylog(2,z0)] + [g[n-1]/n for n in range(1,M+1)]

def build(x0, xb0):
    X = uni([x0, 1], 0); XB = uni([xb0, 1], 1)
    lx, lxb = uni(logser(x0),0), uni(logser(xb0),1)
    l1x, l1xb = uni(log1mser(x0),0), uni(log1mser(xb0),1)
    L2x, L2xb = uni(li2ser(x0),0), uni(li2ser(xb0),1)
    U = X*XB; V = (1-X)*(1-XB)
    Phi = ((lx+lxb)*(l1x-l1xb) + 2*L2x - 2*L2xb)/(X-XB)
    def dU(f): return ((1-X)*f.dx() - (1-XB)*f.dxb())/(XB-X)
    def dV(f): return (X*f.dx() - XB*f.dxb())/(XB-X)
    D = {}
    D['1111'] = Phi
    D['2211'] = -dU(Phi)
    D['2222'] = -1*D['2211'] - U*dU(D['2211'])
    D['3322'] = -dU(D['2222'])
    D['3232'] = 2*D['2222'] + U*dU(D['2222']) + V*dV(D['2222'])
    D['3223'] = -1*(V*dV(D['2222']))
    D['3333'] = -1*D['3322'] - U*dU(D['3322'])
    D2312 = 2*D['2211'] + U*dU(D['2211']) + V*dV(D['2211'])
    D['2422a'] = -dV(D2312)
    D1212 = Phi + U*dU(Phi) + V*dV(Phi)
    D['2422b'] = -dU(-dV(D1212))
    # extra for symmetry check: 2233 = (D3+D4-S - U dU) Dbar_2222 with S=4 -> 0
    D['2233'] = -1*(U*dU(D['2222']))
    return X, XB, U, V, D

pi4 = mp.pi**4
def pieces(x0, xb0, Nval=1):
    X, XB, U, V, D = build(x0, xb0)
    # G = A + sigma*B + tau*C + (alpha-alphab)*E
    A = (-96*Nval/pi4)*U*U*((U-1-V)*D['3333'] - U*D['3322'] + D['2222'])
    B = (-96*Nval/pi4)*U*U*((1-U-V)*D['3333'] - D['3232'] + D['2222'])
    C = (-96*Nval/pi4)*U*U*((V-1-U)*D['3333'] - D['3223'] + D['2222'])
    E = (-72*Nval/pi4)*U*U*(X-XB)*D['3333']
    # disconnected
    Ad = S.const(16*Nval**2/pi4); Bd = (16*Nval**2/pi4)*U*U; Cd = (16*Nval**2/pi4)*U*U/(V*V)
    return X, XB, U, V, D, (A,B,C,E), (Ad,Bd,Cd,S.const(0))

def WI_hol(P, x0, ab, cE=1, cEven=1):
    A,B,C,E = P
    al = 1/x0
    G_dx = cEven*(A.dx().val() + al*ab*B.dx().val() + (1-al)*(1-ab)*C.dx().val()) + cE*(al-ab)*E.dx().val()
    G_da = cEven*(ab*B.val() - (1-ab)*C.val()) + cE*E.val()
    return -mp.mpf(1)/2*x0*G_dx + al*G_da
def WI_antihol(P, xb0, a, cE=1, cEven=1):
    A,B,C,E = P
    abv = 1/xb0
    G_dxb = cEven*(A.dxb().val() + a*abv*B.dxb().val() + (1-a)*(1-abv)*C.dxb().val()) + cE*(a-abv)*E.dxb().val()
    G_dab = cEven*(a*B.val() - (1-a)*C.val()) - cE*E.val()
    return -mp.mpf(1)/2*xb0*G_dxb + abv*G_dab

