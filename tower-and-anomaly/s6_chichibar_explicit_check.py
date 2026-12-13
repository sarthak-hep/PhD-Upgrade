"""
Coefficient of chi*chibar in f (small-chi OPE; = lambda_{D2,D2}/9 by eqs. (1)-(2) of the Regge-growth report).
Two independent evaluations for each B_{a,b}:
 (i)  explicit: f(chi)/|chi|^2 at |chi| = 1e-12 (several angles), from the exact B_{a,b} (beval)
 (ii) Mellin: residue at s^ = 0 of eq. (10) of the Witten-diagrams report, then V = 1:
      c[M] = int dr/(2 pi i) G(r)G(r+1)G(1-r)G(2-r) M(0, 1-r, r),  Re r = 1/3  (mpmath quadrature)
"""
import sys
sys.path.insert(0, '/home/claude/scripts')
import mpmath as mp
import beval
mp.mp.dps = 30
KEYS = [(0,0),(1,0),(0,1),(2,0),(1,1),(3,0),(0,2)]

def Mhat(a, b, s, t, r):
    tot = 0
    for i in range(a+1):
        for j in range(a+1-i):
            k = a - i - j
            tot += mp.factorial(a)/(mp.factorial(i)*mp.factorial(j)*mp.factorial(k)) * \
                   mp.rf(s, j)*mp.rf(s+1, j+b)*mp.rf(r, k)*mp.rf(r+1, k+b)*mp.rf(t, i)*mp.rf(t+1, i+b)
    return tot

def c_mellin(a, b):
    f = lambda y: (lambda r: mp.gamma(r)*mp.gamma(r+1)*mp.gamma(1-r)*mp.gamma(2-r)*Mhat(a, b, 0, 1-r, r))(mp.mpf(1)/3 + 1j*y)
    return mp.quad(f, [-mp.inf, -20, 0, 20, mp.inf])/(2*mp.pi)

res = {}
for (a, b) in KEYS:
    vals = []
    for th in ['0.3', '1.1', '2.5']:
        x = mp.mpf('1e-12')*mp.cos(mp.mpf(th)); y = mp.mpf('1e-12')*mp.sin(mp.mpf(th))
        v = beval.eval_all(mp.nstr(x, 40), mp.nstr(y, 40), prec=3000, keys=[(a, b)])[(a, b)]
        vals.append(complex(v.real.mid().str(30, radius=False).replace(' ', '')) if False else float(v.real.mid())/float(x*x+y*y))
    cm = c_mellin(a, b)
    res[(a, b)] = cm.real
    print(f"B{a}{b}: explicit f/|chi|^2 at |chi|=1e-12: {vals};  Mellin c = {mp.nstr(cm.real, 20)}  identify: {mp.identify(cm.real)}")
H = {'H11': {(0,0):-6,(1,0):5}, 'H13': {(0,0):-18,(1,0):5,(0,1):5}, 'H15': {(0,0):132,(1,0):-230,(2,0):35},
     'H17': {(0,0):-162,(1,0):-15,(1,1):35}, 'H19(1)': {(0,0):1632,(1,0):-2160,(3,0):35}, 'H19(2)': {(0,0):-1788,(1,0):590,(0,2):35}}
for n, c in H.items():
    print(n, 'chi chibar coefficient =', mp.nstr(sum(cc*res[k] for k, cc in c.items()), 15))
