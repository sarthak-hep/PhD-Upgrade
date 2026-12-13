import sympy as sp
def spin_mats(j):
    j = sp.nsimplify(j); ms = [j - k for k in range(int(2 * j) + 1)]
    n = len(ms); Jz = sp.diag(*ms); Jp = sp.zeros(n)
    for a in range(n):
        for b in range(n):
            if ms[a] == ms[b] + 1:
                Jp[a, b] = sp.sqrt(j * (j + 1) - ms[b] * (ms[b] + 1))
    return {'3': Jz, 'p': Jp, 'm': Jp.T}, ms
