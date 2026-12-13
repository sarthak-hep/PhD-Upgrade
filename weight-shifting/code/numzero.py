import random, bk
def is_zero_num(g, extra=None, trials=3, seed=0):
    """Exact zero test after substituting random rationals (integers for symbols in `extra`)."""
    rng = random.Random(seed)
    syms = set()
    for c in g.t.values():
        syms |= set(bk.sympify(c).free_symbols)
    for _ in range(trials):
        sub = {}
        for s in syms:
            if extra and str(s) in extra:
                sub[s] = bk.Integer(rng.choice(extra[str(s)]))
            else:
                sub[s] = bk.Rational(rng.randint(-9, 9) or 1, rng.randint(1, 5))
        for c in g.t.values():
            v = bk.expand(bk.sympify(c).subs(sub))
            if v != 0:
                return False
    return True
