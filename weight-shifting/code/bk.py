"""Coefficient backend: SymEngine (fast) with a SymPy fallback."""
try:
    import symengine as _se
    Symbol, Rational, Integer = _se.Symbol, _se.Rational, _se.Integer
    sympify = _se.sympify
    def expand(x): return _se.expand(x)
    def diff(x, v): return _se.diff(x, v)
    def iszero(x): return _se.expand(x) == 0
    BACKEND = "symengine"
except ImportError:
    import sympy as _sp
    Symbol, Rational, Integer, sympify = _sp.Symbol, _sp.Rational, _sp.Integer, _sp.sympify
    def expand(x): return _sp.expand(x)
    def diff(x, v): return _sp.diff(x, v)
    def iszero(x): return _sp.expand(x) == 0
    BACKEND = "sympy"
