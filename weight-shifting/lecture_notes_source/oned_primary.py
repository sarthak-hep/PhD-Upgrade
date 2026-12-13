"""Primaries in W (x) V_Delta for sl(2): [L_m, L_n] = (m-n) L_{m+n}, L_1|D> = 0, L_0|D> = D|D>.
W = spin-1/2:  L_0 w_pm = +-1/2 w_pm,  L_{-1} w_- = w_+,  L_1 w_+ = alpha w_-.  Find alpha and the primary of weight D+1/2."""
import sympy as sp
D, al, c = sp.symbols('Delta alpha c')
# W matrices in basis (w_+, w_-)
L0 = sp.Matrix([[sp.Rational(1, 2), 0], [0, -sp.Rational(1, 2)]])
Lm = sp.Matrix([[0, 1], [0, 0]])          # L_{-1}: w_- -> w_+
Lp = sp.Matrix([[0, 0], [al, 0]])         # L_{1}:  w_+ -> alpha w_-
sol_al = sp.solve(list(Lp*Lm - Lm*Lp - 2*L0), al)
print("alpha =", sol_al)
# V_Delta truncated: basis |D>, L_{-1}|D>; L_1 L_{-1}|D> = 2 D |D>
# state  w_+ (x) |D>  +  c  w_- (x) L_{-1}|D>;  apply L_1 (x) 1 + 1 (x) L_1, collect coefficient of w_- (x) |D>
coef = sol_al[al] * 1 + c * 2 * D
print("primary condition:", sp.Eq(coef, 0), " => c =", sp.solve(coef, c))
