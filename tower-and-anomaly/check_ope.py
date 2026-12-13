"""Check the reconstructed block sum in AnomalousTree.nb using exact fractions.

Run with Python 3.9 or later. The calculation needs only the standard library.
Expand the seven contact functions directly from the scalar box. Match the
coefficient of log(x y) first, then the regular term, at each pair of weights.
Only after solving do we compare with the rules saved at k = 20 and p = q = 6.
This finite check does not establish the expansion at arbitrary weights.
"""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from math import comb


ORDER = 6
COLUMNS = ("f7", "c13", "c15", "c17", "c19a", "c19b")

# The 29 saved rules. Columns follow COLUMNS. D denotes the protected block.
# Opposite orientations of a mixed pair share one coefficient.
SAVED = """
a1[D,D]     -9 0 0 0 0 0
a1[D,3]     0 12/35 72/35 348/35 16992/385 1152/35
a1[D,5]     0 0 160/77 -80/77 3840/91 80/77
a1[2,2]     -121/100 -1011/1225 1756366/11025 -287439/1225 1490052752/444675 340714/1225
a1[2,4]     0 1789/1029 14169550/124509 -87299/3773 1787944836/637637 2308157/11319
a1[2,6]     0 0 49012850/6073353 2625/1573 59673500/184041 -4375/4719
a1[3,3]     -52/1225 -74944/11025 1236374912/444675 -1806476512/444675 5547822137408/75150075 468928/75
a1[3,5]     0 524000/160083 5044463552/9018009 -1050821536/9018009 202311889856/9018009 -92867408/693693
a1[4,2]     0 1789/1029 14169550/124509 -87299/3773 1787944836/637637 2308157/11319
a1[4,4]     937/1372 -2213500/290521 322646953000/49098049 -495379301250/49098049 13449175979900/49098049 891093232500/49098049
a1[4,6]     0 3913625/8097804 14527571725/28342314 402954775/2699268 21948474479650/455051597 -3578493550/2024451
a1[5,3]     0 524000/160083 5044463552/9018009 -1050821536/9018009 202311889856/9018009 -92867408/693693
a1[5,5]     64948/160083 3286000/3864861 96947279200/27054027 -4491965200/693693 2966080139504000/7818613803 393326290400/27054027
a1[6,2]     0 0 49012850/6073353 2625/1573 59673500/184041 -4375/4719
a1[6,4]     0 3913625/8097804 14527571725/28342314 402954775/2699268 21948474479650/455051597 -3578493550/2024451
a1[6,6]     13031075/97173648 784929775/133613766 -48203011088575/19307189187 2862217462475/990112266 1279856597736070550/6969895296507 -47788973859200/19307189187
gamma[2,2]  -6/5 -12/35 2008/35 -2988/35 454848/385 3288/35
gamma[2,4]  0 20/7 10600/77 -60/7 290880/91 2360/7
gamma[2,6]  0 0 11200/143 0 33600/13 0
gamma[3,3]  -30/7 -80/7 277920/77 -405120/77 87908160/1001 7560
gamma[3,5]  0 500/11 677400/143 -158700/143 21667200/143 35400/11
gamma[4,2]  0 20/7 10600/77 -60/7 290880/91 2360/7
gamma[4,4]  -10 -10000/77 66796000/1001 -99444000/1001 2137232000/1001 163167000/1001
gamma[4,6]  0 49000/143 8537200/143 -852600/143 7208107200/2431 -6154400/143
gamma[5,3]  0 500/11 677400/143 -158700/143 21667200/143 35400/11
gamma[5,5]  -210/11 -122500/143 93261000/143 -11140500/11 72940896000/2431 261177000/143
gamma[6,2]  0 0 11200/143 0 33600/13 0
gamma[6,4]  0 49000/143 8537200/143 -852600/143 7208107200/2431 -6154400/143
gamma[6,6]  -420/13 -576240/143 10367325920/2431 -1308641040/187 13660619071680/46189 33334331520/2431
"""


# Series keys (i, j, l) stand for x^i y^j log(x y)^l. Negative powers may
# occur during differentiation. The contact prefactors cancel them.
def nonzero(series):
    return {key: value for key, value in series.items() if value}


def combine(*terms):
    result = defaultdict(Q)
    for weight, series in terms:
        for key, value in series.items():
            result[key] += weight * value
    return nonzero(result)


# Polynomial factors are lists of (x power, y power, coefficient).
U = [(1, 1, 1)]
V = [(0, 0, 1), (1, 0, -1), (0, 1, -1), (1, 1, 1)]
E = [(0, 0, 2), (1, 0, -1), (0, 1, -1), (1, 1, 2)]  # 1 + U + V


def multiply(series, polynomial):
    result = defaultdict(Q)
    for (i, j, ell), value in series.items():
        for a, b, c in polynomial:
            result[i + a, j + b, ell] += c * value
    return nonzero(result)


def derivative(series, variable):
    """Differentiate in U = x y or V = (1-x)(1-y) by the chain rule."""
    # The numerator is antisymmetric. Only d/dU differentiates the log.
    numerator = defaultdict(Q)
    for (i, j, ell), value in series.items():
        numerator[i, j, ell] += (i - j if variable == "U" else j - i) * value
        if variable == "U":
            numerator[i - 1, j, ell] -= i * value
            numerator[i, j - 1, ell] += j * value
            if ell:
                numerator[i - 1, j, 0] -= value
                numerator[i, j - 1, 0] += value

    # Divide each pair (x^i y^j - x^j y^i) by (x-y) as a finite sum.
    result = defaultdict(Q)
    for (i, j, ell), value in numerator.items():
        if numerator.get((j, i, ell), 0) != -value:
            raise ValueError("The contact series lost exchange symmetry")
        for m in range(i - j):
            result[i - 1 - m, j + m, ell] += value
    return nonzero(result)


def contacts(cutoff):
    """Build the six columns of the tree-level ansatz from seven contacts."""
    # In the box integral, the divided differences of 2 Li2 and log(1-x)
    # contribute 2/n^2 and -1/n at each monomial of total degree n-1.
    box = {
        (i, n - 1 - i, ell): Q(-1, n) if ell else Q(2, n * n)
        for n in range(1, cutoff + 1)
        for i in range(n)
        for ell in (0, 1)
    }

    @cache
    def dbar(a, b):
        if a:
            g = derivative(dbar(a - 1, b), "U")
            return combine((b + 2, g), (1, multiply(derivative(g, "U"), U)))
        seed = dbar(0, b - 1) if b else box
        g = derivative(derivative(seed, "V"), "U")
        return combine(
            (3 * (b + 1), g),
            (1, multiply(derivative(g, "U"), U)),
            (1, multiply(derivative(g, "V"), V)),
        )

    def contact(a, b):
        series = dbar(a, b)
        for factor in [U] * (b + 2) + [V] * (b + 1) + [E] * a:
            series = multiply(series, factor)
        return {k: v for k, v in series.items() if max(k[:2]) <= ORDER}

    b00, b10 = contact(0, 0), contact(1, 0)
    return {
        "f7": combine((-3, b00)),
        "c13": combine((-18, b00), (5, b10), (5, contact(0, 1))),
        "c15": combine((132, b00), (-230, b10), (35, contact(2, 0))),
        "c17": combine((-162, b00), (-15, b10), (35, contact(1, 1))),
        "c19a": combine((1632, b00), (-2160, b10), (35, contact(3, 0))),
        "c19b": combine((-1788, b00), (590, b10), (35, contact(0, 2))),
    }


def catalan(h):
    return comb(2 * h, h) // (h + 1)


def free_weight(h, k):
    """Weight one labels D. Allowed long weights start at two."""
    if h == k == 1:
        return Q(18)
    if min(h, k) == 1:
        r = max(h, k)
        return Q(6 * (r - 1), catalan(r))
    return Q(2 * (h - 1) * (k - 1), catalan(h) * catalan(k))


@cache
def block(h, power):
    """Return the Taylor coefficient and its regular weight derivative.

    Differentiate the normalisation and Pochhammer factors here. The
    derivative of the leading z^h contributes log(z) separately.
    """
    value = Q(1, 3 if h == 1 else h - 1)
    slope = Q(0) if h == 1 else Q(-1, h - 1)
    for n in range(power - h):
        value *= Q((h + n) * (h + 1 + n), (2 * h + 2 + n) * (n + 1))
        if h != 1:
            slope += Q(1, h + n) + Q(1, h + 1 + n) - Q(2, 2 * h + 2 + n)
    return value, value * slope


def channels():
    """Even spin requires equal parity. Include both orientations."""
    for h in range(1, ORDER + 1):
        for k in range(1, ORDER + 1):
            if (h + k) % 2 == 0:
                yield h, k, free_weight(h, k)


def check_free():
    """Recover 1 + x y + x y / ((1-x)(1-y)) including the identity."""
    actual = defaultdict(Q, {(0, 0): Q(1)})
    for h, k, weight in channels():
        for i in range(h, ORDER + 1):
            for j in range(k, ORDER + 1):
                actual[i, j] += weight * block(h, i)[0] * block(k, j)[0]
    expected = {(i, j): 1 for i in range(1, ORDER + 1) for j in range(1, ORDER + 1)}
    expected.update({(0, 0): 1, (1, 1): 2})
    if actual != expected:
        raise ArithmeticError("Free correlator mismatch")


def recover(series):
    """Solve for the smallest remaining powers and subtract their full blocks."""
    left = defaultdict(Q, series)
    rules = {}
    for h, k, weight in channels():
        x0, dx0 = block(h, h)
        y0, dy0 = block(k, k)
        # Each chiral weight shifts by gamma, giving gamma * log(x y).
        gamma = left[h, k, 1] / (weight * x0 * y0)
        change = (left[h, k, 0] - gamma * weight * (dx0 * y0 + x0 * dy0)) / (x0 * y0)
        if min(h, k) == 1:
            if gamma:
                raise ArithmeticError("Unexpected logarithm in a protected channel")
            r = max(h, k)
            key = f"a1[D,{r if r > 1 else 'D'}]"
            if key in rules and rules[key] != change:
                raise ArithmeticError(f"Mixed orientations disagree for {key}")
        else:
            rules[f"gamma[{h},{k}]"] = gamma
            key = f"a1[{h},{k}]"
        rules[key] = change
        for i in range(h, ORDER + 1):
            x, dx = block(h, i)
            for j in range(k, ORDER + 1):
                y, dy = block(k, j)
                left[i, j, 1] -= gamma * weight * x * y
                left[i, j, 0] -= change * x * y + gamma * weight * (dx * y + x * dy)
    if nonzero(left):
        raise ArithmeticError(f"Unmatched coefficient at {next(iter(nonzero(left)))}")
    return rules


def main():
    check_free()
    print("Free correlator matches through degree 6 in each variable.")
    series = contacts(28)
    if series != contacts(34):
        raise ArithmeticError("Contact expansion changed at higher cutoff")

    expected = {}
    for line in SAVED.strip().splitlines():
        key, *values = line.split()
        if key in expected or len(values) != len(COLUMNS):
            raise ValueError(f"Malformed saved rule for {key}")
        expected[key] = list(map(Q, values))

    for index, name in enumerate(COLUMNS):
        rules = recover(series[name])
        if rules.keys() != expected.keys() or len(rules) != 29:
            raise ArithmeticError(f"{name} has a different set of rules")
        for key, actual in rules.items():
            target = expected[key][index]
            if actual != target:
                raise ArithmeticError(f"{name} {key} gave {actual}, expected {target}")
        print(f"{name:4}  All 29 rules match. Logarithmic and regular residuals vanish.")


if __name__ == "__main__":
    main()
