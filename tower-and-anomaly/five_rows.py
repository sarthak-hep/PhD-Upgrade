"""Exact finite check of identifiability from the tree-level OPE table.

Run from this directory with Python 3.9 or later. The five columns are
H13, H15, H17, H19(1), H19(2), in the Barnes convention of Step 5.
No additional anomaly prescription is imposed.
"""
from functools import lru_cache
from itertools import combinations
from math import lcm

import check_ope as ope


def main():
    series = ope.contacts(34)
    if series != ope.contacts(28):
        raise ArithmeticError("OPE expansion changed with cutoff")
    columns = [ope.recover(series[name]) for name in ope.COLUMNS[1:]]
    responses = {key: tuple(col[key] for col in columns) for key in columns[0]}
    if len(responses) != 29 or [k for k, row in responses.items() if not any(row)] != ["a1[D,D]"]:
        raise ArithmeticError("Unexpected channels")
    # Eight reverse orientations duplicate the response of their partner.
    distinct = list(dict.fromkeys(row for row in responses.values() if any(row)))
    if len(distinct) != 20:
        raise ArithmeticError("Unexpected number of distinct responses")

    # Nonzero row scalings preserve independence. Clear denominators to
    # compute all 5x5 minors with exact integers from the standard library.
    rows = []
    for row in distinct:
        scale = lcm(*(v.denominator for v in row))
        rows.append([v.numerator * (scale // v.denominator) for v in row])

    @lru_cache(maxsize=None)
    def det(indices):
        """Use the first k columns and expand along column k."""
        k = len(indices)
        if k == 0:
            return 1
        return sum(
            (-1)**(i+k-1) * rows[r][k-1] * det(indices[:i] + indices[i+1:])
            for i, r in enumerate(indices)
        )

    total = 0
    for subset in combinations(range(len(rows)), 5):
        if det(subset) == 0:
            raise ArithmeticError(f"Dependent subset {subset}")
        total += 1
    print(f"{len(responses)} entries, {len(distinct)} distinct nonconstant responses.")
    print(f"All {total:,} five-row determinants are nonzero.")


if __name__ == "__main__":
    main()
