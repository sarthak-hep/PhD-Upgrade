# Which solutions survive the anomaly constraint?

This calculation tests a tower of candidate four-point functions on a Wilson surface. The seven functions $B_{a,b}$ studied here have symmetric reduced Mellin amplitudes. Two observables can distinguish some of their linear combinations. The first is the coefficient $c$ of $\chi\bar\chi$ in the short-distance expansion. The second is the integrated anomaly functional $L$, reported in units of $\pi$.

## An exact example

Run these scripts from this directory in a Python 3 environment with SymPy.

```bash
python -m pip install sympy
python s5_two_functionals_exact.py
python s1_mellin_and_functional.py
```

[Step 5](s5_two_functionals_exact.py) evaluates both observables using rational arithmetic. Consider $H_{11}=-6B_{0,0}+5B_{1,0}$ and $H_{13}=-18B_{0,0}+5B_{1,0}+5B_{0,1}$.

| Function | $c$ | $L/\pi$ |
| --- | ---: | ---: |
| $B_{0,0}$ | $1/3$ | $-1$ |
| $B_{1,0}$ | $2/5$ | $-1$ |
| $B_{0,1}$ | $4/5$ | $-13/5$ |
| $H_{11}$ | $0$ | $1$ |
| $H_{13}$ | $0$ | $0$ |

Both combinations have a vanishing short-distance coefficient. The anomaly distinguishes them. In this seven-dimensional basis, five independent combinations still vanish under both tests.

<details>
<summary>Verify the five remaining directions with SymPy</summary>

Run this in a Python session in the same directory. The imported script prints its values first. The columns of `C` correspond to `H11`, `H13`, `H15`, `H17` and the two `H19` solutions, in that order.

```python
from sympy import Matrix, zeros
from s5_two_functionals_exact import KEYS, Lv, cv, H

Q = Matrix([[Lv[k] for k in KEYS], [cv[k] for k in KEYS]])
C = Matrix([[h.get(k, 0) for h in H.values()] for k in KEYS])
assert Q.rank() == 2
assert C[:, 1:].rank() == 5
assert Q * C[:, 1:] == zeros(2, 5)
```

</details>

[Step 1](s1_mellin_and_functional.py) constructs the Mellin polynomials, checks permutation symmetry at $s+r+t=1$ and evaluates $L/\pi$ by a Barnes identity. Its function `eq16` records a separate finite sum for comparison. The two expressions disagree for some inputs. For example, `H13` gives $0$ by the Barnes calculation and $-10/3$ by the finite sum. The table uses the Barnes result.

## Numerical checks

[Step 4](s4_mb_functional_numeric.py) compares direct quadrature of the kernel with its gamma-function expression and tests eight Mellin moments against exact values. For example, the constant moment is $1/2$.

```bash
python -m pip install numpy scipy
python s4_mb_functional_numeric.py
```

The remaining checks need explicit position-space functions. [The FLINT builder](dbar_flint.py) raises the weights of the seed $\bar D_{1111}$ and saves the coefficients for [arbitrary-precision evaluation](beval.py). Generate the pickle caches locally. Use `B_explicit.pkl` from the FLINT builder for these checks. The [SymPy implementation](dbar_symbolic.py) writes a different representation to `B_symbolic.pkl`.

```bash
python -m pip install python-flint mpmath
python dbar_flint.py
python s2_checks_mellin_vs_explicit.py
python s3_direct_integration.py 24 32
python s6_chichibar_explicit_check.py
python s7_dks_kernel_build.py
python s7_dks_compare_explicit.py
python s7_dks_kernel_integrate.py 24 32
```

| Script | What to compare |
| --- | --- |
| [Step 2](s2_checks_mellin_vs_explicit.py) | Explicit functions and Mellin–Barnes integrals at sample points, followed by two crossing tests. |
| [Step 3](s3_direct_integration.py) | Direct integration over the complex plane against the exact anomaly values. For $B_{0,0}$ it also tests $W=L/2$. |
| [Step 6](s6_chichibar_explicit_check.py) | The short-distance limit at three angles against a Mellin residue integral. |
| Step 7 | [Build the channels](s7_dks_kernel_build.py), [compare their leading-order normalisation](s7_dks_compare_explicit.py) and [integrate the curvature kernel](s7_dks_kernel_integrate.py) of [Drukker, Kong and Sakkas](https://arxiv.org/abs/2203.17157). |

The two integer arguments set the radial and angular resolutions. Increase both and compare successive outputs to assess convergence. The exact rank statement applies only to the seven functions listed in `KEYS`.

## From the correlator to the spectrum

[AnomalousTree.nb](../AnomalousTree.nb) matches two series for the same correlator. Its original OPE sum was missing. The annotated notebook reconstructs the sum from the protected and long blocks. Run the following independent check with Python 3.9 or later from this directory.

```bash
python3 check_ope.py
```

[The script](check_ope.py) expands the contact functions with rational arithmetic. It recovers the dimension shifts from the logarithmic coefficients and the OPE corrections from the remaining terms. Only then does it compare the 29 rules with the saved output, separately for the base solution and the five deformations. The check covers powers through six in each variable.

## How many OPE entries fix the answer?

Hold the reference solution $f_7$ fixed. Vary the coefficients of $H_{13},H_{15},H_{17},H_{19}^{(1)},H_{19}^{(2)}$. These are the five directions left by the short-distance and Barnes constraints. No additional condition from `eq16` is used.

Each OPE entry in the finite expansion changes linearly in those five coefficients. Of 29 entries, the protected coefficient `a1[D,D]` is constant and eight orientations repeat a response already present. This leaves **20 distinct nonzero rows**. Nine are shifts per chiral weight and eleven are corrections to block coefficients.

```sh
python3 five_rows.py
```

[The script](five_rows.py) reconstructs the responses from the contact expansion at two cutoffs, checks that they agree, clears denominators row by row and evaluates all $\binom{20}{5}=15{,}504$ five-row determinants over the integers. Every determinant is nonzero.

Consequently any five of the 20 response rows determine the deformation. Any four leave a direction along which **each remaining distinct response changes**. If one further row were constant along that direction, the corresponding five-row determinant would vanish. The [notebook](../verification/one_check.ipynb) gives an explicit example of a surviving deformation.

This result concerns exact input data, through degree six in each variable, in this particular affine family. It does not settle physical admissibility, resolve operator mixing or bound the effects of finite precision. In the [channel selection experiment](../verification/selection/), different invertible choices amplify error by very different amounts.

[Return to the spectrum calculation](../README.md#6-reading-the-spectrum) · [Research portfolio](../PORTFOLIO.md)
