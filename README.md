# Wilson surfaces and the conformal bootstrap

**Sarthak Talukdar** · Theoretical Physics, King’s College London · [Research portfolio](PORTFOLIO.md) · [Worked example](docs/monodromy.md)

[Notebook guide](#notebook-guide) · [AI review pilot](verification/) · [Research code and lecture notes](#research-code-and-lecture-notes) · [Running the notebooks](#running-the-notebooks)

How much can symmetry tell us about four excitations on a Wilson surface? The ten Mathematica notebooks in this directory accompany my MPhil-to-PhD upgrade report. They cover the first 18 months of my work on the displacement multiplet in six-dimensional $\mathcal{N}=(2,0)$ theory.

![The same four labelled insertions paired as 12 and 34, 13 and 24, or 14 and 23.](docs/channels.svg)

Each pairing gives a different way to expand the same four-point function. Crossing relates the expansions. Short-distance limits and integral identities then help distinguish solutions that obey the same symmetry constraints.

## How I check AI-assisted calculations

I first solved a crossing equation by hand and used it to guide AI through the remaining equations. Substitution checked that the equations held. To decide which solutions could describe the system, I brought in [two additional physical measurements](tower-and-anomaly/).

For the one-loop problem, I could not verify the interaction terms AI proposed. A symmetry identity let me isolate the part of the calculation that mattered and reduce it to two diagrams. I then used AI to implement the action and checked the leading terms against published results.

The [scientific review pilot](verification/) turns a related question into a test. If a calculation reproduces one result exactly, can a reviewer spot a second result that the same code gets wrong? It includes a [worked example](verification/#one-error-two-checks), the original prompts, saved responses and executable checks.

## Notebook guide

Each notebook opens with a physics question and includes explanations alongside the calculation. The order below follows the argument. Each file has its own definitions.

| Stage | What to look for |
| --- | --- |
| [1–3 · Symmetry and superblocks](#symmetry-and-superblocks) | Two ways to determine which ordinary conformal blocks belong together. |
| [4–5 · The tree-level answer](#the-tree-level-answer) | How a known membrane calculation suggests a function basis and how an integral fixes the last coefficient. |
| [6–8 · Families of solutions and operator data](#families-of-solutions-and-operator-data) | Which candidate solutions coincide, which survive further tests and what each predicts. |
| [9–10 · Functions and equations at one loop](#functions-and-equations-at-one-loop) | How to handle a failed symbolic test and set up crossing with elliptic integrals. |

### Symmetry and superblocks

#### 1. [characters.nb](characters.nb) · How do representations split?

A character records the weights of a representation and their multiplicities. I multiply characters to decompose tensor products and restrict them to subgroups to find branching rules. For a quick check, evaluate `sl2productexpand[{2}, {2}]`. The result has labels 0, 2 and 4, so the dimensions add up to $1+3+5=9$.

The last two sections follow a six-dimensional representation of $SU(4)$ through two restrictions. `branchsu4tosp4[0,1,0]` gives a singlet and a five-dimensional representation. Then `branchsp4tosu2su2[0,1]` splits the five into a singlet and a doublet under each of the two $SU(2)$ factors. The dimension count is $6=1+1+4$.

#### 2. [allaboutosp42.nb](allaboutosp42.nb) · How does supersymmetry act?

I represent each insertion by a $3 \times 3$ supermatrix. Multiplication and differentiation must track the signs that appear when two anticommuting coordinates change order. I check the inverse on both sides, construct the four-point cross-ratio matrix and switch off the odd coordinates. Its diagonal then reads $\chi,\chi,\zeta$, with $\chi$ the spacetime cross-ratio and $\zeta$ the internal one.

The remaining cells test the generators on two- and three-point functions, check their graded commutators and calculate the separate contributions to the quadratic Casimir acting on the first pair of insertions. The [Ward identity scripts](surface-defect-ward/) give another way to explore the symmetry checks.

#### 3. [Superblocks.nb](Superblocks.nb) · Which operators contribute together?

A superblock collects the contribution of one exchanged supermultiplet. I first expand it in one-dimensional conformal blocks and Legendre polynomials. Matching the Casimir equation fixes their relative coefficients. In the short multiplet, the weight-three block carries a factor of $1/5$ relative to the weight-two term.

The second derivation uses the Ward identity to express the answer through a single function of $\chi$. I solve the resulting equations for identity, short and long exchange. The last cell applies the reconstruction twice, once for each chirality, and subtracts the free four-point function. The saved difference is zero.

<details>
<summary>Checking the Casimir sign when moving between the two notebooks</summary>

In the superspace notebook, `Cas2pt` subtracts `QSPart + QtStPart`. Its final cells also display the projection of this sum separately as `Supersymm`. In the block notebook, `Cas` uses the sign of that displayed expression. The block calculation has a direct check. Expand $(\zeta-\chi)(\mathrm{Cas}-2)G_{B_2}$ at small $\chi$. The coefficient of $\chi^3$ is $2\zeta(5a-1)$, where $a$ denotes `a[1]`. Setting it to zero gives $a=1/5$. Reversing the sign instead leaves a nonzero term $-8(\zeta-2)\chi^2$ for generic $\zeta$. Both original definitions are preserved.

</details>

### The tree-level answer

#### 4. [D functions.nb](D%20functions.nb) · Which functions belong in the ansatz?

Starting from the contact integral `D1111`, I differentiate with respect to $U=\chi\bar\chi$ and $V=(1-\chi)(1-\bar\chi)$ to generate the higher D-functions in the [membrane calculation](https://arxiv.org/abs/2004.04562). Setting each internal cross-ratio equal to its spacetime counterpart gives a reduced function. Applying the Ward operator `Op` in both chiralities reconstructs the disconnected and tree-level correlators.

I then separate rational terms, logarithms and dilogarithms. The weight-two combination `2 Li2M + LChiP LOneM` equals twice the function labelled `B[2,1]` in the next notebook. This is how the known answer informs the choice of functions for the bootstrap.

#### 5. [treeboot.nb](treeboot.nb) · What fixes the normalisation?

I keep the function basis and replace the known rational prefactors with unknown polynomials over $(\chi-\bar\chi)^7$. Permuting the four points gives linear equations for those polynomials. Short-distance behaviour and regularity at $\chi=\bar\chi$ leave one undetermined coefficient in `ftree1free`.

For the last step, write $\lambda$ for `lambda[D2,D2,1]`. The integral identity fixes $\pi\lambda/18=-\pi/2$, hence $\lambda=-9$. The leading coefficient of $\chi\bar\chi$ must therefore be $\lambda/9=-1$. The series gives $-a_0[4,3]/120$, explaining the final substitution `a0[4,3] -> 120`.

### Families of solutions and operator data

#### 6. [tower.nb](tower.nb) · Does a larger ansatz produce a new solution?

I vary the denominator $(\chi-\bar\chi)^k(UV)^q$ and solve the crossing and braiding equations with `cbrules[k,q]`. The three examples at $k=2$ illustrate a redundancy. Raising $q$ from zero to one or two produces the same factor of $(UV)^q$ in every numerator. It cancels against the denominator, leaving the same family after relabelling the coefficients. The $k=3$ examples show how the allowed polynomial structures change with parity.

#### 7. [OPEIntegralTree.nb](OPEIntegralTree.nb) · Which solutions survive additional constraints?

Here $x$ and $y$ denote the spacetime cross-ratios. I remove spurious poles at $x=y$ and impose the operator product expansion (OPE) near the origin. For $q=0$ the first seven trials vanish. The first nonzero example occurs at $k=7$, where the integrated constraint fixes the coefficient of $xy$ without a logarithm to $-1$. This agrees with the normalisation in `treeboot.nb`.

The next test fixes the coefficient of $x^2 y^2 \log(xy)$ to $-3/5$. The saved anomaly calculations give `a[0,1,2] -> 2880` at $k=9$ and $10$. At $k=11$, `a[0,2,2]` remains free. The [anomaly scripts](tower-and-anomaly/) explore the same problem using two observables on seven basis functions.

#### 8. [AnomalousTree.nb](AnomalousTree.nb) · What changes in the spectrum?

A change in a scaling dimension produces a logarithm because $x^{h+\epsilon\gamma}=x^h(1+\epsilon\gamma\log x+\cdots)$. I match the logarithmic terms first to isolate shifts in the dimensions, then use the regular terms to determine corrections to the OPE coefficients.

At $k=20$ the saved solution includes five deformations. The protected coefficient `a1["D","D"]` remains $-9$ for all five. Setting their coefficients to zero gives `gamma[2,2] = -6/5` per chiral weight. The sum gives $-12/5$, also obtained by the [independent Ward calculation](surface-defect-ward/W6c_twisted_unmixing.py).

The original notebook called `OPE` without defining it. The annotated copy includes a reconstructed block sum. An [independent check with exact fractions](tower-and-anomaly/check_ope.py) recovers all 29 stored rules through sixth order in each variable for the base solution and the five deformations.

### Functions and equations at one loop

#### 9. [SVHPLs till weight4.nb](SVHPLs%20till%20weight4.nb) · Do the functions return to their original values?

I construct 31 single-valued harmonic polylogarithms across weights zero to four, including the constant. The test continues the two variables around zero and one in opposite directions. At weight four, `singleValuedQ` initially reports `False` for two of the 16 entries. Inspecting the residuals for `B[4,1]` and `B[4,3]` reveals a simplification that Mathematica missed. [Euler’s dilogarithm identity](docs/monodromy.md) reduces both residuals to zero.

#### 10. [one-loop crossing.nb](one-loop%20crossing.nb) · How do elliptic terms transform?

I combine 15 ordinary terms through weight three with three channel images of an elliptic integral and their three derivatives. Keeping the integrals unevaluated lets me work with 21 symbolic terms. For example, crossing exchanges `el1` and `el2`. The chain rule gives the minus sign in `del1 -> -del2`.

After clearing denominators, `CoefficientRules` extracts equations for the unknown prefactors. Removing zeros and duplicates leaves 42 equations in the saved output. The notebook stops at this system. Its rank and a complete solution are separate questions.

## Research code and lecture notes

Each project includes a worked example, dependencies and instructions for running the checks. The Python examples run independently of the Mathematica notebooks.

| Project | Calculation to try |
| --- | --- |
| [Surface-defect Ward identities](surface-defect-ward/) | Test the two membrane interactions separately, then check that their sum satisfies the Ward identities. |
| [Towers of solutions and the defect anomaly](tower-and-anomaly/) | Compute two observables exactly and find the five directions they leave undetermined in a seven-function basis. |
| [Weight-shifting operators](weight-shifting/) | Start with a one-dimensional block, then alter a coefficient to test which tensor channels detect the error. [Read the lecture notes](weight-shifting/ws_lectures.pdf). |

The [original scripts and lecture source](https://github.com/sarthak-hep/PhD-Upgrade/tree/dd85d6d0d466de9e2aad912ffa78b26ea3fd2c80) are preserved in Git history. The current version uses local paths, separates the SymPy and FLINT caches and corrects the second sequence of raising operations in the $\bar D_{3533}$ consistency check.

## Running the notebooks

[Download the complete project](https://github.com/sarthak-hep/PhD-Upgrade/archive/refs/heads/main.zip) or open any linked notebook in Mathematica. The originals were saved in version 14.3. Use a fresh kernel for each file and evaluate the definitions in order. Symbols such as `B`, `k` and `q` have local conventions. Expand closed input groups to see long saved outputs.

- **Try the first nonzero tree solution.** In `OPEIntegralTree.nb`, evaluate the definitions through `rules`. The first line of the code below returns seven zeros. Continue through the definition of `treecorrelator` and compare the $k=7$ result.
- **Check the OPE without Mathematica.** From the repository root, run `python3 tower-and-anomaly/check_ope.py` with Python 3.9 or later. It uses only the standard library.
- **Reading saved outputs.** Results come from the original working sessions. In the tower scan, the earlier displays at $k=9,10$ already lack a parameter that the later anomaly calculation solves for. Re-evaluate both stages in one session before comparing. The [original notebooks](https://github.com/sarthak-hep/PhD-Upgrade/tree/38152ad3571f20d254f0a1f0faf023272a212f3a) preserve the exploratory cells and interrupted runs.

```mathematica
Table[ftree[x, y, i, 0] /. rules[i, 0] // Simplify, {i, 0, 6}]
(* {0, 0, 0, 0, 0, 0, 0} *)

treecorrelator[x, y, 7, 0] // Simplify
```

[Back to the notebook guide](#notebook-guide) · [Research portfolio](PORTFOLIO.md)
