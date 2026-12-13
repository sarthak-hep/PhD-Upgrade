# Weight-shifting operators and orthosymplectic superconformal blocks

How can we change the external fields of a conformal block while keeping the exchanged operator fixed? The lectures start with a one-dimensional example and develop the construction in analytic superspace for the six-dimensional surface defect and the half-BPS Wilson line.

[Read the 19-page PDF](ws_lectures.pdf) · [LaTeX source](lecture_notes_source/ws_lectures.tex) · [Python and Wolfram Language code](code/)

I started from the [weight-shifting construction of Hansen, Heslop and Puerta Ramisa](https://arxiv.org/abs/2506.08682). The symmetries of these defects belong to a different family. In the orthosymplectic case the superspace coordinates obey a graded symmetry, which changes the derivative and its action on tensor indices. Sections 4–6 explain the construction.

## Start with a conformal block

Run the commands from this directory. The examples use Python 3, SymPy and mpmath. The [coefficient backend](code/bk.py) uses SymEngine when available.

```sh
python -m pip install sympy mpmath
python lecture_notes_source/oned_example.py
python lecture_notes_source/oned_block.py
```

In section 2, a pair of derivatives raises each of the first two external dimensions by $\tfrac12$. The exchanged dimension $\Delta$ stays fixed. The shifted block picks up the factor

$$
(\Delta_1+\Delta_2-\Delta)(\Delta_1+\Delta_2+\Delta-1).
$$

[The block calculation](lecture_notes_source/oned_block.py) compares direct differentiation with this prediction. Both supplied examples print `rel.diff = 0` at 30-digit working precision.

## Test what happens when a coefficient is wrong

In superspace, the derivative must commute with the symmetry action in the appropriate input and output representations. [The covariance test](code/check_ws_general.py) checks this on polynomial superfields. [The negative control](code/negctrl.py) adds one to a single denominator and repeats the test.

```sh
python code/check_ws_general.py 1
python code/negctrl.py
```

For $n=1$ and $\gamma=7/3$, each pair below reports **(covariant, nonzero)**. The labels give the Young diagrams of the input and output fields.

| Input | Output | Predicted coefficient | Perturbed coefficient |
| --- | --- | --- | --- |
| [2] | [3] | (True, True) | (False, True) |
| [2] | [2,1] | (True, True) | (False, True) |
| [1,1] | [1,1,1] | (True, True) | (True, True) |
| [1,1] | [2,1] | (True, True) | (False, True) |

The perturbation breaks covariance in the three channels that use the altered coefficient. The remaining channel projects out that component. All four outputs stay nonzero.

## Follow the implementation

- [Grassmann algebra](code/grassmann.py) and [graded tensors](code/tensors.py) keep track of signs when odd variables and tensor slots change order.
- [Superspace](code/osp_local.py) and [local operators](code/ws_local.py) implement the generators, matrix derivative and multiplication operator.
- [The scalar bubble](code/bubble.py) contracts a derivative with a multiplication operator. For $m=1$ the coefficient is $2-n$, giving one for a chiral half of the surface defect and zero for the Wilson line.
- [Wolfram Language checks](code/OspWeightShifting.wl) cover a subset of the scalar tests. The notes report testing in Mathics3.

Section 10 and Appendix B map checks C0–C13 to the scripts. The tensor checks use selected representations and seeded inputs. The explicit cross-ratio form of the shifted superblocks remains open.

## Building the notes

Compile [the source](lecture_notes_source/ws_lectures.tex) with pdfLaTeX twice, with `ytableau` installed. The PDF here uses TikZ to draw the three Young diagrams in Figure 2. The source retains the original `ytableau` commands.
