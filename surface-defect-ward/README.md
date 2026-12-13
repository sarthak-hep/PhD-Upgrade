# Ward identities on a half-BPS surface defect

How much of the four-point function of tilt operators can we recover from a single function of two variables? On a half-BPS surface in the six-dimensional $(2,0)$ theory, the two chiral Ward identities give a reconstruction formula. These scripts test it against the generalised free field and the [M2-brane tree-level correlator](https://arxiv.org/abs/2004.04562) of Drukker, Giombi, Tseytlin and Zhou (DGTZ).

## Testing the cancellation between brane interactions

Run these commands from this directory in a Python 3 environment. The example was tested with Python 3.12, SymPy 1.14.0 and mpmath 1.3.0.

```bash
python3 -m pip install sympy==1.14.0 mpmath==1.3.0
python3 W5_dgtz_tree.py
```

[W5](W5_dgtz_tree.py) tests the chiral identity

$$
\left.(\partial_\chi+2\partial_\zeta)\,G\right|_{\zeta=\chi}=0
$$

and its barred counterpart. Here $\chi$ is a spacetime cross-ratio and $\zeta$ is an R-symmetry cross-ratio. The code differentiates **before** setting the two equal.

Across three pairs of spacetime cross-ratios, the largest absolute residual for the full tree-level correlator was $1.85\times10^{-37}$ in units of $16/\pi^4$. Keeping only the Nambu–Goto term or only the Wess–Zumino term gave a chiral residual of at least $0.0578$ in the same units. The cancellation therefore tests the relative normalisation of the two contributions.

## From symmetry to operator data

| Stage | What to inspect |
| --- | --- |
| [W1](W1_algebra.py) and [conventions](conventions.md) | Compute the supercharge brackets and check the twisted translation using the [superalgebra](d21a.py). |
| [W2](W2_ward.py) | Set both R-symmetry cross-ratios equal to their spacetime counterparts to define the doubly twisted function. Reconstruct the full tilt correlator by applying one differential operator per chirality. |
| [W3](W3_superblocks.py) and [W3b](W3b_remaining.py) | Find allowed combinations of conformal blocks as null vectors of the truncated Ward equations. W3b samples three rational weights for the more expensive cases. |
| [W4](W4_gff_decomposition.py) | Decompose the generalised free correlator into superblocks and test the Bose selection rule. |
| [W5](W5_dgtz_tree.py) and [Taylor series library](dgtz_lib.py) | Expand the DGTZ functions around real and complex points and test both the Ward identities and the reconstruction formula. |
| [W6](W6_tree_superblocks.py), [W6b](W6b_bosonic_gamma.py) and [W6c](W6c_twisted_unmixing.py) | Extract tree-level anomalous dimensions from logarithmic terms. Compare the twisted superblock calculation with a singlet projection of the untwisted correlator. |

For a second example, run `python3 W6c_twisted_unmixing.py`. The diagonal long-multiplet pairs agree numerically with

$$
\gamma_{L_n\times L_n}=-\frac{(n-1)n(n+1)(n+2)}{2(2n+1)N},
\qquad n=2,\ldots,7.
$$

The script prints the coefficient of $1/N$. For $n=2$ this gives $-12/5$, matching the separate bosonic calculation recorded in the [Python run log](run_ward.log). The finite series and numerical samples support the formula over the tested range. A proof for all $n$ would require a separate argument.

## Running the other checks

Run `bash run_ward.sh` for the main Python sequence. W3 writes `W3_blocks.pkl` in this directory. The slower bosonic check runs separately with `python3 W6b_bosonic_gamma.py`. Inspect the printed `PASS` and `FAIL` lines as well as the W3 solution counts, since an individual failed check can still return a zero exit status.

[SurfaceDefectWardIdentity.wl](SurfaceDefectWardIdentity.wl) gives a parallel Wolfram Language implementation. Start in a fresh kernel because section 0 clears the global context. The [Mathics transcript](mathics_sections_1_4.log) covers sections 1–4. Sections 5–6 require Mathematica and remain unverified in a Wolfram kernel.
