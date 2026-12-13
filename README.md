# Wilson surfaces and the conformal bootstrap

**Sarthak Talukdar** · Theoretical Physics, King’s College London · [Research portfolio](PORTFOLIO.md) · [Worked example](docs/monodromy.md)

How much can symmetry tell us about four excitations on a Wilson surface? The ten Mathematica notebooks in this directory accompany my MPhil-to-PhD upgrade report. They cover the first 18 months of my work on the displacement multiplet in six-dimensional $\mathcal{N}=(2,0)$ theory.

![The same four labelled insertions paired as 12 and 34, 13 and 24, or 14 and 23.](docs/channels.svg)

Each pairing gives a different way to expand the same four-point function. Crossing relates the expansions. Short-distance limits and integral identities then help distinguish solutions that obey the same symmetry constraints.

## Start here

- **For a quick calculation**, open [characters.nb](characters.nb) and evaluate the definitions under **sl(2)**. The example `sl2productexpand[{2}, {2}]` gives labels 0, 2 and 4. The dimensions agree, since $3 \times 3 = 1 + 3 + 5$.
- **For the main physics result**, follow [treeboot.nb](treeboot.nb) from **Crossing and Braiding** through **Final Correlator**. The integral identity fixes `lambda[D2,D2,1]` to −9 in the notebook's conventions.
- **To read a calculation without Mathematica**, see [why two single-valuedness tests initially return False](docs/monodromy.md). The residuals vanish after applying a dilogarithm identity.

## Research code and lecture notes

Each project includes a worked example, dependencies and instructions for running the checks. The Python examples run independently of the Mathematica notebooks.

| Project | Calculation to try |
| --- | --- |
| [Surface-defect Ward identities](surface-defect-ward/) | Test the two membrane interactions separately, then check that their sum satisfies the Ward identities. |
| [Towers of solutions and the defect anomaly](tower-and-anomaly/) | Compute two observables exactly and find the five directions they leave undetermined in a seven-function basis. |
| [Weight-shifting operators](weight-shifting/) | Start with a one-dimensional block, then alter a coefficient to test which tensor channels detect the error. [Read the lecture notes](weight-shifting/ws_lectures.pdf). |

The [original scripts and lecture source](https://github.com/sarthak-hep/PhD-Upgrade/tree/dd85d6d0d466de9e2aad912ffa78b26ea3fd2c80) are preserved in Git history. The current version uses local paths, separates the SymPy and FLINT caches and corrects the second sequence of raising operations in the $\bar D_{3533}$ consistency check.

## Notebook guide

The order below follows the physics. Each file is a working notebook with its own definitions and saved calculations.

| Question | Notebook | Key calculation |
|---|---|---|
| How do the representations branch? | [characters](characters.nb) | Characters, dimensions and branching from SU(4) to Sp(4) and from Sp(4) to SU(2) × SU(2). |
| How does supersymmetry act? | [allaboutosp42](allaboutosp42.nb) | Grassmann algebra, cross-ratios, generators and the two-point quadratic Casimir. |
| What can be exchanged? | [Superblocks](Superblocks.nb) | Casimir equations and Ward identities for the identity, short and long sectors. |
| Which functions enter at tree level? | [D functions](D%20functions.nb) | Change variables from the conformal cross-ratios, reduce the tree result and collect functions by weight. |
| How is the normalisation fixed? | [treeboot](treeboot.nb) | Combine crossing and braiding with the operator product expansion (OPE), regularity and an integral identity. |
| How do new solutions appear? | [tower](tower.nb) | Explore polynomial solutions of crossing and braiding for several small values of the parameters `k` and `q`. |
| Which solutions survive further tests? | [OPEIntegralTree](OPEIntegralTree.nb) | Impose regularity, match short-distance data and evaluate integral constraints. |
| How is spectral data extracted? | [AnomalousTree](AnomalousTree.nb) | Match logarithmic and non-logarithmic series coefficients to extract corrections. See the dependency note below. |
| How is single-valuedness checked? | [SVHPLs till weight4](SVHPLs%20till%20weight4.nb) | Construct 31 basis elements through weight four and examine continuation around zero and one. |
| What changes at one loop? | [one-loop crossing](one-loop%20crossing.nb) | Turn an ansatz with ordinary and elliptic functions into coefficient equations. The saved calculation ends at the constraints. |

## Reproducing a tree-level check

In [OPEIntegralTree.nb](OPEIntegralTree.nb), evaluate the first five input cells to define the variables, basis, ansatz and rules. The next input scans the first seven values of `k` at `q = 0`.

```mathematica
Table[ftree[x, y, i, 0] /. rules[i, 0] // Simplify, {i, 0, 6}]
(* Saved output: {0, 0, 0, 0, 0, 0, 0} *)
```

Evaluate the next definition of `treecorrelator`, then try `treecorrelator[x, y, 7, 0] // Simplify`. The saved result is nonzero. This locates the first nonzero example in this scan, with this ansatz and these constraints.

## Running the notebooks

Download the [notebook collection](https://github.com/sarthak-hep/PhD-Upgrade/archive/refs/heads/main.zip) or open individual files locally in Wolfram Mathematica. The files were saved in version 14.3. Use a fresh kernel per notebook and evaluate the relevant definitions in order. Several files reuse names such as `B`, `rules` and `k`.

- **Saved output vs. a fresh run.** The values above are checkpoints from the stored cells. Some large symbolic calculations take substantial time. In `OPEIntegralTree.nb` the saved `(7, 2)` calculation and a later `(13, 0)` anomaly calculation were interrupted.
- **AnomalousTree.nb** calls `OPE[eps, p, q]`. Its definition is absent from this collection, so that step requires the original definition to reproduce the stored result.
- **One-loop scope.** The elliptic integrals are kept inactive while deriving the equations. The 42 equations shown in the saved output may have linear dependencies.
