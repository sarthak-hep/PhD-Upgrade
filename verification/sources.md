# Sources and adaptations

[Back to the pilot](README.md) · [Original research snapshot](https://github.com/sarthak-hep/PhD-Upgrade/tree/dbc11a4712a5d791c54fcef4aa5c07acd124b979)

The claims were constructed for this exercise. They simplify the underlying research so that each verdict follows from the supplied evidence alone. The keys do not certify the underlying physical model.

| Cases | Calculation | Adaptation |
| --- | --- | --- |
| P1, P5, R3, R4 | [Seven basis functions](../tower-and-anomaly/s5_two_functionals_exact.py) | The claims take the Barnes evaluation of the two observables as given. R3 and R4 add the hypothetical condition that two coefficients sum to one. The [separate finite-sum discrepancy](../tower-and-anomaly/README.md#an-exact-example) remains open. |
| P2 | [Ward identity](../surface-defect-ward/W5_dgtz_tree.py) | The exercise assumes exact cancellation to isolate what fixes the relative strength of two terms. The research script checks the cancellation numerically. |
| P3, P8, R5, R6 | [Operator extraction](../tower-and-anomaly/check_ope.py) | P3 uses a constructed normalisation. P8 asks about predictions beyond a finite series. R5 and R6 use one actual channel, condense the leading branch of the code and introduce a hypothetical omission of derivatives. |
| P4 | [Symbolic residuals](../docs/monodromy.md) | A simplified residual keeps the real domain and the identity needed to decide the question. |
| P6 | [An example of an extracted shift](../tower-and-anomaly/check_ope.py) | Two hypothetical operators share a given mean. The question concerns what can be inferred about a second moment. It makes no claim about the actual mixing spectrum. |
| P7, R1, R2 | [Perturbation test](../weight-shifting/code/negctrl.py) and [recorded channels](../weight-shifting/README.md#test-what-happens-when-a-coefficient-is-wrong) | The follow-up condenses the loop and supplies four pairs of outcomes. The partial log of run R is hypothetical. |
| P9 | [Superblocks](../Superblocks.nb) | A constructed low-order residual illustrates why a special evaluation point can hide an error. |

## Limits of the checks

The arithmetic script re-evaluates the seven observable pairs using finite differences. Agreement checks the calculation conditional on the supplied formulas. It cannot decide between two conflicting derivations of the functional. Likewise, the operator check reproduces one finite series coefficient and the effect of deleting a derivative term. It does not prove a formula at arbitrary weight.
