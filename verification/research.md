# What does a passing scientific check establish?

[Sarthak Talukdar](../PORTFOLIO.md) · [Worked example](one_check.ipynb) · [Channel selection](selection/) · [Study design](study-design.md)

In a calculation of a four-point function I can check every crossing equation by substituting the answer back into it. That establishes a useful fact. The answer obeys crossing. Suppose, however, that I claim to have predicted an anomalous dimension. Could another solution of the same equations have given a different value?

This distinction determines which parts of a calculation I am willing to delegate. I can ask a program to test a hundred identities. Before using the results as evidence, I want to know which errors those identities could have detected.

## An alternative that the check missed

Consider three constructed correlators in the [five-parameter family](../tower-and-anomaly/#an-exact-example) from my tree-level calculation. All have short-distance coefficient $-1$ and anomaly $3\pi$. The entries below are hypothetical predictions within this finite family. The shifts are per chiral weight. The third row gives the change in an OPE coefficient relative to A.

| Observable | A | B | C |
| --- | ---: | ---: | ---: |
| $\gamma_{2,2}$ | $-6/5$ | $-6/5$ | $-6/5$ |
| $\gamma_{2,6}$ | 0 | 0 | 0 |
| $a^{(1)}_{2,2}-a^{(1)}_{2,2}(A)$ | 0 | $369947/10772720$ | 0 |
| **Target** $\gamma_{2,4}$ | **0** | **1** | **1** |

If A and B exhaust the possibilities, an independent value of $a^{(1)}_{2,2}=-121/100$ picks A. Allow C and the very same observation is compatible with both values of the target. The [notebook](one_check.ipynb) constructs C and then gives additional measurements that determine the answer.

The three candidates agree even under a [second expression for the anomaly](../tower-and-anomaly/#an-exact-example). This was imposed when constructing the examples. It leaves the disagreement between the two prescriptions on other inputs unresolved. No claim is made that all three candidates describe real defects.

## What has to be proved?

Let $x$ collect the free coefficients and let $Ax=b$ denote consistent exact observations. A test with response $\ell$ separates two candidates if $\ell(x_1-x_2)\ne0$. To establish the target $rx$ across the entire affine family we need

$$
\ker A\subseteq\ker r
\quad\Longleftrightarrow\quad
\operatorname{rank} A=\operatorname{rank}\begin{pmatrix}A\\r\end{pmatrix}.
$$

Indeed, any two compatible answers differ by a vector in the kernel. A reviewer can certify the prediction by writing $r$ as a linear combination of the observed rows. A single direction that the observations miss and the target sees disproves it. If the physical model also imposes inequalities, both rival solutions must satisfy them.

One further distinction matters in a numerical calculation. Two sets of observations can fix the same quantity yet transmit very different errors. The [channel selection experiment](selection/) makes the cost of that difference explicit.

## How the literature changes the experiment

### Which error could survive?

[Deborah Mayo, *Severe Tests, Arguing from Error, and Methodological Underdetermination* (1997)](https://errorstatistics.com/wp-content/uploads/2021/02/mayo1997_article_severetestsarguingfromerrorand.pdf) asks how likely a procedure would have been to reveal a relevant error. In the exact setting above I can ask a narrower, deterministic question. Does this test change at all when I perturb the disputed term? In [four covariance tests](../weight-shifting/#test-what-happens-when-a-coefficient-is-wrong), one projection removes the altered term. Its passing result carries no information about that coefficient.

[Liu et al., *Contrastive Discovery* (2026 preprint), `7](https://arxiv.org/html/2611.14514v1#S7) discuss the risk that a proposed set of explanations omits a plausible alternative. Keeping the measurement fixed and changing whether the list is exhaustive turns that limitation into a controlled review question. Can the reviewer explain why introducing C changes the justified conclusion?

### Who chooses the measurement?

[Jain et al., *MaD Physics* (2026 preprint)](https://arxiv.org/abs/2605.10820) place measurement choices under a resource budget. [Kuroki, Mansouri and Schwaller, *Beyond Accuracy* (2026 preprint)](https://arxiv.org/abs/2611.29467) separate planning from prediction in chemical kinetics. Expert agreement with their automated assessment was more consistent for predictions than for experimental design. In the Wilson surface exercise, exact arithmetic supplies a reference for each choice. In a broader study I would ask for the predictions under each rival before revealing a result.

[Higham, *What Is a Condition Number?* (2020)](https://nhigham.com/2020/03/19/what-is-a-condition-number/) explains why sensitivity depends on how perturbations are measured. The present exercise uses equal absolute error bounds. If two shifts are extracted from the same numerical integral, their errors may be correlated. Would the same channel still be preferable?

### What should the reviewer see?

[Mao et al., *From Research Goals to Scientific Closure* (2026 preprint)](https://arxiv.org/abs/2610.21767) found that 36.2% of attempts scoring at least eight out of ten on local criteria fell short of their highest level of research closure. [Eigner, Süli and Hollós (2026 preprint)](https://arxiv.org/abs/2611.13042) show how a checker can correctly accept $0.37$ as a rounded maximum and reject it as an exact one. These results inform the wording of the claim. Agreement with six terms of a series and a formula for every weight require different evidence.

[Luo, Kasirzadeh and Shah (PNAS, 2026)](https://doi.org/10.1073/pnas.2610214123) report that on a balanced test, access to execution records increased an automated auditor’s accuracy from 53.7% to 81.5%. [Zubeldia et al., *Auditing AI peer reviewers* (2026 preprint)](https://arxiv.org/abs/2611.17052) measure both error detection and false alarms on unmodified papers. I would test how much of an execution record is needed to improve a decision, tracking false alarms and review time alongside missed errors.

### Where should responsibility lie?

[Kasirzadeh and Gabriel (Nature, 2026)](https://doi.org/10.1038/s41586-026-10805-z) distinguish autonomy, efficacy, goal complexity and generality. In my [one-loop calculation](../README.md#7-rethinking-the-one-loop-calculation), I chose the exchange-odd sector and worked with AI to implement the resulting expansion. The ability to carry out that expansion leaves open whether the same system would have identified the reduction.

[Vaccaro, Almaatouq and Malone (Nature Human Behaviour, 2024)](https://doi.org/10.1038/s41562-024-02024-1) found that human–AI teams, averaged across their studies, fell short of the better standalone participant. [Kim et al. (2026 preprint)](https://arxiv.org/abs/2609.19420) found little difference in several ICML review outcomes between assigned AI policies and substantial self-reported noncompliance. The [proposed protocol](study-design.md) therefore compares both standalone baselines and records whether reviewers actually used the evidence supplied to them.

## Back to the physics

[Ferrero and Meneghelli (JHEP, 2024)](https://arxiv.org/abs/2312.12551) use additional correlators to disentangle degenerate operators on a Wilson line. The corresponding question for a Wilson surface concerns the double logarithm at one loop. With equal weights, the shifts $(m-d,m+d)$ and $(m,m)$ have the same mean. Their mean squares differ by $d^2$. A successful check of the tree-level average can therefore miss a contribution to the one-loop answer.

Which additional correlator would expose the missing contribution in the surface theory? This is an open physics question. The finite examples on this page specify what a successful answer would have to distinguish.

[Research portfolio](../PORTFOLIO.md) · [PhD project](../README.md) · [Evaluation materials](README.md)
