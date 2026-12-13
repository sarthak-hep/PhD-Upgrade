# Which calculation should come next?

[Research portfolio](../../PORTFOLIO.md) · [Physics derivation](../../tower-and-anomaly/#how-many-ope-entries-fix-the-answer) · [Model results](#model-results) · [Reproduce](#reproduce-the-calculation)

Suppose I know four shifts in the spectrum of a Wilson surface and can afford to calculate one more. I want to predict the shift in a different channel. Which calculation should I choose?

In the example below **every choice works in exact arithmetic**. The choices differ in what happens to a small error in the input.

## The fifth measurement

Write $\gamma_{h,k}$ for the first correction to a chiral weight in the [tree-level block expansion](../../README.md#6-reading-the-spectrum). In a degenerate sector this can be an OPE-weighted average. I want $\gamma_{2,4}$ and already have the four diagonal entries $\gamma_{3,3},\gamma_{4,4},\gamma_{5,5},\gamma_{6,6}$.

![Worst-case error multipliers for four possible fifth inputs. Gamma 3,5 gives 1.93, gamma 4,6 gives 2.50, gamma 2,6 gives 3.90 and gamma 2,2 gives approximately 36.49 million.](gain.svg)

If each of the five inputs is accurate to within $10^{-8}$ in absolute terms, adding $\gamma_{2,2}$ permits an error of approximately **0.365** in the target. Adding $\gamma_{3,5}$ reduces that bound to **0.0000000193**. The first set contains only diagonal shifts. An off-diagonal shift can be far more informative here.

This is a sensitivity calculation with a hypothetical error budget. The source table consists of exact fractions. A different normalisation, correlated errors or unequal costs can change which measurement is preferable.

## From the correlator to a decision

The [five independent deformations](../../tower-and-anomaly/#an-exact-example) preserve a short-distance coefficient and the Barnes evaluation of an integrated anomaly. Write their amplitudes as a column $x$. Subtract the known reference correlator from each prediction. The remaining shift in channel $i$ is $r_i x$ for a row $r_i$ of the [response table](responses.csv). For example, `g24` denotes $\gamma_{2,4}$.

Stack the five selected rows in $S$ and denote the target row by $r$. A linear reconstruction with weights $w$ must obey

$$
w S = r,\qquad \widehat{y}=w(Sx+e).
$$

If each component of the error $e$ has magnitude at most $\epsilon$, the largest possible error is

$$
\max_{\lVert e\rVert_\infty\leq\epsilon}|\widehat{y}-rx|
=\epsilon \sum_{i=1}^{5}|w_i|.
$$

The bound is attained by taking each error with the sign of its weight. The score compares this sum across the four choices. A rank test alone gives a four-way tie.

<details>
<summary>Why these particular rows?</summary>

The [OPE code](../../tower-and-anomaly/check_ope.py) recovers 29 entries for the base solution and five deformations through degree six in each variable. Removing the constant protected entry and repeated orientations leaves 20 distinct responses. Nine are shifts in chiral weights. Restricting this exercise to those nine makes the common absolute error convention easy to state.

There are nine targets and 70 ways of choosing four known entries among the remaining eight. Each decision has four options. The [exact scorer](evaluate.py) checks all 2,520 reconstructions by substitution. It uses determinants and rational arithmetic. The two submitted Python programs use elimination.

</details>

## Model results

**Development exercise · 13 December 2026.** Four fresh ChatGPT sessions received the same [question](task.txt) and [matrix](responses.csv). Two sessions were instructed to solve the task without computational tools. Two could write and run Python. The second order reverses both the cases and the choices within each case.

| Condition | Order 1 | Order 2 | Same choice across orders |
| --- | ---: | ---: | ---: |
| No calculation tools | [18/18](trials/A1.csv) | [15/18](trials/A2.csv) | 15/18 |
| Python available | [18/18](trials/B1.csv) | [18/18](trials/B2.csv) | 18/18 |

Each score counts selections with the smallest worst-case error. Uniform random choice has an expectation of 4.5 out of 18. The median ratio of selected to minimum error was 1 in all four sessions. **That median hides three decisions.** In the second unaided session, the corresponding multipliers were 1.76, 2.09 and 2.84 times the optimum. [Inspect every decision](trials/by_case.csv).

For example, to infer $\gamma_{4,6}$ from the known channels $(3,5),(4,4),(5,5),(6,6)$, one session chose $(2,4)$ in place of $(2,6)$. Both reconstruct the target. The first allows 2.84 times the worst-case error of the second.

### What the exercise establishes

The two submitted programs also chose the optimum in **630/630** cases each when replayed on the complete table. These are deterministic code replays. The model saw 18 decisions per session. The other cases share the same matrix.

This exercise tests a choice under a supplied objective. Deciding which physical quantity matters, whether the five-parameter family is adequate and which error model to use all precede the task. A [different example](../one_check.ipynb) shows how the answer changes when a candidate was missing.

All sessions used the same configured model. There was one session per condition and order. Session variation and order effects cannot be separated here. Neither the benefit of Python in a wider population nor the effect of physicist involvement can be inferred. See the [proposed human study](../study-design.md).

## Reproduce the calculation

From the [repository root](../../) run the following with Python 3.9 or later. These checks use only the standard library and make no model calls.

```sh
python3 tower-and-anomaly/five_rows.py
python3 verification/selection/evaluate.py
```

The first command verifies all 15,504 five-row determinants. The second rebuilds the response table in memory, verifies the archived inputs, computes the reference answers and checks the saved scores.

| Material | Files |
| --- | --- |
| Input construction | [Generator](make_tasks.py) · [All 630 decisions](tasks.csv) · [Order 1](order1.csv) · [Order 2](order2.csv) |
| Protocol | [Design](trials/design.txt) · [Input hashes](trials/manifest.sha256) · [Run instructions](trials/README.md) |
| Executable submissions | [B1](trials/B1.py) · [B2](trials/B2.py) · [Replay script](replay.py) |

After inspecting the two submissions, run `python3 verification/selection/replay.py` to run each in a temporary directory on its assigned order and then the full table. To evaluate another selection rule, supply a CSV with columns `id,choice` following [this format](trials/A1.csv) and run `python3 verification/selection/evaluate.py --score choices.csv`. Include either the 18 development cases or all 630.

**Provenance.** Sarthak Talukdar developed the underlying physics calculation and described the decisions that motivated the evaluation. ChatGPT constructed this exercise from the public calculation, generated the inputs and reference code, ran the model sessions and prepared the analysis. The inputs and answers are public development material. No independent human evaluation has taken place.

[Back to scientific verification](../) · [Research questions and literature](../research.md)
