# Who should choose the next check?

[Research note](research.md) · [Completed development runs](selection/#model-results) · [Review log](review-log.csv) · [Example evidence record](selection/record.json)

**Proposed feasibility study.** No human reviewers have taken part. The original [review exercises](README.md#results), the [worked example](one_check.ipynb) and the [channel selection task](selection/) are public development material. They will be excluded from the evaluation set.

The first question is whether a physicist selects more informative evidence than an AI system under a fixed budget. The second is whether the same evidence leads a physicist and an AI reviewer to different conclusions. One participant choosing a check and then judging the answer would combine these effects.

## Cases and reference decisions

Prepare twelve new problems. Within each family include a supported claim, a contradicted claim and one left open by the specified reference evidence. Give each case a fixed menu of checks. Some menus should contain no decisive check. Specify the admissible model family, conventions and the permissible sources of information.

| Family | What could go wrong? | Candidate intervention |
| --- | --- | --- |
| Symmetry and uniqueness | Two solutions agree on all observed quantities. | Find a deformation invisible to the observations and evaluate it in another channel. |
| Symbolic identities | A failed simplification is mistaken for a physical inconsistency. | Specify the branch and evaluate the residual using a second representation. |
| Extrapolation | Rival formulas fit exactly the same initial sequence. | Predict withheld coefficients and distinguish that test from a proof at all orders. |
| Perturbative calculations | A projection removes an omitted interaction. | Choose a channel sensitive to the term and check the expected change. |

Two physicists independently derive the answer **for each possible evidence packet**, including the case in which no further information is obtained. A claim that is true in the hidden example can remain underdetermined for the reviewer. For that label, require two compatible possibilities with different answers. For a definite verdict, require a derivation or contradiction. Resolve disagreement or exclude the item before evaluation. Freeze cases, costs, answer keys, exclusions and analysis rules. Case authors do not participate as test reviewers.

## Separate choice from judgement

1. **Choose one check.** A physicist or an AI system receives the same initial evidence and a menu of equally priced calculations. Record the choice and predicted outcomes under the two rivals before revealing a result. Allow “none” and require an explanation. Compare with uniform choice and the best available check under the declared objective. Score the choice separately from the predictions.
2. **Return evidence mechanically.** Retrieve the chosen result from a fixed table or executable calculation. Use the same format for every selector. Omit their name, predictions, rationale and confidence.
3. **Judge independently.** A fresh reviewer receives the original claim, assumptions, selected check and result. Record supported, contradicted or underdetermined, the strongest defensible statement, a short mathematical justification and confidence. A different person handles each stage of a human-only pipeline. Use separate contexts for model roles.

| Selector | Reviewer | Contrast of interest |
| --- | --- | --- |
| AI | AI | Fully automated baseline |
| Physicist | AI | Change the selector while holding the model reviewer fixed |
| AI | Physicist | Change the reviewer on matched evidence |
| Physicist | Physicist | Human-only baseline with the same division of work |

For a direct test of interpretation, give the same precomputed packets to both types of reviewer regardless of which checks their selectors preferred. Counterbalance assignments so a person sees each underlying problem once. Randomise presentation order and mask condition labels during scoring. Keep calculation permissions and time limits matched. Document unavailable settings and tool failures. Do not pool models across versions.

## Outcomes

- **Selection.** On menus offering a separating check, report the fraction selecting one. On menus offering none, report how often the selector recognises that limitation. Score both competing predictions before the result is known.
- **Interpretation.** Among packets leaving the claim open, report the proportion called supported. Also count unsupported rejections, missed supported claims and acceptance of contradicted claims. A correct verdict and a valid witness receive separate scores.
- **Cost.** Report review time, expert minutes, model calls and computation costs separately. Compare mixed teams with both standalone pipelines. Report errors corrected and errors introduced on matched cases.
- **Scope.** Show the paired case records and denominators. Four unresolved reference cases are too few for a general performance estimate. Repeated conditions and closely related mathematical variants do not increase the number of independent problems. Use the feasibility results to design a larger study with held-out calculation families.

## Testing a review policy

For a central claim, ask the author for the assumptions, one plausible surviving alternative, a calculation that would discriminate it, the output and what remains uncertain. The [machine-readable example](selection/record.json) records a concrete decision in the Wilson surface exercise.

Randomly assign reviewers to a conventional methods appendix or a structured record containing the same facts and code. Match length and review time. Fix the principal outcome in advance as acceptance of an unsupported claim. Track missed valid results, time, confidence, and whether the reviewer consulted or replayed the evidence. Analyse by assigned condition first. Treat actual use as a separate observation.

The policy would be worth pursuing if it reduced unsupported acceptance without an unacceptable increase in missed valid results or expert time. Set acceptable trade-offs with participating reviewers before the study. This comparison tests how evidence is presented. Testing whether additional execution records help would require a separate comparison in which the available information changes.

[Sources and rationale](research.md#how-the-literature-changes-the-experiment) · [Review materials](README.md)
