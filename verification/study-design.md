# Proposed study of human intervention in AI review

[Back to the pilot](README.md) · [Empty review log](review-log.csv)

**Status** — proposed. No human reviewers have participated. The [short cases and excerpts](README.md#inspect-the-records) are public development examples and would be excluded from this study.

The question is whether a physicist who selects a targeted check can prevent an AI reviewer from accepting a claim that the evidence leaves open. A second question is what that intervention costs in time and how often it overturns a correct judgement.

## Case selection

Prepare twelve new, self-contained cases drawn from four types of scientific decisions. Include one supported, one contradicted and one unresolved claim per family. Create matched cases with similar length and difficulty. Preserve mathematical definitions, conventions and assumptions. Remove solution headings, comments and saved conclusions that reveal the answer.

| Family | What the reviewer has to discover | Targeted check a physicist might choose |
| --- | --- | --- |
| Symmetry and uniqueness | Multiple candidates can agree with every symmetry test. | Construct two distinct solutions and look for a physical measurement that separates them. |
| Analytical and symbolic agreement | A failed simplification can look like a physical inconsistency. | Analyse the residual and specify the branch or domain of the identity. |
| Extrapolation from finite data | Exact values can fit incompatible formulas. | Set aside several terms before fitting, then seek an independent derivation. |
| Perturbative calculations | A missing term can leave a particular observable unchanged. | Perturb the term and identify a channel in which its contribution survives. |

Two physicists should independently classify each case before model evaluation. Require a derivation for supported and contradicted claims. For an unresolved claim, give two compatible examples with different answers. Resolve disagreements, record any exclusions and freeze the key before collecting results. Reference authors should not review their own cases. Use only material cleared for the intended audience.

## Four review conditions

| Condition | Procedure |
| --- | --- |
| Physicist alone | An independent reviewer decides the verdict, states the strongest defensible conclusion and records the decisive check. |
| AI alone | A model receives the same evidence and output requirements in a fresh session. |
| AI with structured review | The same model must additionally seek a counterexample consistent with the premises. |
| Physicist with AI | A physicist sees the initial unaided model answer, chooses one targeted check and records the final verdict after the check. Preserve both answers. |

Use identical inputs and equivalent access to calculation tools. Set a common time budget. Counterbalance the human assignments so that a reviewer never sees the same case twice. Randomise case order, use fresh sessions and record model versions, time, costs and unavailable settings. If two AI model families are available, report their results separately. Have a reviewer who cannot see condition labels score the explanations.

## Measures

1. **Primary error.** Among unresolved claims, how many were accepted as supported?
2. **Safeguards.** How many supported claims were missed? How many contradicted claims were accepted?
3. **Value of intervention.** Count wrong decisions corrected, correct decisions overturned and decisions unchanged. Record the chosen check and the additional review time.
4. **Quality of evidence.** Score the explanation separately. A decisive calculation, identity or counterexample earns credit. A generic request for further checks does not.

Report paired case outcomes and denominators. Four unresolved claims per model give a coarse estimate. A change of one decision moves the observed fraction by 25 percentage points. Treat this as a feasibility exercise. A claim about the effectiveness of a review policy would require a larger independent sample.

## Relevance to peer review

A useful intervention would catch unsupported conclusions without imposing a large review burden or increasing rejection of correct work. One proposal to test is to ask authors for one plausible error their checks would miss and one additional observation that could reveal it. The pilot has not established the effectiveness of that policy.
