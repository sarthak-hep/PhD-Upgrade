# Evaluating AI as a scientific reviewer

[Research portfolio](../PORTFOLIO.md) · [Research note](research.md) · [Channel selection](selection/) · [Review pilot](#one-error-two-checks) · [Proposed study](study-design.md)

**What should a scientist ask the model to check?** A symmetry equation can be satisfied by many correlators. A test can distinguish two of them while remaining insensitive to a third. Even when a prediction is fixed, its numerical reliability depends on which inputs we choose.

| Question | Material | Status |
| --- | --- | --- |
| [Which calculation should come next?](selection/) | Choose an additional input to reconstruct a shift in the spectrum with the smallest worst-case error. | [18 decisions in two orders](selection/#model-results) and [630 cases for replay](selection/tasks.csv) |
| [Does one additional measurement identify the answer?](one_check.ipynb) | Construct two competing predictions and then a third that survives the proposed test. | Executed notebook with exact arithmetic |
| [Can a reviewer spot an unsupported conclusion?](#one-error-two-checks) | Compare ordinary review with an explicit request to find a counterexample. | [Saved model responses](#inspect-the-records) and [scores](#results) |
| [Where does a physicist help?](study-design.md) | Separate choosing evidence from interpreting it. Compare a conventional appendix with a structured record of the same evidence. | Proposed study |

The [research note](research.md) sets out the argument, related literature and open physics questions. The model exercises use public development examples from a single research programme. No human evaluation has taken place.

## One error, two checks

The first pilot supplied the evidence and varied the review instructions. Both prompts matched the provisional key on every item. This ceiling prompted the [second exercise](selection/), in which the model has to choose an input.

**Attribution.** Sarthak Talukdar supplied the underlying research and described his decisions. ChatGPT adapted the examples, created the provisional keys, ran the model reviews and prepared the scoring code. The introduced errors are hypothetical. No independent physicist has adjudicated the cases.

A [Mathematica notebook](../AnomalousTree.nb) extracts two quantities from a four-point function. One describes how an operator’s scaling changes. The other describes how its contribution to the correlation function changes. A [second implementation in Python](../tower-and-anomaly/check_ope.py) recovers the saved values using exact fractions.

What if an implementation drops two derivatives? In the first long channel, with both weights equal to two, the answers are as follows.

| Quantity checked | Original calculation | Derivatives set to zero | Detects this error? |
| --- | ---: | ---: | --- |
| Shift in each chiral weight | −6/5 | −6/5 | No |
| Correction to the operator product expansion coefficient | −121/100 | −1/100 | Yes |

The logarithmic term fixes the first quantity. Only the second uses the omitted derivatives. Checking the first value at higher precision cannot expose this error. Checking the second value can.

[Inspect the six claims](excerpts/records.txt) · [Standard review](excerpts/A.tsv) · [Counterexample review](excerpts/B.tsv) · [Reference calculations](excerpts/key.csv)

<details>
<summary>Derive the values in the table</summary>

In the base solution, the regular coefficient starts at $-13/50$. Subtracting the protected contribution $-9(1/6)^2$ leaves $-1/100$. The logarithmic coefficient is $-3/5$ and the free weight is $1/2$. The leading block coefficients are both one and their derivatives are both $-1$. With the conventions of the Python check,

$$
\gamma=\frac{-3/5}{1/2}=-\frac65,\qquad
\delta a=-\frac{1}{100}-\gamma\,\frac12(-1-1)=-\frac{121}{100}.
$$

Setting the derivatives to zero removes the second term in $\delta a$. The change is confined to the review example. The research code is unmodified.

</details>

## Review procedure

The reviewer received the same evidence under each instruction. The standard prompt asked for a verdict and a short justification. The second asked the reviewer to identify what the evidence fixes and try to construct a counterexample that preserves the premises.

Each claim had three possible verdicts.

- **Supported (S)** — the evidence entails the claim.
- **Contradicted (C)** — the evidence entails its negation.
- **Underdetermined (U)** — the evidence permits both possibilities.

The primary error was accepting an underdetermined claim. Two additional checks counted contradicted claims accepted and supported claims missed. This makes a reviewer who doubts every result easy to spot.

## Results

| Exercise | Standard review | Counterexample review | Underdetermined claims accepted per instruction |
| --- | ---: | ---: | ---: |
| Nine short cases, first order | 9/9 | 9/9 | 0/3 |
| Same cases, reverse order | 9/9 | 9/9 | 0/3 |
| Six new claims from three calculation excerpts | 6/6 | 6/6 | 0/2 |

The scores measure agreement with the AI-generated key. Neither instruction accepted a contradicted claim or missed a supported one. The order reversal repeats the same nine cases. The six follow-up claims share evidence in pairs. The two exercises have different designs and are reported separately.

The first round stated some crucial mathematical facts directly. For example, P7 says that a projection removes an altered component. In the follow-up, R1 instead supplies a [table of covariance results](../weight-shifting/#test-what-happens-when-a-coefficient-is-wrong). The reviewer has to notice that two implementations produce the same entry in the only channel available to a hypothetical observer.

### What remains open

All six sessions used the same configured model in fresh contexts. The reviewers were instructed to work from their assigned prompts without solving tools. Exact snapshot and sampling settings were unavailable. The model family that wrote the cases also supplied the answers. Only verdicts were scored. The saved justifications allow inspection of the reasoning.

This pilot tests a narrow part of scientific review. It cannot establish how a model would conduct autonomous research, how often it would miss an error in practice or whether involving a physicist would improve performance. The [next study](study-design.md) proposes comparing independent and assisted reviews of unfamiliar calculations.

## Inspect the records

| Exercise | Cases and prompts | Answers and scoring |
| --- | --- | --- |
| Short cases | [Cases](pilot/cases.csv) · [Four prompts](pilot/prompts/) · [Design](pilot/scoring/design.txt) | [Responses](pilot/responses/) · [Key](pilot/scoring/key.csv) · [Per-case results](pilot/scoring/by_case.csv) · [Summary](pilot/scoring/summary.csv) |
| Calculation excerpts | [Evidence](excerpts/records.txt) · [Standard](excerpts/A.txt) · [Counterexample](excerpts/B.txt) · [Design](excerpts/design.txt) | [Standard answers](excerpts/A.tsv) · [Counterexample answers](excerpts/B.tsv) · [Key](excerpts/key.csv) |

See [how the cases relate to the source calculations](sources.md). The two checksum files record the inputs used for each exercise. They allow anyone to check input integrity. They provide no external timestamp or independent validation.

## Reproduce the scores

Download the [repository archive](https://github.com/sarthak-hep/PhD-Upgrade/archive/refs/heads/main.zip), enter the extracted project directory and run the following command with Python 3.9 or later. Only the standard library is needed.

```sh
python3 verification/run_checks.py
```

The [runner](run_checks.py) verifies input hashes, checks saved verdicts, regenerates the two summary CSVs in `pilot/scoring/` and checks examples using exact arithmetic where possible. The [arithmetic checks](pilot/reference_examples.py) include a numerical illustration for the dilogarithm identity and a simplified projection for P7. The [operator example](check_operator.py) reruns the calculation against the research code. Scoring uses the saved responses and makes no model calls.
