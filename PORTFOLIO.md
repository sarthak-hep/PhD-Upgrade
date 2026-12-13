# Sarthak Talukdar

[King’s College London](https://www.kcl.ac.uk/people/sarthak-talukdar) · [INSPIRE](https://inspirehep.net/authors/2750926) · [Google Scholar](https://scholar.google.com/citations?user=TLcUncMAAAAJ&hl=en&inst=15159612047463182172)  

For my PhD, I majorly study how excitations interact on two-dimensional surfaces in quantum field theory. I use Mathematica and Python to solve symmetry equations and test which solutions describe a physical system. In [*A Vestige of FZZ Duality in Higher Dimensions*](https://arxiv.org/abs/2411.16669), Chethan Krishnan and I showed how a condensate of winding strings at its critical amplitude reproduces the entropy of a four-dimensional Schwarzschild black hole. Previously, I co-authored a [book on topology, differential geometry and general relativity](https://github.com/sarthak-hep/sarthak-hep/blob/main/docs/book.md) and [a book on group theory and lie algebra and its application in physics](https://doi.org/10.1140/epjs/s11734-024-01245-9) for physics students. 

## What does a passing scientific check establish?

I use AI to help implement calculations in Mathematica and Python. One of my jobs as a physicist is to find a test that could change my mind. For instance, I deliberately changed one coefficient in a formula that reproduced a known result. Three checks caught the error. The fourth still passed.

| Question | What the calculation shows |
| --- | --- |
| [Why did the fourth check pass?](https://github.com/sarthak-hep/PhD-Upgrade/tree/main/weight-shifting#test-what-happens-when-a-coefficient-is-wrong) | The fourth channel removes the term I changed. Its output remains nonzero, yet it gives no evidence about that coefficient. |
| [Can a valid expression fail a symbolic test?](https://github.com/sarthak-hep/PhD-Upgrade/blob/main/docs/monodromy.md) | Mathematica returned `False` twice. Applying Euler’s dilogarithm identity to the remaining expressions shows that both vanish under the stated branch conditions. |
| [Do two independent measurements fix a unique answer?](https://github.com/sarthak-hep/PhD-Upgrade/tree/main/tower-and-anomaly) | An integral distinguishes two solutions with the same short-distance coefficient. In the seven-function example, five independent combinations remain invisible to both measurements. |
| [How far does agreement with the notebook extend?](https://github.com/sarthak-hep/PhD-Upgrade/blob/main/tower-and-anomaly/check_ope.py) | A separate Python implementation recovers all 29 saved rules in six cases. The check covers the expansion through degree six in each variable. Higher orders remain open. |

### [Evaluating AI as a scientific reviewer](https://github.com/sarthak-hep/PhD-Upgrade/tree/main/verification)

Can an AI reviewer recognise when the evidence leaves a question open? An exploratory pilot based on my calculations compared ordinary review with an explicit request to look for counterexamples. Both prompts matched the AI-generated answer key on all nine short cases and six follow-up claims. The result leaves open whether the extra instruction helps on full research problems.

[Worked example](https://github.com/sarthak-hep/PhD-Upgrade/tree/main/verification#one-error-two-checks) · [Prompts and responses](https://github.com/sarthak-hep/PhD-Upgrade/tree/main/verification#inspect-the-records) · [Proposed human review study](https://github.com/sarthak-hep/PhD-Upgrade/blob/main/verification/study-design.md)

## Scientific epistemology in AI-assisted research

Substituting a solution back into a crossing equation tells me that it works. Claiming it is the only physical solution requires ruling out alternatives. These papers inform how I decide what to automate, when to intervene and what evidence to ask for. The open questions are my own.

**What can a single correlator tell us?**  
[Ferrero and Meneghelli, *Unmixing the Wilson line defect CFT. Part II. Analytic bootstrap*](https://doi.org/10.1007/JHEP06%282024%29010) (JHEP, 2024) show how different correlation functions help separate contributions that appear together in a weighted average. In my Wilson surface problem, which additional correlators would distinguish operators that share the same symmetry labels?

**When is a calculation complete?**  
[Mao et al.](https://arxiv.org/abs/2610.21767) (2026 preprint) found that 83 of 229 attempts scoring at least 8/10 on the PhysClosureBench checklist still fell short of answering the full research question. Could an AI reviewer recognise that all the algebra is correct while the claim of uniqueness remains unsupported?

**Did the code check the intended claim?**  
[Eigner, Süli and Hollós, *Trust, but verify, audit and attribute*](https://arxiv.org/abs/2611.13042) (2026 preprint) checked two readings of the same claim. The maximum was $1/e$, so 0.37 was correct to two decimal places and false as an exact value. When AI infers a formula from my first few exact coefficients, what independent test could distinguish it from another formula that fits the same data?

**What should a reviewer be able to reconstruct?**  
[Luo, Kasirzadeh and Shah, *The more you automate, the less you see*](https://doi.org/10.1073/pnas.2610214123) (PNAS, 2026) found that an automated auditor’s accuracy on a balanced test rose from 53.7% with manuscripts alone to 81.5% with execution records. What would another physicist need to see to judge my decision to abandon the AI-generated interaction terms in my one-loop calculation?

**How do we know whether an AI reviewer helps?**  
[Zubeldia et al., *Auditing AI peer reviewers*](https://arxiv.org/abs/2611.17052) (2026 preprint) introduced 177 errors into 15 astrophysics papers. With structured prompts, one model’s detection rate rose from 11.9% to 37.3% and another’s from 60.5% to 61.3%. In my [proposed review study](https://github.com/sarthak-hep/PhD-Upgrade/blob/main/verification/study-design.md), I want to test whether a physicist choosing one targeted check helps AI catch more unsupported claims without rejecting more correct results.

## [Wilson Surfaces and Conformal Bootstrap](https://github.com/sarthak-hep/PhD-Upgrade#readme)

![Three ways of pairing the same four operator insertions.](https://raw.githubusercontent.com/sarthak-hep/PhD-Upgrade/main/docs/channels.svg)

I study how four local changes in the internal orientation of a Wilson surface interact. The three pairings above give different expansions of the same four-point function. I built a superspace framework in Mathematica to relate them, then used short-distance data and an integral identity to recover the leading interaction calculated from a membrane action. The same method produced a family of other solutions. My next question was how to tell them apart.

[Read the project from the beginning](https://github.com/sarthak-hep/PhD-Upgrade#background) · [Notebook guide](https://github.com/sarthak-hep/PhD-Upgrade#notebook-guide) · [AI interventions by step](https://github.com/sarthak-hep/PhD-Upgrade#ai-interventions)

- [Ten annotated Mathematica notebooks](https://github.com/sarthak-hep/PhD-Upgrade#notebook-guide) follow the calculation from superspace and superconformal blocks to tree-level solutions and one-loop crossing equations. Each includes the physics question, the calculation and checks on the result.
- [From a four-point function to operator dimensions](https://github.com/sarthak-hep/PhD-Upgrade#families-of-solutions-and-operator-data) explains how logarithms encode changes in the spectrum. A [standalone Python check](https://github.com/sarthak-hep/PhD-Upgrade/blob/main/tower-and-anomaly/check_ope.py) recovers all 29 saved rules with exact fractions.
- [Why did two tests return False?](https://github.com/sarthak-hep/PhD-Upgrade/blob/main/docs/monodromy.md) A worked example of how a dilogarithm identity resolves two apparent failures of a symbolic calculation. The derivation can be read directly on GitHub.

### [Ward identities on a surface defect](https://github.com/sarthak-hep/PhD-Upgrade/tree/main/surface-defect-ward)

A symmetry test can fail for each contribution to a correlator and pass for their sum. In the [tree-level calculation](https://github.com/sarthak-hep/PhD-Upgrade/blob/main/surface-defect-ward/W5_dgtz_tree.py), I separate the two membrane interactions and test each one at three pairs of cross-ratios. The individual terms give nonzero residuals. Together they cancel to within $2\times10^{-37}$ in the units used by the code. The test is sensitive to the relative strength of the two interactions.

### [Towers of solutions and the defect anomaly](https://github.com/sarthak-hep/PhD-Upgrade/tree/main/tower-and-anomaly)

How far do two independent constraints narrow a family of solutions? Two examples, $H_{11}$ and $H_{13}$, have the same vanishing short-distance coefficient. The integrated anomaly separates them, giving $1$ and $0$ in units of $\pi$. Using the Barnes evaluation, the [exact calculation](https://github.com/sarthak-hep/PhD-Upgrade/blob/main/tower-and-anomaly/s5_two_functionals_exact.py) leaves five independent combinations invisible to both tests in the seven-function basis. The [calculation notes](https://github.com/sarthak-hep/PhD-Upgrade/tree/main/tower-and-anomaly#an-exact-example) document a discrepancy with an alternative finite sum.

## [Weight-shifting operators](https://github.com/sarthak-hep/PhD-Upgrade/tree/main/weight-shifting)

Can we reuse a known conformal block when we change the external fields but keep the exchanged operator fixed? I proposed adapting a [construction for unitary supergroups](https://arxiv.org/abs/2506.08682) to the symmetries of Wilson lines and surfaces. I worked with AI to implement the operators and test their covariance in Python. The lectures start with a one-dimensional example and build up to tensor fields in superspace.

One way to test a proposed formula is to change a coefficient deliberately. In [four tensor examples](https://github.com/sarthak-hep/PhD-Upgrade/blob/main/weight-shifting/code/negctrl.py), the change breaks covariance in three. The fourth projects out the altered term, so it still passes. All four outputs remain nonzero.

[Lecture notes (PDF)](https://github.com/sarthak-hep/PhD-Upgrade/blob/main/weight-shifting/ws_lectures.pdf) · [LaTeX source](https://github.com/sarthak-hep/PhD-Upgrade/blob/main/weight-shifting/lecture_notes_source/ws_lectures.tex) · [Python and Wolfram Language checks](https://github.com/sarthak-hep/PhD-Upgrade/tree/main/weight-shifting/code)

## [Topology, geometry and relativity in Mathematica](https://github.com/sarthak-hep/DiffGeo_Topology_in_Mathematica)

![The Hopf fibration shown with one circle, two linked circles and ten pairwise linked circles.](https://raw.githubusercontent.com/sarthak-hep/sarthak-hep/main/docs/hopf.svg)

In Appendix A.2 of [*Elements of Topology, Differential Geometry and General Relativity for Physicists*](https://arxiv.org/abs/2608.23266), we trace a vector field from 40 starting points. Every path closes into a circle. Pick any two of these circles and they link exactly once.

[Explore the Hopf fibration](https://github.com/sarthak-hep/sarthak-hep/blob/main/docs/book.md#the-hopf-fibration) · [Find all 47 notebooks by chapter](https://github.com/sarthak-hep/sarthak-hep/blob/main/docs/book.md#chapter-guide) · [Download the notebooks](https://github.com/sarthak-hep/DiffGeo_Topology_in_Mathematica/archive/refs/heads/main.zip) · [Co-authors’ repository](https://github.com/diffgeo-topology-mathematica/DiffGeo_Topology_in_Mathematica)

## [Finite groups in Mathematica](https://github.com/sarthak-hep/Group-Theory-by-Mathematica-#readme)

![The six symmetries of a triangle grouped into the identity, rotations and reflections.](https://raw.githubusercontent.com/sarthak-hep/Group-Theory-by-Mathematica-/main/docs/triangle.svg)

How can you tell which representations are hidden inside a set of matrices? Start with the [three-trace example](https://github.com/sarthak-hep/Group-Theory-by-Mathematica-#from-three-traces-to-two-representations), then explore nine collaborative notebooks on permutations, character tables and tensor products. The collection includes individual author credits and links to the [companion materials for our paper](https://github.com/iisc-ug-20/Group_Theory_for_Mathematica).

## All publications and preprints

### Preprints

**[Elements of Topology, Differential Geometry and General Relativity for Physicists: A Mathematica-based Tutorial Approach](https://arxiv.org/abs/2608.23266)**  
B. Ananthanarayan, Souvik Bera, Subhasish Chakrabarty, Souradeep Das, Amitabha Lahiri, Suhas Sheikh and **Sarthak Talukdar**  
Book preprint (2026) · [arXiv:2608.23266](https://arxiv.org/abs/2608.23266) · [Companion notebooks](https://github.com/sarthak-hep/sarthak-hep/blob/main/docs/book.md#chapter-guide)

### Journal articles

**[A Vestige of FZZ Duality in Higher Dimensions](https://doi.org/10.1007/JHEP01%282025%29177)**  
Chethan Krishnan and **Sarthak Talukdar**  
*Journal of High Energy Physics* **01**, 177 (2025) · [arXiv:2411.16669](https://arxiv.org/abs/2411.16669)

**[Group Theory in Physics: An Introduction with Mathematica](https://doi.org/10.1140/epjs/s11734-024-01245-9)**  
B. Ananthanarayan, Souradeep Das, Amitabha Lahiri, Suhas Sheikh and **Sarthak Talukdar**  
*The European Physical Journal Special Topics* **233**, 1443–1513 (2024) · [arXiv:2408.01441](https://arxiv.org/abs/2408.01441) · [Companion notebooks](https://github.com/iisc-ug-20/Group_Theory_for_Mathematica)

### Expository articles

**[An Excursion to the Information Paradox](https://www.journalofyoungphysicists.org/post/an-excursion-to-the-information-paradox)**  
**Sarthak Talukdar**  
*The Journal of Young Physicists*, 9 November 2023
