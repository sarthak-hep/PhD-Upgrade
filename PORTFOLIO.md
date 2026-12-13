<a name="sarthak-talukdar"></a>

# <picture><img src="https://raw.githubusercontent.com/sarthak-hep/sarthak-hep/main/docs/masthead.svg" alt="Sarthak Talukdar · Conformal field theory, holography and AI for science" width="100%"></picture>

**PhD candidate in theoretical physics** · Department of Mathematics, [King’s College London](https://www.kcl.ac.uk/people/sarthak-talukdar)

[GitHub profile](https://github.com/sarthak-hep) · [INSPIRE](https://inspirehep.net/authors/2750926) · [Google Scholar](https://scholar.google.com/citations?user=TLcUncMAAAAJ&hl=en) · [Publications](#all-publications-and-preprints) · [Collaborations](https://github.com/sarthak-hep/sarthak-hep/blob/main/docs/publications.md)

I work on supersymmetric defects, conformal field theory and holography. My PhD supervisor is Nadav Drukker. I also study how AI systems choose and verify calculations, using examples from my own research where the consequences of a choice can be computed exactly.

[AI for science](#ai-for-science) · [Wilson surfaces](#wilson-surfaces-and-conformal-bootstrap) · [Weight shifting](#weight-shifting-operators) · [Black holes](#winding-strings-and-black-hole-entropy) · [Books and teaching](#books-and-teaching)

## AI for science

<a name="evaluating-ai-as-a-scientific-reviewer"></a>

### Which calculation should come next?

During my PhD I found families of four-point functions that passed the same symmetry tests. To tell them apart, I needed an observable on which they disagreed. This raised a question about the work I was delegating to AI. **If I give a model the freedom to choose its next calculation, what constitutes a good choice?**

Consider five unknown coefficients and four known shifts in the spectrum of a Wilson surface. I want to predict a fifth shift, $\gamma_{2,4}$, which I cannot measure directly. There are four possible additional inputs. Each would determine the target exactly. Their sensitivity to error is markedly different.

[![Error amplification in the reconstruction of gamma 2,4. The fifth input gamma 3,5 amplifies absolute errors by 1.93, while gamma 2,2 amplifies them by about 36.5 million.](verification/selection/gain.svg)](verification/selection/#the-fifth-measurement)

*The four known shifts are the diagonal entries from (3,3) to (6,6). The calculation assumes equal absolute error bounds and allows every combination of signs. Each multiplier gives the largest possible error in the target per unit of input error.*

The [development experiment](verification/selection/#model-results) gave an AI assistant 18 such decisions in two presentation orders. Without calculation tools, it selected the least sensitive input in 18 and 15 cases. With Python, it did so in all 18 cases in each order. Four sessions on one matrix leave the effect of tool access open. The [case records](verification/selection/trials/by_case.csv) show exactly which choices changed and by how much.

[Run the evaluation](verification/selection/#reproduce-the-calculation) · [Inspect the inputs](verification/selection/responses.csv) · [Read the scoring code](verification/selection/evaluate.py)

### What does a passing scientific check establish?

A second problem arises even with perfect arithmetic. Suppose an OPE coefficient distinguishes two candidates. A measurement rules out one of them. Does it determine the target? In this [worked notebook](verification/one_check.ipynb), a third candidate agrees with every revealed value and changes $\gamma_{2,4}$ from zero to one. The [finite calculation](tower-and-anomaly/#how-many-ope-entries-fix-the-answer) also identifies when the data are sufficient.

| Scientific judgement | Evidence to inspect |
| --- | --- |
| Can the test detect the proposed error? | [Dropping two derivatives](verification/#one-error-two-checks) preserves a dimension shift and changes an OPE coefficient. |
| Did a symbolic failure expose a physical inconsistency? | [Two apparent monodromy failures](docs/monodromy.md) disappear after applying a dilogarithm identity on the stated branch. |
| Does an explicit request for a counterexample improve review? | [Both prompts reached the ceiling](verification/#results) in a small pilot. The [proposed study](verification/study-design.md) separates the choice of evidence from its interpretation. |

### Scientific epistemology in AI-assisted research

I distinguish a check that confirms consistency, a check that eliminates a particular rival and evidence that fixes a prediction across every allowed alternative. Which of these is needed depends on the claim. The [research note](verification/research.md) connects this distinction to severe testing, experimental design and AI governance. It also sets out a [review protocol](verification/study-design.md#testing-a-review-policy) for testing whether a short record of the calculation helps another scientist spot an overclaim.

## Wilson surfaces and conformal bootstrap

![Three pairings of the same four operator insertions.](docs/channels.svg)

For my PhD I study a two-dimensional defect in the six-dimensional $(2,0)$ theory. A local rotation of its internal orientation inserts a tilt operator. The four-point function of these operators can be calculated from a membrane action or reconstructed by comparing the three expansions above.

I built an analytic superspace framework in Mathematica, derived the superconformal blocks and used invariant theory to organise solutions of crossing and braiding. Short-distance data and an integrated constraint recovered the leading membrane answer. Allowing more singular terms exposed a tower of candidate corrections.

At one loop I returned to the Ward identity when the interaction terms suggested by AI proved difficult to verify. The exchange-odd part of the correlator reduced the problem to two Witten diagrams. I then used AI to implement the action and its perturbative expansion. The [public crossing notebook](one-loop%20crossing.nb) ends at 42 equations. The [research narrative](README.md#7-rethinking-the-one-loop-calculation) distinguishes this calculation from later work on the diagrams and operator mixing.

[Follow all eight steps](README.md#background) · [Ten annotated notebooks](README.md#notebook-guide) · [AI interventions by step](README.md#ai-interventions)

### Ward identities on a surface defect

The two membrane interactions [fail a Ward identity separately](surface-defect-ward/#testing-the-cancellation-between-brane-interactions). Across three test points the residual for their sum falls below $2\times10^{-37}$ in the stated units. This checks the relative coefficient. Multiplying both terms by a common factor preserves the identity.

### Towers of solutions and the defect anomaly

The integrated anomaly separates two solutions with the same leading short-distance coefficient. In the seven-function basis, the Barnes calculation leaves five directions free. The [calculation notes](tower-and-anomaly/#an-exact-example) record a discrepancy with a second formula. A separate [Python implementation](tower-and-anomaly/check_ope.py) recovers 29 operator data entries for each of six columns in the Mathematica calculation through degree six in both variables.

### Weight-shifting operators

Can I change the external fields of a superconformal block while keeping the exchanged representation fixed? I adapted a [construction for unitary supergroups](https://arxiv.org/abs/2506.08682) to orthosymplectic symmetry and worked with AI to implement covariance tests. Changing one coefficient breaks covariance in three of four tensor examples. The fourth projection removes the term that was changed.

[Lecture notes (PDF)](weight-shifting/ws_lectures.pdf) · [LaTeX source](weight-shifting/lecture_notes_source/ws_lectures.tex) · [Reproduce the four tests](weight-shifting/#test-what-happens-when-a-coefficient-is-wrong) · [Python and Wolfram Language](weight-shifting/code/)

## Winding strings and black hole entropy

In [*A Vestige of FZZ Duality in Higher Dimensions*](https://arxiv.org/abs/2411.16669), Chethan Krishnan and I reduced the dilaton and winding equations to a first-order system. In the low-temperature limit, a winding condensate at its critical amplitude reproduces the entropy of a four-dimensional Schwarzschild black hole.

## Books and teaching

### [Topology, geometry and relativity in Mathematica](https://github.com/sarthak-hep/DiffGeo_Topology_in_Mathematica)

![The Hopf fibration shown with one circle, two linked circles and ten pairwise linked circles.](https://raw.githubusercontent.com/sarthak-hep/sarthak-hep/main/docs/hopf.svg)

In Appendix A.2 of [*Elements of Topology, Differential Geometry and General Relativity for Physicists*](https://arxiv.org/abs/2608.23266), we trace a vector field numerically from 40 starting points. The integral curves are circles. Any two distinct fibres link once.

[Explore the Hopf fibration](https://github.com/sarthak-hep/sarthak-hep/blob/main/docs/book.md#the-hopf-fibration) · [Find all 47 notebooks by chapter](https://github.com/sarthak-hep/sarthak-hep/blob/main/docs/book.md#chapter-guide) · [Download the notebooks](https://github.com/sarthak-hep/DiffGeo_Topology_in_Mathematica/archive/refs/heads/main.zip) · [Co-authors’ repository](https://github.com/diffgeo-topology-mathematica/DiffGeo_Topology_in_Mathematica)

### [Finite groups in Mathematica](https://github.com/sarthak-hep/Group-Theory-by-Mathematica-#readme)

![The six symmetries of a triangle grouped into the identity, rotations and reflections.](https://raw.githubusercontent.com/sarthak-hep/Group-Theory-by-Mathematica-/main/docs/triangle.svg)

How can you tell which representations are hidden inside a set of matrices? Start with the [three-trace example](https://github.com/sarthak-hep/Group-Theory-by-Mathematica-#from-three-traces-to-two-representations), then explore nine collaborative notebooks on permutations, character tables and tensor products. The collection includes individual author credits and links to the [companion materials for our paper](https://github.com/iisc-ug-20/Group_Theory_for_Mathematica).

## All publications and preprints

[Co-author index](https://github.com/sarthak-hep/sarthak-hep/blob/main/docs/publications.md#co-author-index) · [Download the interactive page (HTML)](https://github.com/sarthak-hep/sarthak-hep/raw/refs/heads/main/docs/index.html)

<a href="https://github.com/sarthak-hep/sarthak-hep/blob/main/docs/publications.md#co-author-index"><picture><source media="(max-width: 620px)" srcset="https://raw.githubusercontent.com/sarthak-hep/sarthak-hep/main/docs/network-mobile.svg"><img src="https://raw.githubusercontent.com/sarthak-hep/sarthak-hep/main/docs/network.svg" alt="Sarthak Talukdar and 7 co-authors. See the author index for all names and titles." width="100%"></picture></a>

ST is Sarthak Talukdar. Lines connect authors who share a publication. A filled circle marks two works with me and an open circle marks one.

<a name="preprints"></a>

### 2026

**[Elements of Topology, Differential Geometry and General Relativity for Physicists: A Mathematica-based Tutorial Approach](https://arxiv.org/abs/2608.23266)**<br>
B. Ananthanarayan, Souvik Bera, Subhasish Chakrabarty, Souradeep Das, Amitabha Lahiri, Suhas Sheikh and **Sarthak Talukdar**<br>
Book preprint (2026) · [arXiv:2608.23266](https://arxiv.org/abs/2608.23266) · [Companion notebooks](https://github.com/sarthak-hep/sarthak-hep/blob/main/docs/book.md#chapter-guide)

<a name="journal-articles"></a>

### 2025

**[A Vestige of FZZ Duality in Higher Dimensions](https://doi.org/10.1007/JHEP01%282025%29177)**<br>
Chethan Krishnan and **Sarthak Talukdar**<br>
*Journal of High Energy Physics* **01**, 177 (2025) · [DOI](https://doi.org/10.1007/JHEP01%282025%29177) · [arXiv:2411.16669](https://arxiv.org/abs/2411.16669)

### 2024

**[Group Theory in Physics: An Introduction with Mathematica](https://doi.org/10.1140/epjs/s11734-024-01245-9)**<br>
B. Ananthanarayan, Souradeep Das, Amitabha Lahiri, Suhas Sheikh and **Sarthak Talukdar**<br>
*The European Physical Journal Special Topics* **233**, 1443–1513 (2024) · [DOI](https://doi.org/10.1140/epjs/s11734-024-01245-9) · [arXiv:2408.01441](https://arxiv.org/abs/2408.01441) · [Companion notebooks](https://github.com/iisc-ug-20/Group_Theory_for_Mathematica)

<a name="expository-articles"></a>

### 2023

**[An Excursion to the Information Paradox](https://www.journalofyoungphysicists.org/post/an-excursion-to-the-information-paradox)**<br>
**Sarthak Talukdar**<br>
*The Journal of Young Physicists*, 9 November 2023
