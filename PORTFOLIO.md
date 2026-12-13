# Sarthak Talukdar

**Theoretical physics PhD researcher at King’s College London**

[King’s College London](https://www.kcl.ac.uk/people/sarthak-talukdar) · [INSPIRE](https://inspirehep.net/authors/2750926) · [Personal website](https://sites.google.com/view/sarthak-talukdar/bio)

I study how excitations interact on two-dimensional surfaces in quantum field theory. I use Mathematica and Python to solve symmetry equations and test which solutions describe a physical system. I also co-authored a [book on topology, differential geometry and general relativity](https://github.com/sarthak-hep/sarthak-hep/blob/main/docs/book.md) for physics students.

## [Wilson surfaces and the conformal bootstrap](https://github.com/sarthak-hep/PhD-Upgrade#readme)

![Three ways of pairing the same four operator insertions.](https://raw.githubusercontent.com/sarthak-hep/PhD-Upgrade/main/docs/channels.svg)

The three pairings describe the same four-point function. Requiring them to agree constrains the answer, but several solutions can survive. In my PhD work I use short-distance expansions and integral identities to distinguish them.

- [Ten annotated Mathematica notebooks](https://github.com/sarthak-hep/PhD-Upgrade#notebook-guide) follow the calculation from superspace and superconformal blocks to tree-level solutions and one-loop crossing equations. Each includes the physics question, the calculation and checks on the result.
- [From a four-point function to operator dimensions](https://github.com/sarthak-hep/PhD-Upgrade#families-of-solutions-and-operator-data) explains how logarithms encode changes in the spectrum. A [standalone Python check](https://github.com/sarthak-hep/PhD-Upgrade/blob/main/tower-and-anomaly/check_ope.py) recovers all 29 saved rules with exact fractions.
- [Why did two tests return False?](https://github.com/sarthak-hep/PhD-Upgrade/blob/main/docs/monodromy.md) A worked example of how a dilogarithm identity resolves two apparent failures of a symbolic calculation. The derivation can be read directly on GitHub.

### [Ward identities on a surface defect](https://github.com/sarthak-hep/PhD-Upgrade/tree/main/surface-defect-ward)

A symmetry test can fail for each contribution to a correlator and pass for their sum. In the [tree-level calculation](https://github.com/sarthak-hep/PhD-Upgrade/blob/main/surface-defect-ward/W5_dgtz_tree.py), I separate the two membrane interactions and test each one at three pairs of cross-ratios. The individual terms give nonzero residuals. Together they cancel to within $2\times10^{-37}$ in the units used by the code. The test is sensitive to the relative strength of the two interactions.

### [Towers of solutions and the defect anomaly](https://github.com/sarthak-hep/PhD-Upgrade/tree/main/tower-and-anomaly)

How far do two independent constraints narrow a family of solutions? Two examples, $H_{11}$ and $H_{13}$, have the same vanishing short-distance coefficient. The integrated anomaly separates them, giving $1$ and $0$ in units of $\pi$. The [exact calculation](https://github.com/sarthak-hep/PhD-Upgrade/blob/main/tower-and-anomaly/s5_two_functionals_exact.py) leaves five independent combinations invisible to both tests in the seven-function basis.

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

## Selected papers

- [A Vestige of FZZ Duality in Higher Dimensions](https://arxiv.org/abs/2411.16669) — with Chethan Krishnan, *Journal of High Energy Physics* (2025).
- [Group Theory in Physics: An Introduction with Mathematica](https://arxiv.org/abs/2408.01441) — with B. Ananthanarayan, Souradeep Das, Amitabha Lahiri and Suhas Sheikh, *European Physical Journal Special Topics* (2024).
