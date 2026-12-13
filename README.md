# Wilson surfaces and the conformal bootstrap

**Sarthak Talukdar** · Theoretical Physics, King’s College London · [Research portfolio](PORTFOLIO.md)

[Background](#background) · [Notebook guide](#notebook-guide) · [Running the notebooks](#running-the-notebooks) · [AI interventions](#ai-interventions) · [Scientific verification](verification/)

**How much of an interaction can I reconstruct from symmetry, and at what point do I need to know the dynamics?** I study this question for four local excitations on a Wilson surface. My first target was a result that had already been calculated from a membrane action. Recovering it gave me a way to test my method before asking what else the same equations allow.

## Background

A Wilson surface is a two-dimensional defect in the six-dimensional $(2,0)$ theory. Imagine a flat surface and two ways of changing it locally. I can move it in a direction perpendicular to the plane, or rotate the internal direction to which it couples. The first variation inserts a **displacement operator**. The second inserts a **tilt operator**. On the half-BPS surface, which preserves half the supersymmetry, these operators belong to the same [displacement multiplet](https://arxiv.org/abs/2009.10732).

I study the **four-point function of the tilts**. Its dependence on the four positions and internal directions tells us how the excitations interact. Bring two insertions close together and their product can be expanded in local operators. This is the operator product expansion (OPE). It tells us which intermediate states contribute and with what strength.

![Four insertions grouped into the three pairs of pairs, 12 with 34, 13 with 24, and 14 with 23.](docs/channels.svg)

The three pairings describe the same correlator. Consistency between these expansions is called **crossing symmetry**. In the conformal bootstrap, I use that consistency to work backwards from the symmetries and the allowed intermediate states to the correlator.

At large $N$ there is a second description. A membrane, the M2-brane, ends on the Wilson surface and its worldvolume has the geometry of three-dimensional anti-de Sitter space, $\mathrm{AdS}_3$. Drukker, Giombi, Tseytlin and Zhou ([DGTZ](https://arxiv.org/abs/2004.04562)) calculated the leading connected four-point function from the membrane interactions. I used their tree-level answer to identify the kinds of functions to look for. I then set aside their coefficients and asked how far the bootstrap would take me.

## Notebook guide

The ten Mathematica notebooks cover the first 18 months of my PhD and accompany my upgrade report. Steps 1–6 follow the tree-level calculation. Steps 7–8 explain how I approached the first quantum correction, including later work beyond this collection.

| Step | Research question | Mathematica notebooks |
| --- | --- | --- |
| [1. Superspace](#1-building-the-superspace) | How do I implement the symmetry? | [allaboutosp42](allaboutosp42.nb) · [characters](characters.nb) |
| [2. Superblocks](#2-reducing-the-correlator-to-one-function) | Which contributions does supersymmetry tie together? | [Superblocks](Superblocks.nb) |
| [3. Tree level](#3-learning-from-the-membrane-calculation) | Which functions should I allow at tree level? | [D functions](D%20functions.nb) |
| [4. Crossing](#4-solving-crossing-and-braiding) | Which rational coefficients obey the permutation symmetries? | [treeboot](treeboot.nb) · [tower](tower.nb) |
| [5. Constraints](#5-distinguishing-the-solutions) | What fixes the normalisation, and what remains free? | [OPEIntegralTree](OPEIntegralTree.nb) |
| [6. Spectrum](#6-reading-the-spectrum) | What does each solution predict for the exchanged operators? | [AnomalousTree](AnomalousTree.nb) |
| [7. One loop](#7-rethinking-the-one-loop-calculation) | How much of the membrane calculation do I need? | [Ward reconstruction](Superblocks.nb) · later research |
| [8. Elliptic terms](#8-including-elliptic-integrals) | How do I impose crossing on the enlarged set of functions? | [SVHPLs till weight4](SVHPLs%20till%20weight4.nb) · [one-loop crossing](one-loop%20crossing.nb) |

## Symmetry and superblocks

### 1. Building the superspace

My first problem was to write the symmetry generators in a form I could actually use. The surface has left- and right-moving sectors. I started with one copy of the superalgebra $\mathfrak{osp}(4^*|2)$ and represented each insertion by a $3\times3$ supermatrix. It packages a spacetime coordinate, an internal coordinate and two anticommuting coordinates.

Four insertions give eight anticommuting variables. Even before taking a derivative, there are $2^8=256$ possible ordered monomials. A single sign error here would enter every later calculation. I therefore started with examples small enough to work out by hand. The order of operations matters. A derivative can remove an odd coordinate, leaving a term that would have been lost if I had set the odd coordinates to zero at the outset.

#### Superspace code and AI

I built [the Mathematica framework](allaboutosp42.nb) with AI. The derivative `Dtheta` counts the odd factors it passes before removing a variable. I checked the signs by hand, tested matrix inverses on both sides and verified the graded commutators. In the bosonic limit the diagonal of the cross-ratio matrix reads $\chi,\chi,\zeta$. As a larger test, I adapted the construction to $\mathfrak{osp}(4^*|4)$ and compared it with [Ferrero and Meneghelli’s Wilson line calculation](https://arxiv.org/abs/2312.12550).

[characters.nb](characters.nb) handles a related question. Before calculating the contribution of an intermediate state, I need to know which representations can occur when I combine two operators.

<details>
<summary>Two small checks on the representation algebra</summary>

`sl2productexpand[{2}, {2}]` returns labels 0, 2 and 4. The dimensions give $3\times3=1+3+5$. The branching functions `branchsu4tosp4[0,1,0]` and `branchsp4tosu2su2[0,1]` take the six of $SU(4)$ first to a singlet and a five, then split the five into a singlet and a $(2,2)$. The count is $6=1+1+4$.

</details>

### 2. Reducing the correlator to one function

Supersymmetry groups intermediate states into multiplets. The contribution of one such multiplet is a **superconformal block**. Acting on the first pair of insertions with the quadratic Casimir gave me a differential equation for this block. I solved it in two ways. First I combined ordinary conformal blocks with the allowed internal symmetry structures and solved for their relative coefficients. Then I used a superconformal Ward identity to reduce the same problem to a function of one variable.

Here $\chi$ measures the relative positions of the four points and $\zeta$ measures their internal orientations in one chirality. The Ward identity $(\partial_\chi+2\partial_\zeta)G|_{\zeta=\chi}=0$ lets me reconstruct a chiral block in this problem from its value $f(\chi)$ on the line $\zeta=\chi$.

$$
\mathcal D_{\chi,\zeta}f
= f(\chi)-\left(\frac{1}{\chi}-\frac{1}{\zeta}\right)\chi^2 f'(\chi).
$$

Applying the reconstruction in both chiralities meant that I could work with **one reduced function of two spacetime cross-ratios**, $f(\chi,\bar\chi)$. I would use this simplification again at one loop.

#### Superblock code and AI

I used the AI-assisted superspace code to derive the Casimir operator. I checked its output in [Superblocks.nb](Superblocks.nb) by comparing the two solutions and by restricting a published Wilson line result to the internal variables of the surface problem. The two derivations share an input, so the comparison with a different system mattered. The final cell also applies `CovDer` twice to the free answer and subtracts the three expected pairings. The saved difference is zero.

<details>
<summary>A sign check that changes the answer</summary>

In the superspace notebook, `Cas2pt` subtracts `QSPart + QtStPart`. Its final cells also display the projection of that sum separately as `Supersymm`. In the block notebook, `Cas` uses the sign of the displayed expression. To test the convention directly, I expand $(\zeta-\chi)(\mathrm{Cas}-2)G_{B_2}$ near $\chi=0$. The coefficient of $\chi^3$ is $2\zeta(5a-1)$. Hence the weight-three block carries a factor $a=1/5$ relative to the weight-two term. Reversing the sign leaves $-8(\zeta-2)\chi^2$ for generic $\zeta$, independently of $a$.

</details>

## The tree-level answer

### 3. Learning from the membrane calculation

Reducing the number of variables still left infinitely many possible functions. The membrane calculation gave me a starting point. I rewrote its tree-level result in terms of rational functions, logarithms and a particular combination of dilogarithms. I kept this set of functions and replaced the rational factors multiplying them by unknowns.

This choice limits what I can claim. Recovering the DGTZ answer tests whether I can determine the coefficients **within a function space motivated by that answer**. At one loop I would have to find the function space itself.

#### Function basis and AI

I chose which information to carry over from DGTZ before asking AI to help solve for the coefficients. In [D functions.nb](D%20functions.nb), I used `dU` and `dV` to generate the contact integrals from `D1111`, with $U=\chi\bar\chi$ and $V=(1-\chi)(1-\bar\chi)$. The operator `Op` implements the reconstruction from step 2. The combination `2 Li2M + LChiP LOneM` is twice the function `B[2,1]` in the bootstrap code.

There is a useful [check on the two membrane interactions](surface-defect-ward/W5_dgtz_tree.py). The Nambu–Goto and Wess–Zumino contributions each fail the Ward test on their own. Their sum passes. This tests their relative strength. Multiplying both by the same constant would preserve the cancellation.

### 4. Solving crossing and braiding

I still needed to determine the rational factors. Permuting the insertions sends a cross-ratio $x$ to $1-x$ or $x/(x-1)$. These transformations mix the logarithms and dilogarithms. I wanted a way to generate solutions without starting the algebra again each time I allowed a higher pole.

I first worked through a simpler Wilson line equation by hand. The useful idea from invariant theory was to **homogenise** the variables. In the surface problem, the three quantities $(1,U,V)$ transform by permutations up to a common factor. At fixed degree I could organise the polynomial coefficients by their transformation properties. This gave me a way to solve for whole families of coefficients together.

#### Crossing code and AI

I gave AI the hand solution and asked it to extend the method to the other line equations and then to the surface. I compared the line solutions with [Ferrero and Meneghelli](https://arxiv.org/abs/2312.12551) and substituted the surface solutions back into crossing and braiding in Mathematica.

In [treeboot.nb](treeboot.nb) I used a denominator $(\chi-\bar\chi)^7$. In [tower.nb](tower.nb), `cbrules[k,q]` lets me vary it to $(\chi-\bar\chi)^k(UV)^q$. AI helped me speed up the calculation at larger pole orders.

A larger denominator sometimes gave exactly the same answer. At $k=2$, increasing $q$ from zero to one or two introduces a common factor $(UV)^q$ in the numerators. Cancelling it recovers the original family. I had to remove this redundancy before interpreting a new solution as a possible new interaction.

## Families of solutions and operator data

### 5. Distinguishing the solutions

I now had a family of functions that passed the permutation tests. I imposed regularity when the cross-ratios coincide and the short-distance behaviour required by the OPE. In the $q=0$ scan, the solutions at $k=0,\ldots,6$ vanish. **The first nonzero solution occurs at $k=7$.** Its shape is fixed up to one coefficient.

To determine that coefficient, I used an integrated identity. It relates an integral over the correlator to data that can be read off at short distances. This supplied the overall normalisation that the Ward test in step 3 could never determine.

#### Constraint code and AI

In [OPEIntegralTree.nb](OPEIntegralTree.nb), `reg` tests the cancellation of apparent poles and `treecorrelator` implements the constrained solution. I worked out the boundary terms from integration by parts and used AI to check them by numerical integration. Retaining the lower endpoint was essential to recovering the tree-level answer.

<details>
<summary>How the integral fixes the last coefficient</summary>

Write $\lambda$ for the protected OPE correction. With the angular normalisation in [treeboot.nb](treeboot.nb), the integrated identity gives

$$
\frac{\pi\lambda}{18}=-\frac{\pi}{2}
\quad\Longrightarrow\quad
\lambda=-9.
$$

The coefficient of $\chi\bar\chi$ must therefore be $\lambda/9=-1$. The expansion of `ftree1free` gives $-a_0[4,3]/120$, so I set `a0[4,3] -> 120`.

</details>

For larger $k$, I asked what another piece of OPE data could fix. Matching the coefficient of $x^2y^2\log(xy)$ to $-3/5$ fixes `a[0,1,2]` to 2880 at $k=9,10$. At $k=11,12$, `a[0,2,2]` remains free. Here $x,y$ denote $\chi,\bar\chi$.

A [separate calculation in a seven-function basis](tower-and-anomaly/) makes the ambiguity explicit. Two combinations have the same short-distance coefficient $c$, but the integrated anomaly $L$ distinguishes them.

| Candidate | $c$ | $L/\pi$ from the Barnes calculation |
| --- | ---: | ---: |
| $H_{11}$ | 0 | 1 |
| $H_{13}$ | 0 | 0 |

Together these two measurements still leave five independent combinations undetermined. The [calculation notes](tower-and-anomaly/#an-exact-example) also record an unresolved disagreement with an alternative finite sum for $H_{13}$.

One possible origin of the surviving solutions is a set of higher-derivative corrections to the membrane action. Matching a solution to a particular term in the action is a further problem. To find out how two candidates differ physically, I turned to the spectrum they predict.

### 6. Reading the spectrum

A small shift in a scaling dimension produces a logarithm. For one chiral weight,

$$
x^{h+\epsilon\gamma}
=x^h\left(1+\epsilon\gamma\log x+O(\epsilon^2)\right).
$$

This suggested a simple order of calculation. I matched the logarithms first to extract the shifts in the weights. I then subtracted their contribution to the regular terms before solving for the corrections to the OPE coefficients.

#### Spectrum code and AI

I initially asked AI to implement the extraction. The code was too involved for me to verify, so I wrote a Mathematica implementation about one twentieth as long. In [AnomalousTree.nb](AnomalousTree.nb), the $k=20$ calculation contains the base solution and five deformations. The protected coefficient `a1["D","D"]` stays at $-9$. For the base solution, `gamma[2,2]` is $-6/5$ **per chiral weight**, hence $-12/5$ for the full dimension in units of $1/N$.

I gave the first few exact values to AI and asked for a conjecture at general weight. For the diagonal long sector, the [separate Ward calculation](surface-defect-ward/W6c_twisted_unmixing.py) agrees with the following expression for $n=2,\ldots,7$.

$$
\delta\Delta_n=-\frac{(n-1)n(n+1)(n+2)}{2(2n+1)N}.
$$

The tested values support the conjecture. A proof for arbitrary $n$ requires another argument. Where several operators are degenerate, a single correlator can also give a weighted average. Resolving the individual shifts requires additional information.

<details>
<summary>What the restored notebook and Python check reproduce</summary>

The working notebook called `OPE` without saving its definition. The annotated version includes a reconstructed block sum. A [separate Python calculation](tower-and-anomaly/check_ope.py) uses exact fractions and recovers all 29 saved rules through degree six in each variable for the base solution and each of the five deformations. The [derivative example](verification/#one-error-two-checks) shows why matching the dimension shift alone would miss an error in the OPE coefficient.

</details>

**How many pieces of operator data would fix the answer?** In the finite tree-level calculation, 20 distinct nonconstant responses remain after identifying equivalent orientations. [Every choice of five](tower-and-anomaly/#how-many-ope-entries-fix-the-answer) fixes the five deformations. Any four leave at least one free direction. This led to a [test of AI-assisted calculation](verification/selection/). When several measurements are sufficient, can the system choose the one least sensitive to errors?

## Functions and equations at one loop

### 7. Rethinking the one-loop calculation

At tree level I had started from a known membrane answer. At one loop I had no comparable answer from which to read off a basis. My first attempts to obtain the correlator directly from AI gave me little that I could check. I went back to the Witten diagrams, the integrals that describe interactions on the membrane.

[Dean Carmi’s work on loop diagrams in AdS](https://arxiv.org/abs/1910.14340) gave me identities for simplifying the integrals. I still needed the interaction vertices that tell me which integrals to combine. The expressions AI proposed were complicated enough that I could not establish whether they were correct.

The useful step was to return to the Ward identity from step 2. I separated the tensor structures of the four-tilt correlator according to whether they keep or reverse their sign under exchange. Comparing the crossed channels, I found that the exchange-odd part contains enough information to reconstruct the reduced correlator. **Only two Witten diagrams were needed for this part.** This gave me a much smaller calculation to perform.

#### One-loop code and AI

I made the connection with [Chester, Mouland and Virally’s work on reduced correlators](https://arxiv.org/abs/2611.37842) and used AI to help translate my equations into Mellin space. For the two diagrams, I then worked with AI to implement the [supersymmetric M2-brane action](https://arxiv.org/abs/2511.22306) in Mathematica and expand it order by order. I compared the propagators and leading interactions with the published expressions before using the higher terms.

This account describes work beyond the ten upgrade notebooks. The [Ward scripts](surface-defect-ward/) let you test the reconstruction on free and tree-level data. The full membrane expansion and the two diagram evaluations are outside this repository.

### 8. Including elliptic integrals

The diagram calculation changed what I had to allow in the bootstrap. Single-valued harmonic polylogarithms alone were insufficient for the functions I encountered. I needed to include elliptic integrals as well. This left two distinct problems. Do the proposed functions return to their original values when one insertion goes around another? How do they transform when I permute the insertions?

#### Elliptic code and AI

I used AI for numerical checks of single-valuedness and inspected the symbolic tests in [SVHPLs till weight4.nb](SVHPLs%20till%20weight4.nb). The notebook constructs 31 functions through weight four, including the constant. At weight four, two of the 16 entries returned `False`. For `B[4,1]` and `B[4,3]`, [Euler’s dilogarithm identity](docs/monodromy.md) reduces the remaining expressions to zero in the stated domain. Mathematica had stopped short of the needed simplification.

Direct manipulation of the elliptic integrals proved cumbersome. I used series expansions to study their behaviour, then kept the integrals and their derivatives as formal symbols. With AI I implemented the permutation rules and turned the search for rational prefactors into linear algebra. In [one-loop crossing.nb](one-loop%20crossing.nb), crossing exchanges `el1` and `el2`, while the chain rule sends `del1` to `-del2`.

The public notebook combines 15 ordinary terms through weight three, three elliptic channel functions and their three derivatives. `CoefficientRules` collects the resulting expressions in 11 formal symbols. Removing zeros and duplicates leaves **42 equations**. This is where the saved notebook ends. The number of equations alone does not establish their rank.

In my subsequent work I compared the bootstrap and membrane calculations to constrain a contact-term ambiguity. A further check is whether the double logarithms agree with the operator data after accounting for [mixing between degenerate operators](https://arxiv.org/abs/2312.12551). Two sets of shifts can have the same weighted mean and different mean squares. This brings me back to the original question of which observations actually distinguish the solutions.

## Research code and lecture notes

The same questions led to three companion projects. The first two revisit the calculation above. The third grew out of a practical difficulty in step 2. If I change the external fields, can I generate the new blocks from ones I already know while keeping the exchanged representation fixed? The Python examples run independently of the Mathematica notebooks.

| Project | Calculation to try |
| --- | --- |
| [Surface-defect Ward identities](surface-defect-ward/) | Test the two membrane interactions separately, then check that their sum satisfies the Ward identities. |
| [Towers of solutions and the defect anomaly](tower-and-anomaly/) | Compute two observables exactly and find the five directions they leave undetermined in a seven-function basis. |
| [Weight-shifting operators](weight-shifting/) | Start with a one-dimensional block, then alter a coefficient to test which tensor channels detect the error. [Read the lecture notes](weight-shifting/ws_lectures.pdf). |

The [original scripts and lecture source](https://github.com/sarthak-hep/PhD-Upgrade/tree/dd85d6d0d466de9e2aad912ffa78b26ea3fd2c80) are preserved in Git history. The current version uses local paths, separates the SymPy and FLINT caches and corrects the second sequence of raising operations in the $\bar D_{3533}$ consistency check.

## Running the notebooks

[Download the complete project](https://github.com/sarthak-hep/PhD-Upgrade/archive/refs/heads/main.zip) or open any linked notebook in Mathematica. The originals were saved in version 14.3. Use a fresh kernel for each file and evaluate the definitions in order. Symbols such as `B`, `k` and `q` have local conventions. Expand closed input groups to see long saved outputs.

- **Try the first nonzero tree solution.** In `OPEIntegralTree.nb`, evaluate the definitions through `rules`. The first line of the code below returns seven zeros. Continue through the definition of `treecorrelator` and compare the $k=7$ result.
- **Check the OPE without Mathematica.** From the repository root, run `python3 tower-and-anomaly/check_ope.py` with Python 3.9 or later. It uses only the standard library.
- **Reading saved outputs.** Results come from the original working sessions. In the tower scan, the earlier displays at $k=9,10$ already lack a parameter that the later anomaly calculation solves for. Re-evaluate both stages in one session before comparing. The [original notebooks](https://github.com/sarthak-hep/PhD-Upgrade/tree/38152ad3571f20d254f0a1f0faf023272a212f3a) preserve the exploratory cells and interrupted runs.

```mathematica
Table[ftree[x, y, i, 0] /. rules[i, 0] // Simplify, {i, 0, 6}]
(* {0, 0, 0, 0, 0, 0, 0} *)

treecorrelator[x, y, 7, 0] // Simplify
```

<a name="how-i-check-ai-assisted-calculations"></a>

## AI interventions

The most useful way I found to work with AI was to solve a small case, explain why it worked and give the model a larger calculation with a check I could carry out myself. When that check was missing, I sometimes had to rewrite the code or change the physics question first.

Each link goes back to the code and the decision at that stage.

| Step | What I used AI for | What I decided or checked |
| --- | --- | --- |
| [1. Superspace](#superspace-code-and-ai) | Implementing the algebra of anticommuting coordinates | I tested small products by hand and compared the framework with a Wilson line calculation. |
| [2. Superblocks](#superblock-code-and-ai) | Carrying out the superspace algebra behind the Casimir equation | I solved the equation two ways and checked the free correlator. |
| [3. Function basis](#function-basis-and-ai) | Working with a specified set of functions and unknown rational coefficients | I chose the basis from the known membrane answer and identified what that choice assumed. |
| [4. Crossing](#crossing-code-and-ai) | Extending my hand calculation and speeding up the search | I tested the permutations and identified equivalent solutions. |
| [5. Physical constraints](#constraint-code-and-ai) | Numerical checks on the boundary terms | I selected the OPE and integral constraints and identified what they left free. |
| [6. Operator data](#spectrum-code-and-ai) | Proposing an implementation and later a general formula | I replaced the implementation and tested the conjecture against finite data. |
| [7. One-loop diagrams](#one-loop-code-and-ai) | Translating the equations and expanding the action after the reduction | I isolated the exchange-odd part and checked lower orders against the literature. |
| [8. Elliptic functions](#elliptic-code-and-ai) | Numerical continuation and symbolic coefficient matching | I separated a simplification failure from the question of which functions the physics requires. |

These decisions led to two experiments in scientific verification. The [review pilot](verification/#one-error-two-checks) asks whether an AI reviewer notices that two omitted derivatives change the OPE coefficient while leaving a dimension shift untouched. The [channel selection exercise](verification/selection/) asks the system to decide which quantity to compute next. The [proposed study with physicists](verification/study-design.md) separates the choice of a check from the interpretation of its result.

[Back to the notebook guide](#notebook-guide) · [Research portfolio](PORTFOLIO.md)
