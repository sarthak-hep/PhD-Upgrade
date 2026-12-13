# Why did two single-valuedness checks return `False`?

[Notebook collection](../README.md) · [Open the source notebook](../SVHPLs%20till%20weight4.nb) · [Research portfolio](../PORTFOLIO.md)

A logarithm can change by a multiple of $2\pi i$ after a trip around a branch point. The combinations of functions used here should return to their original values when the two variables circle the branch point in opposite directions. The difference after that trip is the **monodromy residual**.

In [SVHPLs till weight4.nb](../SVHPLs%20till%20weight4.nb), there are 31 basis elements across weights zero to four. At weight four, the first symbolic check returns `True` for 14 of the 16 elements. The exceptions are `B[4,1]` and `B[4,3]`.

The key detail is `TrueQ`. A test wrapped in `TrueQ` returns `False` both when the equality is false and when the expression has failed to simplify to the literal value `True`. To tell the difference, inspect the residual itself.

## A hand check

Write $x$ and $y$ for the notebook's two cross-ratio variables. Use the same base region $0<x,y<1$ when simplifying the logarithms. Define

$$
D(z)=\operatorname{Li}_2(z)+\operatorname{Li}_2(1-z)+\log z\log(1-z)-\frac{\pi^2}{6}.
$$

Euler's reflection identity gives $D(z)=0$ for $0<z<1$. You can see this by differentiating the right-hand side. The derivatives cancel, and taking $z\to 0^+$ fixes the constant.

For the continuation around one, set

$$
u=\log(xy), \qquad v=2\log\frac{1-x}{1-y}+4\pi i.
$$

Regrouping the terms in the two saved outputs, `Out[54]` and `Out[55]`, gives

$$
R_{4,1}=-i\pi u\left[D(x)+D(y)\right],
$$

$$
R_{4,3}=\frac{i\pi}{2}\left[(u+v)D(x)+(u-v)D(y)\right].
$$

Both vanish. The ratio inside the logarithm in $v$ is important. The branch assumptions allow us to split that logarithm into a difference of two real logarithms. Extending the same manipulation to arbitrary complex inputs would require a fresh check of the branches.

## Follow the calculation in Mathematica

1. In a fresh kernel, evaluate the basis definitions and the rules under **Checking vanishing monodromy**. The notebook denotes the two variables by `\[Chi]` and `\[Chi]b`.
2. Find which entries remain unresolved with the original test.

```mathematica
basis4 = SVHPLBasis[4][\[Chi], \[Chi]b];
Position[singleValuedQ /@ basis4, False]
(* {{14}, {16}} in the saved ordering *)
```

3. Evaluate the definitions of `unbranchForm` and `identityReduce` near the end of the notebook. Keep the residuals until the last step so that you can examine them before and after the identity.

```mathematica
residuals = Table[
  Simplify[unbranchForm[monodromyAroundOne[B[4, j][\[Chi], \[Chi]b]]]],
  {j, {1, 3}}
];
identityReduce /@ residuals
(* {0, 0} *)
```

The notebook saves these last two zeros in separate output cells. This check resolves the two residuals for the continuation rules used here. Whether the chosen functions span a particular loop calculation is a separate question.

The notebook follows the single-valued harmonic polylogarithm conventions in [Dixon, Duhr and Pennington, Appendix A](https://arxiv.org/abs/1207.0186).
