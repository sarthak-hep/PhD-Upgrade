(* ::Package:: *)

(* ::Title:: *)
(*Weight-shifting operators of osp(4m*|2n) on analytic superspace*)


(* ::Text:: *)
(*Companion to the note "Weight-shifting operators for orthosymplectic superblocks".*)
(*Mirrors the Python scripts check_algebra.py, check_ws.py, fit_box.py, check_m2.py and bubble.py step by step,*)
(*with the same check names. Python is the reference implementation; every check there ran.*)
(*This file ran in Mathics3 10.0.1 for n = 1: C1 (gamma = 7/3), C3, the C3 negative control and C10 all PASS.*)
(*It has not been run in Mathematica itself (no kernel was available); evaluate it and compare report[].*)
(*Symbolic gamma in C1 exceeds Mathics3's default $IterationLimit; Mathematica handles it, or pass a number.*)


(* ::Section:: *)
(*0. Conventions*)


(* ::Text:: *)
(*Upgrade report (Talukdar) eq. (4.15), App. A/B; Ferrero-Meneghelli 2312.12550 eq. (2.10) for n = 2.*)
(*X = {{x, th}, {-Transpose[th], y}}, x antisymmetric 2m x 2m (t eps for m = 1), y symmetric n x n, th odd 2m x n.*)
(*Supertranspose: {{A,B},{C,D}}^st = {{A^T, C^T},{-B^T, D^T}}.  Sigma X == X^st,  Sigma = diag(-1_{2m} | 1_n),  k1 = -Sigma.*)
(*K = {{0, k1},{1, 0}} on W = U + U', U = C^{2m|n}.  Lie algebra h = (a b; c d):  c^st = Sigma c, d = -k1 a^st k1, b = b^st Sigma.*)
(*deltaX = c + d.X - X.a - X.b.X.  Fields: F'(X') = sdet(A+BX)^gamma rho(A+BX) F(X);  pi(h) F = gamma str(a+bX) F + rho(a+bX) F - deltaX.dF.*)
(*Report generators (4.21) = -pi(h) with gamma = k.  Odd derivatives are LEFT derivatives.*)


ClearAll["Global`*"];
$checks = {};
check[name_String, ok_] := (AppendTo[$checks, {name, If[TrueQ[ok], "PASS", "FAIL"]}]; ok);
report[] := Grid[Prepend[$checks, {"check", "result"}], Frame -> All];


(* ::Section:: *)
(*1. Grassmann algebra*)


(* ::Text:: *)
(*An element is gr[{{mono1, c1}, {mono2, c2}, ...}] with each mono a sorted list of odd-generator numbers.*)
(*A plain list representation is used (not Association) so that the file also runs in Mathics3.*)


gNorm[l_List] := gr[DeleteCases[Map[{#[[1, 1]], Together[Total[#[[All, 2]]]]} &, GatherBy[l, First]], {_, 0}]];
gLift[x_gr] := x;
gLift[x_] := If[x === 0, gr[{}], gr[{{{}, x}}]];
gAdd[a_, b_] := gNorm[Join[First[gLift[a]], First[gLift[b]]]];
gScale[c_, a_] := gNorm[Map[{#[[1]], c #[[2]]} &, First[gLift[a]]]];
gNeg[a_] := gScale[-1, a];
gSub[a_, b_] := gAdd[a, gNeg[b]];
(* portable permutation sign (Mathics3 leaves Signature[{}] unevaluated) *)
permSign[l_List] := (-1)^Total[Flatten[Table[If[l[[i]] > l[[j]], 1, 0], {i, Length[l]}, {j, i + 1, Length[l]}]]];
monoMul[{k1_, c1_}, {k2_, c2_}] := If[Intersection[k1, k2] =!= {}, {},
   {{Sort[Join[k1, k2]], permSign[Join[k1, k2]] c1 c2}}];
gMul[a_, b_] := gNorm[Flatten[Table[monoMul[p, q], {p, First[gLift[a]]}, {q, First[gLift[b]]}], 2]];
gD[a_, x_Symbol] := gNorm[Map[{#[[1]], D[#[[2]], x]} &, First[gLift[a]]]];
(* left derivative with respect to odd generator number i *)
gDodd[a_, i_Integer] := gNorm[Flatten[Map[
     If[MemberQ[#[[1]], i], With[{p = First[First[Position[#[[1]], i]]]}, {{Delete[#[[1]], p], (-1)^(p - 1) #[[2]]}}], {}] &,
     First[gLift[a]]], 1]];
gZeroQ[a_] := (First[gNorm[Map[{#[[1]], Simplify[#[[2]]]} &, First[gLift[a]]]]] === {});
oddCount = 0;
newOdd[name_String] := (oddCount++; oddNameF[oddCount] = name; gr[{{{oddCount}, 1}}]);


(* ::Subsection:: *)
(*Matrices of Grassmann elements*)


mMul[A_, B_] := Table[Fold[gAdd, gr[{}], Table[gMul[A[[i, l]], B[[l, j]]], {l, Length[B]}]], {i, Length[A]}, {j, Length[First[B]]}];
mAdd[A_, B_] := MapThread[gAdd, {A, B}, 2];
mSub[A_, B_] := MapThread[gSub, {A, B}, 2];
mNeg[A_] := Map[gNeg, A, {2}];
(* supertranspose with row parities pr and column parities pc *)
mST[M_, pr_, pc_] := Table[gScale[(-1)^Mod[(pr[[i]] + pc[[j]]) pc[[j]], 2], M[[i, j]]], {j, Length[pc]}, {i, Length[pr]}];
strace[M_, p_] := Fold[gAdd, gr[{}], Table[gScale[(-1)^p[[i]], M[[i, i]]], {i, Length[p]}]];
mZero[n_, m_] := Table[gr[{}], {n}, {m}];
blockJoin[{{A_, B_}, {C_, D_}}] := Join[MapThread[Join, {A, B}], MapThread[Join, {C, D}]];
mId[n_] := Table[If[i == j, gr[{{{}, 1}}], gr[{}]], {i, n}, {j, n}];


(* ::Section:: *)
(*2. Superspace and the Lie superalgebra (m = 1)*)


(* ::Text:: *)
(*Coordinates t, y[i,j] (i <= j), odd th[a,i]; X as in (4.2) of the note.*)


setupSpace[n_] := Module[{},
   nR = n; kU = 2 + n; par = Join[{0, 0}, ConstantArray[1, n]];
   ySym[i_, j_] := ySym[j, i] /; i > j;
   ySym[i_, j_] := ySym[i, j] = Symbol["y" <> ToString[i] <> ToString[j]];
   thG = Table[newOdd["th" <> ToString[a] <> ToString[i]], {a, 0, 1}, {i, 0, n - 1}];
   thIdx = Map[#[[1, 1, 1, 1]] &, thG, {2}];
   Xm = mZero[kU, kU];
   Xm[[1, 2]] = gr[{{{}, t}}]; Xm[[2, 1]] = gr[{{{}, -t}}];
   Do[Xm[[a, 2 + i]] = thG[[a, i]]; Xm[[2 + i, a]] = gNeg[thG[[a, i]]], {a, 2}, {i, n}];
   Do[Xm[[2 + i, 2 + j]] = gr[{{{}, ySym[i - 1, j - 1]}}], {i, n}, {j, n}];
   k1m = Table[If[i == j, gr[{{{}, If[par[[i]] == 0, 1, -1]}}], gr[{}]], {i, kU}, {j, kU}];
   bosVars = Join[{t}, Union@Flatten@Table[ySym[i, j], {i, 0, n - 1}, {j, 0, n - 1}]];
  ];

rnd[] := RandomInteger[{-9, 9}]/RandomInteger[{1, 5}];
(* random element of osp(4|2n); odd entries multiply the odd parameter eps *)
lieElement[eps_] := Module[{a, b, c, d, n = nR, k = kU, s},
   a = Table[If[par[[i]] == par[[j]], gLift[rnd[]], gScale[rnd[], eps]], {i, k}, {j, k}];
   c = mZero[k, k]; s = rnd[]; c[[1, 2]] = gLift[s]; c[[2, 1]] = gLift[-s];
   Do[With[{v = gScale[rnd[], eps]}, c[[al, 2 + i]] = v; c[[2 + i, al]] = gNeg[v]], {al, 2}, {i, n}];
   Do[With[{v = rnd[]}, c[[2 + i, 2 + j]] = gLift[v]; c[[2 + j, 2 + i]] = gLift[v]], {i, n}, {j, i, n}];
   b = mZero[k, k]; s = rnd[]; b[[1, 2]] = gLift[s]; b[[2, 1]] = gLift[-s];
   Do[With[{v = gScale[rnd[], eps]}, b[[al, 2 + i]] = v; b[[2 + i, al]] = v], {al, 2}, {i, n}];
   Do[With[{v = rnd[]}, b[[2 + i, 2 + j]] = gLift[v]; b[[2 + j, 2 + i]] = gLift[v]], {i, n}, {j, i, n}];
   d = mNeg[mMul[k1m, mMul[mST[a, par, par], k1m]]];
   {a, b, c, d}];

deltaX[{a_, b_, c_, d_}] := mSub[mSub[mAdd[c, mMul[d, Xm]], mMul[Xm, a]], mMul[mMul[Xm, b], Xm]];

(* vector field deltaX.d acting on a Grassmann element F *)
vecField[h_] := Module[{dX = deltaX[h]},
   Function[F, Fold[gAdd, gMul[dX[[1, 2]], gD[F, t]],
     Join[
      Flatten@Table[gMul[dX[[2 + i, 2 + j]], gD[F, ySym[i - 1, j - 1]]], {i, nR}, {j, i, nR}],
      Flatten@Table[gMul[dX[[a, 2 + i]], gDodd[F, thIdx[[a, i]]]], {a, 2}, {i, nR}]]]]];

(* pi(h) on a scalar superfield of weight gamma *)
piScalar[h_, gam_][F_] := Module[{M = mAdd[h[[1]], mMul[h[[2]], Xm]]},
   gSub[gMul[gScale[gam, strace[M, par]], F], vecField[h][F]]];

randomSuperfield[parity_] := Module[{monos},
   monos = Select[Subsets[Flatten[thIdx]], EvenQ[Length[#] - parity] &];
   gNorm[Map[{Sort[#], Sum[rnd[] v, {v, Join[{1}, bosVars]}]} &, monos]]];


(* ::Section:: *)
(*3. Check C1: pi is a Lie superalgebra homomorphism*)


commutatorElement[h1_, h2_] := Module[{H1, H2, Hc, k = kU},
   H1 = blockJoin[{{h1[[1]], h1[[2]]}, {h1[[3]], h1[[4]]}}];
   H2 = blockJoin[{{h2[[1]], h2[[2]]}, {h2[[3]], h2[[4]]}}];
   Hc = mSub[mMul[H1, H2], mMul[H2, H1]];
   {Hc[[1 ;; k, 1 ;; k]], Hc[[1 ;; k, k + 1 ;;]], Hc[[k + 1 ;;, 1 ;; k]], Hc[[k + 1 ;;, k + 1 ;;]]}];

checkHomomorphism[n_, gam_] := Module[{e1, e2, h1, h2, hc, F, lhs, rhs},
   setupSpace[n]; e1 = newOdd["e1"]; e2 = newOdd["e2"];
   h1 = lieElement[e1]; h2 = lieElement[e2]; hc = commutatorElement[h1, h2];
   F = randomSuperfield[0];
   lhs = gSub[piScalar[h1, gam][piScalar[h2, gam][F]], piScalar[h2, gam][piScalar[h1, gam][F]]];
   rhs = piScalar[hc, gam][F];
   gZeroQ[gSub[lhs, rhs]]];


(* ::Section:: *)
(*4. Weight-shifting operators (5.1), (5.4): frames and the matrix derivative (4.6)*)


frameS[] := Join[mId[kU], Xm];                       (* s(X) = (1; X) *)
frameShat[] := Join[mZero[kU, kU], mId[kU]];         (* shat = (0; 1) *)
sig = Function[i, If[par[[i]] == 0, 1, -1]];

(* matrix derivative frakD F (4.6): dF = str(dX . frakD F) *)
frakD[F_] := Module[{M = mZero[kU, kU]},
   M[[1, 2]] = gScale[-1/2, gD[F, t]]; M[[2, 1]] = gScale[1/2, gD[F, t]];
   Do[M[[a, 2 + i]] = gScale[1/2, gDodd[F, thIdx[[a, i]]]]; M[[2 + i, a]] = gScale[1/2, gDodd[F, thIdx[[a, i]]]], {a, 2}, {i, nR}];
   Do[M[[2 + i, 2 + j]] = gScale[If[i == j, -1, -1/2], gD[F, ySym[i - 1, j - 1]]], {i, nR}, {j, nR}];
   M];

(* scalar derivative operator (5.4):  D F = shat k1^{-1} F + (1/gamma) s (frakD F) k1^{-1}; a (4|2n) x (2|n) matrix *)
Dscalar[F_, gam_] := Module[{U0 = frakD[F]},
   U0 = Table[gScale[sig[j], U0[[i, j]]], {i, kU}, {j, kU}];
   mAdd[mMul[frameShat[], Table[If[i == j, gScale[sig[i], F], gr[{}]], {i, kU}, {j, kU}]],
        Map[gScale[1/gam, #] &, mMul[frameS[], U0], {2}]]];

(* action on a W x U matrix field G (G' = g G h^st):  pi(h) G = gamma str(M) G + H.G + G.M^st - deltaX.dG *)
piWU[h_, gam_][Gm_] := Module[{M = mAdd[h[[1]], mMul[h[[2]], Xm]], H, vf = vecField[h], w},
   H = blockJoin[{{h[[1]], h[[2]]}, {h[[3]], h[[4]]}}];
   w = gScale[gam, strace[M, par]];
   mSub[mAdd[mAdd[Map[gMul[w, #] &, Gm, {2}], mMul[H, Gm]], mMul[Gm, mST[M, par, par]]], Map[vf, Gm, {2}]]];

checkScalarD[n_, gam_] := Module[{e, h, F, lhs, rhs},
   setupSpace[n]; e = newOdd["eps"]; h = lieElement[e]; F = randomSuperfield[0];
   lhs = piWU[h, gam][Dscalar[F, gam]];
   rhs = Dscalar[piScalar[h, gam][F], gam];
   (And @@ Map[gZeroQ, Flatten[mSub[lhs, rhs], 1]])];

(* negative control: wrong coefficient 1/(gamma+1) must fail *)
checkScalarDWrong[n_, gam_] := Module[{e, h, F, lhs, rhs},
   setupSpace[n]; e = newOdd["eps"]; h = lieElement[e]; F = randomSuperfield[0];
   lhs = piWU[h, gam][mAdd[mMul[frameShat[], Table[If[i == j, gScale[sig[i], F], gr[{}]], {i, kU}, {j, kU}]],
        Map[gScale[1/(gam + 1), #] &, mMul[frameS[], Table[gScale[sig[j], frakD[F][[i, j]]], {i, kU}, {j, kU}]], {2}]]];
   rhs = Module[{G2 = piScalar[h, gam][F]}, mAdd[mMul[frameShat[], Table[If[i == j, gScale[sig[i], G2], gr[{}]], {i, kU}, {j, kU}]],
        Map[gScale[1/(gam + 1), #] &, mMul[frameS[], Table[gScale[sig[j], frakD[G2][[i, j]]], {i, kU}, {j, kU}]], {2}]]];
   (And @@ Map[gZeroQ, Flatten[mSub[lhs, rhs], 1]])];


(* ::Section:: *)
(*5. Check C10: bubble on scalars, X . D = (2 - n) F*)


checkBubbleScalar[n_, gam_] := Module[{F, Gm, K, sTK, Hm, tr},
   setupSpace[n]; F = randomSuperfield[0];
   Gm = Dscalar[F, gam];
   K = blockJoin[{{mZero[kU, kU], k1m}, {mId[kU], mZero[kU, kU]}}];
   sTK = mMul[mST[frameS[], Join[par, par], par], K];
   Hm = mMul[sTK, Gm];
   tr = Fold[gAdd, gr[{}], Table[gScale[(-1)^par[[b]], Hm[[b, b]]], {b, kU}]];
   gZeroQ[gSub[tr, gScale[2 - n, F]]]];


(* ::Section:: *)
(*6. Run*)


SeedRandom[7];
check["C1 homomorphism, n=1, symbolic gamma", checkHomomorphism[1, gamma]];
check["C3 scalar D covariant, n=1, gamma=7/3", checkScalarD[1, 7/3]];
check["C3' negative control (1/(gamma+1)) fails, n=1", ! checkScalarDWrong[1, 7/3]];
check["C10 scalar bubble = sdim U, n=1", checkBubbleScalar[1, 7/3]];
check["C1 homomorphism, n=2, symbolic gamma", checkHomomorphism[2, gamma]];
check["C3 scalar D covariant, n=2, gamma=5", checkScalarD[2, 5]];
check["C10 scalar bubble = sdim U = 0, n=2", checkBubbleScalar[2, 5]];
report[]


(* ::Text:: *)
(*One-index and two-index checks (C6-C9), the m = 2 runs and the two-point pair (C11) are in the Python files*)
(*fit_box2.py, check_ws_general.py, check_m2.py, pair2pt.py; porting them needs the graded tensor-slot permutations of tensors.py.*)
