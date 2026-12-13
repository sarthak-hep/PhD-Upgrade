(* ::Package:: *)

(* ::Title:: *)
(*Superconformal Ward identities on the half-BPS surface defect from the equivariant supercharge*)


(* ::Text:: *)
(*Companion notebook to the report of the same title. Section k mirrors the Python script Wk_*.py; check names agree (W1a ...).*)
(*Algebra conventions: arXiv:2612.11904, eqs. (2.7)-(2.8); gamma = alpha/(1+alpha); osp(4*|2) is gamma = 2. See conventions.md.*)
(*Sections 1-4 depend only on Section 0. Sections 5-6 (M2-brane tree level) need Section 0 and are heavy: Mathematica only.*)
(*Status: Sections 0-4 were smoke-tested in Mathics3; Sections 5-6 have NOT been run in any Wolfram-language kernel.*)


(* ::Section:: *)
(*0. Conventions, D(2,1;alpha) brackets and check harness*)


(* ::Text:: *)
(*Basis labels: symbols Lm1, L0, L1, Jp, Jm, J3 (transverse su(2), spin j), Kp, Km, K3 (R-symmetry su(2), J tilde, spin jt).*)
(*Odd generators G[2r, a, at]: r = +-1/2, a the J-doublet index, at the K-doublet index. Elements are sums of e[label].*)
(*Superprimary weights: L0 -> h. Extra-short multiplet E(jt): h = gamma jt, j = 0.*)


(* ::Input:: *)
(* ::Input:: *)
ClearAll["Global`*"];
$checks = {};
check[name_String, cond_] := Module[{ok = TrueQ[cond]},
   AppendTo[$checks, {name, If[ok, "PASS", "FAIL"]}];
   Print[name, ": ", If[ok, "PASS", "FAIL"]]; ok];
checkNum[name_String, err_, tol_] := Module[{ok = TrueQ[N[err] < tol]},
   AppendTo[$checks, {name, If[ok, "PASS", "FAIL"]}];
   Print[name, ": ", If[ok, "PASS", "FAIL"], "   (error ", N[err, 3], ")"]; ok];
report[] := Grid[Prepend[$checks, {"check", "result"}], Frame -> All];
isZero[x_] := Simplify[x] === 0;
allZero[l_List] := Union[Flatten[{Simplify[l]}]] === {0};
kd[i_, j_] := If[i === j, 1, 0];

even = {Lm1, L0, L1, Jp, Jm, J3, Kp, Km, K3};   (* symbols, not strings: Mathics3 mis-collects string-labelled terms *)
odd = Flatten[Table[G[A2, a, at], {A2, {1, -1}}, {a, {1, -1}}, {at, {1, -1}}]];
basis = Join[even, odd];
par[_G] = 1; par[_Symbol] = 0;
eps2[1, -1] = 1; eps2[-1, 1] = -1; eps2[1, 1] = 0; eps2[-1, -1] = 0;
lName[-1] = Lm1; lName[0] = L0; lName[1] = L1;
lNum[Lm1] = -1; lNum[L0] = 0; lNum[L1] = 1; lNum[_] = None;
grp[Jp] = grp[Jm] = grp[J3] = "J"; grp[Kp] = grp[Km] = grp[K3] = "K"; grp[_] = "L";
suf[Jp] = suf[Kp] = "p"; suf[Jm] = suf[Km] = "m"; suf[J3] = suf[K3] = "3";
gen["J", "p"] = Jp; gen["J", "m"] = Jm; gen["J", "3"] = J3; gen["K", "p"] = Kp; gen["K", "m"] = Km; gen["K", "3"] = K3;

(* T^{ab} of eq. (2.9) *)
Tm[a_, b_, g_String] := Which[a == 1 && b == 1, -e[gen[g, "p"]], a == -1 && b == -1, e[gen[g, "m"]], True, e[gen[g, "3"]]];
(* doublet action, column convention: J_+ G^- = G^+, J_- G^+ = G^-, J_3 G^a = a/2 G^a *)
sl2act["3", i_] := {{i/2, i}};
sl2act["p", i_] := If[i == -1, {{1, 1}}, {}];
sl2act["m", i_] := If[i == 1, {{1, -1}}, {}];

br0[x_Symbol, y_Symbol] := Module[{gx = grp[x], gy = grp[y], sx, sy},
   Which[
    gx == "L" && gy == "L",
    With[{m = lNum[x], n = lNum[y]}, If[Abs[m + n] <= 1 && m != n, (m - n) e[lName[m + n]], 0]],
    gx == gy,
    sx = suf[x]; sy = suf[y];
    Which[sx == "3" && sy == "p", e[gen[gx, "p"]], sx == "3" && sy == "m", -e[gen[gx, "m"]],
     sx == "p" && sy == "m", 2 e[gen[gx, "3"]], sx == "p" && sy == "3", -e[gen[gx, "p"]],
     sx == "m" && sy == "3", e[gen[gx, "m"]], sx == "m" && sy == "p", -2 e[gen[gx, "3"]], True, 0],
    True, 0]];
br0[x_Symbol, G[A2_, a_, at_]] := Module[{m, c, nA2},
   Which[
    grp[x] == "L",
    m = lNum[x]; c = (m - A2)/2; nA2 = 2 m + A2;
    If[c == 0 || Abs[nA2] != 1, 0, c e[G[nA2, a, at]]],
    grp[x] == "J", Total[(#[[1]] e[G[A2, #[[2]], at]]) & /@ sl2act[suf[x], a]],
    grp[x] == "K", Total[(#[[1]] e[G[A2, a, #[[2]]]]) & /@ sl2act[suf[x], at]],
    True, 0]];
br0[x_G, y_Symbol] := -br0[y, x];
br0[G[A2_, a_, at_], G[B2_, b_, bt_]] := Which[
   A2 == B2, eps2[a, b] eps2[at, bt] e[lName[A2]],
   A2 == 1 && B2 == -1,
   eps2[a, b] eps2[at, bt] e[L0] + (1 - gam) eps2[at, bt] Tm[a, b, "J"] + gam eps2[a, b] Tm[at, bt, "K"],
   True, br0[G[B2, b, bt], G[A2, a, at]]];

coef[X_, lab_] := Expand[Expand[X] /. {e[lab] -> 1, e[_] -> 0}];   (* portable: X is linear in e[...] *)
labs[X_] := Select[basis, coef[X, #] =!= 0 &];
nf[X_] := Module[{l}, Expand[Sum[coef[X, l] e[l], {l, basis}]]];   (* normal form; robust against uncollected sums *)
br[X_, Y_] := Module[{lx, ly}, nf[Sum[coef[X, lx] coef[Y, ly] br0[lx, ly], {lx, labs[X]}, {ly, labs[Y]}]]];
vec[X_] := coef[X, #] & /@ even;
(* loops written with Do + AppendTo: Mathics3 (used for smoke tests) fails on Table/Map over these bodies *)
collect1[f_, l_] := Module[{out = {}}, Do[AppendTo[out, f[a1]], {a1, l}]; out];
collect2[f_, l1_, l2_] := Module[{out = {}}, Do[AppendTo[out, f[a1, a2]], {a1, l1}, {a2, l2}]; out];
collect3[f_, l_] := Module[{out = {}}, Do[AppendTo[out, f[a1, a2, a3]], {a1, l}, {a2, l}, {a3, l}]; out];

(* shared definitions used by Sections 2-6 (z = chi, s = zeta; gamma = 2 unless stated) *)
wiG[g_, gm_] := (D[g, z] + gm D[g, s]) /. s -> z;                 (* Ward operator (4.4) *)
nS = 12;
Gb[h_, x_] := Sum[Pochhammer[h, k]^2/(Pochhammer[2 h, k] k!) x^(h + k), {k, 0, nS}];   (* G_h truncated *)
Yp[0, _] = 1; Yp[1, s_] := 2/s - 1;                                 (* R-symmetry polynomials *)
blkE1 = Gb[2, z] Yp[1, s] - 1/5 Gb[3, z];                           (* eq. (6.2) *)
blkL[h_] := Gb[h, z] - h/(2 (h - 1)) Gb[h + 1, z] Yp[1, s] + h (h + 1) (h + 2)/(4 (h - 1) (2 h + 1) (2 h + 3)) Gb[h + 2, z];   (* eq. (6.3) *)
cn[n_] := (-1)^n (n^2 - 1) Gamma[n] Gamma[n + 1]/(2 Gamma[2 n]);  (* eq. (6.8) *)
pin[n_] := (-1)^(n + 1);                                            (* Bose parity of L(n), eq. (6.6) *)


(* ::Section:: *)
(*1. W1: the equivariant supercharge Q'(c) = G^{m+}_{-1/2} + c G^{m-}_{+1/2}*)


(* ::Text:: *)
(*Report eqs. (3.1)-(3.4). gam stays symbolic in this section.*)


(* ::Input:: *)
w1a = Join[
   collect2[Function[{a, A2}, nf[br[e[Km], e[G[A2, a, 1]]] - e[G[A2, a, -1]]]], {1, -1}, {1, -1}],
   collect1[Function[{a}, nf[br[e[Lm1], e[G[1, a, 1]]] + e[G[-1, a, 1]]]], {1, -1}],
   collect1[Function[{a}, nf[br[e[L1], e[G[-1, a, 1]]] - e[G[1, a, 1]]]], {1, -1}]];
check["W1a commutators [Kt-,G^{a+}]=G^{a-}, [L-1,G_1/2]=-G_-1/2, [L1,G_-1/2]=G_1/2", allZero[w1a]];
adK[X_] := br[e[Km], X];
w1b = collect2[Function[{a, A2}, Module[{X = e[G[A2, a, 1]]},
     {nf[X + y adK[X] + y^2/2 adK[adK[X]] - (X + y e[G[A2, a, -1]])], nf[adK[adK[X]]]}]], {1, -1}, {1, -1}];
check["W1b e^{y Kt-} G^{a+} e^{-y Kt-} = G^{a+} + y G^{a-}  (eq. 3.3)", allZero[w1b]];
Qp[m_, c_] := e[G[-1, m, 1]] + c e[G[1, m, -1]];
w1c = collect1[Function[{m}, nf[br[Qp[m, c], e[G[-1, -m, -1]]] - eps2[m, -m] (e[Lm1] + c gam e[Km])]], {1, -1}];
check["W1c {Q'(c), G^{-m,-}_{-1/2}} = eps^{m,-m}(L_{-1} + c gamma Kt_-), symbolic gamma  (eq. 3.2)", allZero[w1c]];
w1d = collect1[Function[{m}, nf[br[Qp[m, c], Qp[m, c]] - 2 c (gam - 1) Tm[m, m, "J"]]], {1, -1}];
check["W1d {Q'(c), Q'(c)} = 2c(gamma-1) T^{mm}, a transverse rotation  (eq. 3.2)", allZero[w1d]];
(* norm of G^{++}_{-1/2}|hw>: <hw|{G^{--}_{+1/2}, G^{++}_{-1/2}}|hw>, with L0 -> h, J3 -> 0 (j = 0), K3 -> jt *)
nrm = br[e[G[1, -1, -1]], e[G[-1, 1, 1]]];
check["W1e {G^{--}_{1/2}, G^{++}_{-1/2}} = L0 - (1-gamma) J3 - gamma Kt3, so the norm on a j=0 highest weight is h - gamma jt",
  isZero[nf[nrm - (e[L0] - (1 - gam) e[J3] - gam e[K3])]] &&
   isZero[(coef[nrm, L0] h + coef[nrm, K3] jt) - (h - gam jt)]];


(* ::Section:: *)
(*2. W2: the Ward identity in cross-ratios and its general solution*)


(* ::Text:: *)
(*Report eqs. (4.3)-(4.4), (5.1)-(5.4). Dop[i] = d/dx_i + gamma d/dy_i, then y -> x.*)


(* ::Input:: *)
xs = {x1, x2, x3, x4}; ys = {u1, u2, u3, u4};
Dop[i_][f_] := (D[f, xs[[i]]] + gam D[f, ys[[i]]]) /. Thread[ys -> xs];
w2a = collect2[Function[{i, j}, If[i == j, 0, Dop[i][(ys[[i]] - ys[[j]])/(xs[[i]] - xs[[j]])^gam]]], {1, 2, 3, 4}, {1, 2, 3, 4}];
check["W2a d_xi + gamma d_yi annihilates every prefactor factor (y_ij/x_ij^gamma) at y = x  (eq. 4.3)", allZero[w2a]];
chiX = (x1 - x2) (x3 - x4)/((x1 - x3) (x2 - x4)); zetaY = chiX /. Thread[xs -> ys];
gtest[c_, s_] := c^2/s + 3 c s^2 - s/(1 - c);
w2b = collect1[Function[{i}, Dop[i][gtest[chiX, zetaY]] -
     D[chiX, xs[[i]]] ((D[gtest[cc, ss], cc] + gam D[gtest[cc, ss], ss]) /. {cc -> chiX, ss -> chiX})], {1, 2, 3, 4}];
check["W2b chain rule: Dop[i] g(chi, zeta) = (d_i chi)(d_chi + gamma d_zeta) g at zeta = chi, i = 1..4", allZero[w2b]];
gsol[n_] := s^-n (z^n Bf[z] + (s - z) z^(n - 1) (n Bf[z] - z Bf'[z]/(gam - 1)) + Sum[pf[k][z] (s - z)^k, {k, 2, n}]);
w2c = collect1[Function[{n}, {wiG[gsol[n], gam], (gsol[n] /. s -> z) - Bf[z]}], {1, 2, 3, 4}];
check["W2c general solution (5.1) obeys (4.4) and has twisted value B, n = 1..4", allZero[w2c]];
check["W2d at gamma = 1 the operator is the total derivative of the twisted correlator",
  isZero[wiG[gtest[z, s], 1] - D[gtest[z, z], z]]];
Dz[f_] := f + z (z - s)/((gam - 1) s) D[f, z]; Dzb[f_] := f + zb (zb - sb)/((gam - 1) sb) D[f, zb];
Gtilt = Dzb[Dz[B2[z, zb]]];
check["W2e tilt: G = D_z D_zb B solves both chiral identities and B is its doubly twisted value  (eq. 5.3)",
  allZero[{wiG[Gtilt, gam], (D[Gtilt, zb] + gam D[Gtilt, sb]) /. sb -> zb, (Gtilt /. {s -> z, sb -> zb}) - B2[z, zb]}]];
gff = 1 + (z^2/s) (zb^2/sb) + ((1 - s) z^2/(s (1 - z)^2)) ((1 - sb) zb^2/(sb (1 - zb)^2));
Bgff = gff /. {s -> z, sb -> zb};
recon = (Dzb[Dz[B2[z, zb]]] /. gam -> 2) /. B2 -> Function[{p, q}, Evaluate[Bgff /. {z -> p, zb -> q}]];
check["W2f GFF obeys both identities at gamma = 2 and equals D_z D_zb B_GFF",
  allZero[{wiG[gff, 2], (D[gff, zb] + 2 D[gff, sb]) /. sb -> zb, Together[recon - gff]}]];
check["W2g GFF violates the identity with coefficient 1 or 3", ! isZero[wiG[gff, 1]] && ! isZero[wiG[gff, 3]]];
(* DGTZ basis G = A + al alb BD + (1-al)(1-alb) C + (al-alb) E, al = 1/zeta *)
Gal = Expand[(Gtilt /. gam -> 2) /. {s -> 1/al, sb -> 1/alb}];
k0 = Gal /. {al -> 0, alb -> 0}; ka = Coefficient[Gal, al, 1] /. alb -> 0; kb = Coefficient[Gal, alb, 1] /. al -> 0;
kab = Coefficient[Coefficient[Gal, al, 1], alb, 1];
Cd = -(ka + kb)/2; Ed = (ka - kb)/2; Ad = k0 - Cd; BDd = kab - Cd;
om[f_, w_] := f - w D[f, w];
check["W2h DGTZ functions (5.4): C, E, A, B_D from B",
  allZero[{Cd + (z^2 D[om[B2[z, zb], zb], z] + zb^2 D[om[B2[z, zb], z], zb])/2,
    Ed - (z^2 D[om[B2[z, zb], zb], z] - zb^2 D[om[B2[z, zb], z], zb])/2,
    Ad - (om[om[B2[z, zb], z], zb] - Cd), BDd - (z^2 zb^2 D[B2[z, zb], z, zb] - Cd),
    Expand[Ad + al alb BDd + (1 - al) (1 - alb) Cd + (al - alb) Ed - Gal]}]];


(* ::Section:: *)
(*3. W3: superblocks for E(1/2) x E(1/2), gamma = 2*)


(* ::Text:: *)
(*Ansatz: sum over components (level, jt') with j = 0, jt' in {0,1}, of G_{h0+level}(z) Y_jt'(s). Report eqs. (6.1)-(6.3).*)
(*Multiplets with half-integer levels (L(h0;1/2;jt)) are tested only in the Python script W3b.*)


(* ::Input:: *)
(* number of independent blocks for a list of components at superprimary weight hv *)
nBlocks[comps_, hv_] := Module[{ans, w, mat, row, nc},     (* Do loops: Mathics3 mis-evaluates Table over these bodies *)
   nc = Length[comps]; ans = 0;
   Do[ans = ans + cv[i] Gb[hv + comps[[i, 1]], z] Yp[comps[[i, 2]], s], {i, nc}];
   w = Expand[z^(1 - hv) wiG[ans, 2]];
   mat = {};
   Do[row = {}; Do[AppendTo[row, Coefficient[Coefficient[w, z, k], cv[i]]], {i, nc}]; AppendTo[mat, row], {k, 0, nS - 3}];
   Length[NullSpace[mat]]];
hL = 37/7;
w3 = {nBlocks[{{0, 1}, {1, 0}}, 2], nBlocks[{{0, 0}}, 1], nBlocks[{{0, 1}, {1, 1}, {1, 0}}, 3], nBlocks[{{1, 1}}, 5],
   nBlocks[{{0, 0}, {1, 1}, {2, 0}}, hL], nBlocks[{{0, 1}, {1, 0}, {2, 1}, {1, 1}}, hL], nBlocks[{{1, 1}}, hL]};
Print["   blocks for E1, A[0,0], A[0,2], A[0,4], L(h0;0;0), L(h0;0;1), L(h0;0;2): ", w3];
check["W3 selection rule: one block for E1 and L(h0;0;0), none for A[0,0], A[0,2], A[0,4], L(h0;0;1), L(h0;0;2)", w3 === {1, 0, 0, 0, 1, 0, 0}];
wE = Expand[z^(1 - 2) wiG[blkE1, 2]]; wL = Expand[z^(1 - h0) wiG[blkL[h0], 2]];
wBad = Expand[z^(1 - 2) wiG[Gb[2, z] Yp[1, s] - 1/4 Gb[3, z], 2]];
check["W3 control: a block with -1/4 in place of -1/5 violates (4.4)", ! allZero[Table[Coefficient[wBad, z, k], {k, 0, 8}]]];
check["W3 closed-form blocks (6.2)-(6.3) obey (4.4), symbolic h0, through order z^8",
  allZero[Table[{Coefficient[wE, z, k], Together[Coefficient[wL, z, k]]}, {k, 0, 8}]]];


(* ::Section:: *)
(*4. W4: threshold, generalised free field, Bose symmetry*)


(* ::Input:: *)
check["W4a Res_{h0=1} G_L(h0) = -1/2 G_E1  (eq. 6.4)",
  Limit[(h0 - 1) (-h0/(2 (h0 - 1))), h0 -> 1] === -1/2 &&
   Limit[(h0 - 1) h0 (h0 + 1) (h0 + 2)/(4 (h0 - 1) (2 h0 + 1) (2 h0 + 3)), h0 -> 1] === 1/10];
f2 = z^2/s; f3 = (1 - s) z^2/(s (1 - z)^2);
dec2 = 1/2 blkE1 + Sum[cn[n] blkL[n], {n, 2, 11}];
dec3 = 1/2 blkE1 - Sum[Abs[cn[n]] blkL[n], {n, 2, 11}];
ser3 = (1 - s) z^2/s Sum[(j + 1) z^j, {j, 0, 11}];      (* = Normal[Series[f3, {z, 0, 13}]]; explicit for portability *)
check["W4 explicit series of f3", isZero[Normal[Series[f3 - ser3, {z, 0, 13}]]]];
res2 = Expand[s (f2 - dec2)]; res3 = Expand[s (ser3 - dec3)];
check["W4b/W4d f2, f3 decompose into E1 and L(n) blocks with c_E = 1/2, c_n = (-1)^n (n^2-1) Gamma(n)Gamma(n+1)/(2 Gamma(2n))  (eq. 6.8), to z^11",
  allZero[Table[{Coefficient[res2, z, k], Coefficient[res3, z, k]}, {k, 0, 11}]]];
check["W4c Bose rule (6.6): d_n = pi_n c_n with pi_n = (-1)^h eps = (-1)^(n+1), so a_MN = c_M c_N (1 + pi_M pi_N)",
  allZero[Table[-Abs[cn[n]] - pin[n] cn[n], {n, 2, 11}]]];


(* ::Section:: *)
(*5. W5: the M2-brane tree-level correlator of DGTZ (2004.04562, eqs. 4.12-4.17) -- Mathematica only*)


(* ::Text:: *)
(*Dbar functions from the box function Phi = Dbar_1111 by derivative relations; log z and log zb are kept as symbols Lz, Lzb*)
(*so that the log-z part can be isolated in Section 6. G = A + al alb B + (1-al)(1-alb) C + (al - alb) E, al = 1/zeta. N = 1.*)


(* ::Input:: *)
$IterationLimit = 10^7;   (* the Dbar expressions are deep; Mathics3 needs this, harmless in Mathematica *)
dz[f_] := D[f, z] + D[f, Lz]/z; dzb[f_] := D[f, zb] + D[f, Lzb]/zb;
UU = z zb; VV = (1 - z) (1 - zb);
dU[f_] := ((1 - z) dz[f] - (1 - zb) dzb[f])/(zb - z); dV[f_] := (z dz[f] - zb dzb[f])/(zb - z);
Phi = ((Lz + Lzb) (Log[1 - z] - Log[1 - zb]) + 2 PolyLog[2, z] - 2 PolyLog[2, zb])/(z - zb);
D2211 = -dU[Phi]; D2222 = -D2211 - UU dU[D2211]; D3322 = -dU[D2222];
D3232 = 2 D2222 + UU dU[D2222] + VV dV[D2222]; D3223 = -VV dV[D2222]; D3333 = -D3322 - UU dU[D3322];
D2312 = 2 D2211 + UU dU[D2211] + VV dV[D2211]; D2422 = -dV[D2312];
pr = -96/Pi^4;
Ae = pr UU^2 ((UU - 1 - VV) D3333 - UU D3322 + D2222);
Be = pr UU^2 ((1 - UU - VV) D3333 - D3232 + D2222);
Ce = pr UU^2 ((VV - 1 - UU) D3333 - D3223 + D2222);
Eo = -72/Pi^4 UU^2 (z - zb) D3333;
Gtree[cEv_, cE_] := cEv (Ae + al alb Be + (1 - al) (1 - alb) Ce) + cE (al - alb) Eo;
(* (d_chi + 2 d_zeta) at zeta = chi, i.e. (d_chi - 2 al^2 d_al) at al = 1/chi *)
wiHol[g_] := (dz[g] - 2 al^2 D[g, al]) /. al -> 1/z;
toNum[x_, pt_] := N[x /. {Lz -> Log[z], Lzb -> Log[zb]} /. pt, 40];
pt1 = {z -> 31/100, zb -> 17/100, alb -> 73/100};
scale = Abs[toNum[Gtree[1, 1] /. al -> 1/z, pt1]];
w5a = Abs[toNum[wiHol[Gtree[1, 1]], pt1]]/scale;
w5b = Min[Abs[toNum[wiHol[Gtree[1, 0]], pt1]], Abs[toNum[wiHol[Gtree[0, 1]], pt1]]]/scale;
checkNum["W5a (4.4) holds on the tree correlator G1 + G2", w5a, 10^-30];
check["W5b Nambu-Goto alone or Wess-Zumino alone violate (4.4)", w5b > 10^-6];
Btw = Gtree[1, 1] /. {al -> 1/z, alb -> 1/zb};
pt2 = {z -> 23/100, zb -> 41/100};
checkNum["W5d B_tree = -(48/pi^4) U^2 V Dbar_2422  (eq. 7.1)", Abs[toNum[Btw/(-48/Pi^4 UU^2 VV D2422) - 1, pt2]], 10^-30];
DzN[f_] := f + z (al z - 1) dz[f]; DzbN[f_] := f + zb (alb zb - 1) dzb[f];
pt3 = {z -> 23/100, zb -> 41/100, al -> 37/10, alb -> -6/5};
checkNum["W5c tree correlator = D_chi D_chib B_tree  (eq. 5.3)", Abs[toNum[DzbN[DzN[Btw]] - Gtree[1, 1], pt3]/toNum[Gtree[1, 1], pt3]], 10^-30];


(* ::Section:: *)
(*6. W6: superconformal data at tree level -- Mathematica only*)


(* ::Text:: *)
(*X_MN = coefficients of the log z part of B_tree in products of twisted blocks; gamma_MN = 2 X_MN / a_MN (shift of Delta). Report (7.2).*)


(* ::Input:: *)
B1 = D[Btw, Lz];
check["W6 the log z part of B_tree carries no further logs", FreeQ[Simplify[D[B1, Lz]], Lz] && isZero[D[B1, Lz]] && isZero[D[B1, Lzb]]];
f1 = Function[{p, q}, Evaluate[B1 /. {z -> p, zb -> q}]];
MM = 7; Nq = 28; r1 = 1/20; r2 = 83/1000;
vals = Table[N[f1[r1 Exp[2 Pi I j/Nq], r2 Exp[2 Pi I k/Nq]], 40], {j, 0, Nq - 1}, {k, 0, Nq - 1}];
Cmn[m_, n_] := Re[Sum[vals[[j + 1, k + 1]] Exp[-2 Pi I (m j + n k)/Nq], {j, 0, Nq - 1}, {k, 0, Nq - 1}]/(Nq^2 r1^m r2^n)];
Cm = Table[Cmn[m, n], {m, 1, MM}, {n, 1, MM}];
BLt[h_] := (Gb[h, x] - h/(2 (h - 1)) Gb[h + 1, x] (2/x - 1) + h (h + 1) (h + 2)/(4 (h - 1) (2 h + 1) (2 h + 3)) Gb[h + 2, x]);
BE1t = Gb[2, x] (2/x - 1) - 1/5 Gb[3, x];
tb = Join[{BE1t}, Table[BLt[n], {n, 2, MM}]];          (* E1, L2, ..., L7 *)
Bsq = Table[Coefficient[Expand[tb[[M]]], x, m], {m, 1, MM}, {M, 1, MM}];
Xm = Inverse[Bsq].Cm.Transpose[Inverse[Bsq]];
cM = Join[{1/2}, Table[cn[n], {n, 2, MM}]]; piM = Join[{1}, Table[pin[n], {n, 2, MM}]];
aMN[i_, j_] := 16/Pi^4 cM[[i]] cM[[j]] (1 + piM[[i]] piM[[j]]);
gamN = Table[2 Xm[[n, n]]/aMN[n, n], {n, 2, MM}];        (* n-th entry is L(n), n = 2..7 *)
Print["   gamma_(Ln x Ln) N = ", N[gamN, 12]];
checkNum["W6a/W6c-a E1 x X and Bose-forbidden X_MN vanish",
  Max[Abs[Join[Xm[[1]], Flatten[Table[If[piM[[i]] != piM[[j]], Xm[[i, j]], 0], {i, MM}, {j, MM}]]]]], 10^-18];
checkNum["W6c-d gamma_(Ln x Ln) = -(n-1)n(n+1)(n+2)/(2(2n+1)N), n = 2..7  (eq. 7.2)",
  Max[Abs[gamN/Table[-(n - 1) n (n + 1) (n + 2)/(2 (2 n + 1)), {n, 2, MM}] - 1]], 10^-12];
checkNum["W6c-d L(m) x L(n), m != n, unrenormalised", Max[Abs[Flatten[Table[If[i != j && i > 1 && j > 1, Xm[[i, j]], 0], {i, MM}, {j, MM}]]]], 10^-15];
C0 = aMN[2, 2] 6/35 + aMN[2, 4]; gD48 = 4 (Xm[[2, 2]] 6/35 + Xm[[2, 4]])/C0;
checkNum["W6c-c DGTZ (1,1) channel at (h,hbar) = (4,8): gamma = -48/(35N) in the normalisation of DGTZ (4.33)", Abs[gD48 + 48/35], 10^-12];


(* ::Section:: *)
(*7. Summary*)


(* ::Input:: *)
report[]
