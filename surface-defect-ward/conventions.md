# Conventions ledger: half-BPS surface defect in 6d (2,0), twisted-sector analysis

All algebra conventions follow arXiv:2612.11904 (De Marco, Mullahasanoglu, Raeymaekers, Rossi, Sengor),
Section 2.1, eqs. (2.1)-(2.11). New conventions introduced here are flagged NEW.

## D(2,1;alpha)
- gamma = alpha/(1+alpha), alpha = gamma/(1-gamma)                                   (2.1)
- Even generators: L_m (m=-1,0,1), J_i, Jt_i (i=1,2,3); J_pm = J_1 +- i J_2, same for Jt.
  Code labels: Lm1, L0, L1, Jp, Jm, J3, Kp, Km, K3 (K = Jt = "J tilde").
- [L_m, L_n] = (m-n) L_{m+n}; [J_i,J_j] = i eps_ijk J_k; same for Jt.                   (2.4)
- Odd generators G^{a at}_A, A = +-1/2, a, at in {+,-}.
- [L_m, G_A] = (1/2)(m - 2A) G_{m+A}                                                   (2.5)
- [J_i, G^{a at}_A] = (1/2) (sigma_i)_{c a} G^{c at}_A  (sum over c; the doublet index of G
  is the COLUMN index of sigma). This reading of (2.6) is the one for which the super-Jacobi
  identity holds and J_+ raises J_3 (checked in step A1). Same for Jt on the second index.
- {G^{a at}_{+-1/2}, G^{b bt}_{+-1/2}} = eps^{ab} eps^{at bt} L_{+-1}                    (2.7)
- {G^{a at}_{1/2}, G^{b bt}_{-1/2}} = eps^{ab} eps^{at bt} L_0 + (1-gamma) eps^{at bt} T^{ab}
  + gamma eps^{ab} Tt^{at bt}                                                            (2.8)
- eps^{+-} = 1, eps^{-+} = -1. T^{++} = -J_+, T^{+-} = T^{-+} = J_3, T^{--} = J_-.        (2.9)
- Hermiticity: L_m^dag = L_{-m}, J_i^dag = J_i, (G^{a at}_A)^dag = a*at G^{-a,-at}_{-A}.   (2.10-2.11)
- H^{a bt}/2 := L_0 - (1-gamma) a J_3 - gamma bt Jt_3 = {G^{a bt}_{-1/2}, (G^{a bt}_{-1/2})^dag}   (2.18-2.19)

## Surface defect (NEW identifications, checked in A2)
- Planar half-BPS surface defect along (x^1, x^2), z = x^1 + i x^2. Transverse R^4, so(4)_perp.
- Preserved superalgebra osp(4*|2)_L + osp(4*|2)_R. Each factor = D(2,1;alpha) at
  gamma = 2 (alpha = -2), with
    sl(2,R): holomorphic (L) or antiholomorphic (R) global conformal algebra on the defect,
    J   = one su(2) factor of so(4)_perp  (transverse rotations),
    Jt  = one su(2) factor of so(4)_R = usp(2)+usp(2) inside so(5)_R = usp(4).
  gamma = 2 and gamma = -1 give isomorphic real algebras (eq. 2.12, J <-> Jt); we use gamma = 2.
- "Uniform" structure constants (NEW): in the complexified algebra with standard sl(2) bases
  the anticommutator reads s_L, s_J, s_Jt = (-1, 1-gamma, gamma), s_L+s_J+s_Jt = 0.
  The invariant supersymmetric form B has B(h_i,h_i) proportional to 1/s_i (checked in A2).

## Cohomology (NEW)
- A supercharge Q is nilpotent if {Q,Q} = 0. Rank one: Q = u^A v^a w^at G_{A a at}.
- Twisted translation: a Q-exact even generator L_{-1} + (R-symmetry or transverse rotation).
- Q-cohomology of local operators = BPS operators (annihilated by Q and Q^dag), Hodge argument
  with {Q, Q^dag} >= 0 in radial quantization.

## Holography (used in step B)
- AdS7 x S4 with R_AdS = 2 R_S4 (Freund-Rubin F_4 = (3/R_S4) vol(S4)). Units R_AdS = 1.
- M2 brane on totally geodesic AdS3 inside AdS7, at a point of S4.
- AdS3 mass-dimension relation for scalars: Delta(Delta-2) = m^2.
