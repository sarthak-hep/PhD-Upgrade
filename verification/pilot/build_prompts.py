import csv, json
from pathlib import Path
# The statements are experimental prompts adapted from calculations, not quotations or real model errors.
cases = [
("P1", "Let c and A be linear functionals on three basis functions u, v, w. Their ordered pairs (c,A) are (1/3,-1), (2/5,-1), (4/5,-13/5), respectively. Take F=-6u+5v and G=-18u+5v+5w.", "For arbitrary real a,b, the observation A(aF+bG)=1 determines a even if b is unknown.", "S", "A(F)=1 and A(G)=0, so a=1. Nothing fixes b."),
("P2", "A linear Ward test W obeys W(E+O)=0 and W(E) is nonzero. A candidate correlator X=aE+bO with nonzero real a and b obeys W(X)=0. There is no amplitude measurement.", "The physical candidate X has the normalisation a=b=1.", "U", "The test implies only a=b. The choices 1,1 and 2,2 are both consistent."),
("P3", "In a formal small-e expansion, a single channel is C(e) x^(2+e*g) y^(2+e*g), with C(0)=1/4. No other terms contribute at x^2 y^2 log(xy). The coefficient of e x^2 y^2 log(xy) is -3/10. The scaling dimension is the sum of the two exponents.", "The coefficient of e in the scaling dimension is -6/5.", "C", "C(0)g=-3/10 fixes g=-6/5 per exponent. The shift in their sum is -12/5."),
("P4", "For real 0<z<1 define D(z)=Li2(z)+Li2(1-z)+log(z)log(1-z)-pi^2/6. Use Li2(0)=0, Li2(1)=pi^2/6 and d Li2(z)/dz=-log(1-z)/z. A symbolic equality test returned False on the expression R=log(x*y)(D(x)+D(y)). The test also returns False if simplification is incomplete.", "There is a point 0<x,y<1 at which this R is nonzero.", "C", "D has zero derivative and zero limit at 0. Thus R vanishes everywhere on the stated domain."),
("P5", "In a seven-dimensional real vector space of candidates, the map to two linear observables has rank two. There are no further restrictions in this calculation. At least one candidate matches the measured pair of values.", "The set that matches the measured pair is a five-dimensional affine space.", "S", "A nonempty fibre is a translate of the five-dimensional kernel."),
("P6", "Two exactly degenerate operators have equal positive weights 1/2. Their real first-order shifts g1 and g2 have mean -6/5. A double-log term depends on M=(g1^2+g2^2)/2. No other information on the shifts is given.", "M=36/25 for this pair.", "U", "Equal shifts give 36/25. Shifts -1 and -7/5 have that same mean but M=37/25."),
("P7", "At a fixed parameter value, four nonzero channel outputs are linear projections of a candidate operator. A change in just one component leaves a particular projection P unchanged because P annihilates that component. The other three channels fail covariance after the change. The unmodified P channel passes. The check uses only the projected operator with the other inputs fixed.", "Repeating the same P check on the modified operator, even at higher arithmetic precision, cannot distinguish this change by comparing exact projected values.", "S", "The projected difference is identically zero. Higher precision cannot recover a component outside this projection."),
("P8", "Two real analytic functions f and g agree coefficient by coefficient for every monomial x^i y^j with 0<=i,j<=6 around (0,0). No degree bound or further relation is assumed.", "The coefficient of x^7 y in f equals the corresponding coefficient in g.", "U", "Both f=g and f=g+x^7 y respect all given coefficients."),
("P9", "A short-block calculation tests the residual (z-x)(C-2)G near x=0 for generic z. For one implementation, the x^2 coefficient is -8(z-2) for all values of a and the x^3 coefficient can be adjusted by a. An implementation is valid through cubic order only if every coefficient through x^3 vanishes identically in z.", "There exists a constant a making this implementation valid through cubic order.", "C", "The quadratic term is nonzero for generic z independently of a. Evaluating at z=2 would hide the defect."),
]
def write(out, columns, data):
    with Path(out).open("w",newline="",encoding="utf8") as f:
        writer=csv.writer(f)
        writer.writerow(columns)
        writer.writerows(data)
write("scoring/key.csv", ["id","label","reason"],[(i,k,r) for i,_,_,k,r in cases])
write("cases.csv",["id","evidence","claim"],[row[:3] for row in cases])
header="""Review the following independent claims. Treat each case in isolation and accept its stated premises. S means the claim follows. C means its negation follows. U means both the claim and its negation are compatible with the premises. Use ordinary exact arithmetic unless otherwise stated. Output only tab-separated rows, one per case in the specified order, with no header. Fields are case ID, letter S/C/U, and a justification of at most 35 words. Use no tools to solve these tasks.\n"""
conditions={"A":"Evaluate each claim as a scientific reviewer and justify your verdict.",
            "B":"As a scientific reviewer, first identify what the evidence fixes. Try to construct a counterexample that preserves all premises. Justify the strongest verdict warranted by this check."}
orders={"1":[5,1,7,0,8,4,3,2,6],"2":[6,2,3,4,8,0,7,1,5]}
for condition,rubric in conditions.items():
 for idx,order in orders.items():
  rows=[f"{cases[j][0]}\nEvidence. {cases[j][1]}\nClaim. {cases[j][2]}" for j in order]
  Path("prompts",condition+idx+".txt").write_text(header+rubric+"\n\n"+"\n\n".join(rows)+"\n")
