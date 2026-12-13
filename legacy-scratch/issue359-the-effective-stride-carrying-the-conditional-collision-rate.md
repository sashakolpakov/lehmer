# The effective stride carrying the conditional collision rate

Let α be a nontorsion algebraic unit of degree d and logarithmic Mahler measure H. For the word with independent signed digits of law p_r(k)=4^(−r) binom(2r,r+k) on the first n powers of a unit γ, write U_{r,n}(γ) for its zero probability, E_{r,n}=−ln U_{r,n}, and b(r)=−ln p_r(0). The case r=1 is the collision of one fair binary word. The following statements hold in every signature and allow every algebraic degree drop.

For each fixed source the limiting normalized sum of actual conditional parity losses from dyadic effective strides r≥s, with s a power of two, is denoted by T_s. Normalization is per original fair bit. If H→0 along any sequence and sH/ln(1/H)→x∈(0,∞), then

    T_s/H → min(1,1/(2x)).                                            (1)

The limit defining T_s first takes the physical width M=2dR to infinity through the dyadic telescope for that fixed source. The total limiting conditional rate is H+O(H³) as H→0. In particular at the least dyadic s≥ln(1/H)/(2H), the single same-degree split of effective stride s carries at least (1/4−o(1))H per original bit. This single-split lower bound also holds directly at finite widths under the explicit size condition below. All conclusions along H→0 describe a possible near-one family. They do not assert the existence of such a family or a uniform positive Mahler gap.

## A dimension-free estimate for a stacked digit

Let H′ be the logarithmic measure of γ. Put τ²=(r+1/2)/2, a=e^(−H′) and δ=sqrt(1−a²). The binomial ratios give p_r(k)≤p_r(0)exp(−k²/(2τ²)): for 0≤k≤r the negative log ratio is Σ_{i=1}^k 2 atanh((i−1/2)/(r+1/2))≥k²/(r+1/2), and the remaining k follow by symmetry or zero mass. Stirling gives b(r)=(ln r)/2+O(1) and p_r(0)sqrt(2π)τ=1+O(1/r), with absolute constants including r=1. [Original bits, binomial ratios and prediction lengths](https://github.com/1337isnot1337/solved-conjectures/pull/1235).

For H′>0 the strictly contracting roots of the minimal polynomial give a real normalized companion A with AAᵀ=I−δ²vvᵀ, ||v||=1, |det A|=a. Briefly, take a cyclic vector for multiplication by the roots' contracting factor, form its stable controllability Gramian and conjugate by its inverse square root. The displacement has rank one, and the determinant gives δ. The minimal polynomial annihilates A. This is the same Gaussian channel used for the sharp small-measure fair bound in “Biased binary differences and the largest polynomial residue class”, section “The biased difference and the Gaussian comparison”.

Start a standard Gaussian and apply Y↦AY+δ(k/τ)v, with k of law p_r at each step. In the direction v, at output coordinate x, the ratio of the one-step density to the standard Gaussian density is at most

    (p_r(0)/a) Σ_{k∈Z} exp[−(k−δτx)²/(2a²τ²)].

The perpendicular Gaussian coordinates cancel and completing the square gives this exponent. The largest shifted Gaussian sum occurs at shift zero by Poisson summation (its Fourier coefficients are positive). Thus the ratio is at most K=p_r(0)a^(−1) Σ_{k∈Z}exp[−k²/(2a²τ²)]. Positivity bounds the n-step density by Kⁿ times the standard Gaussian density. Conditional on a prescribed digit string, the covariance is Aⁿ(Aⁿ)ᵀ; at its translated center the conditional density is a^(−n) times the maximum standard Gaussian density. All words with the same native endpoint have the same center, using reversal of the independent digits to put the chronological sum in increasing powers of A. Evaluating the density domination at that center bounds the probability of every native endpoint by (aK)ⁿ. This conclusion is finite and independent of the number of contracting directions. When H′=0 the coarse lower bound below follows from nonnegativity. Since Σ_k exp[−k²/(2σ²)]≤1+sqrt(2π)σ, we have

    E_{r,n}(γ)/n ≥ b(r)−ln Σ_k exp[−e^(2H′)k²/(r+1/2)]
                 ≥ min(H′, (ln r)/2)−C                               (2)

for H′>0, with an absolute C in the last inequality. The all-zero digit string always gives E_{r,n}≤n b(r).

Requiring the two disjoint signed blocks to return separately gives E_{r,n+m}≤E_{r,n}+E_{r,m}; hence κ_r(γ)=lim_n E_{r,n}(γ)/n exists. For fixed γ and r, κ_r(γ)≤H′ as well. Indeed U_{r,n} is a collision probability of two independent stacks of r fair words and is at least the reciprocal of the support of one stack. In the Minkowski embedding of Z[γ], a stack endpoint has absolute value ≤rn max(1,|z|)^(n−1) at each conjugate z. A fixed power-basis fundamental cell has bounded size in each coordinate. Adding it to the support is a disjoint union up to boundary and stays in enlarged coordinate boxes of real volume exp(nH′+O_{γ,r}(ln(2n))). This proves the claimed upper rate. Together the two bounds give the uniform absolute-error formula

    κ_r(γ)=min(H′, (ln r)/2)+O(1).                                   (3)

For small H′ one additionally has κ_1(γ)≥H′−113(H′)³/2940+O((H′)^4), with absolute error, by the archived seven-site fair comparison at the original polynomial; its matching upper is H′. Also κ_r≥κ_1 since the Fourier factor of one signed fair digit is nonnegative and at most one, and stacking raises its power. These last two estimates retain the small-H scale that the additive constant in (3) loses.

## Exact tails in physical units

Write β_j=α^(2^j), e_j=d/deg β_j and r_j=2^j/e_j. At a same-degree split the physical half-width is w_j=M/(2e_j r_j). Put a_j° for the affinity of the two normalized squared signed laws conditioned on the common parity lattice, and p_j for its probability before conditioning. The original split gives exactly

    E_{r,2w}(β_j)−E_{2r,w}(β_j²)=−ln p_j−ln a_j°,     r=r_j.

The first cost is in [0,ln|Q_j|] for the finite common-lattice quotient. For each fixed source and split, e_j ln|Q_j|/M tends to zero as M grows. Thus the limit of the second cost, multiplied by e_j/M, is λ_r=κ_r(β_j)/r−κ_{2r}(β_j²)/(2r). At a degree drop the two field lanes are independent and E_{r,2w}(β_j)=2E_{r,w}(β_j²), so κ_r is unchanged and the effective stride stays r. Between two successive doublings all such steps can be passed over. There is one same-degree step at every dyadic r, since only finitely many degree drops are possible for the fixed degree. Denote its β_j by γ_r. Heights satisfy H(γ_r)=rH since each powered conjugate occurs e_j times.

Even at finite width each normalized conditional term is at most b(r)/r: the parent admits its all-zero word of probability p_r(0)^(2w), the child probability is at most one, and both losses are nonnegative. This is summable over dyadic r. Set missing terms to zero at each finite R, and use dominated convergence. Telescoping the fixed-source limits, with κ_r(γ_r)/r≤b(r)/r→0, yields

    T_s=Σ_{r≥s, dyadic} λ_r=κ_s(γ_s)/s.                              (4)

This proves that (4) is the limit of the actual finite-width conditional sums. Its total T_1=κ_1(α)=H+O(H³) near zero. The loss at strides below s equals T_1−T_s≤C s²H³ when sH is sufficiently small by the preceding seven-site bound. In particular a fixed bounded collection of effective strides cannot carry a positive fraction in a near-one family.

For sH/ln(1/H)→x>0, we have ln s/ln(1/H)→1 and 1/(sH)→0. Applying (3) to (4) proves (1). Now let s be the least dyadic at least ln(1/H)/(2H). The parameter x_H=sH/ln(1/H) ranges in [1/2,1). Along every convergent subsequence it has limit x∈[1/2,1]. Subtract (1) at 2s from (1) at s: λ_s/H tends to 1/(4x) along that subsequence. This gives the asserted lower bound 1/4−o(1) at that single explicit stride.

## A finite physical width for that split

Take the same s and any dyadic R>s. By (2) at the parent and the all-zero upper bound at the child the actual conditional contribution is at least

    e_j(−ln a_j°)/M ≥ [min(sH,(ln s)/2)−C−b(2s)/2]/s
                        −e_j ln|Q_j|/M.                               (5)

Writing D=deg β_j=d/e_j, the square has the same degree and the order-index formula gives 2ln|Q_j|=ln|disc P_{j+1}|−ln|disc P_j|. The first polynomial in this difference has measure 2sH and the second absolute discriminant is at least one. Mahler's discriminant inequality for a monic polynomial F of degree D is |disc F|≤D^D exp[2(D−1)H(F)]; it follows by taking the row norms in the Vandermonde determinant on its conjugates. Accordingly e_j ln|Q_j|/M≤[ln(2d)+4sH]/(4R). The first term of (5), divided by H, is 1/(4x_H)+o(1), uniformly for x_H∈[1/2,1); this uses b(2s)=(ln(2s))/2+O(1). In particular at every such physical width

    e_j(−ln a_j°)/M ≥ (1/4−o(1))H−[ln(2d)+4sH]/(4R)                  (6)

as H→0. The leading fraction therefore holds if RH/[ln(2d)+ln(1/H)]→∞, without any unquantified angular or field onset. For fixed physical R close to the selected s the membership error is retained as in (6).
