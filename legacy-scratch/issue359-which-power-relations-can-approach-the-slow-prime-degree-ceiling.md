# Which power relations can approach the degree ceiling at a slow prime?

Let x have order greater than √p in F_p, N=ceil(log₂ p), E=E_N(x) its original fair binary collision entropy, and h=E/N sufficiently small. For sufficiently large p, the full plateau gives one monic unit polynomial D with d_D=deg D≪E/ln(2+1/h), ln M(D)≪h, and E_J(x)≥E_J(D)−C min(d_D,|J|)ε for every mask of the original word, where ε=exp(−c exp(c′/h)). Projecting to any root α of any nontorsion irreducible factor gives E_J(D)≥E_J(α). Write d=[Q(α):Q], H₀=ln M(α), u=N/d and E*=E+C d_D ε. Then H₀≪h, u≫ln(2+1/h)/h, and E*/E=1+O(ε/ln(2+1/h)). Conclusions for d concern this factor's degree. [Full plateau, (3)](../research/lehmer-mahler-measure/how-much-an-added-block-reduces-collision-at-a-slow-prime-multiplier.md#paying-for-the-degree-of-the-selected-polynomial).

## A dyadic stride retaining the determinant after degree loss

For any nontorsion algebraic unit α and dyadic r=2^a, set K_j=Q(α^{2^j}), e_j=[Q(α):K_j]=2^{v_j} and P_j=min(α^{2^j}). Each transition increases v_j by 0 or 1 because it consists of taking a square. The integers j−v_j start at zero, increase by at most one, and tend to infinity since e_j≤d. Take the last j with j−v_j=a. Put e=e_j, δ=d/e, k=2^j=r e, β=α^k and P=P_j. Then e_{j+1}=e. Thus P and P'=P_{j+1} have the same degree δ, and ln M(P)=rH₀, ln M(P')=2rH₀.

The full characteristic polynomials of multiplication by β and β² are Q_j=P^e and Q_{j+1}=(P')^e. The characteristic congruence for integral matrix powers gives Q_j≡Q_{j+1} mod 2^{j+1} regardless of degree loss. Each signed coefficient is the trace of the corresponding power of an integral exterior-power matrix. In expanding its 2^{j+1}-st power, cyclic index words of least period 2^b contribute 2^b w^{2^{j+1−b}} for integer primitive weight w. The longest period vanishes modulo 2^{j+1}, and all smaller periods compare to the preceding power using w^{2^m}≡w^{2^{m−1}} mod 2^m. Frobenius injectivity over F₂[X] gives P≡P' mod 2. Every sum P^{2^i}+(P')^{2^i} has all coefficients even and leading coefficient exactly two. The minimum coefficient valuation is additive under polynomial products by Gauss's lemma. Factoring the difference of e-th powers gives

    P ≡ P' mod 2^{j+1−v_j}=2r.                                        (1)

The irreducibles differ by their positive measures. Let Δ_t(P) be the Gram determinant of its first t coefficient shifts. Evaluating (1) at β and taking norms shows (2r)^δ divides Res(P,P'). The Sylvester determinant bound gives Δ_δ(P)Δ_δ(P')≥(2r)^{2δ}. Among the first 4δ powers of β the even columns are the 2δ power coordinates of β² after an integral basis inclusion of full rank, because K_{j+1}=K_j. Cauchy–Binet and the complementary-minor Gram identity give Δ_δ(P')≤Δ_{3δ}(P)≤Δ_δ(P)^3, the last estimate by blocking the shifts into thirds. Thus

    ln Δ_δ(P) ≥ (δ/2)ln(2r).                                            (2)

Only the last square had to preserve degree. [Characteristic and complementary-minor proofs, (2)–(4)](../research/lehmer-mahler-measure/how-binary-occupancy-in-one-interval-controls-mahler-measure.md#congruences-between-powers-and-their-binary-zonotopes).

For H₀→0 the selected δ→∞ uniformly in r. Indeed η=Norm_{Q(α)/Q(β)} α is an algebraic integer unit in Q(β). Each of its e relative conjugate factors has k-th power β, so η^k=β^e and (η^r/β)^e=1. Thus η is nontorsion. Its absolute logarithmic Weil height is at most e times that of α, and its degree is at most δ, so ln M(η)≤H₀. Bounded-degree Northcott gives the claim.

## Independent lanes inside the original word

Let s_i be the Gram–Schmidt lengths of successive coefficient shifts of P. Thus s_i decrease, s_i≥M(P), and the first δ log lengths sum to (1/2)ln Δ_δ(P). Write c_r=4^{−r}binom(2r,r), b(r)=−ln c_r, τ²=(r+1/2)/2 and D_G(t)=Σ_{z∈Z}exp(−z²/(2t²)). At width n=r e(δ+l) with l≥0 integral,

    E_n(α) ≥ e[(δ+l)b(r)−Σ_{i=1}^l ln D_G(τ/s_i)].                    (3)

Index the original positions by m r e+a e+b, 0≤m<δ+l, 0≤a<r, 0≤b<e. Apply Hölder across the r groups indexed by a. For fixed a the e lattices α^{ae+b}Z[β] form a direct sum: divide by α^{ae} and use the linear independence of 1,…,α^{e−1} over Q(β). Restricting Haar to this subgroup gives product Haar on the e character groups. After Hölder the single β-lane binomial integral with exponent r therefore occurs e times. Its binomial coefficient at t relative to the zero coefficient c_r is ≤exp(−t²/(r+1/2)) by the exact successive ratios. Summing on the integral cofactor lattice of dimension l gives the product of the D_G(τ/s_i) by successive QR and Poisson summation. This proves (3) with the stated multiplicity and physical width. [Binomial and QR bounds](../research/lehmer-mahler-measure/how-prediction-lengths-add-fair-binary-entropy-on-the-original-power-sites.md#original-bits-binomial-ratios-and-prediction-lengths).

In particular, the previously degree-stable short-window excess holds for every nontorsion unit as H₀→0. For dyadic r→∞ with rH₀≤1/16, choose l=floor[δ ln r/(8K)], where K=C√δ ln(2δ) bounds ln||P||₂ by the folded discriminant estimate below. By (2) and monotonicity all first l log lengths exceed (ln r)/8: otherwise their total over the first δ is ≤lK+δ ln r/8, less than (δ/4)ln(2r). We have l≍√δ ln r/ln(2δ) since δ→∞; (2) also implies l≤δ. Every one contributes b(r)−ln D_G(τ/s_i)≫ln r for large r. Compared to r fair bits on each of the d basis vectors, distributing the extra r e l sites on these vectors as evenly as possible costs ≤r e l/(2r+1)≤e l/2, since b(t+1)−b(t)=ln(1+1/(2t+1)). At the same width n the original native gain over the balanced repeated-basis entropy is thus ≫e√δ(ln r)^2/ln(2δ). The balanced benchmark also dominates the earlier reflected bound at all strides: its full-mask rank is min(d,n/v) even when degrees drop for the stride parameter v, and nH₀/d≤1/8 gives exactly the scalar comparison already proved. At slow marks one may choose a dyadic r≍1/h with a sufficiently small absolute constant; n≤2rd≤N by the plateau ceiling, and one subtracts at most C d_D ε from the native excess. This error can matter for a single low-degree factor. [Same-width scalar comparison](../research/lehmer-mahler-measure/how-prediction-lengths-add-fair-binary-entropy-on-the-original-power-sites.md#an-excess-above-two-same-width-benchmarks).

## The original budget forces concentration on initial shifts

For any dyadic 2≤r≤u/2 use (1), and put L=ln r, t_i=ln s_i for i≤δ, X=E*/d and G=1+(X−b(r))_+. Setting l=δ in (3) uses width 2rd≤N. Then

    Σ_i min(t_i,L/2) ≤ C δ G,      Σ_i t_i ≥ (δ/4) ln(2r).              (4)

More precisely X≥b(r)+δ⁻¹Σ_i min(t_i,L/2)−C₀. Indeed D_G(τ/s)≤1+√(2π)τ/s and b(r)=(1/2)ln(πr)+O(1/r), so b(r)−ln D_G(τ/s)≥min(ln s,L/2)−C₀ for every s≥1. The second bound in (4) is (2). E* pays the full plateau transfer once. All these strides refer to the same prime and same original word.

If G≤c₀L for small enough absolute c₀, put A=c₁L²/G with a sufficiently small absolute c₁>0, then choose c₀ so A≥L/2. On the indices with t_i≤A one has t_i≤(2A/L)min(t_i,L/2), so their total is at most δL/8 by (4). At least half the full logarithmic determinant, equivalently half of Σt_i, is carried by the initial m indices t_i>A. Moreover

    c δL/ln||P||₂ ≤ m ≤ C δG/L,     ||P||₂>exp(c₁L²/G).              (5)

The upper count follows from the first bound of (4), and the lower from the required mass and t_i≤ln||P||₂. Every nonzero integral multiple F of P with deg F<δ+m satisfies ||F||₂>exp(A), hence also ||F||₁>exp(A). The last nonzero cofactor coordinate is an integer of absolute value at least one, and projection off its predecessors costs the corresponding s_i>exp(A). Thus the concentration restricts actual integral relations on the powered lane.

For completeness, t_i≥rH₀ and (4) give rH₀≤CG if G≤c₀L. At ρ=exp(−1/δ) the folded discriminant estimate gives

    ln||P||₂ ≤ rH₀+1/2+C √[δ ln(2δ)(ln(2δ)+rH₀)].

The damped folded potential is at most √{L₁[δL₁+2(δ−1)rH₀+(δ−1)/2]} with L₁=−ln(1−ρ); passing to the circle costs at most ρ^(−δ/2) and undoing the folding multiplies the boundary modulus by exp(rH₀). Combine this with (5), decreasing c₀ to absorb 1/2+CG into c₁L²/G. This yields

    δ ln(2δ)[ln(2δ)+G] ≫ L⁴/G².                                       (6)

For bounded G this implies δ≫L⁴/ln²(2L), with constants depending on its bound. This degree-only consequence is not a new lower bound for Mahler measure. Indeed the relative norm η above has log measure ≤H₀, and Dobrowolski gives ln(2δ)≫H₀^{−1/3} for H₀→0. In the near-ceiling regime below with rH₀≤CG and G=o(L), this degree growth already dominates (6). The location of the determinant and the relation-length condition in (5) are the additional restrictions. [Folded discriminant estimate](../research/lehmer-mahler-measure/how-many-channels-carry-the-finite-scattering-determinant.md#a-single-channel-cannot-carry-the-whole-lower-bound).

Take the largest dyadic r≤u/2, so u/4<r≤u/2. If ||P||₂≤r^B for a fixed B>0, then min(t_i,L/2)≥t_i/max(1,2B). Consequently

    X ≥ [1/2+1/(4 max(1,2B))] ln u−O(1),
    d ≤ [1/2+1/(4 max(1,2B))−o(1)]^(−1) E/ln(1/h).                    (7)

Here h→0, ln u≥ln(1/h)+ln ln(1/h)−O(1), and E*/E=1+O(ε/ln(2+1/h)). The balanced-basis estimate alone gives leading coefficient two in the degree bound: the first d consecutive sites and their successive length-d translations are bases, and Hölder on floor(N/d) complete blocks gives E*≥d b(floor(N/d)). Thus (7) adds a fixed fraction to the coefficient in the logarithmic denominator under the stated norm bound.

Conversely suppose d∼2E/ln(1/h) along a sequence of actual marked factors with h→0. Then u∼ln(1/h)/(2h), d_D/d=O(1), and X=(1/2+o(1))ln u. For every dyadic r in [u exp(−sqrt(ln u)),u/2] we have G=o(L) uniformly. Equations (4)–(5) force half the determinant mass onto o(δ) initial shifts, all with t_i/ln r→∞ uniformly in this window. In fact the mass fraction with t_i≤B ln r tends to zero for each fixed B, since its sum is ≤max(1,2B)CδG. Thus the powered polynomial coefficient norm grows faster than every fixed power of r throughout that window. Bounded additive slack G is a stronger assumption than this leading saturation. An unconditional exclusion of the concentration or an improved leading coefficient for all possible factors is still open.
