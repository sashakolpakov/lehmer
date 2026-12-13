# The prediction lengths of a power polynomial add fair binary entropy on the original sites

Let α be an algebraic unit, r a positive integer, β=α^r, P the minimal polynomial of β, d=deg P and H'=ln M(P). Put w=d+k with k≥0 and n=rw. Write E_n(α) for minus the logarithm of the probability that two independent fair binary sums on 1,α,…,α^{n−1} agree. Define

    D(t)=Σ_{z∈Z}exp(−z²/(2t²)),    c_t=4^(−t)binom(2t,t),    b(t)=−ln c_t

where c_t,b(t) are used only at positive integers. In real coefficient Euclidean space let s_j be the distance of X^{j−1}P from the span of P,…,X^{j−2}P, with s₁=||P||₂. Write Δ_j for the Gram determinant of these first j shifts, so s_j²=Δ_j/Δ_{j−1} and Δ₀=1. With σ²=r/2 and τ²=(r+1/2)/2, two finite lower bounds are

    E_n(α) ≥ d ln D(σ)+k ln[D(σ)/D(σ e^(−H'))]
                    +Σ_{j≤k} ln[D(σ e^(−H'))/D(σ/s_j)],                (1)
    E_n(α) ≥ (d+k)b(r) − Σ_{j≤k} ln D(τ/s_j).                         (2)

Here and below 1≤j≤k in each such sum. The added terms in (1) are nonnegative. Its first two terms are the existing reflected rank-and-measure bound at stride r in the degree-preserving case. The two bounds apply even if the power degree drops. We next give a regime where (2) beats the exact repeated-basis entropy at the same width and also the optimized reflected rank-and-measure lower estimate.

## Original bits, binomial ratios and prediction lengths

Identify Z[α] with its additive lattice and integrate its Haar characters. Write F(z)=cos²(πz). The collision Fourier integral is a product over the n actual exponents. Group by their r residue classes and apply Hölder with all exponents r. In each class, restriction of Haar characters to α^a Z[β] is Haar on its dual, so every resulting integral is identical, namely the integral on the β lattice of ∏_{i<w}F(z_i)^r, z_i the character phase at β^i. This step uses neither independent residue observations nor repetitions of the same digit. No assumption on the index of Z[β] is required.

The probability coefficients of F^r are p_r(t)=4^(−r)binom(2r,r+t) on |t|≤r. For 0≤t≤r,

    ln[p_r(0)/p_r(t)] = Σ_{j=1}^t 2 arctanh((j−1/2)/(r+1/2))
                       ≥ t²/(r+1/2).

Symmetry handles t<0; outside the support the probability is zero. The integral is thus at most c_r^w times Σ_v exp(−||v||²/(2τ²)), where v ranges over the integer kernel of evaluation at β on w positions. For (1), use instead F(z)^r≤exp(−rπ² dist(z,Z)²). The latter is at most the characteristic function of the centered integer Gaussian of parameter σ: Poisson writes this characteristic function as Σ_l exp(−π²r(z+l)²)/Σ_l exp(−π²r l²), and pairing opposite l at a centered z gives the inequality via cosh≥1. Hence the same integral is at most D(σ)^(−w) Σ_v exp(−||v||²/(2σ²)).

The complete kernel consists of coefficient vectors of P times integer polynomials of degree <k by monic division. Successive summation in the QR decomposition of its shift basis, starting with the first cofactor coordinate, bounds its Gaussian mass at any parameter t by ∏_{j≤k}D(t/s_j); translated one-dimensional Gaussian sums are largest at zero by Poisson. The lengths are decreasing since shifting the previous approximation once furnishes an admissible next approximation. Each is ≥exp(H'): the distance is the minimum of ||PQ||₂ over monic real Q of degree j−1, and Parseval and Jensen give ||PQ||₂≥M(PQ)≥M(P). These observations prove (1)–(2).

## An excess above two same-width benchmarks

Suppose now α varies through power-stable nontorsion units with H₀=ln M(α)→0 and d=[Q(α):Q]. It suffices that the degrees stay unchanged at the powers used in the cited dyadic determinant comparison. Fix a small absolute a>0, say a=1/16, and choose a power of two r with a/(2H₀)<r≤a/H₀. The same following conclusions apply to dyadic r→∞ with rH₀≤a. The inequalities concern the source α itself; the stride-r exponents are already counted in n. For sufficiently large d there is an integer

    k ≍ √d ln r / ln(2d)

for which n=r(d+k) and, with u=n/d, t=floor u and j=n−td, the balanced repeated-basis benchmark is B_rep(n,d)=(d−j)b(t)+j b(t+1). Then

    E_n(α) − B_rep(n,d) ≫ √d (ln r)² / ln(2d).                        (3)

It is the collision entropy of n independent digits distributed as equally as possible on d basis vectors. The entropy of the independent geometric word is the left-hand term E_n, with no change of digit law. The benchmark is also at least the published reflected bound at every integer stride for this source and width, as verified below.

At a dyadic index r the two-power congruence and even-column Gram estimate, (4) in ‘How binary occupancy in one interval controls Mahler measure’, give ln Δ_d(P)≥(d/2)ln(2r). The actual pivot upper is ln s_j≤ln||P||₂≤K=C√d ln(2d), uniformly for H'≤a. Indeed fold every exterior root into the disk. At ρ=exp(−1/d) the discriminant energy bounds the log modulus of the ρ-damped folded polynomial by √{L[dL+2(d−1)H'+(d−1)/2]}, where L=−ln(1−ρ), as in the published ‘How many channels carry the finite scattering determinant’. The modulus on the circle before folding includes the factor exp(H'). Passing from ρ to 1 on the folded polynomial costs at most ρ^(−d/2) for this upper bound, from |1−z|≤ρ^(−1/2)|1−ρz| for |z|≤1. Parseval finishes the estimate. Thus the decreasing first d numbers ln s_j have sum ≥(d/4)ln(2r) and are bounded above by K. At least d ln r/(8K) of them exceed (ln r)/8: otherwise the sum is ≤d ln r/8+K d ln r/(8K), contradicting the displayed strict excess. Take k=floor(d ln r/(8K)), eventually positive. This proves the indicated scale with an absolute fixed K coefficient. In particular k≤d.

For j≤k, D(τ/s_j)≤1+√(2π)τ/s_j by comparison of a decreasing Gaussian with its integral. As b(r)=(1/2)ln(πr)+O(1/r), each b(r)−ln D(τ/s_j) is ≥c ln r for all sufficiently large r. On the other hand distributing the extra rk sites in the repeated-basis model costs at most rk/(2r+1)≤k/2 extra nats, since b(t+1)−b(t)=ln(1+1/(2t+1)) for t≥r. Inserting both bounds in (2) proves (3). In particular the O(d/r) error of replacing the first d binomials by Gaussians has never been subtracted.

For the comparison with the archived bound (3) of ‘What one slow binary endpoint costs on every subset of its sites’, let v be any positive integer stride, σ_v²=v/2 and f(v)=ln D(σ_v), extended to positive real v. At power-stable sources the finite bound there for the consecutive window equals (n/v)ln[D(σ_v)/D(σ_v exp(−vH₀))]+min(d,n/v)ln D(σ_v exp(−vH₀)). Poisson shows the logarithm of the ratio is at most vH₀. For v≤u this upper-bounds that entire expression by d[f(v)+(u−v)H₀]. We have f'(v)≥1/(4v) on [1,∞), since Poisson gives f(v)=(1/2)ln(πv)+ln Σ_l exp(−π²v l²) and 2π²vΣ_{l≥1}l² exp(−π²v l²)<1/4 there (bound by the geometric series with l²≥l and use monotonicity of v exp(−π²v l)). Since uH₀≤2rH₀≤1/8, this is at most d f(u). At v≥u the expression is (n/v)f(v)≤d f(u), since f(v)/v decreases for all sufficiently large v by the same formula and u≥r→∞. Finally B_rep(n,d)/d ≥ f(u) for large u. Indeed Stirling gives b(t)=(1/2)ln(πt)+1/(8t)+O(t^(−2)); linear interpolation from t to t+1 changes the interpolated logarithm from ln u by O(u^(−2)) uniformly, and f(u)=(1/2)ln(πu)+O(exp(−π²u)). Thus (3) gives a strictly positive excess over both finite benchmarks at a width n≍d/H₀ for the stated choice r≍1/H₀. The plain height term nH₀ is O(d) here.

For transfer, at any degree-one reduction x where the original n-site partition is native the very same (3) holds; the uniform sufficient condition is p>n^d exp((n−1)H₀). At any slow prime-field mark x in the published full plateau comparison, let D be its selected full polynomial of degree d_D, let α be any irreducible-factor root satisfying the power-stability hypothesis above, and let N=ceil(log₂ p), h=E_N(x)/N. Whenever n≤N, E_n(x)≥E_n(α)−C min(d_D,n)ε(h), ε(h)=exp(−c exp(c′/h)), by (3) of ‘How much an added block reduces collision at a slow prime multiplier’. One may choose instead a dyadic r≍1/h with a sufficiently small absolute constant: H₀≪h and d≤d_D≪Nh/ln(2+1/h) imply rH₀≤a and n≤N for small h. This yields the displayed original subwindow excess with its explicit transfer error; this error need not be negligible compared with (3) uniformly in d_D. A height drop in the dyadic chain requires a separate argument. The gain in (3) divided by the physical width is of order (ln r)²/(r√d ln(2d)), which can tend to zero. No positive uniform rate for the full cyclic word follows from this estimate.
