# The integral cost of isolating one power across a gap

Let p be prime, n=⌈log₂p⌉, ordₚ(x)>√p and h=−n⁻¹ ln Pr(Σ_{j<n}(ξ_j−ξ'_j)x^j=0), for independent fair bits. For a monic integral polynomial D and t≥deg D, let K_D(t,g) be the least coefficient one-norm of an integral polynomial B of degree <t for which D divides T^{t−1+g}−B, g≥1. Define K_x by replacing divisibility with evaluation at the original residue x. The costs count repeated signed uses of the first t powers.

For all sufficiently large p and sufficiently small h, there are t∈[n/3,n/2] and a nonconstant monic integral D with constant term ±1 and D(x)=0, working simultaneously for all g≥1. Write R for the largest modulus of a root of D. With absolute constants,

    R^g ≤ K_D(t,g) ≤ C n + C√(nh) R^{g−1} exp[C(gh)^{2/3}].             (1)

The same upper bound holds at x and at every root of D. The isolated highest power is inside the original word whenever t+g≤n. A marked irreducible factor from the usual larger-threshold plateau at width ≥n divides this D. The lower bound in (1) refers to the full D and need not hold at the particular residue or irreducible factor. The estimate gives polynomial cost in n when gh=O(ln n), since ln R=O(h) below.

## A fixed determinant threshold for integral rounding

Use the [observed-atom plateau construction](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom) also at a fixed large absolute threshold w. At length j write L_j for the modular evaluation kernel and choose a largest-rank primitive minimizer M_j of ln det M−w rank M inside L_j. Its rational span V_j has codimension at most ln(p)/w whenever proper. Every orthogonal quotient by a primitive sublattice of M_j has determinant at most exp(w times its rank), whereas each nonzero sublattice of the orthogonal projection of L_j off V_j has determinant strictly greater than that threshold.

Padding and shifts map V_j into the next such span, and into the span at any larger threshold and later length. Indeed a nonzero projected image would have determinant bounded above by the smaller-threshold quotient bound and strictly bounded below by the larger-threshold projection bound. If V_j filled its coefficient space, all its shifted copies would fill every later length. This contradicts the archived nonfull plateau at some length ≥n and threshold ≫1/h≥w (the peak exponent is at most the collision exponent). Thus V_j is proper below n. Choose w so ln(p)/w<n/12. For j∈[⌈n/3⌉,⌊n/2⌋] its codimension is positive, at most ln(p)/w, and nonincreasing since V_j+TV_j has dimension at least 1+dim V_j. Two consecutive codimensions agree, at t and t+1 in this interval. The same plateau lemma gives V_t=D ℚ[T]_{<t−d}, with D primitive integral and d=codim V_t. Its degree is exactly d: if V_t did not reach degree t−1, multiplication by T would embed M_t isometrically into L_t at this same length, forcing TV_t⊂V_t by the determinant comparison, contrary to maximal degree in V_t. Its integral points equal M_t. Otherwise the modular evaluation on those points is nonzero, its kernel M_t has index p, and det M_t≥p contradicts the nonzero projected lattice bound. Thus D(x)=0. Padding V_t into the larger-threshold archived plateau shows its polynomial divides D.

For the projected collision comparison the lattice rank is exactly d. The [shifted fair-atom and theta bounds](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#the-prime-and-the-original-endpoint-probabilities) give

    E_D(t) ≤ E_x(t)+d ε(w) ≤ nh+d ε(w),      ε(w)=−ln(1−exp[−e^{2w}/(4πe)]).

Here E is minus the log collision probability, and native equality modulo D over ℚ means equality after orthogonal projection off V_t. The theta bound uses the actual rank d. Also E_D(t)≥d ln 2 since the first d bits form an injective power basis and convolution does not increase squared mass. Take w absolute with ε(w)<(ln 2)/2. Then E_D(t)≤2nh, d≤2nh/ln 2, and a nontrivial signed collision divisible by D exists since 2nh<t ln 2. Gauss's lemma shows that the leading and lowest nonzero coefficients of D are ±1. If every element of M_t had zero constant term, its backward shift would be an isometric lattice in L_t because x≠0. The determinant comparison above forces that shifted space into V_t, contradicted by any nonzero polynomial of least order of vanishing there. Thus D(0)≠0. Normalize D to be monic.

## Finite powers of the native shift

In the ordinary power basis modulo D write a_i for the coordinate vector of T^i and A for multiplication by T. Put G_j=Σ_{i<j}a_i a_iᵀ and s_j=a_jᵀG_j⁻¹a_j for j≥d. The [one-site innovation bound](../../solved-conjectures/research/lehmer-mahler-measure/biased-packets-inside-the-support-of-one-original-binary-word.md#a-leverage-bound-for-every-site-of-the-geometric-word) gives decreasing s_j and E_D(j+1)−E_D(j)≥−ln[(1+exp(−s_j/2))/2]. Summing to t and using the degree and entropy estimates gives s_t≤C h. The constant term of D gives |det A|=1. For C_t=G_t^{−1/2} A G_t^{1/2}, the difference C_t C_t*−I is a difference of two rank-one matrices, with positive term G_t^{−1/2}a_t a_tᵀG_t^{−1/2}. Thus the singular values are one except for a possible pair σ,σ⁻¹ and σ²≤1+s_t. In particular R≤σ and σ−σ⁻¹≤Ch. [Native companion and its finite cycle](../../solved-conjectures/research/lehmer-mahler-measure/comparing-the-native-shift-with-the-original-finite-cycle.md)

In a complex unitary Schur basis write C_t=Λ+U with Λ diagonal and U strictly upper triangular. The diagonal entries are the roots of D with multiplicity. Their product has modulus one, hence Σ|Λ_ii|²≥d. The Hilbert–Schmidt identity gives

    ||U||²_HS = ||C_t||²_HS−Σ|Λ_ii|² ≤ (σ−σ⁻¹)² ≤ C h².

Let b_i² be the sum of squared moduli in row i of U. For any vector z, |(Uz)_i|²≤b_i² Σ_{j>i}|z_j|². Iteration with arbitrary diagonal contractions before and between U factors bounds the squared operator norm of a product containing k copies of U by the k-th elementary symmetric function in the b_i², at most ||U||_HS^{2k}/k!. Indeed all row indices in the nested sums are strictly increasing, and the innermost tail of |z_j|² is bounded by ||z||². Expanding (Λ+U)^s using Λ/R as diagonal contraction gives

    ||C_t^s|| ≤ R^s Σ_{k≥0}(s ||U||_HS/R)^k/(k!)^{3/2}
               ≤ R^s exp[(3/2)(s ||U||_HS/R)^{2/3}].                       (2)

For the last inequality use Σ b_k^{3/2}≤(Σ b_k)^{3/2} at b_k=(s||U||_HS/R)^{2k/3}/k!. This argument allows repeated eigenvalues.

The real coefficient map with columns a_0,…,a_{t−1} has Gram matrix G_t. Its least Euclidean norm solution representing a_{t−1+g} has norm ||G_t^{−1/2}a_{t−1+g}||≤√s_t ||C_t^{g−1}||. Monic division supplies an integral representative in this affine fiber. Its integral points form a translate of M_t. Every sublattice of the dual of e^{−w}M_t has determinant at least one by the orthogonal quotient bound. The [Euclidean covering theorem, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4) gives covering radius ≤C e^w√(t−d) in the real span. Round the least-norm solution within the affine fiber and multiply the resulting Euclidean norm by √t to bound the integral one-norm. This proves the upper half of (1) with fixed w. Evaluation at a root of largest modulus gives R^{t−1+g}≤K_D(t,g)R^{t−1}, proving the lower half.

A physical binary collision would additionally require every lower coefficient to be zero or a single sign. The covering bound gives integral coefficients and pays an additive polynomial cost. The uniform exponential growth of the ordinary binary word remains open.
