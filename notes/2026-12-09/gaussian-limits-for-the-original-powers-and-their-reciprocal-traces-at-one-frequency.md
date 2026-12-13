# Gaussian limits for the original powers and their reciprocal traces at one frequency

Let (p) be a prime, (x ∈ 𝔽ₚˣ), (n=⌈log₂ p⌉), and sample one uniform (h ∈ 𝔽ₚ). Put (e_p(a)=exp(2πia/p)). If the order of (x) exceeds (4n), then, as (p) tends to infinity,

    ( n^(−1/2) Σ_{j=1}^n e_p(h xʲ),   n^(−1/2) Σ_{j=1}^n e_p(h (xʲ+x⁻ʲ)) )
                          → (Z₁,Z₂) in distribution,                          (1)

where (Z_1,Z_2) are **independent** standard complex Gaussians, with real and imaginary parts each of variance (1/2). The same conclusion holds on two independently chosen deterministic subsets of these positions whose sizes both tend to infinity, with each sum divided by the square root of its own size. All primes and multipliers satisfying the order condition are covered. A version with comparable subset sizes follows immediately from counting moments. The proof below allows their ratio to vary arbitrarily.

A second conclusion concerns any fixed number (l) of freely chosen Laurent polynomials (F_1,…,F_l) over the prime field. Their nonzero exponents have absolute value at most (D), fixed. Each has a nonzero coefficient at some nonzero exponent. Take distinct underlying powers from a translated interval of at most (C ln p+1) sites for each polynomial separately. For fixed (k≥1), arbitrary complex weights, and (A_ν) denoting the chosen input powers in each row, one has

    E_h |Σ_{ν=1}^l Σ_{u∈A_ν} a_{ν,u} e_p(h F_ν(u))|^(2k)
       ≤ C_(k,D,l,C) (Σ_{ν,u} |a_{ν,u}|²)^k.                               (2)

In particular every subset of (M) distinct inputs under one such projection has at least (c_{k,D,C}M^k) distinct sums of (k) projected values (repetitions allowed), by Cauchy–Schwarz. The estimate is uniform over all input orders, including when a site interval wraps, and over the coefficients. The constant term in each row does not affect its one-row norm. Minkowski then handles differing constants across rows.

## How many completions can one projected site have?

First give each (F_ν) zero constant term. Fix (s) labeled sites, with prescribed choices of rows and signs. Call a solution of

    Σ_{j=1}^s ε_j F_(ν_j)(u_j) = 0                                          (3)

minimal if no nonempty proper selection of the **sites** sums to zero with its assigned signs. At (s=1) there are at most (2D) choices, since a nonzero Laurent polynomial has at most this many nonzero roots. At (s≥2), prescribing the value of *any one* input (u_j) leaves at most (C_{s,D,C}) choices for the remaining inputs in a minimal solution of (3). No coefficient sizes enter this bound.

To see this, expand each site into its nonzero Laurent monomials. Partition all the resulting signed terms into minimal vanishing subsums in the prime field, allowing repeated variables and exponents. The number of partitions is bounded in terms of (s,D). In each part normalize at a fixed term, obtaining a prescribed nonzero sum of powers with no vanishing subsum on its left. Each new exponent is the difference between two monomial exponents (m i-m' i'), where (u=x^i, u'=x^{i'}). Its possible integer values lie in an interval of length at most (2DC ln p+O_D(1)), independently of the beginnings of the site intervals. If this interval extends through an entire period, represent powers by the (ordₚ(x)) consecutive residues instead. Otherwise the original interval suffices. The prime-field prescribed-sum estimate bounds the number of normalized lists of monomial powers solely in terms of (s,D,C). It allows different intervals for all coordinates, arbitrary nonzero field coefficients and torsion. The one-variable equation fixes its sole power directly. [Prescribed sums of powers, equation (4)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md#a-prescribed-sum-of-powers)

Join two site labels when they contribute terms to one part. Every connected component is a vanishing collection of whole sites, so minimality of (3) makes this graph connected. On any edge the fixed list prescribes (u_i^a/u_j^b), with (0<|a|,|b|≤D). Knowing one input leaves at most (D) choices for the other. Follow a spanning tree to obtain the asserted uniform bound after any one input has been prescribed. For a single polynomial and fixed projected arity this bounds the number of primitive signed returns containing any particular site at the original multiplier.

For arbitrary solutions partition the *sites* into minimal vanishing blocks. For a block of size (s≥2), let (w_j) be the absolute weights on the appropriate row at its (j)-th position. Hölder on the set of solutions, with all (s) exponents equal to (s), bounds its weighted sum by

    C_(s,D,C) ∏_j (Σ_u w_j(u)^s)^(1/s).

Indeed each coordinate value has only boundedly many completions. A singleton block has at most (2D) possible values and costs at most 2D‖w_j‖₂. Bounding each norm of order (s≥2) by its norm of order two, summing over partitions, and expanding the Fourier moment proves (2) in the one-row zero-constant case. The preceding triangle inequality gives the stated general form.

## Mixed moments at one character

The same counting singles out the leading terms of the joint law. More generally take a fixed list of zero-constant Laurent polynomials on the above site intervals. Suppose that within and between the retained rows all output values are nonzero and distinct up to sign. Let (M_ν=|A_ν|) tend to infinity for each row. The separately normalized sums of their additive characters converge jointly to independent standard complex Gaussians.

For a fixed mixed moment write a positive sign for an unconjugated term and a negative sign for a conjugated term. Pair-only solutions can connect only opposite signs in the same row at exactly the same site. Their normalized count is the product of factorials (a_ν!) if the numbers of positive and negative slots agree at (a_ν) for every row, and is zero otherwise, up to an error tending to zero. Indeed, for any fixed pairing the assignments with a repeated value among different pairs in a row have relative count (O_s(1/M_ν)). Apart from these the pairing is unique.

Every other solution admits a partition of its sites into minimal zero subsums with a block of at least three. Singleton blocks cannot occur. In a block of size (s≥3), give every input of row (ν) the weight (M_ν^{-1/2}). The preceding Hölder bound for that block is at most

    C_(s,D,C) ∏_(j in block) M_(ν_j)^(1/s−1/2) = o(1).

Two-site factors are bounded. All normalized unpaired contributions therefore tend to zero even with very different row sizes. Mixed moments converge to those of independent complex Gaussians. Their real and imaginary joint law is moment-determinate, giving the distributional assertion.

For (1) the raw powers on the stated interval are distinct up to sign. So are their traces: if (a+a^{-1}=b+b^{-1}), then (a=b) or (a=b^{-1}); a sign change replaces (b) by (-b). The order bound excludes every unintended equality and excludes zero. There are also only (O(1)) cross-row aliases. Indeed (x^i=±(x^j+x^{-j})) implies

    x^(i−j) = ±(1+x^(−2j)).

This is a nondegenerate two-variable prescribed sum with nonzero target. Each exponent ranges over an interval of length (O(ln p)); there are (O(1)) power pairs. Each pair determines (x^j) in at most two ways and then determines (x^i). Discard the (O(1)) implicated sites in both rows. Their normalized sums have changed by (o(1)) deterministically, which proves (1), including arbitrary growing masks.

The [earlier Cayley moment theorem](../../solved-conjectures/research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md) treats the raw powers, including their real cosine observable over longer full intervals. Here the mixed law reads the reciprocal projection and the original sites at the very same frequency. Each fixed additive moment of either list has Gaussian scale, including for slow high-order prime marks if they exist. Uniform exponential binary growth still requires control beyond fixed moments.

