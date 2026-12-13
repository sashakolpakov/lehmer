# The trace and projective budgets at slow and fast generators of the same order

Use the three incidence tests in [the projective binary-growth criterion](when-projectively-compressed-powers-force-binary-growth-at-the-original-multiplier.md). For a prime p write Q_p=ln p, n=⌈log₂p⌉ and let E₂(x) denote the negative logarithm of the fair binary collision probability on the first n powers. For s=ordₚ(x)>6 define three minima, with an empty minimum taken as infinity:

* T(x) is the least |ac|j² with xʲ+x⁻ʲ=a/c in the field, ac≠0, p∤ac, gcd(a,c)=1, and ordₚ(xʲ)>6.
* C(x) is the least K³j² for four exponent sites i,i+j,i+2j,i+3j sent to a K-term arithmetic progression by a projectivity, with ordₚ(xʲ)>6.
* D(x) is the least K³U⁴ for more than the absolute b₀ distinct powers from an interval of U+1 exponent sites sent to a K-term progression by a projectivity.

One may optimize the starting times, projectivities, ranges and rational representatives separately for each multiplier. Trivially T(x)≤p/2: j=c=1 works with the centered representative of x+x⁻¹, which is nonzero.

Unconditionally at δ=1/4, a positive lower proportion of the primes in every sufficiently large dyadic interval have a single exact order s>√p, a fixed prime k independent of p, and ≫ln p distinct pairs (x,xᵏ) of generators of that order such that

    |S_n(x)| ≤ p^δ,       E₂(xᵏ) ≥ ln p − ln ln p − ln ln ln p − O(1).       (1)

For every element w of every one of these pairs,

    T(w) ≫ p/(ln p)³,          min(C(w),D(w)) ≫ p/(ln p)².                    (2)

If Lehmer fails, the same conclusions hold for each fixed 0<δ<1 and 0<η<1, with s>max(√p,p^(1−η)). The constants, k and prime proportion can depend on δ,η. Equation (2) puts the minimum of all three budgets between p/(ln p)^O(1) and p/2, for both rates in (1). In particular, no fixed power saving in the joint budget is necessary for either rate, including at a predetermined small positive rate in the conditional construction.

## Counting thresholds without a loss for every choice of stride

Fix a finite list of nontorsion units α satisfying H(α)=ln M(α)<ln φ. No positive power of any such α has degree at most two: its relative norm to that power field would be a nontorsion unit of degree ≤2 and log measure ≤H(α), as in the projective criterion. Thus every root of P_α(Tᵇ), for every b≥1, has the same exclusion. We use the native classification and the nonzero fourth-point test from that criterion for any such root, without a bound on the binary rate.

On a prime dyad X<p≤2X put Q=ln X. Allow 1≤b≤c₀Q with any fixed c₀. For every irreducible factor P of every P_α(Tᵇ), count P separately for each b and seed. Write D_Σ for the sum of their degrees and H_Σ for the sum of their logarithmic measures. We have D_Σ=O(Q²) and H_Σ=O(Q). Indeed the total degree per seed and b is b deg(α) and the total log measure is H(α). A nonzero resultant for a test F therefore has a total dyadic-prime cost, summed across all listed factors at which F is nonzero, of at most

    [D_Σ ln‖F‖₁ + (deg F)H_Σ]/Q.

This counts at most one event per (prime, seed, b) even if several roots of a factor pass. Tests that vanish at some factors can simply omit them; at least one comparison is nonzero at the particular marked factor of every detected configuration.

For any threshold 2≤Z≤2X the number of triples (p,seed,b) for which some reduction of a root of P_α(Tᵇ) has T≤Z is

    ≪ (Z/Q)(D_Σ+H_Σ) ln²(2Z).                                               (3)

At j≤√Z there are O((Z/j²)ln(2Z/j²)) possible coprime signed pairs with |ac|≤Z/j². Each trace test c(T²ʲ+1)−aTʲ has one-norm at most 3Z/j² and degree 2j. The degree contribution uses Σ_{j≤√Z} ln(2Z/j²)/j ≪ ln²(2Z); the coefficient contribution uses Σ_j j⁻²<∞.

For C≤Z or D≤Z the number of triples is

    ≪ (Z/Q)(D_Σ+H_Σ) ln(2Z).                                                  (4)

For C≤Z and a fixed j there are O(Z/j²) ordered normalized grid-coordinate patterns: four distinct integer coordinates in a K-term interval have three free offsets after translating their minimum. They give degree 2j tests of one-norm at most 8K² by the equispaced cross ratio. The two sums needed here are Σ_j j⁻² and Σ_{j≤√Z}1/j. For D≤Z, take a witnessing nonzero four-site comparison of exponent span t≤U, so K³t⁴≤Z. With the two extreme sites fixed at 0,t there are O(t²) ordered exponent patterns. Multiplying by O(Z/t⁴) grid patterns gives O(Z/t²) tests of degree ≤2t and one-norm ≤8K². This is the same summation. It is essential here to enumerate the actual exponent span of the witness, rather than every containing window.

For a single fixed source (no radical list), (3)–(4) already show that on a density-one set every one of its reductions has T≫p/[f(p)(ln p)²] and min(C,D)≫p/[f(p)ln p], for any prescribed f(p)→∞. For an irregular f use its infimum on the dyad. The constants in this sentence can depend on the fixed source.

## Two rates on the same radical indices

The following input suffices: a finite list as above with max H(α)<δ ln 2 and a proportion σ>0 in every sufficiently large dyad having some reduction z of a listed seed at an order s above the asserted cutoff. For the unconditional claim take the degree-ten Lehmer Salem number. Its log measure is less than (ln 2)/4. Completely split primes have positive density, and its reductions have order >√p after a density-zero deletion by the [fixed-source norm and shifted-prime divisor estimates](../../solved-conjectures/research/lehmer-mahler-measure/when-small-strongly-connected-affine-graphs-lift-to-characteristic-zero.md#the-exact-limit-at-fixed-reductions-and-over-high-order-marks). Under failure of Lehmer, use the [finite-list near-full-order theorem](testing-lehmer-only-at-orders-above-any-fixed-power-of-the-prime.md#a-direct-proof-with-a-finite-list-also-at-completely-split-primes) with H smaller than both height cutoffs and with the prescribed maximum order bound.

Choose a fixed prime k large enough that each αᵏ has a conjugate of modulus ≥2 and ℚ(αᵏ)=ℚ(α). Only finitely many primes can collapse two distinct conjugates: their ratio would have order k. Any fixed nontorsion unit has an expanding conjugate. Take k also so large that primes p≡1 mod k have proportion less than σ/4 in large dyads, by the prime number theorem in a fixed progression. Hence gcd(k,s)=1 on the remaining selected primes.

Let g_α be the divisibility of α in the unit group of ℚ(α) modulo torsion. Restrict to b coprime to p−1 and to k∏g_α. After another deletion leaving a positive lower dyadic proportion, ≫B such b exist up to B for every sufficiently large B. This is the [fixed-source coprime index argument](testing-lehmer-only-at-orders-above-any-fixed-power-of-the-prime.md#many-multipliers-of-the-same-high-order): include the finitely many additional prime divisors in the initial fixed cutoff, then bound the reciprocal sum of the other primes dividing p−1 by Brun–Titchmarsh and Markov. In the group of order s take x_b=z^(b⁻¹ mod s) and y_b=x_bᵏ. They are generators. The x_b for distinct b<s are distinct, as are the y_b.

Fix a small constant a₀>0. For b≤a₀n the binary positions in residue classes modulo b give z-words of lengths l differing by at most one. Their supports have log sizes at most l H(α)+O_α(ln(2l)) by the fixed-source archimedean box count. Thus ln|S_n(x_b)|≤nH(α)+O(b ln(2+n/b))≤δ ln p for sufficiently small a₀, uniformly over our finite list. There are at least c n qualifying b with a fixed c>0 on the selected primes.

Put β=αᵏ. For each admitted b the polynomial P_β(Tᵇ) is irreducible and the native binary sums at its roots are injective for every width. To see irreducibility, let γᵇ=β, K=ℚ(β)=ℚ(α), e=[K(γ):K]≤b. The unit η=N_{K(γ)/K}γ satisfies ηᵇ=α^(ke). An integer homomorphism on the free unit lattice taking α to g_α gives b|keg_α. Hence e=b. The b lanes 1,γ,…,γᵇ⁻¹ are independent over K, and each individual β-lane is binary-injective at its expanding conjugate by geometric dominance. The modular y_b is a root of this same polynomial since y_bᵇ=zᵏ.

For each admissible b, each seed and either dyadic word width, choose independent fair n-bit words with signed difference W. For W nonzero all resultants with the corresponding P_β(Tᵇ) are nonzero. The uniform log bound b deg(β) ln n + nH(β) costs O(1+b ln(2Q)/Q) dyadic prime divisors. For each prime and pair (seed,b), maximize the modular collision probability over its reducing roots, taking zero excess over 2⁻ⁿ for an empty selection. Averaging the resultant bound and summing over b≤a₀n shows

    Σ_{p,seed,b} (max_root Pr(collision) − 2⁻ⁿ)₊ ≪ Q ln(2Q),                 (5)

where only indices with gcd(b,k∏g_α)=1 need be included. The constants can depend on the fixed finite list and k.

## Simultaneous selection

Take Z₁=c₁X/Q³ in (3) and Z₂=c₁X/Q² in (4) with c₁>0 sufficiently small. Together the counts of bad triples are O(c₁X). Use (5) also to mark triples whose maximum collision probability exceeds 2⁻ⁿ+C₁Q ln(2Q)/X, now testing the fast polynomials. There are O(X/C₁) of these. Outside O((c₁+1/C₁)X/Q) primes, each prime has fewer than c n/2 bad triples in total, by increasing constants relative to c. Choose c₁ small and C₁ large enough that a positive lower proportion of the previously selected primes survives. At each such prime fix an eligible seed and its reduction z; at least c n/2 indices b yield the slow bound and the collision bound in (1). The latter implies (1) since p is within a factor two of X.

The remaining slow x_b avoid the two thresholds by (3) and (4). The same follows for y_b without repeating the sieve: a trace or equispaced incidence for x_bᵏ at stride j is already one for x_b at stride kj with the same coordinates. An arbitrary-window incidence lies in a window of k times the exponent span for x_b. Hence T(y_b)≥T(x_b)/k², C(y_b)≥C(x_b)/k² and D(y_b)≥D(x_b)/k⁴. This proves (2). For large p the two families are disjoint by (1). The bounds on the separate projective minima are lower bounds; the elementary upper p/2 for the joint minimum comes from T alone.

## Searching simultaneously over all bidegrees

In (2) the projective lower bound extends with the **same implied constant for all positive integers D,E at once**. Use b_{D,E} from the [bounded-bidegree grid theorem](when-projections-of-trace-powers-meet-a-short-grid-on-an-algebraic-curve.md) and put N=(D+1)(E+1). Suppose more than b_{D,E} distinct powers in an arbitrary window of U+1 sites are paired with distinct points of a K-term arithmetic progression, and that all these pairs lie on one nonzero field curve of bidegree at most (D,E). For the families of (1), after the same type of positive-proportion selection, each such observation at either member w satisfies

    K^(N−1) U^N ≫ p/(ln p)².                                                  (6)

The degrees, coefficients, grid, starting point and sites may all be selected at the individual mark. The lower bound on the number of observed points continues to depend on D,E.

Use the union of the polynomial lists of the slow seeds and the powered seeds αᵏ, with the same indices b as before. Their total degree and log measure satisfy the same bounds D_Σ=O(Q²), H_Σ=O(Q). Every root γ involved has no positive power of degree at most two: a quadratic power of γ would give such a power of α after raising it to b. Hence two of its conjugates are multiplicatively independent modulo torsion, by the argument in the bounded-bidegree theorem (equal Weil heights force each proportional conjugate to be a torsion multiple of γ or γ⁻¹). Its characteristic-zero grid bound therefore applies also on the fast side, irrespective of the log measure of αᵏ.

Each observation supplies a nonzero native determinant on N of the actual rows that vanishes at the residue. Sort the rows by their distinct exponents, subtract the smallest exponent, and let t be their actual span. These translations preserve the two vanishing tests, as does subtracting the smallest integer grid index. There are at most binom(t−1,N−2) possible interior exponent sets, since 0 and t are fixed. The normalized integer grid has at most N K^(N−1) ordered patterns by specifying which row attains zero. With K^(N−1)t^N≤Z this gives at most NZ/[(N−2)! t²] templates of span t; when t<N−1 there are none. The determinant degree is at most N²t and the logarithm of its coefficient one-norm at most N² ln(2Z), including the permutation factor N!. Summing over t gives, at bidegree (D,E), at most

    C N³/(N−2)! · (Z/Q)(D_Σ+H_Σ) ln(2Z)

bad triples, with absolute C. The series of N³/(N−2)! over all positive bidegrees converges since at most N ordered bidegrees give a particular N. Thus the union over all bidegrees costs just the right side of (4) with an absolute factor. Apply the simultaneous pruning at Z₂ to the enlarged list; it leaves the asserted number of pairs on a positive lower dyadic proportion. The factorial here comes from the distinct, sorted physical exponents. Testing the powered list directly avoids a factor k^N in the simultaneous statement.
