# Binary growth at sums of several slow multipliers

For a prime p put n=⌈log₂p⌉. Write Sₙ(t) for the set of sums of the first n powers of t with coefficients zero or one, beginning with the constant term. Write κₙ(t) for the probability that two independent fair binary words of length n agree at t. Call x slow at exponent δ if its multiplicative order is at least (log₂p)² and |Sₙ(x)|≤p^δ.

**Two inputs.** For every 0<ε<1 there are δ,c>0 such that, outside O(X^(1−c)) primes X<p≤2X, the following holds for every pair of slow inputs x,y, including x=y. Unless y=−x or y/x is a primitive cube root of unity,

    κₙ(x+y) ≤ p^(−1+ε),     |Sₙ(x+y)| ≥ p^(1−ε).                    (1)

Both exceptions have direct descriptions. At y=−x the support is {0,1}. If y=ωx with ω of exact order three then x+y=−ω²x and |Sₙ(x+y)|≤|Sₙ(x)|⁶. Indeed for a multiplier ξ of order m partition the sites by their indices modulo m. Each restricted sumset at x is contained in Sₙ(x), and the factor ξʲ is constant on each part. Take the sum of the m rotated sets. Inputs may come from different algebraic units and different multiplicative orders.

**Several inputs.** Fix any integer W≥2 and 0<ε<1. There are δ,c>0 giving the same exceptional-prime bound for every integral combination t=∑cᵢxᵢ of slow inputs with ∑|cᵢ|≤W. Put M=∏_{ℓ≤2W, ℓ prime} ℓ. If the collision bound in (1) fails for t, then all subsums obtained by grouping the inputs by equal xᵢᴹ vanish, except possibly one. In that case the surviving subsum equals t and tᴹ=xᵢᴹ for an input in that group. At t=0 all groups vanish. In particular nonzero exceptional outputs have support at most p^(Mδ). One can take δ small enough that Mδ<1−ε.

## A lower degree bound for the sum

Let αᵢ be nontorsion algebraic units of degrees at least d₀, with H(αᵢ)=ln M(αᵢ)≤1, where M(α) is Mahler measure. Write h for absolute logarithmic Weil height, so h(αᵢ)≤1/d₀. We use the following integral power-propagation lemma. If ∑aᵢuᵢ=0 among nonzero algebraic integers, s is the number of terms, V=∑|aᵢ| and m is the product of the primes at most V, then

    [1+(s−1)m]∑h(uᵢ)<ln(1+1/V)

implies that every subsum with the same uᵢᵐ vanishes. Reduction at successive rational primes >V propagates the relation to exponents 1+jm, 0≤j<s, by bounding the norm of any nonzero multiple of the prime. Vandermonde inversion separates the groups. The conclusion also holds on grouping by any multiple of m. [Power propagation, equation (2)](../../solved-conjectures/research/lehmer-mahler-measure/additive-relations-among-conjugate-slow-multipliers-in-a-prime-cycle.md#propagation-by-prime-powers)

Let γ=∑cᵢαᵢ and W bound the total weight. Suppose d₀ is large and 2≤W≤(ln d₀)/16. The elementary primorial estimate gives M≤4^(2W)≤d₀^(1/4). For each algebraic value z put v(z)=∑_{αᵢᴹ=z}cᵢαᵢ, taken as zero outside these classes. For any automorphism σ of the algebraic closure fixing γ, subtract σ's expression for γ from its original expression. The total weight is at most 2W and the sum of the heights at most 2W/d₀. The hypothesis of propagation follows from (1+2WM)2W/d₀<ln(1+1/(2W)). The resulting identities give

    σ(v(z))=v(σz) for all z.

If γ≠0, at least one v(z) is nonzero. The orbit of this z over Q(γ) has at most W terms, since all nonzero classes are represented among the inputs. For an input αᵢ with αᵢᴹ=z this gives [Q(αᵢ):Q]≤MW[Q(γ):Q]. Thus

    deg γ ≥ d₀/(MW).                                                  (2)

Now suppose also that H(γ)≤d₀^(1/4). By (2), h(γ)≤WM d₀^(−3/4)≤W d₀^(−1/2). Apply propagation to ∑cᵢαᵢ−γ=0 with total weight at most W+1. The left side of the height condition is at most (1+WM)(W/d₀+W/√d₀), which is o(1/W). The group containing γ must contain an input. Every other group vanishes. For γ=0, direct propagation to the inputs gives zero in every group. Every sum therefore either has the stated grouping or has H(γ)>d₀^(1/4). In the pair case the grouped possibility for nonzero γ requires α,β and γ=α+β to be in the same class. Both β/α and 1+β/α have modulus one. Hence β/α is a primitive cube root. The zero possibility forces β=−α.

## Transferring the output to the prime field

For the fixed-exponent theorem use the dyadic catalogue at C=1/ln 2. Outside X^(2δ+o(1)) exceptional primes each slow input at width n lifts to a nontorsion unit α of degree <n and H(α)≪δ. All labels in the dyad and all their conjugates fit a single list of size J≤X^(Γ(δ)+o(1)) with Γ(δ)→0 as δ↓0. The degree of every eligible unit is at least d₀(δ) with d₀(δ)→∞, by finiteness of algebraic integers of bounded degree and bounded Mahler measure. Use a single place over p for all inputs, which is possible because the list contains all conjugates. [Lifts and dyadic count](../../solved-conjectures/research/lehmer-mahler-measure/coupling-degree-and-shannon-entropy-in-the-count-of-small-binary-supports.md#counting-the-possible-minimal-polynomials)

For every nonzero algebraic integer γ the native collision probability is at most exp(−nI(H(γ))) if γ is a unit, where I increases to ln 2. The collision probability is bounded by the largest atom. For a nonunit γ it is 2^(−n). A nonzero difference of words vanishing at γ, after removing a power of the variable and adjusting the sign, would be monic with constant ±1. [Largest binary-word fiber](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Take δ small enough for the native proof, for I(d₀^(1/4))>(1−ε/4)ln 2, and for WΓ(δ)<ε/4. Form all sums of at most W signed list elements, allowing repetitions and zeros. There are at most (2J+1)^W candidate values γ, of degrees at most n_max^W with n_max=⌈log₂(2X)⌉. Their houses are at most eW, since H(α)≤1 bounds every conjugate in modulus by e. Fix a signed difference V of two n-bit words. For each γ with V(γ)≠0, the number of dyadic prime divisors of its nonzero norm is at most

    n_max^W [ln(2n_max)+n_max ln(eW)] / ln X.

If those two words collide after reduction at a γ where they differed natively, p divides this norm. Union bound over the list and then average over the random words. The sum over dyadic primes of the probability of even one such additional collision anywhere in the list is at most X^(WΓ(δ)+o(1)). Allow both possible n separately. By Markov, outside O(X^(1−ε/4)) primes this probability is at most X^(−1+ε/2) for large X, using the strict inequality for WΓ(δ). At each retained prime add this error to the native collision probability for the particular candidate under test. For H(γ)>d₀^(1/4) the result is at most p^(−1+ε). Cauchy–Schwarz gives the support bound. Otherwise the native zero-group identities specialize to the claimed modular ones, even when groups merge. For pairs the exceptional ratios reduce to the two listed possibilities for p>3.

## Width allowed by the rank catalogue

There is also a version with W growing. On the dyad put N=⌈log₂X⌉. Take a bound B on the maximal number of dissociated sites among the first n, with h₀=B/N→0, and include marks of order >K₀B at the cutoff of the rank catalogue. The catalogue has H(α)≪h₀, degree between d₀=exp(c h₀^(−1/3)ln(1/h₀)) and D≪B/√ln(1/h₀), and ln J≪1+Nh₀²/√ln(1/h₀)+ln(2N). Outside o(X/ln X) primes it contains lifts of every such mark. Take W=⌊(ln d₀)/16⌋ when the catalogue is nonempty. Then W=O(ln N) and W ln(2J+1)=o(ln X). Indeed the leading product divided by N is O(h₀^(5/3)√ln(1/h₀)). Also n_max^W=X^o(1). Thus the transfer costs X^o(1) in the averaged incidence bound. For any fixed ε>0 this gives κₙ(t)≤p^(−1+ε) throughout the large-H alternative on density-one primes. By taking successive fixed ε↓0 slowly one gets p^(−1+o(1)) there. In the other alternative the same grouping assertion holds with this W. [Rank catalogue and degree floor](how-many-slow-generators-can-share-an-order-or-a-multiplicative-pattern.md#tracking-how-many-independent-units-are-allowed)

## A consequence at the primes forced by small Salem numbers

Suppose Salem numbers approach one. For arbitrary fixed W and ε choose the δ above. For any fixed 0<η<1, at ≫X/(ln X)² primes per large dyad the bounded-factor theorem supplies a set A of at least c ln p slow elements of one even order q>p^(1−η). Here p−1 is twice a squarefree product of primes greater than p^(1/K) for a constant K, and all those factors are odd. Discarding the power-saving exceptional set above preserves this lower bound. For large p the only M-th roots of unity in the field are ±1. Also q is twice an odd number, so the negative of an element of order q has order q/2. Thus distinct members of A lie in distinct M-th power classes. [Bounded-factor theorem, Salem case](testing-binary-growth-when-the-shifted-prime-has-boundedly-many-factors.md#for-salem-numbers-the-small-factor-is-exactly-two)

It follows that every positive multiset sum of between two and W elements of A, with repetitions allowed, satisfies (1). Indeed its group contributions are positive multiplicities times distinct nonzero marks, so none vanish. A single occupied class with multiplicity k≥2 cannot give ± that mark at large p. Also all multiset sums of at most ⌊W/2⌋ members, including the empty sum, are distinct as multisets. Apply the zero-group assertion to their difference and cancel like terms. These properties still allow a set of size c ln p for fixed W. Controlling how many slow marks can occupy q at one fixed positive support exponent remains necessary for the uniform gap.
