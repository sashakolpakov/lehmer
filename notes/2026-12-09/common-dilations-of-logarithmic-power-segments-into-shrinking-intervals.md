# Common dilations of logarithmic power segments into shrinking intervals

Write Q=ln X on X<p≤2X. Fix C,s>0, 0<ε,η,κ<1 and an integer L≥1. Let m=m(p)→∞ with m≤Q/(100 ln(2Q)), set T=⌈C ln p⌉ and ρ=p^(−s/m). Retain x if its first m powers have at most exp(m/2) distinct binary subset sums. For h∈𝔽_p, ‖h/p‖ denotes distance to the nearest integer after dividing an integer representative by p.

If Lehmer fails, a positive lower proportion of primes in each sufficiently large dyadic interval have the following property. One exact order q>max(√p,p^(1−η)) has a set Y of at least c m retained generators. For every choice of at most L members y_j of Y and arbitrary nonzero scalars a_j there are at least p^(1−ε) nonzero dilations h satisfying

    ‖h a_j y_j^i/p‖ ≤ ρ             for every j and every 0≤i<T.          (1)

Choose any segment h=h₀g^v with h₀≠0 and v in an interval of N consecutive integers, where p^κ<N≤ord_p(g). At least N p^(−ε) positions in that segment satisfy (1). The rows, scalars and segment may all depend on the prime and Y. The constant c and prime proportion can depend on the fixed parameters. The primes can additionally be required to split completely in any prescribed finite Galois extension. At the largest m the interval has relative width at most a negative power of ln p. At m=⌊√ln p⌋ its relative width is exp(−(s+o(1))√ln p).

## A compactly supported test for the entire segment

The circle tent f(t)=max(1−‖t‖/ρ,0) for 0<ρ<1/2 is the autocorrelation of an interval indicator divided by the interval length. Its Fourier coefficients w_k are nonnegative, sum to one, and satisfy w₀=ρ and w_k≤1/(π²ρ k²) for k≠0. Thus an integer Z with law (w_k) satisfies Pr(|Z|>A)≤2/(π²ρ A) for integers A≥1.

Use independent Z_{j,i} and put V=∑ Z_{j,i} a_j y_j^i modulo p. Its Fourier transform is the product of the tents at those sites. The squared modulus G of that product is at most one and vanishes outside (1). Its Fourier coefficients are nonnegative and sum to one, since they give the law of V−V′. Take A=⌈4LT/ρ⌉. All digits lie in [−A,A] with probability at least 1/2 by the tail estimate. If those bounded digits give at most W distinct endpoints, Cauchy–Schwarz on their restricted probability mass shows that

    uniform mean of G = Pr(V=V′) ≥ 1/(4W).                                (2)

For any frequency law whose nontrivial additive character means have modulus at most u, the mean of G is at least 1/(4W)−u by its nonnegative Fourier expansion. This lower bounds the probability of (1).

## Counting with bounded digits on the original powers

Choose δ with 0<δ<min(ε,1,γ(κ))/4, where γ(κ)>0 is an exponent of additive cancellation for the specified multiplicative segments. The uniform law on each such segment has nontrivial character means O(p^(−γ(κ))), uniformly in its initial point. [Bourgain, *Sum-Product Theorems and Applications*, §6, Theorem 1](https://beckassets.blob.core.windows.net/product/readingsample/147474/9780387370293_excerpt_001.pdf#page=18)

Under failure the high-order reduction theorem supplies a fixed finite list of nontorsion units α with H_α=ln M(α)<H_* for arbitrarily small prescribed H_*>0. On a positive lower dyadic proportion of primes one of them reduces to z of the required order q. Take y_b=z^(b⁻¹ mod q) for 1≤b≤a m coprime to q. For every sufficiently small fixed a>0, after decreasing the positive proportion there are at least c m such b, and all y_b are retained. The proof first excludes finitely many small prime divisors of p−1 from b and then controls the sum of reciprocals of the remaining prime divisors on the dyad. [Construction, retention and coprimality count](how-many-generators-of-one-order-can-violate-the-punctured-spectral-bound.md#many-generators-at-one-exact-order)

At a fixed source of degree d, the first J consecutive powers with integer coefficients in [−A,A] give at most K_α(2AJ+1)^d exp(H_α J) values. In each embedding the modulus of the sum is at most AJ max(1,|σ(α)|)^(J−1). Thicken the box by a fixed fundamental cell of ℤ[α] and compare volumes, counting both real dimensions at each complex place. At y_b split the T sites by their index modulo b, since y_b^b=z. The subsequence lengths sum to T. Reduction, row scaling and addition cannot increase the product of the individual support bounds. Hence, with d the maximum source degree and K≥1 a finite-list constant,

    ln W ≤ L H_* T + L a m [ln K + d ln(2AT+1)].                         (3)

For large primes ln(2AT+1)≤s(ln p)/m+2 ln T+O_L(1). First choose H_* with LC H_*<δ/4. With the list and its degrees now fixed, take a small enough for retention and to bound the second term of (3) by δQ/2, using m ln T≤(1/100+o(1))Q. This gives W≤p^δ uniformly in all choices of rows and scalars. From (2) the count of uniform frequencies is at least p^(1−δ)/4 before removing zero. On each specified segment the fraction is at least p^(−δ)/4−O(p^(−γ(κ))). Both imply the stated counts.

## Linear prefix lengths and simultaneous starting times

The conclusions under failure extend to every m→∞ with m≤C′Q for any fixed C′>0, using ρ=min(1/100,p^(−s/m)). For m=⌈log₂ p⌉ the family has size at least c ln p and each member passes the binary support test at that full width. Take A=⌈K₀/ρ⌉, with K₀ sufficiently large depending on L,C,δ. The one-digit tail probability is at most 2/(π²K₀), so by independence the bounded-digit mass is at least p^(−δ/8) for large primes. The lower bound (2) becomes p^(−δ/4)/W. Take a small enough that b≤T. Since each lane has at most ⌈T/b⌉ sites, the logarithm of the support size per row is at most

    H_* T + b ln K + db ln(2A⌈T/b⌉+1).

Since b≤a m≤a C′Q and b ln(1/ρ)≤a s ln p+b ln 100, the last two terms are O(aQ ln(2/a)) for the fixed parameters and finite source list. This uses the monotonicity of b ln(eT/b) on 0<b≤T. Decrease a after fixing the sources so the product of the row support bounds is at most p^δ. The mean is at least p^(−5δ/4), sufficient for both counts. The sieve and retention use only b≤a m and m=O(Q).

There is also a conclusion in which the common parameter is time. For any distinct y₁,…,y_l in Y, l≤L, arbitrary nonzero a_j, and any interval of N>p^κ successive times, at least N p^(−ε) times t satisfy

    ‖a_j y_j^(t+i)/p‖ ≤ ρ                 for all j and 0≤i<T.            (5)

Use the same squared tent product on l independent field coordinates, one per row. The constant Fourier coefficient is the product of the individual row collision probabilities. Applying Cauchy–Schwarz in each row bounds this product below by p^(−5δ/4), since the product of the row support bounds is at most p^δ and the product of the bounded-digit masses is at least p^(−δ/8). All Fourier coefficients are nonnegative and sum to one. Evaluate at the vector (y₁^t,…,y_l^t), absorbing a_j into its row. For distinct parameters b,c the order of y_b/y_c is q/gcd(q,b−c)≥q/|b−c|. All the bases and pairwise ratios have order above p^(1/3) eventually. Bourgain's estimate therefore bounds every nonconstant Fourier mode on the time interval by O_{L,κ}(p^(−γ′)) for some γ′>0. Use it just on the nonzero coefficients and absorb the starting time into them. Choose δ smaller than γ′/4 as well in the original construction. The resulting mean is at least p^(−5δ/4)−O_{L,κ}(p^(−γ′)), proving (5). [Bourgain, Theorem 3.2, conditions (17) and (18)](https://www.numdam.org/item/10.1016/j.crma.2004.06.013.pdf#page=5)

## A sufficient finite-group upper bound

On a density-one prime set, it suffices to show that the largest size of a subset Y of retained generators of any tested order, for which every L distinct members have at least p^(1−ε) common nonzero dilations satisfying (1) with all a_j=1, is o(m). Here one may choose fixed C,s,ε,L,η with ε,η∈(0,1). The construction proves sufficiency for every fixed parameter choice. Conversely, for the original m≤Q/(100 ln(2Q)), under Lehmer this estimate holds for sufficiently large C. For every retained label of log measure H, the uniform character bound on a common density-one prime set gives ∑_{i<t}π²‖h x^i/p‖²>t/64 at t=⌈9Q/(4H)⌉ for every h≠0. A Mahler gap puts t≤C ln p, and (1) would contradict the estimate in one row since ρ→0. [Uniform character estimate for growing prefixes](../../solved-conjectures/research/lehmer-mahler-measure/when-a-fixed-algebraic-unit-forces-logarithmically-many-punctured-eigenvalues.md#one-common-prime-set-for-growing-prefixes)

For any dilation satisfying (1), let v_{j,i} be the centered integer representative of h a_j y_j^i. Every modular relation ∑u_{j,i}a_j y_j^i=0 with integer coefficients and ∑|u_{j,i}|<p^(s/m) lifts to the exact equality ∑u_{j,i}v_{j,i}=0 over the integers. The sum is divisible by p and has absolute value less than p. The upper bound excluding such sets Y remains open.

## A rank bound at every prime and its consequence for the Cayley graph

For any list of nonzero sites v_j modulo p, take a nonempty set B of dilations for which all centered representatives of h v_j lie in [−ρp,ρp]. Write r for the real rank of the matrix of those representatives, with rows indexed by B. For each integer 1≤k≤r,

    |B| ≤ p [2(k+1)ρ]^k.                                                 (4)

Choose k independent columns. Their projection modulo p lies on a line, whose inverse image Λ in ℤ^k has determinant p^(k−1). Distinct h give distinct projected points since the sites are nonzero. Choose k independent projected rows and let Λ′ be the lattice they generate. Its half-open fundamental parallelepiped lies in [−kρp,kρp]^k. Within each coset of Λ′ in Λ, its translates by the projected points are disjoint and fit into a box of side 2(k+1)ρp. The index is det(Λ′)/det(Λ). This proves (4) by volume comparison. At m=⌊√ln p⌋ the condition |B|≥p^(1−ε) gives r≤(ε/s+o(1))m for the entire combined list. Apply (4) with k just above (ε/s)m, using k ln(2(k+1))=o(ln p).

For one multiplier this gives one rational recurrence on every observed word. For fixed ζ>0 put k=⌈(ε/s+ζ)m⌉ at m=⌊√ln p⌋. Use the k+1 columns 1,x,…,x^k and the distinct starting points in the union of x^e B for 0≤e<T−k. They stay within the interval on every column and there are at least |B| of them. Their real rank is less than k+1 by (4). A primitive integer vector in the kernel gives a nonzero polynomial P of degree at most k with P(x)=0 modulo p. Its coefficients give the same exact recurrence on the centered sequence for every h∈B and every starting time from 0 through T−k−1.

In the undirected additive Cayley multigraph on 𝔽_p generated by ±a_j y_j^i, the normalized adjacency eigenvalue of h is the average of cos(2πh a_j y_j^i/p) over the sites. Thus at least p^(1−ε) nonconstant eigenvalues counted with multiplicity lie in [1−2π²ρ²,1] under the packet conclusion. Even one dilation satisfying (1) puts every step within ρp of zero in the dilated coordinates. The vertex mapped to (p−1)/2 requires at least (1−1/p)/(2ρ) steps. For m=⌊√ln p⌋ the diameter is at least (1−1/p)exp((s+o(1))√ln p)/2 for every tested tuple. [Single-generator diameter threshold](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md)
