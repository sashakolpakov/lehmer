# The Cayley diameter of a set of slow generators

Suppose Lehmer fails. Fix 0<δ,η<1. A positive lower proportion of the primes in every sufficiently large dyadic interval admit a set A of at least c ln p elements of one order q>p^(1−η), each having at most p^δ binary subset sums on its first n=⌈log₂p⌉ powers. For the undirected additive Cayley graph on Fₚ with steps ±A its diameter D satisfies

    ln D ≤ exp(C √[ln n · ln ln n]).                                    (1)

The relaxation time of its simple random walk has the same upper bound on its logarithm after increasing C. On these very sets all binary subset sums of A itself are distinct. Every signed sum of 2≤m=o(ln p) distinct members of A has fair binary collision probability p^(−1+o(1)) on its own powers. The graph has degree of order ln p. In particular the diameter is smaller than exp((ln p)^s) for every fixed s>0 at all sufficiently large p. A uniform spectral gap for this graph is a stronger question.

## A fixed list of denominators on almost all primes

Use the [construction of the dissociated set A](how-independent-a-linear-packet-of-slow-generators-can-be.md). There is a fixed finite list of primitive nontorsion units α, a constant a>0 and a positive lower dyadic proportion of primes with the following property. Write N=⌈log₂X⌉ for X<p≤2X. At a place over p a listed seed reduces to z∈Fₚ of order q>p^(1−η). The set A contains y_b=z^(1/b mod q) for every b∈[aN,2aN] which divides lcm(1,…,⌊N/ln N⌋) and is coprime to p−1. These generators are slow. We retain the entire A; only the paths used for (1) require a special subset.

Put L=ln N, r=⌊√(L/ln L)⌋, Y=(aN)^(1/r), and U=2^(r+1)Y. For large N we have r≥2 and U<N/ln N. Choose every (r−1)-element subset of the primes in [Y/2,Y], and form its product P. For each P choose one prime ℓ_P in (aN/P,2aN/P]. There is always such a prime for large N by the prime number theorem on dyadic intervals. Its lower endpoint is at least Y. The chosen integer b=Pℓ_P lies in [aN,2aN], is squarefree, and has its prime factors in [Y/2,U]. Stripping off the unique prime factor greater than Y recovers P. The set of constructed denominators has size

    m = binom(π(Y)−π(Y/2)+O(1), r−1) ≥ N exp(−C√(L ln L)).              (2)

Indeed the number of primes available is at least cY/ln Y. Use binom(s,k)≥(s/k)^k and r ln Y=ln(aN). The loss in the logarithm is bounded by O(ln Y+r ln(r ln Y))=O(√(L ln L)).

Except on o(X/ln X) primes in the dyad, none of the primes in [Y/2,U] divides p−1. Brun–Titchmarsh bounds the proportion lost by a constant times the sum of 1/(ℓ−1) over those primes, since U=X^o(1). Splitting the range into O(r) dyadic intervals and applying π(2v)≪v/ln v bounds this by O(r/ln Y)=O(1/ln L). Thus all m denominators work simultaneously on the retained primes, including a positive lower proportion of the successful seed primes. The m denominators are fixed across the dyad.

## Reducing a digit box with m independent coordinates

Let B be the product of the primes in [Y/2,U]. It has ln B≪U, with U≤exp(C√(L ln L)). Every selected b divides B. For each listed K=Q(α), fix θ with θᴮ=α. Primitivity modulo torsion in the unit group gives [K(θ):K]=B by taking norms and applying an integral linear functional taking the class of α to 1. The m elements θ^(B/b) are linearly independent over K, since they are distinct members of its power basis. On retained primes gcd(B,q)=1, so a reduction through θ↦z^(1/B mod q) realizes the whole selected set of y_b. The argument applies in the order O_K[θ] by the monic relative minimal polynomial.

Choose H=⌈(2X)^(2/m)⌉ and take m independent uniform digits in {0,…,H−1}. Their linear combination of θ^(B/b) has native collision probability H^(−m)≤(2X)^(−2). Let V be the difference between two independent combinations. If V≠0 its nonzero absolute norm has logarithm at most

    [K:Q] B ln(C₀mH),

where C₀ is fixed over the seed list, since every conjugate of θ^(B/b) has modulus |σα|^(1/b)≪1. Sum the number of dyadic prime divisors over the finite list, then average over the two independent digit vectors. The sum over all dyadic primes of the probability of a collision added by reduction anywhere on the list is at most C₁B ln(C₀mH)/ln X. This averages the incidences without multiplying the bound by the size H^m of the digit box.

Put R=exp(C₂√(L ln L)) with C₂ sufficiently large. Equations (2) and ln B≪U give ln H≤R and a summed incidence bound ≤exp(R/2) for large X. Markov's inequality at threshold exp(R)/X discards at most X exp(−R/2)=o(X/ln X) primes. At every retained prime and successful seed the modular collision probability of the box is at most exp(R)/X+(2X)^(−2). Its support S⊂Fₚ therefore has size at least c p exp(−R) by Cauchy–Schwarz. The support contains 0, and each of its elements is reached using at most m(H−1) positive generator steps.

By the iterated Cauchy–Davenport theorem, kS=Fₚ at k=⌈(p−1)/(|S|−1)⌉≪exp(R). Thus the diameter is at most k m(H−1)≤exp(O(R)), proving (1). For each nontrivial additive character choose a vertex where its distance from one is at least one. A path of length at most D to this vertex has some generator with character distance at least 1/D. Averaging the squared distances over A gives a normalized Laplacian eigenvalue at least 1/(2|A|D²). This gives the bound on the inverse Laplacian gap.

## An equivalent finite-group test

Here is a formulation at a fixed positive exponent. Fix 0<η,ε<1. For each prime use only sets A⊂Fₚ× of size between √ln p and ln p whose elements generate the same multiplicative subgroup of order >p^(1−η). Require all binary subset sums of A to be distinct and its Cayley graph with steps ±A to have diameter at most exp(exp(10√(ln n · ln ln n))). One may additionally require that every signed sum of between two and |A| distinct members has collision entropy ≥(1−ε)ln p on its own powers.

Lehmer is equivalent to the assertion that for some δ>0, at a density-one set of primes every such A has a member y with |Sₙ(y)|>p^δ. Under Lehmer the known finite-field equivalence gives the individual lower bound on these high orders. Conversely, under failure use the construction above for arbitrarily small δ, shrinking a in advance for the all-weight condition. Its A has size between c ln p and aN+2≤ln p. In (2), ln Y=(1+o(1))√(L ln L) and r ln(r ln Y)=(1+o(1))√(L ln L). Also ln U=(1+o(1))√(L ln L). Thus the fixed constant 10 absorbs the losses in (1) for all sufficiently large p with any fixed seed list and a. These primes have positive lower dyadic proportion. The requisite lower bound for an individual y in every such A is open. [Finite-field equivalence, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3) · [Signed sums at all weights](how-independent-a-linear-packet-of-slow-generators-can-be.md)

## An explicit coefficient from disjoint prime intervals

For the same sets A, the bound in (1) can be sharpened to

    ln ln D ≤ (1/√2 + o(1)) √(ln n · ln ln n).                         (3)

Put T=ln(aN), J=√(T ln T), r=⌊√(2T/ln T)⌋ and v=T/r. For 1≤i≤r−1, let cᵢ=v+i−r/2. Choose one prime ℓᵢ from each disjoint interval [exp(cᵢ−1/2),exp(cᵢ+1/2)), and put P=∏ℓᵢ. The centers sum to (r−1)v, so ln(aN/P)=v+O(r). Use every prime t in (aN/P,2aN/P] different from the ℓᵢ to form b=Pt. The prime number theorem gives ≫aN/(Pv) choices even after removing the r−1 primes, since exp(v−O(r))/v grows faster than r. In each initial interval the sum of the reciprocals of its primes is ≫1/v, uniformly in i. A given b has at most r representations: after its last prime is specified, the others are assigned uniquely to their disjoint intervals. Summing over P gives a fixed list of m distinct squarefree denominators in [aN,2aN] with

    m ≥ N/[r(Cv)ʳ],      ln(N/m) ≤ r ln v + O(r) = (1/√2 + o(1))J,

where C may depend on the fixed a. All prime factors lie in [exp(v−Cr),exp(v+Cr)] for an absolute C. Let B be the product of the primes in this band. Each b divides B and also divides lcm(1,…,⌊N/ln N⌋). Brun–Titchmarsh and the prime number theorem bound the proportion of dyadic primes p with gcd(p−1,B)>1 by O(r/v)=O(1/ln T), summing the reciprocals of the primes over O(r) dyadic intervals. The remaining successful primes therefore still have positive lower dyadic proportion and every listed direction belongs to A.

The prime number theorem gives ln B≪exp(v+Cr), with v+Cr=(1/√2+o(1))J. In the digit-box argument above use H=⌈(2X)^(2/m)⌉ and R=C₁(ln B+N/m+ln N), with a sufficiently large fixed C₁. The summed collision incidence is ≤exp(R/2), ln H≤R, and the same Markov and Cauchy–Davenport bounds give ln D=O(R). Both ln B and N/m are at most exp((1/√2+o(1))J). Since T=ln n+O(1), this proves (3). Any fixed coefficient greater than 1/√2 thus suffices in the finite-group test above.

The coefficient in (3) also minimizes the two size terms in this digit-box estimate. Let m be the number of selected distinct divisors b≤2aN of any common integer B. Put T=ln N and J=√(T ln T). Then

    ln max{ln B,N/m} ≥ (1/√2−o(1)) J.                                    (4)

It suffices to treat ln B≤exp(J/√2). Replace the j-th smallest prime factor of B in each b by the j-th rational prime, keeping exponents. The images are distinct and no larger than the corresponding b. Chebyshev's estimate for the sum of prime logarithms shows that the largest replacement prime is at most C(1+ln B). Thus m is at most the number of y-smooth integers through 2aN for y=C′exp(J/√2). For s=1−√(ln T/(2T)), Rankin's bound for that count is (2aN)^s times the product of (1−ℓ^(−s))⁻¹ over primes ℓ≤y. The logarithm of the product is o(J). Indeed terms of prime-power order at least two cost O(1) since s→1. Partial summation with π(v)≪v/ln v bounds the first powers by O(ln ln y + y^(1−s)). To see this bound split the logarithmic integral at ln v=1/(1−s), then substitute w=(1−s)ln v on the upper part. Here y^(1−s)=O(√T), whereas J/√T→∞. Taking logarithms gives ln m≤ln N−J/√2+o(J), as claimed.

This comparison concerns the common field degree B in the norm bound and the minimum digit budget ln H of order N/m used to fill the field. It leaves open shorter paths in the graph itself.
