# How many powers of one slow multiplier inherit its binary rank?

Let p be prime, x in the multiplicative group of its field, q the order of x, and 1≤n≤q. Write b_n(y) for the maximum number of sites among 1,y,…,y^{n−1} on which binary subset sums are distinct in the additive field. If T is a positive integer with 2T²<q, then at least

    (1−π²/12−o(1))T²                                                       (1)

different powers y=x^k satisfy b_n(y)≤2T b_n(x) and ord(y)≥q/T. The o(1) tends to zero as T→∞ uniformly in q. The estimate requires no prime distribution hypothesis about q. For example, small prime divisors of q can prevent taking inverses of many prospective denominators modulo q. The count below includes all the solutions furnished by those denominators.

Previous results compare a mark to its positive integral powers and, for reductions of a fixed algebraic source, produce large families of slow power preimages at selected primes. Here the starting multiplier is any single given field element. The certificate uses only covers of the original positions by multiplicative translates of the original n-site list. [Integer-stride comparison, (3)](../../solved-conjectures/research/lehmer-mahler-measure/the-total-width-of-signed-tests-covering-many-slow-power-preimages.md#what-the-elementary-returns-determine-at-an-arbitrary-mark)

## The cost of covering a powered word

For k modulo q form the lattice Λ_k of integer pairs (v,u) with kv≡u mod q, of determinant q. Let h be the minimum of max(|v|,|u|) on its nonzero vectors. Define C_n(k) to be the fewest intervals of n consecutive residues in ℤ/q whose union contains all kj, 0≤j<n. The fractional version assigns intervals nonnegative weights whose sum at every required site is at least one, minimizing total weight. The two costs are comparable with absolute constants:

    c min(n,h,q/n) ≤ C_n^frac(k) ≤ C_n(k) ≤ 2 min(n,h,q/n).             (2)

The one-site cover costs at most n, and tiling the entire group costs at most ⌈q/n⌉. For h<q a shortest vector has v≠0, so change its sign to take v>0. Split the j's into residue classes modulo v. Each class of m sites lies in an integral exponent interval of length |u|(m−1)+1 before reducing mod q. It costs at most 1+|u|(m−1)/n intervals. Summation gives at most v+|u|≤2h. When h=q the one-site bound suffices.

Conversely a single target interval of n residues hits only O(1+n/h+n²/q) of the n indices j, including repeated values of kj if present. Lift its hits to points (j,z) in an axis-parallel n-square with z≡kj mod q. If w is a shortest lattice vector, the determinants det(w,(j,z)) on these points are multiples of q within a range of length at most 2hn. Thus there are at most 1+2hn/q containing lines parallel to w. On any such line consecutive points are separated by at least h in the maximum norm, giving at most 1+n/h points. Finally h≤2√q by pigeonholing integer pairs in a square, so the product is O(1+n/h+n²/q). Summing the weighted site counts proves the fractional lower bound.

Every intersection of a dissociated mask of the powered word with one covering interval projects injectively to a dissociated subset of a translate of the original word. Multiplication by its starting field element preserves binary equalities. Consequently b_n(x^k)≤C_n^frac(k)b_n(x), also when the powered list has repetitions. In particular a relation kv≡u mod q with 1≤u,v≤T gives the asserted rank bound; gcd(k,q) divides u, proving the order bound.

## Counting distinct slopes, with noninvertible denominators

Let C_q(T) count k modulo q for which at least one such positive pair exists. If two positive pairs belong to the same k their determinant is divisible by q and has absolute value less than T². They are collinear. The intersection of their rational line with Λ_k is a rank-one lattice, so the positive pairs for that k are precisely the multiples, within the T-square, of one least positive lattice vector. Its two coordinates can have a common integer factor. For integers 1≤t≤T put

    A_q(t) = Σ_{v=1}^t gcd(v,q) ⌊t/gcd(v,q)⌋.
    C_q(T) = Σ_{j=1}^T μ(j) A_q(⌊T/j⌋).                                 (3)

Indeed A_q(t) counts triples (u,v,k), since kv≡u has gcd(v,q) solutions exactly when that divisor divides u. The collinearity gives A_q(t)=Σ_{j≤t}C_q(⌊t/j⌋), and ordinary Möbius inversion gives (3).

We have A_q(t)≤t². Since gcd(v,q) divides v, the largest multiple of gcd(v,q) at most t is at least the largest multiple of v at most t. Hence

    A_q(T) ≥ Σ_{v≤T}v⌊T/v⌋
           = (1/2)Σ_{j≤T}(⌊T/j⌋²+⌊T/j⌋)
           = (π²/12)T²+O(T ln(2T)).

All repetitions above the first presentation cost at most Σ_{j≥2}A_q(⌊T/j⌋)≤(π²/6−1)T². Subtraction proves (1). The proof also gives C_q(T)≤T². Allowing either sign of u contributes at most another T², and u=0 with 1≤v≤T gives at most Σ_{d|q,d≤T}φ(d)≤T(T+1)/2 additional k. Thus the number of all k with h≤T is between constant multiples of T² when T→∞ and 2T²<q. If T=o(min(n,q/n)), (2) gives the same order for powers certifiable with covering cost ≤T. This upper bound applies to this covering method; other mechanisms may give small rank at additional inputs.

At the original width n=⌈log₂p⌉, if b=b_n(x)=o(n), take T→∞ with Tb=o(n). Whenever q≥p^δ for a fixed positive δ, all the marks in (1) have order ≥p^{δ−o(1)} and small rank at that same prime and width. If q>√p and T=o(√n), every one passes the threshold √(p/n). As an inverse counting test, a bound K on the number of original multipliers with rank ≤B and order ≥q/T forces K≥(1−π²/12−o(1))T² at any starting input with 2Tb≤B. The available exponential exceptional-set estimates do not contradict this lower count for a hypothetical sublinear-rank input.

## Keeping the precise multiplicative order

Let U_q(T) count the k in (3) that are invertible modulo q. These powers have exactly the original order. Uniformly for 2T²<q and T sufficiently large,

    U_q(T) ≥ c T²/[ln T (ln ln T)²].                                      (4)

For each sufficiently large prescribed T there are primitive multipliers at arbitrarily large primes with

    U_{p−1}(T) ≤ C T² ln ln T / ln T.                                     (5)

Thus the worst-case exponent of ln T in this exact-order presentation count is one. The example for (5) imposes no condition on the starting binary rank.

A shorter argument preserves the exponent of T. If at least half the primes in [T/2,T] do not divide q, each ratio u/v of two distinct such primes gives a different unit k, yielding ≫T²/(ln T)² of them. Otherwise use each prime ℓ in that interval dividing q. The powers with k=1+i(q/ℓ), 1≤i<ℓ, satisfy ℓk≡ℓ. At most one i makes k a nonunit, and ℓ is the additive order of k−1 modulo q. This case supplies ≫T²/ln T.

For (4), take Y=(ln T)^4. There are ≫T/ln Y squarefree positive integers m≤T with every prime factor greater than Y, by the elementary sieve below; squares of primes above Y eliminate at most O(T/Y). Write m=g a with g=gcd(m,q), so g divides q and is squarefree and Y-rough, and a is coprime to q. For each such g let A_g consist of all a≤T/g coprime to q having no prime factor ≤Y. Then Σ_g |A_g|≫T/ln Y. Cauchy–Schwarz and Σ_{g≤T}1/g≤1+ln T give Σ_g g|A_g|² ≫ T²/[ln T (ln Y)²].

Pairs a,b in A_g with a common prime factor cost at most Σ_{g≤T}g Σ_{ℓ>Y}(T/(gℓ))²≪T² ln T/Y, with ℓ running over primes. For each remaining reduced pair and each h modulo g coprime to g, solve bk≡a+(q/g)h mod q. This gives (gb)k≡ga, with both positive coordinates at most T. Outside the primes dividing g, k is a unit. At ℓ|g the requirements that h and k be units exclude at most two residue classes. Since g is squarefree the number of retained k is at least g∏_{ℓ|g}(1−2/ℓ)≥g/2 for large T, uniformly since ℓ>Y and g≤T. The argument includes g=1. Collinearity determines the reduced fraction a/b uniquely, and g is the exact additive order of bk−a modulo q. This proves (4).

For (5), put Z=T^{1/(200 ln ln T)}. By the Chinese remainder theorem and Dirichlet's theorem there are arbitrarily large primes p such that p−1 is divisible exactly once by every prime ℓ≤Z and by no further prime up to T. Use p≡1+ℓ mod ℓ² for ℓ≤Z and p≡2 mod ℓ for Z<ℓ≤T. Let x be primitive and q=p−1>2T². For any positive pair with vk≡u and k a unit modulo q, g=gcd(v,q) is squarefree with all primes at most Z. Both u/g and v/g are integers coprime to every prime ≤Z outside g. Each pair gives at most g different k. For g≤√T the number of possibilities for either cofactor is at most C(T/g)(g/φ(g))/ln Z by the sieve below. Their total triple count is at most

    (C T²/(ln Z)²) Σ_{g|∏_{ℓ≤Z}ℓ} (g/φ(g))²/g ≪ T²/ln Z,

using the Euler product with factors 1+(1−1/ℓ)^{-2}/ℓ. The contribution of larger g is at most T² times their reciprocal sum. Rankin's bound gives Σ_{g>√T, g|∏_{ℓ≤Z}ℓ}1/g ≤ T^{−1/(2 ln Z)}∏_{ℓ≤Z}(1+ℓ^{−1+1/ln Z}) ≪ (ln T)^{-100} ln Z. Here Σ_{ℓ≤Z}1/ℓ=ln ln Z+O(1) and Σ_{ℓ≤Z}ln ℓ/ℓ=O(ln Z) control the product. This proves (5). Negating k (equivalently inverting the multiplier) changes the upper count by at most a factor two if both signs of u are allowed. The zero slope cannot represent a unit k when T<q.

For completeness the sieve estimates are uniform consequences of Bonferroni's inequalities. For z≤Z, any subset of the primes ≤z, and √T≤t≤T, the count of integers up to t avoiding that subset equals t times the product of (1−1/ℓ) over the subset, up to o(t/ln T). Truncate inclusion–exclusion at each parity around 20 ln ln T. With truncation index J the total floor errors are at most 2(J+1)Z^{J+1}≤T^{1/4}. Applying Bonferroni also to independent events of probabilities 1/ℓ bounds the normalized truncation error by (Σ_{ℓ≤z}1/ℓ)^J/J! ≤ (ln T)^{-10}. Both errors are o(t/ln T) on the stated range. Mertens' product estimate gives the claim for (4) at z=Y,t=T and the bound for (5) at z=Z,t=T/g after omitting primes dividing g. [Mertens' estimates and Dirichlet's theorem, Apostol, Introduction to Analytic Number Theory](https://doi.org/10.1007/978-1-4757-5579-4).

## The number of actual subset sums at the same order

Write S_n(y) for the actual set of endpoints and h_x=ln|S_n(x)|/n. For every unit exponent k modulo q one has

    ln |S_n(x^k)| ≤ C_n(k) ln |S_n(x)|.

Indeed the n powered sites are distinct because q≥n. Assign each one to one of the covering intervals from (2). The binary sums from each part form a subset of a dilate of S_n(x) by setting unneeded bits to zero. The number of sums of all parts is at most the product of their sizes. In particular all the unit exponents counted in (4) satisfy ln|S_n(x^k)|/n≤2T h_x. This transfers the actual support exponent without the logarithmic loss from passing through a bound on rank. The same integral-cover proof works for Shannon entropy or for minus the log fair collision probability, by independence of disjoint sets of input sites and monotonicity under convolution.

Fix δ>0 and n=⌈log₂p⌉. Suppose that outside a density-zero set of primes, for each order q≥√(p/log₂p) at most M multipliers of that exact order have ln|S_n(y)|≤δn, for a fixed finite M. Choose fixed T large enough that (4) exceeds M. At sufficiently large primes 2T²<q. The preceding argument forces ln|S_n(x)|>δn/(2T) for every eligible x at those primes. This suffices for Lehmer by the [finite-prime support equivalence](counting-power-cayley-eigenvalues-at-a-fixed-cutoff.md). Conversely that equivalence supplies M=0 at a suitable δ under Lehmer. The pointwise result (4) also applies before taking a prime-density limit.
