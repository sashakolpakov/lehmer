# How many independent primitive returns one fair binary word can actually flip

Let B be a fair binary word on m labeled sites with values a_i in an abelian group. Write X(B)=Σ_i B_i a_i, Y=|supp X|, H=H_Sh(X), and E=−ln Pr(X(B)=X(B′)) for an independent copy B′. A primitive return at B is a nonempty set I such that Σ_{i∈I}(2B_i−1)a_i=0 with no proper nonempty vanishing subsum of those signed terms. Flipping exactly I preserves X(B). Write d_k(B) for the rank over F₂ of the incidence vectors of all such returns of size at most k. All ranks below measure individual moves available at the same word. Independently chosen moves supported on different bins can also be performed simultaneously.

## A finite-radius bound on each endpoint fiber

Write V(m,r)=Σ_{i=0}^{min(m,r)} binom(m,i). For every integer 0≤r≤m and d≥0,

    H ≥ E_B ln[V(m,r)/V(d_{2r}(B),r)],
    Pr(d_{2r}(B)≤d) ≤ Y V(d,r)/V(m,r),
    Pr(d_{2r}(B)≤d | X(B)=X(B′)) ≤ exp(E) V(d,r)/V(m,r).                 (1)

All three estimates apply separately on every fixed set of sites. To prove them, fix any Hamming ball of radius r and a word B inside it. Every other word C in the ball with X(C)=X(B) differs from B on a set of size at most 2r. Partition the difference into minimal zero subsums using its actual signs. Their incidence vectors add to B+C over F₂ and are among the generators counted by d_{2r}(B). The fiber inside the ball is contained in the affine space through B formed from these generators. For a d-dimensional binary affine space, projection onto d suitable coordinates is injective. It maps the intersection with any radius-r ball into a radius-r ball on those coordinates. Thus the size of this fiber slice is at most V(d_{2r}(B),r), for each of its words.

Take B uniformly from the ball about a uniform random center. Its marginal is fair. Conditional on the center, the information in the endpoint is the mean log of the ball size divided by the fiber-slice size, and conditioning can only decrease endpoint entropy. This proves the first estimate. For a fixed endpoint x at most V(d,r) words of rank at most d lie in each ball. Double counting ball centers shows Pr(X=x, d_{2r}≤d)≤V(d,r)/V(m,r). Sum over x for the second bound. Multiply instead by Pr(X(B′)=x), sum, and divide by exp(−E) for the third.

## Nearly full rank inside one actual signed collision

Now take the original n powers of a nontorsion complex multiplier, or of x in F_p of order at least n with n≤C ln p. Suppose h=2E/n tends to zero along these windows. Let L→∞ be arbitrary with L≤h^(−1/2), and let k=ceil(n h L). There are fixed disjoint bins of at most k original sites and a fixed discarded set D of o(n) sites such that inside each surviving bin every primitive return, under any signing, has size greater than

    s₀ = floor(c_C [ln(1/h)/ln ln(1/h)]^(1/4)).                         (2)

For the complex case the constant is absolute. The following are conclusions about one word, with probability tending to one. They hold along every such sequence, with no generic multiplier or prime hypothesis.

* At an ordinary fair tape B, the primitives supported in single surviving bins have joint binary rank n−o(n). Their sizes all lie in (s₀,k].
* For two fair tapes conditioned on an actual collision, put T={i:B_i≠B′_i}. Then |T|=(1/2+o(1))n. Within the observed signed difference, primitives supported in single surviving bins have rank |T|−o(n). Every one is a subreturn whose signs are those of this same collision.
* Either rank assertion holds simultaneously after any further deletion of at most r=o(n) sites chosen using the tape or collision (for any prescribed r=r_n). The ranks on the remaining coordinates are at least their remaining site counts minus o(n).

Here H≤2E for fair binary sums. Also, for the information content F=−ln μ(Z) of any such sum Z, ln E exp(F/2)≤H_Sh(Z). Both inequalities follow by taking λ=−1 and λ=1/2 in the [binary information-content bound (1)](concentration-and-decoding-for-two-geometrically-shifted-binary-words.md). Since the powers are nonzero, H≥ln 2. Thus nh≥ln 2, k→∞ and k=o(n).

For the bin construction randomly permute the n sites and use successive bins of k, allowing a shorter last bin. The [prescribed-sum completion estimate (1)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md) bounds the number of primitive signed supports of size s through a given site by exp(A_C s⁵ ln(2s)), including sign choices. A prescribed support lies in the same bin as its first site with probability at most (k/n)^(s−1), by sampling without replacement. For 2≤s≤s₀ take c_C such that A_C s⁵ ln(2s)≤(s−1)ln(n/k)/2. This works since k/n≤2√h eventually. Single-site returns are impossible. The mean number of such small signed supports in all bins is at most

    n Σ_{s=2}^{s₀} (k/n)^((s−1)/2) = O(n√(k/n)).

Fix an arrangement with at most this many. Delete one site from each listed support, obtaining D. There are b=ceil(n/k) bins, and every further subset of a surviving bin remains free of these small returns.

Let U be any fixed subset of the surviving sites and consider the endpoint vector from B restricted to U, recording one sum per bin. It is a single fair sum in the product group. Its Shannon entropy is at most bH by independence and monotonicity of each component under adding independent site variables. For a word on U, in one bin the affine hull of its entire fiber is exactly the translate of the span of its flippable primitive incidence vectors. Every other word in that fiber decomposes by signed zero subsums; each individual primitive also gives a word of the fiber. The fiber size is at most two raised to this rank. The bins have disjoint coordinates, and their fibers form a Cartesian product. Hence the information content of the observed endpoint vector is at least (|U|−d(U,B))ln 2, where d(U,B) is the sum of these bin ranks. The λ=1/2 bound and Markov give

    Pr(|U|−d(U,B)≥t) ≤ exp(bH−t ln(2)/2).                              (3)

For an initial fixed mask U, taking the union over all further deletions of at most r sites costs at most V(n,r). The same bound holds after averaging over any initial U independent of B. Take U to be all surviving sites in the first assertion. For the second take U=T outside D before imposing the collision. The mismatches of independent fair binary tapes are independent fair indicators and are jointly independent of B. On T the signs 2B_i−1 are exactly the coefficients B_i−B′_i. Imposing the collision on the failure event costs at most exp(E). In both assertions the total failure bound is at most

    exp(E + bH + ln V(n,r) − t ln(2)/2).                                 (4)

One may use t=ceil(4(E+bH+ln V(n,r)+√n)/ln 2). This is o(n), since bH=O(n/L+nh), E=o(n), and ln V(n,r)=o(n) when r=o(n). Before conditioning, standard binary tails give Pr(||T|−n/2|>na)≤2exp(−2na²). Taking a→0 with na²≫E+1 proves the claimed size even after conditioning. This proves all assertions. The earlier [subreturn covering estimate](../../solved-conjectures/research/lehmer-mahler-measure/how-a-binary-collision-decomposes-into-short-returns.md) controls coverage by disjoint subreturns. Here the primitive incidence vectors in a single observed signing span almost every binary dimension, and the bin construction enforces both arity bounds. The argument supplies a necessary condition on slow growth. It does not exclude near-full rank in the indicated band.

## A linear-rank contrast at the same prime and order

At n=ceil(log₂ p), any x with |S_n(x)|≤p^(1/4) satisfies

    Pr(d_{2 floor(n/9)}(B)≤floor(n/4)) ≤ exp(−c n)                       (5)

for all sufficiently large n, with absolute c>0. Indeed V(floor(n/4),floor(n/9))≤2^(n/4) and ln V(n,floor(n/9))≥n H_bin(1/9)−O(ln n), with H_bin the binary entropy in nats. In bits H_bin(1/9)/ln 2=log₂ 9−8/3>1/2. Apply (1).

On a positive proportion of primes in every large dyad there are ≫n such x at one exact order above √p, and a single fixed power k₀ such that their partners y=x^(k₀) at this order obey d_{2 floor(n/9)}(B)=0 for *every* tape. The stronger conclusion for y is that the minimum weight of any signed return is at least ρn−O(ln n), where ρ in (0,1/2) solves H_bin(ρ)/ln 2+ρ=1. Under failure of Lehmer, the construction works with any prescribed fixed δ∈(0,1/4] in the slow bound and any order cutoff p^(1−η), 0<η<1. The same pairs retain the projective and trace bounds of the [paired slow and fast construction](the-trace-and-projective-budgets-at-slow-and-fast-generators-of-the-same-order.md#two-rates-on-the-same-radical-indices).

For the extra sieve, that construction uses finitely many fixed source units α and b≤a₀n. Each allowed polynomial P_{α^{k₀}}(Tᵇ) is irreducible and the native binary sums of every width at its roots are injective. Thus each nonzero signed test W of degree <n has nonzero resultant there. Its log absolute value is at most b deg(α^{k₀}) ln n+n ln M(α^{k₀}), where M is Mahler measure. It costs O(ln(2n)) primes in X<p≤2X. Over the two possible widths and O(n) eligible b there, the total cost per test is O(n ln(2n)). The number of nonzero signed tests of weight ≤t is at most Σ_{i≤t}binom(n,i)2^i. For t=floor(ρn−C′ln n) this is O(2ⁿ/n⁴) with C′ sufficiently large, by the binomial entropy bound and the strictly positive derivative at ρ. Since 2ⁿ≤4X, all exceptional primes together are o(X/ln X). Remove them from the positive-proportion construction. Finally H_bin(2/9)/ln 2+2/9<1, so the asserted weight cutoff includes 2 floor(n/9) for large n. This compares the actual signed moves of the two original lists at their measured widths.

