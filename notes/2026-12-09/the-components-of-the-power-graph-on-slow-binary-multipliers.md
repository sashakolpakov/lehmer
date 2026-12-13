# The components of the power graph on slow binary multipliers

Let n=⌈log₂p⌉. Fix 0<δ<1/3 and an order q≥(log₂p)² dividing p−1. Let Sⱼ(x) be the set of binary sums on 1,x,…,xʲ⁻¹. The vertices are the order-q residues with |Sₙ(x)|≤p^δ. Fix Y=C ln⁴(3n) with a sufficiently large absolute C. Use the primes ℓ>Y coprime to q, and draw an arrow x→xˡ whenever both are vertices and ℓ≤n. All statements below hold simultaneously over q on a density-one set of primes.

Each vertex x has a nontorsion algebraic unit label with monic irreducible polynomial Pₓ. Let c(P) be the greatest common divisor of the positive term indices of P. The arrows out of x are exactly the allowed prime divisors of c(Pₓ). More generally, for a≤n all of whose prime factors are allowed,

    xᵃ is a vertex   if and only if   a divides c(Pₓ).                    (1)

For such an a giving a vertex, Pₓ(T)=P_{xᵃ}(Tᵃ). Let b be the entire part of c(Pₓ) supported on the allowed primes. Then z=xᵇ is the unique terminal vertex in the component of x. All descending paths continued as far as possible end there.

For each terminal vertex z its component has one vertex for each allowed denominator b in the following set. Here b=1 is included, n=mb+r with 0≤r<b, and a positive integer composed of allowed primes is called admissible.

    1≤b≤n,   b admissible,   |Sₘ(z)|^(b−r) |S_{m+1}(z)|^r ≤ p^δ.         (2)

The vertex is the unique b-th root of z in the subgroup of order q. The denominators form a set closed under taking divisors, and edges divide by one prime. For the graph using only primes in (√n,2√n] coprime to q, the same description holds with that set of allowed primes. Its components are isolated vertices and stars directed towards their centers. A descent through two successive edges in this band is impossible.

## Lifting one arrow

Use the density-one set on which every vertex has an exact native binary partition, distinct label polynomials have disjoint reduced root sets, and all power relations with exponents at most n lift at one chosen reduction place. The native label has degree below n and logarithmic Mahler measure at most (ln n)/2. The pairwise power sieve costs X^{2δ+o(1)} rational primes on X<p≤2X, by taking nonzero norms across the O(n²(2X)^δ) frequent signed factors and their conjugates. [Exact native partitions and uniqueness, equation (2)](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md) · [Pairwise power sieve](how-many-slow-multipliers-fit-in-consecutive-powers-of-a-generator.md#pairwise-lifting-over-a-dyad)

If x and xᵃ are both vertices, choose corresponding conjugates α and β at the common place. Then β=αᵃ. Write e=[ℚ(α):ℚ(β)]≤a. In the unit group of ℚ(β) modulo roots of unity let t be the largest integer dividing the class of β. A primitive unit in this direction has degree <n and logarithmic Mahler measure at most H(β)/t. Hence t≤C ln⁴(3n) by ordinary Dobrowolski. The norm ν of α down to ℚ(β) satisfies νᵃ=βᵉ. Taking an integral coordinate equal to one on the primitive unit direction gives a dividing et. As gcd(a,t)=1, this forces e=a. Comparing degrees of the binomial composition now gives Pₓ(T)=P_{xᵃ}(Tᵃ). [Dobrowolski's inequality](https://doi.org/10.4064/aa-34-4-391-401)

Conversely, if a divides c(Pₓ), write Pₓ(T)=Q(Tᵃ). Irreducibility implies that Q is the minimal polynomial of αᵃ and [ℚ(α):ℚ(αᵃ)]=a. At α, the a residue classes of the n sites give independent coordinates over ℚ(αᵃ). The native support at αᵃ using n consecutive sites is at most the product of the a short support sizes, by splitting into consecutive blocks of the same lengths. This product equals |Sₙ(α)|. Reduction can only lower the first count; exact partition transfer gives |Sₙ(α)|=|Sₙ(x)|. Hence xᵃ is a vertex. This proves (1) and identifies its polynomial as Q by the preceding norm argument.

## Every component has one terminal vertex

At an edge with prime label ℓ, the integer c(P) is divided by ℓ exactly. Along any path descending from x, the terminal exponent must therefore be its full admissible part b. Equation (1) supplies every step of every factorization of b. The terminal map is constant along each undirected edge, giving uniqueness on a whole component. In the subgroup of order q there is a unique b-th root when gcd(b,q)=1. Different admissible denominators at most n give distinct roots since q>n and their inverses are distinct modulo q.

For a terminal z, the product in (2) is always an upper bound for the support at its b-th root: split the n sites modulo b. If that root x is a vertex, (1) forces a native extension of degree b, and the upper bound is exact. Indeed the modular product is bounded by its native counterpart, and the latter equals |Sₙ(x)| by independence and exact transfer. In this case c(Pₓ)=b c(P_z), so z is its terminal. This proves (2), including the converse. For the band above √n, c(P)<n cannot contain two band primes counted with multiplicity. There is at most one outgoing edge at any vertex and no directed path of length two. In particular the [common unit at two slow prescribed primes](two-and-three-prescribed-prime-powers-at-the-square-root-of-the-word-length.md) is the center of its star in that band. On density-one primes all primes in this band are coprime even to p−1, by Brun–Titchmarsh and the sum of prime reciprocals in a fixed-ratio interval tending to zero.

## For fair entropy, the denominators form an initial segment

Write F_j(z) for the Shannon entropy in nats of the sum at z of j independent fair bits, F₀=0. Keep the same graph on vertices with Fₙ(x)≤h ln p instead, for fixed h>0 so small that the binary entropy of h in bits is <1/3. Such a vertex automatically has |Sₙ(x)|≤p^κ for some fixed κ<1/3. Indeed if k is the largest number of dissociated sites then k ln 2≤Fₙ(x) by conditioning, and the binary Sauer bound gives |Sₙ(x)|≤∑_{i≤k} binom(n,i). This allows the same exact partition and pair sieves on all the new vertices. [Binary Sauer bound](wide-digit-independent-sites-among-original-prime-powers.md#extracting-the-original-positions)

The norm argument for necessity in (1) is unchanged. For sufficiency, the native product of short-word supports was a bijection respecting the fair product law. It therefore adds their entropies exactly, whereas concatenating the same independent blocks at the powered label can only reduce entropy. The degree and terminal conclusions all follow for the entropy graph as well.

Extend F_j(z) to real j≥0 by linear interpolation. For each entropy terminal z define B_z to be the largest integer b in [1,n] such that

    E_z(b) := b F_{n/b}(z) ≤ h ln p.                                     (3)

Then its entire component is exactly the set of admissible integers b≤B_z, ordered by the same prime division edges. For each of its vertices x=z raised to b⁻¹ modulo q one has Fₙ(x)=E_z(b). This equivalence follows from interlacing, with equality for a vertex by (1) and the exact native partition. The increments Δ_j=F_j−F_{j−1} are decreasing: each equals the mutual information of the first bit with the j-site sum, and adding an independent next digit contracts mutual information. Hence F_j is concave with F₀=0. Its perspective b F_{n/b} is nondecreasing, proving the initial-segment assertion.

There is a quantitative entropy drop to the terminal. Put d=deg P_z and take b in the component with n=mb+r. Since bd=deg Pₓ<n, one has m≥d. At z the first d bits are independent, by the exact partition and the native power basis. Concavity yields Δ_{m+1}≤E_z(b)/n≤h ln 2. Subtract the ordinary entropy from the independent residue-class entropy:

    Fₙ(x)−Fₙ(z) = (b−1)(F_m(z)−mΔ_{m+1})
                  + ∑_{i=m+1}^n (Δ_{m+1}−Δ_i)
                ≥ (b−1) d (1−h) ln 2.                                    (4)

Thus a terminal with a leaf is strictly better for the fair-entropy minimum at the same exact order. Formula (4) gives the cost for every possible denominator in the component.

## Size of an entropy component

Uniformly over the terminals and the eligible orders q on a density-one set of primes, its number of vertices satisfies

    |component(z)| = e^(−γ_E) B_z / ln Y + o(n/ln Y),                    (5)

where γ_E is Euler's constant. For the graph with the support cutoff, (2) gives the upper bound (e^(−γ_E)+o(1))n/ln Y for every component without requiring an initial segment.

For any 1≤B≤n first count integers b≤B having no prime factor ≤Y. Truncate inclusion-exclusion on the prime divisors up to Y at two consecutive depths near k=⌈(ln ln n)²⌉. Bonferroni bounds the count between those sums. Replacing each floor by its argument costs at most (k+2)Y^(k+1)=n^{o(1)}. The resulting truncated sums differ from B times ∏_{ℓ≤Y}(1−1/ℓ) by at most B∑_{j≥k−1}Aʲ/j!, where A=∑_{ℓ≤Y}1/ℓ=O(ln ln Y). This error is o(n/ln Y), uniformly in B. Mertens' product theorem evaluates the product as (e^(−γ_E)+o(1))/ln Y. [Rough-number sieve and Mertens' product](https://math.dartmouth.edu/~stevefan/papers/Numerically%20Explicit%20Estimates%20for%20Phi%28x%2Cy%29_for%20publication.pdf#page=1)

It remains to remove multiples of primes ℓ>Y dividing q. There are at most n times the sum of 1/ℓ over Y<ℓ≤n dividing p−1. By Brun–Titchmarsh the dyadic prime mean of this sum is O(1/Y) (the possible n and Y vary by a negligible factor on the dyad). Markov's inequality makes the sum o(1/ln Y) outside a density-zero set, simultaneously for every divisor q of p−1. This proves (5).

Lehmer is equivalent to the existence of one fixed sufficiently small h>0 such that on density-one primes the largest entropy component over all eligible orders is o(n/ln ln n), with size zero for the empty graph. If Lehmer holds, choose h small enough that the induced small-support cutoff excludes every nontorsion label by the native measure cap. Conversely if Lehmer fails, choose a fixed unit β with logarithmic Mahler measure <h ln 2, and choose h' strictly between its logarithmic measure and h ln 2. The archimedean support bound gives ln |S_j(β)|≤h'j at all sufficiently large j. On a fixed positive lower proportion of primes per large dyad β has a reduction z of order q>√p/ln p, by splitting in its fixed field and excluding small orders by norms. There is a fixed d₀>0 such that for every admissible b≤d₀n the b-th root of z in this group has entropy at most h'n<h ln p, by modular interlacing. All these roots lie in the component of z by (1), and are distinct. The same sieve used in (5) counts (d₀e^(−γ_E)+o(1))n/ln Y of them on the surviving primes. This proves the converse. [Fixed-source count and order bound](how-many-slow-multipliers-fit-in-consecutive-powers-of-a-generator.md#obtaining-many-such-powers-from-one-small-unit)

The outstanding assertion is a cutoff bound: for one fixed h>0, the maximum B_z over the terminals must be o(n) on density-one primes. The graph description and entropy drop (4) hold even for components with B_z proportional to n.

## Which positive cutoffs actually occur?

For a nontorsion algebraic unit β use its native entropies F_j(β), with the same interpolation, and put

    k_h(β) = sup {0<t≤1 : t F_{1/t}(β) < h ln 2},

using zero for the empty set. For every ε>0 only finitely many algebraic β have k_h(β)≥ε, including their conjugates. For ε≤1 take J=⌈1/ε⌉. The function t F_{1/t} is continuous and nondecreasing on t>0. If k_h≥ε, its value at ε is ≤h ln 2. A collision must occur among the first J digits, since otherwise this value would be ln 2. Thus β is a root of a nonzero polynomial of degree <J with coefficients in {−1,0,1}.

Sample an automorphism σ from Haar measure on the absolute Galois group of ℚ. Form the multiset of positive k_h(β) for the nontorsion units β fixed by σ, counting distinct conjugate roots individually. In dyadic prime distribution, the multiset of the normalized cutoffs B_z/n over all terminal residues z of all eligible orders converges to this random multiset away from zero. Precisely, for any continuous test function on (0,1] supported in [ε,1], its sum over the prime multiset converges in distribution to its sum over the Haar multiset. Any fixed finite number of such sums may be tested jointly. In particular the limiting distribution of the largest normalized cutoff is purely atomic, and zero is the only possible accumulation point of its positive values. By (5) the largest-component statement also holds with e^{γ_E} ln(Y)|component(z)|/n in place of B_z/n.

For the proof, a terminal with B_z/n≥ε/2 has a native label β with k_h(β)≥B_z/n by exact partition transfer and h ln p<h n ln 2. Thus only the finite catalogue at resolution ε/2 is needed for this direction. Conversely, each root of one of these fixed polynomials, when it occurs modulo p, has order greater than (log₂p)² on density-one primes by the fixed-source norm bound. As k_h(β)>0, a strictly subcritical finite width (or one of the integer widths in the interpolation) gives F_j(β)<h j ln 2. Concatenation makes the reduced residue z an entropy vertex for all large such primes. Its label equals the fixed polynomial: a nonzero signed relation of bounded width exists at β, hence also at the label above z by the exact partition. Its other irreducible factors have nonzero fixed resultants with the minimal polynomial of β. Omit their finitely many prime divisors. Since the term-index gcd of this fixed polynomial is eventually below Y, z is terminal. Omitting finitely many more primes separates all the distinct fixed roots and identifies their residue count with the Frobenius fixed-root count.

At a positive cutoff the function f(t)=tF_{1/t}(β) crosses h ln 2 strictly. For m=⌊1/t⌋ its slope on each interval is F_m−mΔ_{m+1}, which is at least ln 2−Δ_{m+1} and hence ≥(1−h)ln 2 as long as f(t)≤h ln 2. Replacing the native threshold h ln 2 by h ln p/n moves this crossing by O_h(1/n), and rounding b changes b/n by at most 1/n. Exact partition transfer allows use of the native curve on the relevant range. This proves B_z/n=k_h(β)+O_h(1/n) for the retained roots. Chebotarev in the splitting field of the finite catalogue proves the stated distribution. For the maximum, the omitted roots contribute at most ε/2 to its possible value; take ε to zero.

The largest possible cutoff in the limiting law has a finite approximation. Enumerate the nontorsion factors of the signed polynomials through degree ⌈1/ε⌉−1 and compare entropies on words through width ⌈1/ε⌉. This determines all k_h≥ε; if the set is empty the largest cutoff is at most ε. The largest retained value is realized as a largest cutoff with positive probability, for example on the identity conjugacy class in the finite splitting field. For rational h and rational trial t, comparing tF_{1/t} with h ln 2 uses integer arithmetic: the positive endpoint probabilities have denominator a power of two, and clearing denominators in the logarithms reduces the comparison to two integer products. This resolves every fixed positive resolution. Proving that the largest cutoff equals zero for one h>0 still requires control down to arbitrarily small resolutions.
