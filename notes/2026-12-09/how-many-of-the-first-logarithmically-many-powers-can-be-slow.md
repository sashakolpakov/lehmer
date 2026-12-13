# How many of the first logarithmically many powers can be slow?

Let n=⌈log₂p⌉. The subset sums Sₙ(x) use 1,x,…,xⁿ⁻¹ in the additive group of the prime field. Suppose a fixed nontorsion algebraic unit β has |Sⱼ(β)|<2^{δj} at one finite width j. For every ε>0 a positive lower proportion of primes in every sufficiently large dyad have some g for which at least a fraction 1−ε of

    g, g², …, g^⌊ln n⌋

satisfy |Sₙ(gᵃ)|≤p^δ. The order of g exceeds √p/ln p. Every listed multiplier has order at least ord(g)/⌊ln n⌋, and every one certified slow below has order exceeding √p/ln p.

More generally, if U=U(n)→∞ with ln U/ln ln n→t, 0≤t<∞, the fraction in the list up to U is at least ρ(t)−ε, with ρ the Dickman function extended by 1 on [0,1]. The orders of the selected powers can differ. This is unconditional at δ=1/4 using Lehmer's degree-ten Salem number, and applies for every δ>0 if Lehmer's conjecture fails. [Explicit finite-width source](the-multiplication-table-constant-for-slow-powers.md)

## Choosing a simultaneous root

Tiling words with j-site blocks gives some h<δ ln 2 and m such that ln |Sₖ(β)|≤hk for all k≥m. Put N=⌈log₂X⌉ on X<p≤2X, so n=N+O(1). Choose L large enough to include the ramified primes of the splitting field of the minimal polynomial P of β and to have ∑_{prime ℓ>L}1/[ℓ(ℓ−1)]<ε/32. Choose fixed integers vℓ≥1 for primes up to L with ∑_{ℓ≤L}ℓ^(−vℓ−1)<ε/8. Let C be the product of ℓ to these exponents and F the splitting field of P(T^C).

The field F is unramified above every rational prime ℓ>L. Over the splitting field of P one adjoins roots of unity of order C and C-th roots of units. Locally away from C the binomial for a C-th root has unit discriminant, so its splitting field is unramified there. Consequently F and ℚ(ζℓ) are linearly disjoint for ℓ>L since every nontrivial subfield of the latter is ramified at ℓ.

Restrict to primes splitting completely in F, of fixed positive density σ. For each fixed ℓ>L, conditional on splitting, the limiting dyadic proportion with ℓ dividing p−1 equals 1/(ℓ−1) by Chebotarev. In this conditional distribution,

    limsup E ∑_{L<ℓ≤n, ℓ prime, ℓ|p−1} 1/ℓ
         ≤ ∑_{ℓ>L, ℓ prime} 1/[ℓ(ℓ−1)].

Indeed truncate at a fixed cutoff. Above it Brun–Titchmarsh bounds the upper limit of the remaining mean by an absolute constant times the convergent reciprocal tail divided by σ. Send the cutoff to infinity after F is fixed. Thus Markov leaves a positive lower proportion of all primes where the sum is below ε/4. At split primes take reductions z,w with w^C=z and P(z)=0. Outside density zero the chosen z has order above √p/ln p by the elementary norm bound for a fixed nontorsion unit. [Fixed-source norm estimate](how-many-slow-multipliers-fit-in-consecutive-powers-of-a-generator.md#obtaining-many-such-powers-from-one-small-unit)

Put y=⌊(ln n)/2⌋ and take D₀ to be the part of lcm(1,…,y) coprime to p−1. Put D=C D₀. By the prime number theorem D≤n^{1/2+o(1)}. Take g equal to w raised to the inverse of D₀ modulo p−1. Then gᴰ=z. If a≤U divides D, put b=D/a. Since b=o(n), each class of sites modulo b has length at least m for large p. As (gᵃ)ᵇ=z, interlacing gives ln |Sₙ(gᵃ)|≤hn<δ ln p, and the order of gᵃ is at least the order of z.

## Counting the powers covered

The fraction of integers a≤U all of whose prime divisors are at most y tends to ρ(t) by the fixed-parameter smooth-number asymptotic, monotonicity and continuity. For t<1 the fraction is eventually one. Among these integers, all but O(U/√y) divide lcm(1,…,y). Indeed for primes ℓ≤√y the reciprocal of their first prime power above y is at most 1/y, and for √y<ℓ≤y its reciprocal is at most 1/ℓ². Among the remaining integers, failure to divide D requires either a multiple of ℓ^(vℓ+1) for some ℓ≤L, or a multiple of a prime ℓ>L dividing p−1. The fractions removed are at most ε/8 and ε/4 respectively, since U≤n eventually. This proves the claimed lower bound. [Dickman's asymptotic, equation (1.1)](https://tenenb.perso.math.cnrs.fr/PPP/Psi%2B.pdf#page=1)

Thus Lehmer is equivalent to the following finite-field assertion. There are δ,ε>0 such that on a density-one set of primes, for every g of order above √p/ln p, at least ε⌊ln n⌋ of its first ⌊ln n⌋ positive powers x satisfy |Sₙ(x)|>p^δ. If Lehmer holds, the native measure bound makes all the powers fast at a sufficiently small δ, since even the least possible order in these lists exceeds (log₂p)² eventually. If it fails, choose a fixed unit of measure below 2^δ and use its archimedean support bound to supply a finite witness. Applying the result with ε/2 gives a positive lower proportion of primes violating the assertion. The issue is now to establish that positive fraction of fast powers for one fixed positive δ and ε.
