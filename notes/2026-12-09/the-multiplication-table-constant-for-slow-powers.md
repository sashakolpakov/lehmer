# The multiplication-table constant for slow powers

Put n=⌈log₂p⌉ and fix 0<δ<1/2. In the [consecutive-powers count](how-many-slow-multipliers-fit-in-consecutive-powers-of-a-generator.md), M(p,U) counts the largest number of exponents a≤U in any one list for which gᵃ has order at least (log₂p)² and at most p^δ binary sums on its first n powers starting with 1. Fix B>0 and put

    L = ln n / ln ln n,       c(B) = (1+B)ln(1+B) − B ln B.

On a set of primes of density one,

    ln(1+M(p,nᴮ)) ≤ (c(B)+o(1)) L.                                       (1)

If there is a nontorsion algebraic unit β with ln |Sⱼ(β)|<δ j ln 2 at even one finite width j, the reverse bound holds on a positive lower proportion of primes in every sufficiently large dyad. The orders of the powers realizing it all equal the order of g and exceed √p/ln p.

In particular the leading constant in (1) is attained unconditionally for δ=1/4. Lehmer's classical degree-ten Salem number τ has Mahler measure τ=1.1762808…<2^(1/4). The archimedean box bound gives ln |Sⱼ(τ)|≤j ln τ+O(ln(2j)), which supplies the strict inequality for large j. The same example works throughout log₂(τ)<δ<1/2. Under failure of Lehmer the matching lower bound holds for every 0<δ<1/2. [Lehmer's Salem polynomial and its measure](https://www.math.fsu.edu/~hironaka/papers/salem.pdf#page=3) · [Archimedean support bound, Lemma 5](https://arxiv.org/pdf/1810.13363#page=4)

## How often can one integer occur in the multiplication table?

For x,y≥1 define Δ(x,y) as the largest multiplicity of any entry in the table with positive integer row ≤x and column ≤y. For any prescribed V=p^{o(1)}, on a density-one set of primes, simultaneously for 1≤U≤V,

    M(p,U) ≤ C ln⁴(3n) Δ(n,U).                                           (2)

For the full range δ<1/2 use the frequent signed-factor list of at most O(n²(2X)^δ) algebraic roots, with degree below n and H≤(ln n)/2, outside X^{2δ+o(1)} exceptional primes per dyad. At the order cutoff each such label is nontorsion. Exact pairwise power equalities then hold by the nonzero norm exclusion up to V, costing at most X^{2δ+o(1)} primes. The stable-field argument in the consecutive-powers theorem gives integers e≤n and 1≤k≤C ln⁴(3n), with ae/k=R/S fixed over the entire list. For each contributing k, S divides k since gcd(R,S)=1, and ae=R(k/S) is an integer. At this k each index gives a different representation in one fiber of the table. Summing over k proves (2). [Frequent signed factors](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md#a-short-list-of-factors-on-the-full-window)

For U=nᴮ and an entry D≤n^(1+B), separate its prime factors at Z=(ln n)/(ln ln n)³. At a prime ≤Z the exponent allocated to the row has at most 1+ln D/ln 2 possibilities. Multiplying over even all integers up to Z gives exp(o(L)) choices. Label the prime occurrences of D above Z, including repeated occurrences. In a representation D=ea with e≤n and a≤nᴮ, at most I=⌊ln n/ln Z⌋ of these occurrences go to e, at most J=⌊B ln n/ln Z⌋ to a. If the respective counts are i,j, there are at most binom(i+j,i)≤binom(I+J,I) choices. The total i+j is fixed and there are at most I+1 possibilities for i. Since I=(1+o(1))L and J=(B+o(1))L, Stirling's formula gives ln Δ(n,nᴮ)≤(c(B)+o(1))L. The factor ln⁴(3n) is negligible on this logarithmic scale. This proves (1).

## Realizing the same constant in the prime field

For a fixed witness β choose h<δ ln 2 and m with ln |Sₜ(β)|≤ht for every t≥m, by tiling words with copies of the witness. Fix 0<d<1/(2m). The split-prime and norm argument in the consecutive-powers theorem gives a reduction z of β of order q>√p/ln p on some positive lower proportion σ of each sufficiently large dyad. Write N=⌈log₂X⌉, Y=5(1+B)ln N and set

    m₀ = ⌊ln(dN)/ln Y⌋,        m₁ = ⌊B ln N/ln Y⌋.

The prime number theorem supplies at least m₀+m₁ primes in (Y/2,Y]. By Brun–Titchmarsh, the proportion of dyadic primes p for which even one prime in that interval divides p−1 is O(∑_{Y/2<ℓ≤Y, ℓ prime}1/(ℓ−1))=O(1/ln Y). Choose m₀+m₁ of these primes and call their product D. On the surviving source primes, D is coprime to q. Take g=z to the power D⁻¹ modulo q. For any product b of m₀ of the chosen primes, b≤dN, and the complementary product a=D/b is at most Nᴮ≤nᴮ. The element gᵃ is the b-th root of z in its group and has order q. Interlacing the n sites in b classes bounds ln |Sₙ(gᵃ)| by hn<δ ln p. Different choices give different a, and distinct multipliers since b<q. Hence M≥binom(m₀+m₁,m₀). Stirling's formula gives the lower bound in (1), on at least σ/2 of each sufficiently large dyad. In particular for B=1 the leading constant is 2 ln 2.

## A lower comparison for arbitrary rectangular tables

The same witness supplies 0<d<1 and C>0 for which, on a positive lower proportion of primes in every large dyad, simultaneously for every U≥1,

    M(p,U) ≥ Δ(dn,U) exp(−C(ln ln n)²).                                  (3)

Choose the source primes as above. By Brun–Titchmarsh the dyadic prime mean of the number of prime divisors of p−1 up to n is O(ln ln n), by summing 1/(ℓ−1) up to N+1. Markov's inequality leaves at least half the source proportion satisfying the same upper bound with a larger constant. At each such prime the part of an integer b≤n supported on primes dividing q can take at most (1+ln n/ln 2) to the power O(ln ln n) different values.

Take a table entry D with Δ(dn,U) representations D=ba, b≤dn, a≤U. By the pigeonhole principle, at least the right side of (3) have the same part b₀ of b supported on primes dividing q. Remove from D its entire part supported on primes dividing q, leaving D'. For each of these representations the distinct b'=b/b₀ divide D', and the complementary a'=D'/b' is an integer at most a≤U. The integer D' is coprime to q. As above, one g=z to the power D'⁻¹ modulo q gives slow powers at every a', since (g to the power a') raised to b' equals z and b'≤dn. This choice can be made separately for every U on the same prime set. Equations (2) and (3) compare the finite-field problem directly to the largest multiplicity in an ordinary multiplication table.

## A strict saving in one square table would suffice

For any fixed B>0, Lehmer is equivalent to the existence of some 0<δ<1/3 and some κ>0 such that on density-one primes

    ln(1+M(p,nᴮ)) ≤ (c(B)−κ) ln n/ln ln n

for all sufficiently large p in that set. Under Lehmer take δ sufficiently small for the native measure cap to exclude every nontorsion label, giving M=0. Under its failure one fixed unit supplies a finite-width witness at each δ, and the matching lower bound contradicts the strict saving. Already B=1 suffices.

At each particular 0<δ<1/3 there is also a dichotomy. Impose exact length-n partition transfer on the good set. If any marked residue exists on that set, its nontorsion label gives a witness at length j=n because p^δ<2^{δn}. Once that one label is fixed, (1) reaches its full constant on a positive proportion of primes in every sufficiently large dyad. If there is no such witness at any finite width, the count vanishes on density-one primes. [Exact partition transfer, equation (2)](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md)
