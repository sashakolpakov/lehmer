# How many binary words can certify a gap at the highest disagreement?

For 1 ≤ r < g ≤ n let Mᵣ(n,g) be the largest family of length-n binary words in which each pair of distinct words has at most r differing bits among the g sites starting at the highest disagreement and proceeding downwards. Stop at site zero if necessary.

Let A(g,r) be the maximum size of a subset of the g-cube of Hamming diameter at most r. Then

    Mᵣ(n,g) ≤ A(g,r)^ceil(n/g).

Partition the sites into intervals of length g, padding the last with zeros. With all higher intervals fixed, two different values of the next interval have a highest disagreement there. All their disagreements in that interval lie within g sites of this one. Thus the interval values have diameter at most r. Multiply the bounds through the tree of words. By Kleitman's diameter theorem, A(g,2k) is the sum of binom(g,i) for 0 ≤ i ≤ k, and A(g,2k+1) is twice the corresponding sum with g−1 in place of g. [Kleitman, On a combinatorial conjecture of Erdős](https://doi.org/10.1016/S0021-9800(66)80027-3) · [Statement of the diameter theorem](https://arxiv.org/abs/1812.05989)

For r=1 equality holds by using one freely chosen bit every g sites. For 2 ≤ r=o(g) and n/g → ∞ we have, with k=floor(r/2),

    ln Mᵣ(n,g) = (1+o(1))(n/g)k ln(g/k).

For the upper estimate use the diameter formulas and ln(g/k) → ∞. For the lower estimate take active intervals of width s=floor(g/ln(g/k)), each followed by g−1 fixed zero sites. Freely select a subset of size k in each active interval. The window below the highest disagreement meets no lower active interval, and the highest active interval has at most 2k differences. Here s=o(g), s/k → ∞ and ln(s/k) ∼ ln(g/k). The floor(n/(s+g−1)) blocks each give binom(s,k) choices, proving the asymptotic.

If the number of endpoints is exp(hn), a pigeonhole argument from the size of such a family alone needs ln Mᵣ > hn. For r=2, h → 0 and nh/ln(1/h) → ∞, the sharp leading threshold is g ∼ ln(1/h)/h. A factor 1−η suffices and a factor 1+η fails, for each fixed 0<η<1. One freely selected site per active interval proves the lower side. The upper two terms of a nonzero difference have opposite signs. For a multiplier of order greater than n, distinct one-site choices within a single block evaluate differently. Hence a collision differs in a lower block as well. [Common-end returns](sparse-returns-with-two-common-ends-in-the-original-binary-word.md)

## Larger libraries with cyclotomic differences

Suppose a set of binary polynomials of degree less than s has the property that every nonzero difference of two members has constant weak sign on (0,1). This holds when all the nonzero differences are signed products of monomials and cyclotomic polynomials. Then the set has at most exp(C√s) members.

For every nonzero difference W, Theorem 3.2 of Borwein, Erdélyi and Kós gives a uniform norm on [0,1] of at least exp(−C√s). Also the derivative has norm at most s², by the coefficient bound. Consequently on an interval of length at least ‖W‖∞/(2s²) its modulus is at least half its maximum. Thus the integral of its modulus is at least exp(−C′√s). By the constant-sign hypothesis this also bounds the absolute value of the integral of W below. The integrals of all library elements lie between zero and the s-th harmonic number. Their spacing proves the claim. [Borwein, Erdélyi and Kós, Littlewood-Type Problems on the unit interval](https://www.cecm.sfu.ca/~pborwein/PAPERS/P122.pdf#page=9)

For copies of one such library with g fixed sites after each copy, the logarithm of the cardinality per site is at most C√s/(s+g) ≤ C/(2√g) over complete blocks. Thus this product cannot force g ≫ 1/h² using the cardinality argument alone. A family tailored to the arithmetic can admit other pairs and establish a stronger property specifically for those that collide.
