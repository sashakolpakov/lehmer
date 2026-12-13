# Joint binary relations among the roots of several determinant obstructions

Fix $`M_0>1`$ and $`C>0`$. At each prime consider **every** monic squarefree integer polynomial $`F`$ of degree $`D\le C\ln p`$ and Mahler measure $`M(F)\le M_0`$, with unit constant. Its factors can be chosen after seeing the prime. If several multipliers miss the binary determinant at a sufficiently large fixed logarithmic width, each has a reciprocal low-measure label of degree at most $`2\ln p`$. The results below allow arbitrary collections of those distinct labels within the total degree and measure bounds just given. They also apply to unrelated monic unit polynomials within the same bounds. [Labels for determinant misses](how-many-sites-a-difference-of-two-products-of-binary-words-needs.md#a-logarithmic-window-leaving-only-a-subpower-number-of-possible-exceptions)

Write $`S`$ for any subset of the roots of $`F`$ which reduce to scalars in $`\mathbb F_p`$, at any one choice of a place in a splitting field. On one density-one set of primes all of the following hold simultaneously.

* If $`D\le (1-\epsilon)\log_3 p`$ for any fixed $`\epsilon>0`$, the binary equality partition on $`S`$ is exactly its native partition. Thus every two bit strings have the same modular sum if and only if they have the same characteristic-zero sum. If $`D\le (1-\epsilon)\log_2p`$, no subset of $`S`$ can have sum $`1/2`$ modulo $`p`$.
* Put $`b=D-|S|`$. Without either of these stronger degree cutoffs, the fair collision probability on the scalar roots of $`S`$ exceeds its native value by at most
```math
                      2^b p^{-1+O_{C,M_0}(1/\ln\ln p)}.                  \tag{1}
```
  This applies in particular at every full splitting of any polynomial in this growing list, with $`b=0`$. For partial splitting only the number of omitted roots enters the penalty.
* If $`\ln M_0<\tfrac12\ln((1+\sqrt5)/2)`$, every native binary equality on $`S`$ is also an equality on the list of the inverse elements, and conversely. In the exact degree range this gives a bijection between the two finite-field subset-sum sets, taking each word to the reading of the same word. At general degrees $`D\le C\ln p`$, the probability that two independent uniform words collide at the original reading and separate at the inverse reading is at most (1). The same holds upon interchanging the readings.

The estimate compares all bit strings of the multipliers themselves. Each multiplier's original determinant test still concerns sums of its own consecutive powers.

## A symmetric integer for all incidences in the packet

On a dyad $`X<p\le2X`$ put $`Q=\ln X`$. The number of admissible polynomials with $`D\le C\ln(2X)`$ is $`\exp(O_{C,M_0}(Q/\ln Q))`$ by the squarefree bounded-measure count. Mahler's Vandermonde bound gives $`\ln|\mathop{\rm disc}F|\le D\ln D+2(D-1)\ln M_0`$, so we may omit the prime divisors of all these discriminants at a total cost $`\exp(O_{C,M_0}(Q/\ln Q))`$ dyadic primes. For every remaining prime the reductions are distinct and a splitting field of $`F`$ is unramified there, by simple-root Hensel lifting in the maximal unramified extension. [Count for all squarefree polynomials](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

Order the roots $`\alpha_1,\ldots,\alpha_D`$ arbitrarily. Put $`Z_e=\sum_i e_i\alpha_i`$ and take the product of all its nonzero values, with multiplicity, over $`e\in\{-1,0,1\}^D`$. It is a nonzero rational integer since the multiset and the test for zero are Galois invariant and each term is integral. Its log absolute value is at most $`3^D\ln(2+DM_0)`$ since all complex roots have modulus at most $`M_0`$. For every nonzero modular coincidence of formerly distinct native sums, the prime divides this product. Likewise the product of $`2Z_e-1`$ over $`e\in\{0,1\}^D`$ is a nonzero rational integer with logarithm at most $`2^D\ln(2+2DM_0)`$. Here every factor is nonzero because $`1/2`$ is not an algebraic integer. These two integers give the exact statements even when $`S`$ and its coefficient mask vary with $`p`$. For a common density-one set one can delete all such prime divisors from polynomials with $`D\ln j\le Q-Q/\sqrt{\ln Q}`$ for $`j=3,2`$, respectively. Summation over the catalogue costs $`o(X/Q)`$.

## The fair collision error with many conjugate positions

For each fixed $`F`$ consider the difference $`e`$ of two independent fair bit strings on all $`D`$ roots. For an unramified $`p`$ let $`a_{F,p}`$ denote the probability that $`Z_e\ne0`$ but $`Z_e`$ vanishes at a chosen place above $`p`$. This probability is independent of the place by Galois invariance. For each $`j=1,\ldots,D`$, form the nonzero product $`H_j`$ of $`Z_e\ne0`$ over all signed masks with exactly $`j`$ nonzero entries; the empty product is one. Every such mask has probability $`w_j=2^{-D-j}`$. If $`m_j(p)`$ nonzero native values in this multiset vanish at the chosen place, then $`p^{m_j(p)}\mid H_j`$: the valuation of the rational integer is the sum of the nonnegative valuations of all factors, and $`p`$ has valuation one because it is unramified. It follows that

```math
 \sum_{X\lt p\le2X}^{*}a_{F,p}
 \le \frac1Q\sum_{j=1}^D w_j\ln|H_j|
 \le \frac{\ln(2+DM_0)}Q
        \sum_{j=0}^D 2^{-D-j}\binom Dj 2^j
 = \frac{\ln(2+DM_0)}Q .
```

The star omits the discriminant primes. The probability weights cancel the number of masks, so no factor exponential in $`D`$ remains. Markov's inequality after summing over the whole catalogue bounds $`a_{F,p}`$ by $`X^{-1}\exp(C'Q/\ln Q)`$ at all but $`o(X/Q)`$ primes, if $`C'`$ is sufficiently large. Conditioning all deleted positions to have zero difference has probability $`2^{-b}`$ and leaves the other differences independent with their original law. This gives (1) for every subset $`S`$, including choices made after reduction.

Finally fix two binary words equal natively and cancel the positions where they agree. Apply the height theorem of Beukers and Zagier to the remaining signed unit entries, whose sum is the integer zero. The sum of their absolute Weil heights is at most the sum over all conjugates of all factors, namely $`\ln M(F)`$. This bound counts each root position only once and can hold for an arbitrarily long relation. Below the stated height threshold their signed reciprocals sum to zero. Applying the same argument to the inverse entries gives the converse. An inverse discrepancy in the modular partition must therefore include a new collision. Applying (1) to $`F`$ or its monic reciprocal, which has the same degree and measure, proves the last assertions. [Beukers and Zagier, Corollary 2.1](https://webspace.science.uu.nl/~beuke106/heights.pdf#page=3) · [Earlier four-mark Sidon estimate](../../solved-conjectures/research/lehmer-mahler-measure/additive-sidon-and-affine-spacing-for-small-binary-support-multipliers.md)
