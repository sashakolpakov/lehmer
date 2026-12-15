# The typical binary collision exponent at every exact order

Let $`n=\lceil\log_2p\rceil`$ for an odd prime $`p`$. Take two independent fair binary words of length $`n`$. Write $`C_p(x)`$ for the probability they have the same sum on $`1,x,\ldots,x^{n-1}`$. The number $`Y_p(x)`$ of distinct sums satisfies $`Y_p(x)\ge1/C_p(x)`$ by Cauchy–Schwarz.

Fix any function $`\eta(p)\ge0`$ tending to zero. On a set of primes of relative density one, **simultaneously for every** $`r\mid p-1`$ with $`r\ge n`$, all but an $`O(1/\log p)`$ fraction of the generators of the subgroup of order $`r`$ satisfy

~~~math
              1/C_p(x)\ge p^{2/3+\eta(p)}.
~~~

For $`r>\sqrt p`$ the lower bound improves to $`p^{3/4+\eta(p)}`$. Neither the order nor the generators require a specified power equal to a fixed seed.

More generally fix $`0<\lambda\le1`$. At every such order take **any** nonempty subset $`E`$ of its generators of size at least $`\varphi(r)^\lambda`$. All but an $`O(1/\log p)`$ fraction of the members of $`E`$ satisfy

~~~math
 1/C_p(x)\ge p^{2/(4-\lambda)+\eta(p)},\qquad
 1/C_p(x)\ge p^{1/2+\lambda/4+\eta(p)}\quad\text{if }r>\sqrt p.
~~~

The prime set may depend on $`\lambda,\eta`$. The estimates there are uniform over the sets $`E`$, which may be chosen after evaluating all the probabilities. The proof combines two moments, one at primitive roots of unity and one over the nontorsion factors of an ordinary word difference. [Earlier square-root bound for individual multipliers up to square-root order](../2026-12-11/a-square-root-bound-for-ordinary-binary-subset-sums-below-square-root-order.md) · [Bounds on index roots with prescribed nonunit seed](how-many-index-roots-of-two-have-large-ordinary-binary-support.md)

## The first moment within one order

Put $`X=2^h`$ and work on $`X<p<2X`$, so $`n=h+1`$. Outside $`o(X/\log X)`$ primes every divisor $`r\ge n`$ of $`p-1`$ has $`\varphi(r)>n`$. Indeed Ford's shifted-prime divisor estimate removes $`[n,4n\log_2(2n)]`$, whose endpoint logarithms have ratio tending to one. For $`r`$ above that range use $`r/\varphi(r)\le1+\log_2 r`$ and monotonicity of $`r/(1+\log_2r)`$. The totient inequality follows by sorting the distinct prime divisors of $`r`$ and bounding the $`j`$th from below by $`j+1`$. [Small-order divisor exclusion](the-shortest-bilinear-relation-between-two-slow-prime-multipliers.md#applying-the-finite-calculation-at-primes)

Condition the difference $`D`$ of the two random word polynomials to be nonzero. Its degree is less than $`n`$. Write $`c_{p,x}=\Pr(D(x)=0)`$ under this conditioning, so $`C_p(x)=2^{-n}+(1-2^{-n})c_{p,x}`$. For $`\varphi(r)>n`$, the resultant of $`D`$ with the cyclotomic polynomial $`\Phi_r`$ is a nonzero integer, of log absolute value at most $`\varphi(r)\log n`$, by taking the product over the complex primitive roots. If $`w`$ primitive $`r`$th roots at a prime $`p`$ are zeros of $`D`$, then $`p^w`$ divides the resultant, since multiplication by $`D`$ on $`\mathbb F_p[T]/(\Phi_r)`$ has nullity at least $`w`$. For a dyadic integer $`R`$ the total number of such triples $`(p,r,x)`$ with $`R\le r<2R`$ and $`\varphi(r)>n`$ is $`O(R^2\log n/\log X)`$ for each nonzero word difference.

Average over words first. Markov's inequality and a union over the $`O(\log X)`$ dyadic bins remove $`o(X/\log X)`$ primes and leave, for each eligible order separately,

~~~math
                   \sum_{\mathop{\mathrm{ord}}_p(x)=r} c_{p,x}
                     \ll r^2(\log p)^3/p .                         \tag{1}
~~~

Indeed the allowed threshold per bin is $`R^2(\log X)^3/X`$, and the exceptional count per bin is $`O(X\log n/(\log X)^4)`$. Hence inside each $`E`$, apart from a fraction $`O(1/\log p)`$, the individual $`c_{p,x}`$ are at most $`r^2(\log p)^4/(p|E|)`$ up to an absolute constant.

## A second moment independent of order

For every fixed $`\theta<1`$ with $`\theta>0`$, there is a dyadic catalogue of $`X^{o(1)}`$ monic irreducible nontorsion unit polynomials of degrees at most $`n`$ such that on a density-one prime set

~~~math
    \sum_{x\ {\rm unlabelled},\ \mathop{\mathrm{ord}}_p(x)\ge n}
               (c_{p,x}-p^{-\theta})_+^2
                 \ll (\log p)^2/p .                                \tag{2}
~~~

Here unlabelled means that no catalogue polynomial has $`x`$ as a root on reduction. In fact take all nontorsion unit polynomials in this degree range of measure below a sufficiently large fixed bound. The subexponential census bounds their number. For each irreducible $`P`$ write $`a_P=\Pr(P\mid D)`$ with the same conditioning. The averaged resultant inequality states

~~~math
 \sum_{p,x}c_{p,x}(c_{p,x}-\max_{P(x)=0}a_P)\le3n\log(2n)/\log X .
~~~

The sum runs over the dyad and nonzero marks, with zero for an empty maximum. Factors of nonzero signed words other than $`T`$ are unit polynomials after choosing the sign and trimming the initial power. Each cyclotomic factor reducing to a mark of order $`r`$ would have degree at least $`\varphi(r)`$: its complex order is a multiple of $`r`$, and the totient of a multiple of $`r`$ is at least $`\varphi(r)`$. Such labels are absent for eligible orders at the retained primes of (1). For a nontorsion factor outside the catalogue the unconditioned native fair collision probability is at most $`2^{-n}\vartheta(M(P)^2\log 2)^n`$, where $`\vartheta(t)=\sum_{j\in\mathbb Z}e^{-tj^2}`$. Choosing the fixed measure bound sufficiently large depending on $`\theta`$ makes even the conditioned probability at most $`p^{-\theta}`$ for all sufficiently large $`X`$. It follows that the sum in (2), summed over retained dyadic primes, is $`O(\log(2n))`$ because $`0\le a_P\le c_{p,x}`$ at a marked factor. One application of Markov gives (2). [Averaged resultant and native Gaussian inequality](../2026-12-11/a-square-root-bound-for-ordinary-binary-subset-sums-below-square-root-order.md#two-independent-words-and-their-irreducible-factors) · [Bounded-measure census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

When $`r\ge p^{1/8}`$, the catalogue contributes at most $`n X^{o(1)}=o(|E|/\log p)`$ scalar roots since $`\lambda`$ is fixed and $`|E|\ge\varphi(r)^\lambda`$. By (2) all but $`O(1/\log p)`$ of the fraction in $`E`$ satisfy $`c_{p,x}\le p^{-\theta}+(\log p)^2/\sqrt{p|E|}`$ up to a constant on the second term. Intersecting the two good subsets, and adding the identical-word probability, gives for some absolute $`A`$ and fixed $`\theta`$

~~~math
 \frac{1}{C_p(x)}\gg\frac1{(\log p)^A}
       \max\left\{\frac{p|E|}{r^2},
                   \ \min(p^\theta,\sqrt{p|E|})\right\}.               \tag{3}
~~~

For $`r<p^{1/8}`$ the first term alone follows from (1), and is already at least $`p^{3/4}`$ before logarithmic losses. More precisely it is at least $`p^{1-(2-\lambda)/8}/(1+\log_2p)^\lambda`$. For (3) at larger orders no fixed upper power cutoff on $`r`$ was used.

## The crossing and the square-root cutoff

Use $`\theta=7/8`$ and $`|E|\ge r^\lambda/(1+\log_2p)^\lambda`$. As functions of $`r`$ the two unrestricted terms in (3) are bounded below up to powers of $`\log p`$ by $`p/r^{2-\lambda}`$ and $`\sqrt p\,r^{\lambda/2}`$. These cross at $`r=p^b`$, $`b=1/(4-\lambda)`$, where both have exponent $`2/(4-\lambda)`$. The truncation at $`p^{7/8}`$ exceeds every claimed exponent by a fixed margin for all sufficiently large $`p`$.

Fix any $`w(p)\to0`$ with $`w(p)\gg_\lambda \eta(p)+\log\log p/\log p`$, taking the implied constant as large as needed. On a dyad widen this using the supremum of $`w`$ on the dyad. A divisor of $`p-1`$ in $`[p^{b-w(p)},p^{b+w(p)}]`$ would lie in $`[X^{b-o(1)},X^{b+o(1)}]`$. Here $`b\le1/3`$, and Ford's shifted-prime divisor bound removes all such primes outside $`o(X/\log X)`$. Away from this interval one of the terms gains an exponent of at least $`\min(2-\lambda,\lambda/2)w(p)`$ before the logarithmic losses. This proves the first assertion, including the small orders via (1). For the second assertion, exclude divisors in $`(\sqrt p,p^{1/2+w(p)}]`$ by applying the same estimate to their complementary divisors below $`\sqrt p`$. Then the second term gives an exponent at least $`1/2+\lambda/4+(\lambda/2)w(p)`$ before those losses. Summation over dyads yields relative density one. [Shifted-prime divisor estimate and parameter range](ordinary-subset-sum-growth-through-orders-above-the-square-root.md#removing-the-remaining-narrow-interval-of-divisors)

The estimates allow a thin exceptional subset of generators at each order. In particular they leave open an absolute positive exponent valid for every generator.
