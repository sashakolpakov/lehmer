# Full-width subset sums of summands and factors of a power

Let $p$ be prime and $n=\lceil\log_2p\rceil$. Write $Y_n(b)$ for the number of distinct sums of subsets of $1,b,\ldots,b^{n-1}$ and $K_n(b)$ for the inverse probability that two independently and uniformly chosen binary words of width $n$ give the same sum. Cauchy–Schwarz gives $K_n(b)\le Y_n(b)$.

There are absolute $c,C>0$ and a set of primes of relative density one with the following property at all sufficiently large retained primes. Suppose $x$ has order at least $n$ and $Y_n(x)\le e^{cn}$. For every pair of nonzero elements $u,v$ in the prime field,

~~~math
 u+v=x^n\quad\text{or}\quad uv=x^n
 \qquad\Longrightarrow\qquad K_n(u)K_n(v)\ge p\,e^{-C n/\ln n}.       \tag{1}
~~~

One of the two full-width supports has size at least $p^{1/2-o(1)}$, uniformly over all decompositions. Taking $u=1$ gives $Y_n(x^n)\ge p^{1-o(1)}$ and the same bound for $Y_n(x^n-1)$ when $x^n\ne1$. The exponent one in (1) is optimal at the scale of powers of $p$ whenever the hypotheses are realized, since $K_n(1)\le n+1$ and $K_n(x^n)\le p$.

## Several summands or factors

Take any $1\le l\le n$, $n\le s\le p$ and $b_1,\ldots,b_l\in\mathbb F_p^\times$. The following bound holds simultaneously for all these choices.

~~~math
 \sum_{i=1}^l\ln K_n(b_i)\ge
 \ln p-2\ln(1+s)-l\ln(2n)-C n/\ln n.                                  \tag{2}
~~~

For a sum the hypotheses are $x^s=\sum_i b_i$ and $2^{4s/n}\ge2l$. For a product they are $x^s=\prod_i b_i$ and $4s/n\ge l$. Signs and reciprocals are allowed since $K_n(-b)=K_n(b)=K_n(1/b)$. Negation complements the bits on odd positions up to translation, and inversion reverses the bits up to a common scale. For one predetermined integer $s=s(n)$ the penalty $2\ln(1+s)$ can be reduced to $\ln(1+s)$ on a density-one set that may depend on that schedule.

For example, fix $B>0$ and $0<\lambda<\ln2/(B+1)$. If $x^{n^2}$ is a sum or product of at most $\lambda n/\ln n$ nonzero elements satisfying $Y_n(b)\le n^B$, then $Y_n(x)>e^{cn}$ at every sufficiently large retained prime where the order condition holds. Indeed the left side of (2) is at most $B l\ln n$, and the losses outside $l\ln(2n)$ are $o(n)$.

## Counting prime divisors with the binary word probabilities

Write $X=2^{n-1}$ and consider $X<p<2X$. At sufficiently small absolute $c$, the previously proved inverse estimate supplies a marked nontorsion algebraic unit $\alpha$ with $d=[\mathbb Q(\alpha):\mathbb Q]\le n/16$, $H=\ln M(\alpha)\le1$, and $\alpha\mapsto x$ under reduction on $\mathbb Z[\alpha]$. There are at most $\exp(C_0 n/\ln n)$ possible minimal polynomials. One root per polynomial suffices since the norm below includes its conjugates. Dimitrov's house theorem gives a conjugate of modulus at least $2^{1/(4d)}$. [Inverse estimate at every prime](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Bounded-measure catalogue](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md) · [Dimitrov's theorem](https://annals.math.princeton.edu/articles/22975)

For each of $l$ slots, independently draw two fair binary words of width $n$ and subtract them as integer polynomials. Discard the tuple if any difference is identically zero. Trim zero end coefficients and make each remaining polynomial monic, obtaining $W_1,\ldots,W_l$. A constant $W_i$ has no roots and can also be discarded. Every root of a remaining $W_i$ is an algebraic integer of absolute value strictly below two by domination of the leading term.

For the chosen operation, form the monic polynomial $P(T)$ whose roots are all sums or all products of an ordered tuple of roots, one from each $W_i$, with multiplicities. Symmetry in each list gives integer coefficients and commutes with reduction modulo $p$. Its degree is at most $n^l$. Each root has modulus strictly below $D$, where $D=2l$ for sums and $D=2^l$ for products. For an allowed shift $s$, some conjugate of $\alpha^s$ has absolute value at least $2^{4s/n}\ge D$. Hence $P(\alpha^s)\ne0$.

The nonzero integer norm satisfies

~~~math
 \ln|N_{\mathbb Q(\alpha)/\mathbb Q}P(\alpha^s)|
          \le n^l\big(d\ln(1+D)+sH\big).
~~~

This follows by applying $|z-w|\le(1+D)\max(1,|z|)$ to every factor at every embedding. If $W_i(b_i)=0$ for all $i$ and the indicated representation of $x^s$ holds, then $P(x^s)=0$ at the prime. Consequently $p$ divides this nonzero norm. The same argument permits $b_i$ in the algebraic closure of the prime field.

Fix $l$, the operation and a dyadic block $S\le s<2S$ meeting $n\le s\le2X$. For any realization of the words, count the primes in the dyad for which some catalogue entry and some allowed $s$ in this block have a divisible norm. Counting prime divisors by logarithmic size and summing over the entries and shifts gives at most

~~~math
                  (1+S)^2 n^l\exp(C_1 n/\ln n).
~~~

Indeed $d\ln(1+D)=O(n^2)$, and polynomial factors in $n$ are absorbed in the exponential. For one predetermined $s$, one factor $1+S$ suffices. Taking expectation over the words leaves the same bound for the sum, over primes, of the probability of this event. Markov's inequality removes at most $X\exp(-2n/\ln n)$ primes per block, operation and arity so that at every remaining prime the probability is at most $(1+S)^2 n^l\exp(C_2 n/\ln n)/X$. The union over at most $n$ arities, two operations and $O(n)$ shift blocks still has density zero, by summing dyadic intervals.

At one retained prime fix any eligible representation and put $q_i=1/K_n(b_i)$. The probability that the $`i`$th difference vanishes there and is nonzero as a polynomial is exactly $q_i-2^{-n}$. A polynomial reducing to a constant after trimming cannot vanish at a nonzero $b_i$. Independence makes the probability of the simultaneous event $\prod_i(q_i-2^{-n})$. Each occurrence forces one of the norm divisibilities just bounded, even though the representation was chosen after the prime. If any $q_i\le2^{1-n}$ then $K_n(b_i)\ge2^{n-1}\ge p/2$ and (2) holds directly. Otherwise $q_i-2^{-n}\ge q_i/2$ for every $i$. Taking logarithms gives (2) and then (1).

The remaining combinatorial question is whether slow growth at $x$ forces any decomposition violating (1) or (2). The summands and factors in these tests may be chosen from the whole prime field. [Short-collision theorem](which-sums-and-quotients-of-short-colliding-multipliers-can-be-powers-of-a-slow-multiplier.md)

## Distinct summands or factors read with the same bits

There is a stronger support bound when the same binary word is evaluated at all the $b_i$. Let $s=n\lceil\log_2(2n)\rceil$. Suppose $b_1,\ldots,b_l$ are distinct nonzero elements of the prime field and either their sum or their product is $x^s$. Let $K_m^{\mathrm{joint}}$ be the inverse collision probability of the vector of all $l$ evaluations of one fair word of width $m$. At the same slow multipliers, on a density-one set of primes, for every $1\le m\le n$,

~~~math
 \frac1{K_m^{\mathrm{joint}}}\le 2^{-m}
       +\frac{\exp(Cn/\ln n)}{p}\binom{m-1}{l}.                         \tag{3}
~~~

The binomial is zero for $l>m-1$. Three consequences hold uniformly over the number and choice of readings.

* At half width $K_{\lfloor n/2\rfloor}^{\mathrm{joint}}\ge p^{1/2-o(1)}$ for any number of distinct readings. The same bound holds at full width by adding independent bits.
* At full width $K_n^{\mathrm{joint}}\ge p^{1-o(1)}$ whenever $l=o(n)$, since $\ln\binom{n-1}{l}=o(n)$. The product of the individual support sizes is at least $K_n^{\mathrm{joint}}$. In the growing-sum example above, distinct summands or distinct factors therefore allow every $\lambda<\ln2/B$, already at this smaller shift $s$.
* For every fixed $0<\kappa<\ln2/\ln6$, **every** binary word of width $\lfloor\kappa n\rfloor$ is determined by the vector of its readings. One relation at these readings would certify exponential growth at $x$.

To prove (3), take one nonzero trimmed signed difference $W$ of degree $D<m$, with roots $r_1,\ldots,r_D$ listed with multiplicity. Form the monic polynomial on the sums or products over all subsets of $l$ different indices. For $l>D$ the polynomial is one. Its coefficients are symmetric in the roots and integral and its degree is $\binom Dl$. At a prime, $l$ distinct specified roots of $W$ can be selected using different indices from the reduced list. Thus a common collision at all readings forces $p$ to divide the norm of the same evaluation at $\alpha^s$.

For sums, the complex roots of this polynomial have modulus at most $2l\le2n$ whenever the list is nonempty. For products their modulus is bounded by $`M(W)\le\|W\|_2\le\sqrt m`$, by Jensen's inequality and Parseval on the unit circle. This product bound is independent of the number of factors. Our prescribed shift gives a conjugate of $\alpha^s$ of modulus at least $2^{4s/n}>2n$, so the integer norm is nonzero. Its logarithmic size is at most $\binom{m-1}{l}(d\ln(1+2n)+sH)$. Weight each difference by its fair word probability and apply the preceding prime-divisor count and Markov inequality. The $O(n^2)$ choices with $l<m\le n$ cost only a polynomial factor. The diagonal word pairs contribute exactly $2^{-m}$. If $l\ge m$, distinct field points already distinguish polynomials of degree below $m$, including when $l>n$. This proves (3).

For the last consequence count possible nonzero differences directly. There are fewer than $3^m$ signed words of this width. Summing $\binom{D}{l}$ over $l$ gives at most $2^{m-1}$. The total number of prime divisors to exclude is at most $6^m\exp(C n/\ln n)$, including all sources and both operations. At each fixed $\kappa<\ln2/\ln6$ this is a power saving on the dyad. One can even use the changing width $m=\lfloor(n\ln2-C' n/\ln n)/\ln6\rfloor$ with a sufficiently large fixed $C'$. This gives a common prime set for every such fixed $\kappa$.

## How often the original fair word can hit any translate of the exceptional multipliers

Here the probability is for a **single word at the original multiplier**. Put $B(p)=\sqrt p/(\sqrt{\ln p}\ln\ln p)$. Define $D_m$ as the union of $`\{0\}`$, the set of all nonzero multipliers with $K_n(b)\le B(p)$, and the set of all nonzero multipliers where two distinct words of width $m$ agree. Allow $m=0$ to omit the short-word test. There are absolute $`c_*,C_*>0`$ such that on a density-one set of primes, whenever $`g=\ln Y_n(x)/n\le c_*`$ and the order is at least $n$, the following holds simultaneously at all $0\le m\le n$. Put

~~~math
 L_m=\left\lfloor p\,3^{-2m}\exp(-C_*n/\ln n)\right\rfloor .
~~~

Whenever $L_m\ge2$, every arithmetic progression of length $L_m$ and difference $x^n$ contains at most one point of $D_m$. If $Z_n$ is the sum of a fair binary word at $x$, this yields the uniform estimate

~~~math
             \sup_{a\in\mathbb F_p}\Pr(a+Z_n\in D_m)
                        \le \frac{1}{L_m}+\sqrt{2g}.                     \tag{4}
~~~

In particular for every fixed $\kappa<\ln2/(2\ln3)$ with $\kappa>0$, the length at $m=\lfloor\kappa n\rfloor$ is $p^{1-2\kappa\log_2 3-o(1)}$. A hit probability at least $\eta>0$ for even one translate certifies $`\ln Y_n(x)\ge n\min(c_*,\eta^2/8)`$ at sufficiently large retained primes.

To prove the spacing, first use the square-root inverse catalogue. Outside a density-zero set on the dyads, all nonzero $b$ with $K_n(b)\le B(p)$ are roots of reductions of monic polynomials of degree at most $n$ and Mahler measure bounded by an absolute constant $A$. The catalogue size is $\exp(O(n/\ln n))$. The inverse is stated for the floor width and applies since adding a fair bit only decreases collision probability. Add the polynomial $T$ for zero and the at most $3^m$ trimmed monic signed words for the short-collision test. All complex roots on this list have modulus at most $A$ on increasing $A$ to at least two. [Square-root inverse and catalogue](../2026-12-11/four-of-six-consecutive-powers-give-a-multiplier-with-many-binary-sums.md#transfer-from-a-complex-conjugate-to-the-finite-field)

Choose the original rate ceiling $`c_*`$ small enough that $2^{n/(4d)}>2A$ for every marked original source. For each pair of polynomials on the new list take the monic polynomial on the differences between a root of the first and a root of the second. It has degree at most $n^2$ and all roots have modulus at most $2A$. For every positive integer $j<p$ its value at $j\alpha^n$ therefore has nonzero integer norm. The logarithm of its absolute norm is at most $n^2(d\ln(j+2A)+nH)=O(n^4)$. If two points of $D_m$ have difference $j x^n$, then $p$ divides that norm for some pair and source. Across all tested $`j\le 2X\,3^{-2m}\exp(-C_*n/\ln n)`$ the count of possible prime divisors is at most $X\exp(-2n/\ln n)$ on taking $`C_*`$ large, since the list pairs and original source choices cost at most $3^{2m}\exp(O(n/\ln n))$. Taking the union over $m$ proves the spacing.

For the probability estimate put $h=x^n$ and let $P$ be the law of $a+Z_n$. The blocks $b,b+h,\ldots,b+(L_m-1)h$ for $b\in D_m$ are disjoint. On each such block the mass at the first point is at most the average mass plus the sum of the positive successive decreases of $P$ on the block. Summing gives $`P(D_m)\le1/L_m+\|P-P(\cdot-h)\|_{\rm TV}`$. Let $H_j$ be the Shannon entropy in nats of the fair $j$-site word at $x$. The Jensen–Shannon divergence of these two laws is $H_{n+1}-H_n$. Their total variation distance is at most $\sqrt{2(H_{n+1}-H_n)}$ by Pinsker's inequality applied to each law against their equal mixture. The increments $H_{j+1}-H_j$ are decreasing: each is the mutual information between the first bit and the $(j+1)$-site sum, which decreases when one more independent term is added. Therefore $H_{n+1}-H_n\le H_n/n\le g$. This proves (4). [Entropy increments for ordinary powers](ordinary-binary-entropy-from-the-boundary-mean-square-of-an-euler-product.md)

This yields a lower bound for the earlier integral against the logarithm of the level-31 modular unit. In the notation of the entropy comparison, $J_n(b)\ge\lambda H_n(b)/\ln2$ with $\lambda=(30/31)(\ln(1+e^{-1})-(\ln2)/31)>0$ for every nonzero $b$. Set $J_n(0)=0$ for this average. Outside $D_0$ one has $H_n(b)\ge\ln K_n(b)>\ln B(p)$. Consequently

~~~math
 \inf_{a\in\mathbb F_p}\mathbb E\,J_n(a+Z_n)
 \ \ge\ \frac{\lambda}{\ln2}
       \left(1-\sqrt{2g}-L_0^{-1}\right)\ln B(p).
~~~

The average is linear in $n$ for sufficiently small original $g$, uniformly in the translate. At a prescribed pair of nonzero multipliers $u+v=x^n$ or $uv=x^n$, (1) likewise gives $J_n(u)+J_n(v)\ge(\lambda/\ln2)(\ln p-Cn/\ln n)$. Bounding $J_n(x)$ from below at the original multiplier without an additional hypothesis remains open. [Definition and bounds for the modular integral](ordinary-binary-entropy-from-the-boundary-mean-square-of-an-euler-product.md#a-linear-comparison-with-the-level-31-modular-unit)
