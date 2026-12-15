# Full prime coverage from the even and odd subset sums

At an odd prime $`p`$ take $`x\ne0`$ and let $`A_j(x)`$ be the sums of subsets of $`1,x,\ldots,x^{j-1}`$ in $`C_p`$. Write $`Y_j(x)=|A_j(x)|`$, $`n=\lceil\log_2p\rceil`$, $`Y=Y_n(x)`$ and $`g=(\log Y)/n`$. Unsubscripted logarithms are natural. Compute the following integers from the one short count $`Y`$:

~~~math
 m=\min\{k:Y^k\ge p^n\},\quad b=\max\{i:Y^i\le2^n\},\quad B=3^b,
 \qquad M=m+\lceil m/B\rceil,\qquad J=\lfloor M/2\rfloor .
~~~

**It suffices to prove a positive absolute lower bound on $`g`$ for multipliers satisfying the single equality $`Y_M(x)=p`$.** The order of $`x`$ is unrestricted. More specifically it suffices to do so on the smaller set satisfying

~~~math
         2Y_J(x^2)>p,\qquad (p-Y_J(x^2))^{1000 B}\le p^{1000 B-1}.       \tag{1}
~~~

Write $`\gamma=(\log2)\log3`$. The relative extra length beyond $`m`$ is at most $`3e^{-\gamma/g}+1/m`$. At every mark passing (1), every residue has at least $`\max(1,p-2p^{1-1/(1000B)})`$ ordered representations $`a+xb`$ by **distinct pairs of endpoints** $`a,b\in A_J(x^2)`$. The bound comes from intersecting $`A_J(x^2)`$ with a translate of $`-x A_J(x^2)`$. Each such pair uses only the first $`2J`$ sites, through the even and odd positions. In particular (1) implies $`Y_M(x)=p`$.

This is a finite reduction for the uniform gap. The two ingredients used below are an estimate on the growth rate at the squared multiplier and a prime average with equal weight on distinct sums. Earlier pointwise mixing results give full coverage with a relative error at a width expressed using the source height. Here the width is computed from $`Y`$, and the multiplicity in (1) counts endpoints on disjoint sets of sites. [Earlier pointwise estimate](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums) · [Representative sieve and missing residues](near-full-prime-support-after-a-logarithmic-correction-to-the-predicted-width.md#the-fraction-of-missing-residues)

## Transferring both parity classes at this width

For a fixed nontorsion algebraic unit $`\alpha`$ of log measure $`H`$ let $`K_j(\alpha)`$ be its number of distinct algebraic binary sums. Write $`s=\inf_j\log K_j(\alpha)/j`$, which is also the limit by subadditivity. For all sufficiently small $`H>0`$ the all-width support estimate gives, with absolute $`C`$ and $`\sigma=\pi^2/(2e)`$,

~~~math
       H(1-Ce^{-\sigma/H})\le s\le H .
~~~

The upper bound follows by counting a containing embedding box. If a uniform gap fails we may choose a sequence of units with $`H\to0`$ and no torsion quotient between different conjugates. Indeed taking the product within each class of conjugates with torsion quotient preserves the measure. Thus $`\beta=\alpha^2`$ has the same degree and log measure $`2H`$. Its support rate $`s_2`$ satisfies $`s_2\ge2H(1-Ce^{-\sigma/(2H)})`$. [Optimized support estimate](how-many-distinct-subset-sums-survive-at-the-predicted-covering-width.md#the-unconditional-rate-on-the-passing-set) · [Class-product construction](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

Put $`a=\exp(-\gamma/s)`$. As $`H\to0`$, the estimate on $`s`$ gives $`1/s=1/H+o(1)`$. Since $`\gamma<\sigma/2`$, for all sufficiently small such $`H`$ we have $`s_2/(2s)\ge1-a/16`$. Fix one such source before sending $`p`$ to infinity. At every sufficiently large scalar reduction of $`\alpha`$, one has $`Y=K_n(\alpha)`$, because a nonzero signed difference at $`\alpha`$ has norm at most $`n^{\deg\alpha}e^{(n-1)H}<p`$. In particular $`g\ge s`$ and $`g\to s`$. Since $`b=\lfloor\log(2)/g\rfloor`$, eventually $`a\le1/B\le4a`$. Hence throughout each sufficiently large dyad $`X<p\le2X`$ the common width

~~~math
          j=\left\lceil (1+a/8)\frac{\log(2X)}{s_2}\right\rceil
          \quad\text{satisfies}\quad j\le J .
~~~

Indeed $`Js_2/\log p\ge(1+a)s_2/(2g)-O_\alpha(1/\log p)`$, whose lower limit exceeds $`1+a/2`$. The bounded variation of $`\log p`$ in the dyad is absorbed for the fixed $`a>0`$.

At $`\beta`$ put equal weight on its $`K_j(\beta)`$ distinct sums, so that the sum of the squared weights is $`1/K_j(\beta)\le (2X)^{-1-a/8}`$. The containing embedding box has volume $`V\le C_\beta(1+j)^{\deg\beta} e^{2Hj}=o(X^2)`$, since $`(1+a/8)2H/s_2<2`$ for all the chosen small $`H`$. The rectangular additive large sieve bounds the sum of the missing fractions over all primes in the dyad and all scalar roots of $`\beta`$ by $`O_\beta((X^2+V)/K_j(\beta))=O_\beta(X^{1-a/8})`$. This applies simultaneously to every $`x^2`$ coming from a scalar root $`x`$ of $`\alpha`$. Outside $`O_\beta(X^{1-a/16})`$ rational primes every such missing fraction at width $`J`$ is at most $`X^{-a/16}`$. Since $`p\le2X`$ and $`1/B\le4a`$, this is eventually at most $`p^{-1/(1000B)}`$ and less than one half. This proves (1). [Large sieve for equal endpoint weights, equation (4)](near-full-prime-support-after-a-logarithmic-correction-to-the-predicted-width.md#the-fraction-of-missing-residues)

Completely split primes have positive density at the fixed source, so arbitrarily large ones survive this exception bound. If desired the roots can be required to have order greater than $`p^{1/3}`$ by excluding the prime divisors of the norms of $`\alpha^k-1`$ for $`k\le(2X)^{1/3}`$, whose product has log size $`O_\alpha(X^{2/3})`$. Choosing a prime after each successively smaller source gives $`g\to0`$ with (1). This order of the two limits allows the threshold prime to depend on the source.

Conversely, if $`g\to0`$ and $`Y_M(x)=p`$, the order $`r`$ must satisfy $`r/(ng)\to\infty`$. Otherwise along a subsequence with $`r=O(ng)`$, recording how many copies of each power modulo the order occur gives $`\log Y_M(x)\le r\log(1+M/r)=O(ng\log(1/g))=o(\log p)`$. Here $`M=O(n/g)`$, and the upper bound increases with $`r`$. The measured dissociation-rank inverse now gives nontorsion units of log measure $`O(g)`$, since the largest dissociated subset of the $`n`$ powers has size at most $`ng/\log2`$. This proves the claimed equivalences. In the published Theorem 4(c), for every $`\epsilon>0`$ there must exist $`\delta>0`$ such that at most $`O_\epsilon(X^\epsilon)`$ primes $`p\le X`$ admit a multiplier of order at least $`(\log_2 p)\log_2\log_2\log_2p`$ with all its degree-$`j`$ binary counts at most $`p^\delta`$ for $`j\le\log_2p`$. These counts increase with $`j`$, and the largest has exactly $`n`$ positions at an odd prime, so its value is our $`Y_n`$. The present equivalence uses the additional full-coverage test and the measured-rank inverse for the individual multiplier. [Measured-rank inverse](../../research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#the-order-cutoff-in-terms-of-the-rank) · [Breuillard and Varjú, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

## A whole interval of powers with exponential growth

There is also a test confined to a short window at every power it uses. With $`b`$ as above, impose

~~~math
   \big(p-Y_{2n}(x^h)\big)^{200}\le p^{199}
       \quad\text{for every integer }\ 9b/10\le h\le41b/40,\quad h\ge1 .
                                                                        \tag{2}
~~~

Every failure of a uniform gap supplies marks with $`g\to0`$ satisfying **both (1) and (2)**. Conversely, slow marks satisfying even (2) alone imply failure of the gap. In particular at every such power $`h`$ the original $`n`$-site cube at $`x^h`$ already has at least $`\sqrt{p-p^{199/200}}`$ distinct endpoints, since concatenation gives $`Y_{2n}(y)\le Y_n(y)^2`$. Thus it suffices to rule out slow multipliers whose whole indicated interval of powers grows exponentially at the natural width.

To prove the forward implication, keep the sources without torsion quotients. For fixed sufficiently small $`H`$ and then all sufficiently large reducing primes, $`Hb/\log2`$ is arbitrarily close to one as $`H\to0`$, uniformly over the remaining rounding choices. This follows from $`b=\lfloor\log(2)/g\rfloor`$, $`g\to s`$ at the fixed source and $`H/s\to1`$ as $`H\to0`$. Thus for every indicated $`h`$, the log measure $`t=hH`$ of $`\alpha^h`$ is in $`[0.895\log2,1.03\log2]`$. If $`s_h`$ is its native binary support rate, the finite native atom inequality gives $`s_h\ge f(t)=(1-e^{-2t})/2`$. Throughout this interval,

~~~math
       2 f(t)/\log2 > 1+1/50,\qquad
       2(t-f(t))/\log2 < 1-1/50.                                     \tag{3}
~~~

Both $`f(t)`$ and $`t-f(t)`$ increase, so the first comparison uses the lower endpoint and the second uses the upper endpoint. The elementary bounds $`\log2<347/500`$ and $`2^{-179/100}<291/1000`$ suffice for the first comparison. For the second use $`1.08(347/500)+1/4<1`$ and $`2^{-2.06}<1/4`$. [All-width atom inequality](an-explicit-all-prime-bound-for-ordinary-binary-words.md#transfer-from-a-short-collision)

For each candidate $`h`$ apply the same large sieve with $`j=2n`$ at $`\alpha^h`$, keeping both terms of $`(X^2+V)/K_j`$. At this width the first is at most $`O_\alpha(X^{2-2 f(t)/\log2})`$ and the second is $`O_\alpha((1+\log X)^d X^{2(t-f(t))/\log2})`$. In a dyad $`n`$ takes at most two values. At the fixed source all candidate powers lie in a fixed finite interval. Equation (3) gives a total $`O_\alpha(X^{1-1/100})`$ for large $`X`$, after summing over these powers, widths, primes and scalar roots of their minimal polynomials. Markov's inequality omits $`O_\alpha(X^{1-1/200})`$ rational primes so that all remaining fractions missing at width $`2n`$ are at most $`(2X)^{-1/200}`$. The exception for (1) can be removed at the same time. For the converse, if $`g\to0`$ then $`b\to\infty`$ and the interval contains integers. A multiplicative order $`r=O(ng)`$ would give $`\log Y_{2n}(x^h)\le r\log(1+2n/r)=o(\log p)`$ at every power. The inverse theorem again applies.

### Independent targets from one binary word

For each positive integer $`k`$ with $`9b/10\le2k\le41b/40`$, all sufficiently large passing primes satisfy $`A_{4n}(x^k)=C_p`$. Indeed its even and odd subwords both use the set $`A_{2n}(x^{2k})`$ up to a nonzero scaling, and (2) puts more than half of $`C_p`$ in that set. Now reduce binary polynomials of degree less than $`4kn`$ modulo $`T^k-x^k`$ over $`\mathbb F_p`$. Each remainder coefficient uses its own residue class of exponents modulo $`k`$ and ranges independently over $`A_{4n}(x^k)`$. All $`p^k`$ remainders occur.

When $`k\mid p-1`$, take an element $`\omega`$ of order $`k`$. The same statement means that at the $`k`$ multipliers $`x,x\omega,\ldots,x\omega^{k-1}`$, **one common binary word attains any prescribed tuple in $`C_p^k`$**. Indeed the evaluations of a remainder are an invertible Vandermonde transform of its $`k`$ coefficients. For the witnesses above one can require $`k\mid p-1`$ for every relevant $`k`$ at once by choosing primes splitting the corresponding cyclotomic fields as well as the fixed source. The extension is finite at each source. In particular one can take $`k=\lfloor b/2\rfloor`$, which along the hypothetical slow sequence gives $`k\sim(\log2)/(2g)`$ independent target residues at width $`(2+o(1))m`$.

The ratio of the number of bits in the target tuple to the allowed word length is $`k\log_2(p)/(4kn)\to1/4`$. For a small exact illustration take $`p=31`$, $`x=3`$, $`k=3`$ and $`\omega=5`$. Four terms at $`x^6`$ give 16 distinct residues, more than half the field. Each of the three independent coefficients therefore ranges over the whole field in a binary word of width $`24`$. Evaluating this word at $`3,15,13`$ attains all $`31^3=29{,}791`$ triples.

On a shorter relative time scale there is still an unbounded number of independent targets. Put $`k=\max(1,\lfloor\sqrt b\rfloor)`$, $`B_k=3^{\lfloor b/k\rfloor}`$, $`T=m+\lceil m/B_k\rceil`$ and $`j_p=\lfloor T/(2k)\rfloor`$. The witnesses may also satisfy $`2Y_{j_p}(x^{2k})>p`$ and $`k\mid p-1`$. Consequently they attain all of $`C_p^k`$ at $`x,x\omega,\ldots,x\omega^{k-1}`$ with one ordinary word of width $`T=(1+o(1))m`$.

Here $`2kH\to0`$ as the source varies. For each of the finitely many candidate $`k`$ at a fixed source put $`a_k=\exp[-\gamma/(ks)]`$. One has $`1/B_k\ge a_k`$ because $`g\ge s`$. The rate at $`\alpha^{2k}`$ is at least $`2kH(1-Ce^{-\sigma/(2kH)})`$ and hence at least $`2ks(1-a_k/16)`$ for small enough sources, since $`\gamma<\sigma/2`$. The common dyadic width $`\lceil(1+a_k/8)\log(2X)/s_{2k}\rceil`$ is then at most $`j_p`$ for all sufficiently large primes at which this $`k`$ is used. The containing volume is $`X^{(1+a_k/8)2kH/s_{2k}+o(1)}=o(X^2)`$. The proof of (1) gives more than half the field at this width outside $`O_\alpha(X^{1-c_\alpha})`$ primes for some $`c_\alpha>0`$, simultaneously for the fixed source's possible $`k`$. Applying the two-parity argument within each class modulo $`k`$ proves the assertion. Finally $`b/k\to\infty`$ along the slow sequence, so $`1/B_k\to0`$.

## What exact coverage already forces

On a sequence with $`g\to0`$ and $`\limsup g\log n<\gamma`$, one has $`m/B\to0`$, since $`\log m\le\log n+\log(1/g)+O(1)`$ and $`1/B<3e^{-\gamma/g}`$. Thus eventually $`M=m+1`$. Whenever $`Y_M(x)=p`$ this forces $`Y_m(x)\ge p/2`$, as the final bit can at most double the support. Such a sequence passes the test $`n^{\lceil\log_2\log_2(2n)\rceil}Y_m\ge p`$, on which the Gaussian relation-lattice estimate gives $`\liminf g\log n\ge\pi^2/(2e)>\gamma`$. This contradiction proves $`\liminf g\log n\ge(\log2)\log3`$ on the full-coverage test by itself. The source and prime choices can also impose the original two-width test together with (1) and (2), giving the larger constant $`\pi^2/(2e)`$ on their intersection while preserving witnesses of any failure. [Strong two-width test](how-many-distinct-subset-sums-survive-at-the-predicted-covering-width.md) · [Relation-rank estimate (1)](which-expanding-conjugates-are-needed-at-a-slow-two-width-prime.md)

The outstanding inequality is an absolute positive lower bound on $`(\log Y_n)/n`$ under the stated full-coverage test, or under (1) alone.
