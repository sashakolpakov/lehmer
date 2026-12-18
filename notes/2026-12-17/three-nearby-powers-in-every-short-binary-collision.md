# Three nearby powers in every short binary collision

If a nontorsion algebraic unit of degree $`d`$ is a root of a nonzero polynomial with coefficients in $`\{-1,0,1\}`$, then **three occupied exponents lie in an interval of span at most $`20d`$**. Span means the largest exponent minus the smallest. The other terms can occur at arbitrary positions.

For a prime $`p`$ put $`n=\lceil\log_2 p\rceil`$ and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y_n(x)`$ for the number of different sums of subsets of $`1,x,\ldots,x^{n-1}`$. At every eligible prime the following suffices for $`Y_n(x)>\exp(n/55)`$. Find two different subsets with equal sums such that **every three exponents in their symmetric difference span at least $`5n/79`$**. This includes a two-site difference. In particular one collision supported on at most two residue classes modulo any $`b\ge5n/79`$ suffices. Here the row sums can cancel even if each progression individually has distinct sums. [Earlier single-progression bound](ordinary-subset-growth-from-the-rate-on-one-arithmetic-progression.md)

At odd primes, $`Y_n(x)`$ is exactly the number of values of binary polynomials of degree at most $`\lfloor\log_2 p\rfloor`$. By nesting, an upper bound at this width holds at every smaller width. The published equivalence asks, for every $`\varepsilon>0`$, for some $`\delta>0`$ such that there are $`O_\varepsilon(X^\varepsilon)`$ primes up to $`X`$ with an $`x`$ of order at least $`(\log_2p)\log_2\log_2\log_2p`$ and $`Y_n(x)\le p^\delta`$. The test here imposes the lower order threshold $`n`$ and applies separately at each prime where its collision hypothesis holds. [Breuillard and Varjú, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)

## Removing opposite conjugates

Let $`F`$ be the signed polynomial and $`\alpha`$ the given unit. A one-term polynomial cannot vanish at $`\alpha`$, and two terms would make it a root of unity. Write its minimal polynomial as $`Q(T^q)`$ with $`q`$ the largest power of two possible. Set $`y=\alpha^q`$ and $`D=\deg Q=d/q`$. Then $`Q`$ is irreducible and no two of its roots are opposites. A common root of $`Q(T)`$ and $`Q(-T)`$ would make them scalar multiples, and the nonzero constant term would force $`Q`$ to be even.

The extension over $`\mathbb Q(y)`$ has degree $`q`$, so writing $`F(T)=\sum_{r=0}^{q-1}T^rF_r(T^q)`$ gives $`F_r(y)=0`$ for every $`r`$. Choose a nonzero $`F_r`$. It has signed coefficients and at least three terms. Let $`B`$ be the smallest span of three of its exponents. The corresponding original exponents span $`qB`$. It suffices to show $`B\le20D`$.

## The top two terms

List the occupied exponents of $`F_r`$ in decreasing order $`a_0>a_1>\cdots>a_{s-1}`$, and put $`u=a_0-a_1`$. For all available indices $`a_{2j}\le a_0-jB`$ and $`a_{2j+1}\le a_1-jB`$. At an exterior conjugate $`z`$ of $`y`$ put $`S=|z|^B`$ and $`t=|z|^u`$. Divide the relation by its second-highest power. The pairs below the leading two are bounded by a geometric series, giving one fixed choice of sign with

~~~math
                     (S-1)|z^u\pm1|\le1+t .                         \tag{1}
~~~

By Dimitrov's house bound the largest conjugate modulus $`\rho`$ satisfies $`\rho\ge2^{1/(4D)}`$. Suppose $`B>20D`$. At the largest conjugate $`S>32`$, and (1) gives $`\rho^u\le S/(S-2)<16/15`$. Thus $`t<16/15`$ for every exterior conjugate and $`u<2D/5`$ since $`(16/15)^{10}<2`$. [Dimitrov, Theorem 1](https://annals.math.princeton.edu/articles/22975)

For $`a=2,4`$ factor $`z^{au}-1`$ through $`z^u\pm1`$. Then

~~~math
 |z^{au}-1|\le1+t^4,\qquad
 (S-1)|z^{au}-1|\le(1+t)^2(1+t^2).
~~~

Adding and using $`t<16/15`$ gives $`S|z^{au}-1|<12`$. Consequently at all the marked points $`W=z^2,z^4`$ we have

~~~math
                        |W|^{B/4}|W^u-1|\le12 .                     \tag{2}
~~~

At exterior conjugates this uses $`aB/4\le B`$. At all other conjugates the left side is at most two.

## Capacity of a set containing the marked points

Put $`m=B/4+u`$ and cut the plane along the $`u`$ radial segments $`T=\{W:W^u\in[0,1]\}`$. On their exterior take

~~~math
                    \Phi(W)=W(1-W^{-u})^{1/m}
~~~

with the principal branch, normalized by $`\Phi(W)/W\to1`$ at infinity. Its modulus to the power $`m`$ is the left side of (2). On the two sides of each cut the boundary values have arguments $`2\pi j/u\pm\pi/m`$ and modulus at most one. Both endpoints have limiting image zero since $`m>u`$.

Take the radial tree $`K'`$ consisting of these boundary segments and the segments from zero to the images of all marked points outside $`T`$. It has at most $`2D+2u`$ segments of length at most $`12^{1/m}`$. The preimage of its exterior, taken in the exterior of $`T`$ on the sphere, maps properly to the exterior of $`K'`$ because no sequence tending to a cut can have a limiting image there. The target is connected and infinity has a unique simple preimage. The degree count for this proper holomorphic map gives a conformal bijection. Its domain is the exterior of a compact set $`K`$ containing zero and all marked points. Normalization at infinity preserves logarithmic capacity. Dubinin's radial segment inequality gives

~~~math
                       \mathrm{cap}(K)\le
                     12^{1/m}4^{-1/(2D+2u)} .                        \tag{3}
~~~

The square root with constant term one of $`\prod_z(1-z^2s)(1-z^4s)`$ has integral Taylor coefficients by Dimitrov's square-root congruence. It is nonrational. The squares $`z^2`$ are distinct, so if the product were a square its second group of $`D`$ factors would have to match the first. Equality of the multisets would force the maximum moduli $`\rho^2`$ and $`\rho^4`$ to agree. In the coordinate $`s=1/W`$ the series extends as a single-valued holomorphic function to the simply connected exterior of $`K`$, which avoids the branch points and zero. Bertrandias's criterion forces $`\mathrm{cap}(K)\ge1`$. [Dimitrov, Proposition 2.2, Theorem 3 and Corollary 5](https://arxiv.org/pdf/1912.12545) · [Cut construction for general leading factors](../../research/lehmer-mahler-measure/a-factorwise-mahler-gap-for-every-fixed-curve-section.md)

By (3), $`B/4+u\le(2D+2u)\ln12/\ln4`$. Since $`\ln12/\ln4<9/5`$ and $`u<2D/5`$, this gives $`B<(464/25)D<20D`$, a contradiction.

Linear dependence on the degree is necessary in this generality. For $`F(T)=T^{2k}-T^k-1`$, take the positive $`k`$th root of the golden ratio. It is a nontorsion unit of degree $`d\le2k`$, and the only triple has span $`2k\ge d`$. The proved bound gives $`d\ge k/10`$, so these degrees tend to infinity.

## Localization at both ends

There is a triple of span less than $`24d`$ within distance

~~~math
                 24d\big(4+\lceil\log_2(96d)\rceil\big)
~~~

of the largest occupied exponent, and another such triple within the same distance of the smallest. The two triples may coincide. For the top end use the residue class of the largest exponent when passing to $`y`$ above, so its top exponent lifts to the original top. Prove the bound in degree $`D`$ and rescale distances by $`q`$. For the bottom end reverse the polynomial and use $`\alpha^{-1}`$.

In degree $`D`$ put $`B=24D`$ and $`L=B(4+\lceil\log_2(4B)\rceil)`$. Suppose the top interval of span $`L`$ contains no triple of span less than $`B`$. At any exterior conjugate with $`S=|z|^B\ge2`$, the full tail below this interval, divided by the top power, has modulus at most

~~~math
 \delta=\frac{|z|^{-L}}{1-|z|^{-1}}\le2B S^{-L/B}\le S^{-2}.
~~~

Here $`1-2^{-1/B}\ge1/(2B)`$ by concavity. At a largest conjugate $`S\ge64`$, so the top interval must contain a second term. Let $`u`$ be its distance from the top. Pair the terms inside the interval as in (1), and divide the tail by the second power as well. This gives $`|z^u\pm1|\le(1+t)/(S-1)+t\delta`$. At the largest conjugate,

~~~math
 t\le S/(S-2-(S-1)\delta)\le64/61<16/15.
~~~

Thus $`u<2D/5`$ once more. At $`S\ge2`$ the upper bound for $`|z^u\pm1|`$ is at most $`(1+2t)/(S-1)`$. In the proof of (2) we now use $`1+t^4+(1+2t)(1+t)(1+t^2)<17`$. For $`1<S<2`$ the elementary bound $`2(1+t^4)<17`$ suffices. Hence (2) and (3) hold with 17 in place of 12. Since $`\ln17/\ln4<9/4`$, they force $`B<18D+14u<24D`$, a contradiction.

## What one collision proves in the prime field

Put $`g=n^{-1}\ln Y_n(x)`$. If $`g\le1/55`$, the fixed-scale lifting theorem supplies a nontorsion unit of degree $`d<n/316`$ whose minimal polynomial divides every signed relation at $`x`$ on the first $`n`$ sites of coefficient two-norm at most $`e^{12}`$. If every triple in a difference spans at least $`5n/79`$, the sites in even-numbered positions of its sorted list are spaced by at least $`5n/79`$, and so are those in odd-numbered positions. The list therefore contains at most $`2\lceil79/5\rceil=32`$ sites. Its two-norm is at most $`\sqrt{32}`$, so it vanishes at the unit. Two sites cannot give a relation there, and any longer relation must have a triple of span at most $`20d<5n/79`$. This proves the prime-field assertion. [Fixed-scale lifting and the degree bound](ordinary-subset-growth-from-the-rate-on-one-arithmetic-progression.md#one-algebraic-unit-for-every-mask)

For any other liftable signed collision of at least three sites, its smallest triple span $`b`$ gives an observable lower bound $`d\ge b/20`$. Thus one can use $`b/20`$ alongside the degree bound from packing masks in the two-prime test. This lower bound can use any one of the available short collisions. [Two-prime test](two-residual-periods-of-short-collisions-at-the-original-prime.md)

There is a positive result even on a short interval anywhere in the word. For a difference with at least three sites let $`E`$ be its total span and $`s`$ its number of sites. If $`E\le Wb`$ for fixed $`W\ge1`$, one such collision implies $`g\ge c(W)>0`$ at every eligible prime. Indeed $`s\le2(W+1)`$. At sufficiently small $`g`$ the moving lift gives a marked unit with log measure $`H\le g+O(e^{-c/g})`$ and lifts every collision having at most $`e^{c/g}`$ sites for an absolute $`c>0`$. For a lifted collision, shift its lowest site to zero. The coefficient correlation inequality applied at any occupied site gives

~~~math
                 H\ \ge\frac{d}{64Es^2}\ \ge\frac{b}{1280Es^2}.
~~~

This precludes $`g\to0`$ with fixed $`W`$. Quantitatively, along any sequence with $`W\to\infty`$ satisfying the same span condition, $`\liminf W^3g\ge1/160`$. Indeed, on a subsequence with bounded $`W^3g`$ the weight condition holds eventually and the lifting error times $`W^3`$ tends to zero. Then $`EH/d\le20WH=O(W^{-2})`$. In this range the sharper coefficient estimate at equation (6) of the same reference gives $`1/s\le(\sqrt2+o(1))\sqrt{EH/d}`$. Hence $`H\ge(1/2-o(1))d/(Es^2)`$. Use $`d\ge b/20`$, $`E\le Wb`$ and $`s\le2(W+1)`$ to obtain the asserted constant. [Moving lift](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Coefficient correlation inequality and its asymptotic constant](../../research/lehmer-mahler-measure/a-coefficient-correlation-bound-for-every-multiple-of-a-small-measure-factor.md#testing-a-whole-relation-and-its-correlations)

## All words with separated ones

Call a word $`B`$-separated if successive ones occur at positions at least $`B`$ apart. The difference of any two such words has no triple of span less than $`B`$. Hence at $`g\le1/55`$ the sum map is injective on the **entire family** of $`\lceil5n/79\rceil`$-separated words. The two words being compared can have different masks. The number injected for separation $`B\ge1`$ is

~~~math
                 1+\sum_{\substack{k\ge1\\(k-1)B\lt n}}
                        \binom{n-(B-1)(k-1)}{k}.
~~~

For $`k`$ ones, subtract $`0,B-1,\ldots,(k-1)(B-1)`$ from their successive positions. This gives an ordinary $`k`$-subset of a shorter interval and a reversible count.

On a sequence with $`g\to0`$, one can take $`B=\lceil(20+\delta)ng/\ln(1/g)\rceil`$ for any fixed $`\delta>0`$. The difference has $`O(1+\ln(1/g)/g)`$ sites, inside the weight range of the moving lift. Its degree bound is $`d/n\le(1+o(1))g/\ln(1/g)`$, so a lifted difference violates the triple-span theorem.

There is also a reduction with arbitrarily slowly increasing separation. For **any** integer function $`L(n)\to\infty`$ it suffices to prove the uniform growth assertion on inputs where all $`L(n)`$-separated words have distinct sums across the entire family. This may be imposed alongside the large-order and power-progression conditions of the earlier reduction. Indeed, if the uniform assertion fails, for each proposed exponent $`c>0`$ that reduction uses one fixed nontorsion unit of degree $`d`$ and log measure $`H<\min(c,1/5)`$. At all large split primes its reductions have exactly the same equality partition on the original word: a nonzero norm of a signed difference has logarithm at most $`d\ln n+(n-1)H<\ln p`$. At the unit, every difference of two $`L(n)`$-separated words is nonzero once $`L(n)>20d`$ unless the words coincide. Thus the same positive-density witnesses for failure satisfy the stronger restriction. The full uniform exponential bound at the remaining inputs is open. [Positive-density reduction and its order conditions](slow-ordinary-words-with-dissociated-separated-positions.md)
