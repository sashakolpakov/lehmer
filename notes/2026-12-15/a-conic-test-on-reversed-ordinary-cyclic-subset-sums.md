# A conic test on reversed ordinary cyclic subset sums

Let $`p\ge5`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. A word is a polynomial $`W\in\{0,1\}[T]`$ of degree below $`n`$, allowing the zero polynomial. Its reversal in the full window is $`W^*(T)=T^{n-1}W(1/T)`$. Write $`Y`$ for the number of distinct word values at $`x`$, and put

~~~math
 R_x=\{W(x)/W^*(x): W(x)W^*(x)\ne0\}.
~~~

Suppose that $`u,v\in R_x`$ satisfy

~~~math
                 1+u^2+v^2=0,\qquad (u^6,v^6)\ne(1,1).
 \tag{1}
~~~

Then the following bounds hold at the original width.

* On a set of primes of relative density one, uniformly over eligible $`x`$, **$`Y>p^{3/8}`$**. Both words can use all $`n`$ positions.
* At **every** prime, **$`Y>e^{n/55}`$** if the two words representing $`u,v`$ have Hamming weights with product at most $`120`$. In particular, each may have weight ten.
* With unrestricted weights, at every sufficiently large prime the same hit gives $`(\log Y)/n\ge ((\log 2)/4-o(1))(\log\log n)/(\log n)`$. Any fixed upper bound for the weight product gives a positive constant rate.

When $`p\equiv2\pmod3`$, the conic equation alone suffices. In the split case there are just eight points to exclude in the chart $`[1:u:v]`$. Their ordered pair of squares consists of the two distinct primitive cube roots of unity. The earlier nine-point test allows an arbitrary irreducible conic with three specified corner coefficients. Here fixing the conic permits a single point and full-width reversals. [Nine-point conic test](when-nine-points-on-a-conic-force-exponential-binary-growth.md)

## Inversion restricts the possible points

Let $`\alpha\ne0`$ have reciprocal irreducible minimal polynomial over $`\mathbb Q`$. The automorphism $`\sigma`$ of $`\mathbb Q(\alpha)`$ sending $`\alpha`$ to $`\alpha^{-1}`$ takes every defined nonzero ratio $`U=W(\alpha)/W^*(\alpha)`$ to $`U^{-1}`$. Indeed

~~~math
 \sigma(W(\alpha))=\alpha^{-(n-1)}W^*(\alpha),\qquad
 \sigma(W^*(\alpha))=\alpha^{-(n-1)}W(\alpha).
~~~

If $`1+U^2+V^2=0`$ for two such ratios, set $`a=U^2,b=V^2`$. Applying $`\sigma`$ gives $`1+1/a+1/b=0`$. Thus $`a+b=-1`$ and $`ab=1`$. Both solve $`T^2+T+1=0`$. Reduction at any mark with nonzero denominators in characteristic $`p\ge5`$ preserves these identities and their distinctness. Conversely, if (1)'s conic equation holds with $`u^6=v^6=1`$, their squares are cubic roots. Neither square can be one, since the other would equal $`-2`$ and $`(-2)^3=1`$ only in characteristic three. They are therefore the two distinct primitive roots. For $`p\equiv1\pmod3`$ each primitive cube root has two square roots, giving eight ordered pairs.

## Transfer of the whole word at a slow multiplier

On a dyad $`X<p\le2X`$ with $`X`$ a power of two, let $`L=\log X`$ and $`B=(2X)^{3/8}`$. Outside $`o(X/L)`$ primes, every eligible mark with $`Y\le p^{3/8}`$ has a nontorsion algebraic unit source $`\alpha`$, whose monic irreducible polynomial $`P`$ satisfies $`P(x)=0\bmod p`$, $`d=\deg P\le n`$, and $`M(P)<13/10`$. There are at most $`\exp(O(L/\log L))`$ candidate polynomials on the dyad. All the sources of measure below $`13/10`$ are reciprocal by Smyth's bound. [Transfer and measure cutoff at exponent 3/8](the-shortest-bilinear-relation-between-two-slow-prime-multipliers.md#applying-the-finite-calculation-at-primes) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

For each reciprocal source, stop when the number of distinct native word values first exceeds $`B`$, or at width $`n`$ if it never exceeds $`B`$. At the stopping width there are at most $`2B`$ values, as one extra position can at most double the count. From each value choose one word representing it. Remove the prime divisors in the dyad of the norms of all nonzero pair differences. Each log absolute norm is at most $`d\log(2n)+(n-1)\log M(P)`$. The surviving reductions are injective on the stopping endpoints. At a slow mark a crossing would give more than $`B`$ modular endpoints, so the stop reaches the full width without a crossing. [Endpoint sieve](one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve)

For every noncrossing source choose a representative at width $`n`$ for each of its at most $`B`$ endpoints. Two words with the same value at $`\alpha`$ have reversals with the same value there, by the first identity for $`\sigma`$. Representing a word thus represents its reversal at the same time. For two representatives $`W,V`$ define

~~~math
 F_{W,V}=(W^*V^*)^2+(WV^*)^2+(W^*V)^2.
~~~

If $`F_{W,V}(\alpha)\ne0`$, remove prime divisors of its norm in the dyad. Its degree is at most $`4(n-1)`$ and its coefficient one-norm is at most $`3n^4`$. Hence its log absolute norm is at most $`d\log(3n^4)+4(n-1)\log M(P)=O(n\log n)`$. Together the two sieves remove at most

~~~math
           \exp(O(L/\log L))\,O(B^2n\log n/L)=o(X/L)
~~~

primes. At a remaining slow mark any conic equality lifts to $`F_{W,V}(\alpha)=0`$. The numerators and denominators having nonzero reductions are nonzero at $`\alpha`$. The inversion calculation forces both sixth powers to equal one at $`x`$, contradicting (1). Summation over dyads proves the density assertion.

## Sparse words at every prime

If $`\log Y\le n/55`$, the fixed-scale lift at this individual prime supplies a reciprocal unit source with $`d\le(\log p)/12`$ and $`H=\log M(P)<19/1000`$. For any word pair of Hamming weights $`s,t`$, the coefficient one-norm of $`F_{W,V}`$ is $`3s^2t^2`$. Consequently, if its value at the source is nonzero and $`st\le120`$, the log absolute norm is bounded by

~~~math
 d\log(3s^2t^2)+4(n-1)H
 <\left(\frac{\log(43200)}{12}+\frac{0.076}{\log 2}\right)\log p
 <0.9992\log p.
~~~

Here $`n-1<\log_2p`$. Vanishing at $`x`$ would make this nonzero integer norm divisible by $`p`$. Thus the conic equality again lifts and contradicts (1). [All-prime fixed-scale lift and norm bound](when-three-points-on-a-line-force-exponential-cyclic-subset-growth.md#how-far-a-sparse-modular-equality-lifts)

For arbitrary Hamming weights, put $`g=(\log Y)/n`$. Along any sequence of eligible marks with (1) and $`g\to0`$, the varying-scale lift gives a source satisfying

~~~math
 H+\frac dn(z-\log z-C)\le g+Cg^3,\qquad z=\log(1/g).
~~~

It is reciprocal since $`H\to0`$. The inversion argument makes $`F_{W,V}(\alpha)\ne0`$ for every representation of (1), so its norm is divisible by $`p`$. Writing $`J=\log(3s^2t^2)`$ gives

~~~math
 \frac{\log p}{n}\le J\,d/n+4H
 \le (g+Cg^3)\max\{4,J/(z-\log z-C)\}.
~~~

Since $`(\log p)/n\to\log2`$, it follows that $`\log(st)\ge((\log2)/2-o(1))\log(1/g)/g`$. This rules out $`g\to0`$ at bounded weight product. With $`st\le n^2`$, it gives $`g\log n\ge((\log2)/4-o(1))\log(1/g)`$. To obtain the stated full-width rate, it suffices to consider $`g\le(\log\log n)/(\log n)`$, where $`\log(1/g)\ge\log\log n-\log\log\log n`$. [Degree and height at varying scale, equation (1)](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

## Consequence for the square-torus values

Let $`C`$ be the collision probability of two independent fair words and $`D_0`$ the Gaussian collision value at the square torus. Let $`b`$ be the largest number of sites on which all subset sums are distinct. The representative form of Sauer–Shelah gives $`Y\le\sum_{j\le b}\binom nj`$, and conditioning on the remaining bits gives $`C\le2^{-b}`$. For the entropy $`h(t)=-t\log t-(1-t)\log(1-t)`$, use $`h(0.07)<(3/8)\log 2`$ and $`h(1/400)<1/55`$. The density-one result gives $`C\le2^{-0.07n}`$ for all sufficiently large primes, and the sparse result gives $`C\le2^{-n/400}`$ at every prime in its scope. [Rank and collision bounds](the-first-coefficient-of-a-modular-form-for-cyclic-subset-collisions.md#the-coefficient-and-the-subset-count)

The same bounds hold for $`D_0`$ and for every isotropic glued quotient $`A_c`$ of this power list. In fact $`D_0\le C`$, while $`A_c=p^{-1}\sum_s\prod_{j=1}^3w_{sc_j}\le p^{-1}\sum_sw_s=D_0`$, since the weights lie in $`[0,1]`$ and at least one coordinate of $`c`$ is nonzero. This controls every conic direction as soon as one word-ratio pair meets (1). The argument leaves open how often such a pair exists for an arbitrary eligible multiplier. [Square-torus comparison](comparing-the-first-two-shells-and-a-fixed-value-of-the-cyclic-collision-theta-series.md#a-single-algebraic-value-at-the-square-torus) · [Glued theta quotients](the-relative-trace-of-the-cyclic-collision-value-at-the-square-torus.md)

## A family realized on a positive density of primes

Take $`Q_d=1+T+T^d`$, $`Q_d^*=1+T^{d-1}+T^d`$ with $`d=3,4`$, and $`G_d=Q_d^2+2(Q_d^*)^2`$. In each degree $`Q_d,Q_d^*`$ are coprime. A common zero would solve $`T^{d-1}-T=0`$ and none of its roots also solves $`Q_d=0`$. All complex roots of $`G_d`$ are nonzero and off the unit circle. Indeed $`|Q_d|=|Q_d^*|`$ on that circle, whereas a root has $`|Q_d/Q_d^*|=\sqrt 2`$.

The primes splitting completely in the joint splitting field of $`G_3,G_4`$ have positive relative density. Exclude the finitely many primes dividing the leading coefficients, the relevant pair resultants, or the squarefree-part discriminants. On each large dyad further remove primes dividing any $`\operatorname{Res}(G_d,T^k-1)`$ for $`1\le k\le n`$ and $`d=3,4`$. These integers are nonzero and their log absolute values are at most $`(\deg G_d)\log 2+k\log M(G_d)`$. Thus at most $`O(n^2/\log X)`$ primes are further removed per dyad. Every remaining root of either polynomial has order greater than $`n`$. [Chebotarev density theorem, Theorem 3.23](https://jmilne.org/math/CourseNotes/CFTc.pdf#page=173)

Choose $`d\in\{3,4\}`$ of the parity of $`n-1`$ and any root $`x`$ of $`G_d\bmod p`$. Pad $`Q_d`$ centrally by multiplying it by $`T^{(n-1-d)/2}`$. Its full-width ratio $`u`$ has $`u^2=-2`$. A centrally padded constant (odd width) or $`1+T`$ (even width) gives $`v=1`$ because it equals its reversal and is nonzero at this mark. Then $`u^6=-8\ne1`$ at $`p\ge5`$, and the two word weights have product at most six. This realizes the sparse test with three-term words on a set of primes of positive relative density.
