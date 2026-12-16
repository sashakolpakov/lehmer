# Four pencils and additive growth of the full-word reversal ratios

Let $`p\ge5`$ be a prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y`$ for the number of distinct binary subset sums of $`1,x,\ldots,x^{n-1}`$. For a binary word $`W(T)`$ on these sites define its full-width reversal $`W^*(T)=T^{n-1}W(T^{-1})`$. Form the observable set

~~~math
 R=\{W(x)/W^*(x): W(x)W^*(x)\ne0\}\subset\mathbb F_p^\times .
~~~

There is an absolute $`c>0`$ and a set of primes of relative density one with the following property, simultaneously for every eligible multiplier. If $`Y\le p^{3/8}`$, then $`R`$ contains an additive Sidon set of size at least $`cY^{6/11}`$. Thus

~~~math
                         |R+R|\gg Y^{12/11}.
 \tag{1}
~~~

A Sidon set here has distinct sums for all unordered pairs, including pairs with repetitions. In particular, for every fixed $`\eta<1/11`$, the directly checkable condition $`|R+R|\le Y^{1+\eta}`$ implies $`Y>p^{3/8}`$ at all sufficiently large primes in that set. There is also a test using the ratios alone. For every fixed $`\rho>0`$, if

~~~math
                    |R+R|\le(1-\rho)\binom{|R|+1}{2},
~~~

then $`Y>p^{3/8}`$ at all sufficiently large retained primes. A fixed percentage of collisions among unordered pair sums suffices in this sense. Both tests use two ordinary word ratios at a time, with no conic point to specify. We have $`Y\ge n+1`$, by adding one nonzero site at a time until the prime group fills.

At **every** eligible prime there is also a lower bound on the number of ratios themselves,

~~~math
                              |R|\gg Y^{8/15}.
 \tag{2}
~~~

## The four pencils come from two binary positions

Over a field take a nonzero multiplier $`z`$ with $`z^2\ne1`$. Give each word the point $`(W(z),W(z^{-1}))`$ in the affine plane. With the first two bit positions set to zero, write $`A`$ for the resulting points. Adding the first bits restores all points in four translates, so $`|A|\ge Y(z)/4`$, where $`Y(z)`$ counts the distinct first coordinates. Use the four centers

~~~math
             0,\qquad -(1,1),\qquad -(z,z^{-1}),\qquad
                       -(1+z,1+z^{-1}).
~~~

They form a nondegenerate parallelogram, since $`z^{-1}-z\ne0`$. Every displacement from a center to a point of $`A`$ comes from one of the full-width words. The quotient of its first coordinate by its second, when both are nonzero, belongs to $`z^{n-1}R(z)`$. Add the horizontal and vertical directions. Apart from the four centers themselves, $`A`$ is covered by a pencil of at most $`m=|R(z)|+2`$ lines at **each** center.

Over $`\mathbb C`$, the Roche-Newton–Warren four-pencil theorem gives $`|A|\ll m^{11/6}`$. Their proof uses complex Szemerédi–Trotter and explicitly records the same exponent over $`\mathbb C`$. Consequently

~~~math
                        |R(z)|+2\gg Y(z)^{6/11}.
 \tag{3}
~~~

Over $`\mathbb F_p`$ the same four-pencil argument gives $`|A|\ll m^{15/8}`$ if $`m^3\ll p^2`$. To see the size restriction, the projective reduction in that proof obtains a Cartesian grid with side sizes at most $`m`$, and at most $`m^2`$ lines. After removing exceptional rows and the line at infinity, costing $`O(m)`$ points, its incidence lower bound is $`\gg |A|^2/m`$ when $`|A|\gg m^{3/2}`$. The grid can be padded to an $`m\times m`$ grid and the lines to $`m^2`$ lines. The Stevens–de Zeeuw Cartesian incidence bound is then $`O(m^{3/4+1/2+3/2}+m^2)=O(m^{11/4})`$. This gives the asserted exponent. If $`m\gg p^{2/3}`$, use $`Y\le p`$ directly. This proves (2), absorbing the bounded cases into its absolute constant. [Four-pencil theorem and extensions, proof of Theorem 1](https://arxiv.org/pdf/1805.09188#page=7) · [Cartesian incidence theorem, Theorem 4](https://arxiv.org/pdf/1609.06284)

## A Sidon subset at the original prime

Take a nontorsion algebraic unit $`\alpha`$ with reciprocal irreducible minimal polynomial $`P`$. The automorphism $`\sigma:\alpha\mapsto\alpha^{-1}`$ sends every native ratio $`u=W(\alpha)/W^*(\alpha)`$ to $`u^{-1}`$ because the two reversal factors $`\alpha^{-(n-1)}`$ cancel. Suppose $`u+v=w+t=h\ne0`$ for four native ratios. Applying $`\sigma`$ gives $`h/(uv)=h/(wt)`$. The pairs have the same sum and product and hence are the same unordered pair. Selecting at most one of $`u,-u`$ from each sign class discards at most half the ratios and ensures that all pair sums are nonzero. The selected ratios form a Sidon set in characteristic zero. [Reciprocal involution for word ratios](a-conic-test-on-reversed-ordinary-cyclic-subset-sums.md#inversion-restricts-the-possible-points)

Use dyads $`X<p\le2X`$ with $`X`$ a power of two, $`L=\log X`$ and $`B=(2X)^{3/8}`$. Outside $`o(X/L)`$ primes, every eligible mark with $`Y\le p^{3/8}`$ has a reciprocal nontorsion source of degree $`d\le n`$ and $`H=\log M(P)<\log(13/10)`$ in a catalogue of size $`\exp(O(L/\log L))`$. For each source stop at the first binary width with more than $`B`$ distinct native endpoints, or at $`n`$ if there is no crossing. Remove primes dividing a nonzero norm of a difference among representatives at the stop. There are at most $`2B`$ endpoints there, and each nonzero log absolute norm is $`O(n\log n)`$. Hence the removals cost $`X^{3/4+o(1)}`$ primes. On the surviving slow marks a crossing is impossible. The full native endpoint set then maps bijectively to the modular endpoints, including zero. In particular any native nonzero numerator or denominator stays nonzero. [Catalogue and reversal at the full width](a-conic-test-on-reversed-ordinary-cyclic-subset-sums.md#transfer-of-the-whole-word-at-a-slow-multiplier)

For each noncrossing source let $`Y_0\le B`$ be its native endpoint count. Fix one binary representative per ratio. By (3) and selection of signs, we can fix a native Sidon subset of size $`K\asymp Y_0^{6/11}`$, taking at least one point in bounded cases. Make these choices before considering individual primes. Compare the sums belonging to its distinct unordered pairs. Clearing the four word denominators in one comparison gives an integer polynomial of degree at most $`4(n-1)`$ and coefficient one-norm at most $`4n^4`$. Its value at $`\alpha`$ is nonzero by the Sidon property. Its log absolute norm is at most

~~~math
                     d\log(4n^4)+4(n-1)H=O(n\log n).
~~~

Remove the primes on the dyad dividing any of these norms. There are $`O(K^4)\ll B^{24/11}`$ norms per source, for a total of $`X^{9/11+o(1)}=o(X/L)`$ primes. At a remaining slow mark each denominator is nonzero and all the selected unordered pair sums stay distinct. In particular the selected ratios themselves stay distinct, by comparing their doubled sums. Here $`Y=Y_0`$, as proved at the stopping width. This proves (1) and the Sidon assertion after summing over the dyads.

## How many pair sums the entire ratio set can lose

Write $`r=|R|`$ and let $`t`$ count the unordered pairs $`\{u,-u\}\subset R`$. For every fixed $`\epsilon>0`$, on a density-one set of primes and simultaneously for all slow marks,

~~~math
 0\le \binom{r+1}{2}-t+\mathbf{1}_{t>0}-|R+R|
       \ll_{\epsilon} r^4 p^{-1+\epsilon}.                         \tag{4}
~~~

In particular, when $`r\le p^{1/4-\eta}`$ for a fixed $`\eta>0`$, at sufficiently large retained primes distinct unordered pairs can have the same sum only if that sum is zero. Even for larger $`r`$, (4) gives $`|R+R|=(1-o(1))\binom{r+1}{2}`$ uniformly under $`Y\le p^{3/8}`$. Indeed $`r\le Y`$ at these marks, (2) implies $`r\to\infty`$, and any fixed $`\epsilon<1/4`$ gives $`r^2p^{-1+\epsilon}=o(1)`$.

For each noncrossing source choose all its distinct native ratios. Their number $`r_0`$ is at most $`Y_0`$, since $`W(\alpha)`$ determines $`W^*(\alpha)`$ by reciprocity. First remove primes dividing the nonzero norms of the cleared numerators of any sum or difference of two distinct ratios there. This costs $`X^{3/4+o(1)}`$ primes across the catalogue. The full denominator and endpoint checks above imply that the native and modular ratio sets are now in bijection, including their opposite pairs. In particular $`r=r_0`$. The native sumset has exactly $`J=\binom{r+1}{2}-t+\mathbf{1}_{t>0}`$ elements by inversion.

For each source choose one representing pair for each of these $`J`$ native values. For a dyadic prime $`p`$, let $`E_P(p)`$ count distinct unordered pairs of native values for which $`p`$ divides the nonzero norm of the cleared comparison. Each comparison costs $`O(n\log n/L)`$ prime divisors in the dyad, so

~~~math
                    \sum_{X<p\le2X} E_P(p)
                       \ll r^4 n\log n/L .
~~~

Discard only those primes at which $`E_P(p)>r^4X^{-1+\epsilon}`$. By the displayed first moment, the cost across the catalogue is $`X^{1-\epsilon+o(1)}=o(X/L)`$. At any remaining marked root the loss in the cardinality of the sumset is at most $`E_P(p)`$, because a fiber of size $`j`$ loses $`j-1\le\binom j2`$ values. This proves (4). It leaves open the case in which almost every unordered pair gives a different sum.

## How much of the original word can lie among its ratios

Let $`S`$ be the ordinary endpoint set and $`b`$ the largest number of its binary positions on which all subset sums are distinct. At the retained slow marks, uniformly in $`a\in\mathbb F_p`$ and $`h\in\mathbb F_p^\times`$,

~~~math
 |R\cap(a+hS)|\ll Y^{(\log_2 3)/2},\qquad
 \Pr_{W\,\mathrm{fair}}[W(x)\in R]\ll 2^{-b/4}
       \ll \exp\!\left[-c n\left(\frac{\log\log n}{\log n}\right)^3\right].
 \tag{5}
~~~

In particular a proportion of fair words in $`R`$ of at least $`\exp(-n^{1-\eta})`$, for any fixed $`0<\eta<1`$, forces $`Y>p^{3/8}`$ at sufficiently large retained primes.

For the first bound put $`E=R\cap(a+hS)`$. The loss in the number of its unordered pair sums is at most the loss for all of $`R`$. Within $`E`$ the forced zero sums lose at most $`|E|/2`$, and all additional losses together are at most the bound in (4), by restriction of the same comparison fibers. Hence $`|E|^2\ll |S+S|+r^4p^{-1+\epsilon}`$. The ternary word bound gives $`|S+S|\le Y^{\log_2 3}`$. Take $`\epsilon=1/32`$ and use $`r\le Y\le p^{3/8}`$ to absorb the error in this upper bound. [Sharp comparison of binary and ternary endpoints](../../research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md#counting-the-larger-words)

To transfer the probability, compare every noncrossing source endpoint with every native ratio. A comparison of $`W\in S`$ with $`V/V^*`$ clears to $`WV^*-V`$, of degree at most $`2(n-1)`$ and coefficient one-norm at most $`n^2+n`$. The nonzero norms again cost only $`X^{3/4+o(1)}`$ primes. Thus membership of **each word** in $`R`$ agrees with its native membership, preserving the fair law.

In the field $`\mathbb Q(\alpha)`$ write $`R_0`$ for the native ratios. For every nonzero shift $`j`$ there are at most two solutions $`u\in R_0\cap(j+R_0)`$. Indeed $`u\sigma(u)=(u-j)\sigma(u-j)=1`$, so

~~~math
                  \sigma(j)u^2-j\sigma(j)u+j=0 .
~~~

For independent native sums $`A,B`$, any fixed $`c`$, and an independent copy $`B'`$, Cauchy–Schwarz in $`A`$ therefore gives

~~~math
 \Pr(A+B+c\in R_0)^2
 \le\Pr(B=B')+2\max_y\Pr(A=y).
~~~

For the first probability estimate in (5), split the $`b`$ dissociated positions into two equal-sized groups up to one position, conditioning on all other bits. Each group is uniform on its entire subcube of distinct native values. The right side is $`O(2^{-b/2})`$.

For the second estimate the native powers contain a dissociated sublist of size $`\gg n\min(1,\log M(P))`$. The degree is at most $`n`$, so Dobrowolski's bound and bounded-degree finiteness give $`\gg n(\log\log n/\log n)^3`$ sites. Full endpoint injectivity retains every distinct subset sum of this sublist. This proves (5). [Native dissociated positions and the uniform degree estimate](the-multiplicative-diameter-generated-by-ordinary-subset-sums.md)
