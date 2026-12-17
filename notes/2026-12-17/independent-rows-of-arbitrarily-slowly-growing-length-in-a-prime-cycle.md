# Independent rows of arbitrarily slowly growing length in a prime cycle

Let $`S_m(z)`$ be the sums of subsets of $`1,z,\ldots,z^{m-1}`$ in $`\mathbb F_p`$ and $`Y_m(z)=|S_m(z)|`$. The question is whether $`Y_n(z)\ge e^{cn}`$ for some absolute $`c>0`$, every sufficiently large prime and every $`z`$ of order at least $`n=\lceil\log_2p\rceil`$. It suffices to test inputs at which the full binary word splits exactly into independent rows. Their length can grow as slowly as prescribed.

## The finite group test

Choose any integer function $`k=k(n)\to\infty`$ with $`k\le n^{1/3}`$. At each sufficiently large integer width $`n`$, choose the following numbers before the prime field,

~~~math
 b=\text{least prime at least }n^{1/100},\qquad
 s=\text{least prime at least }n/(bk),\qquad
 u=bs,\qquad C=\lfloor e^{\sqrt k}\rfloor .
~~~

Eventually $`b,s`$ are distinct odd primes and $`n/k\le u\le(2+o(1))n/k`$ by Bertrand's postulate. Write $`m=\lfloor n/u\rfloor`$ and $`t=n-um`$, so $`m\asymp k`$. For primes $`2^{n-1}<p<2^n`$ with $`2b^2\mid p-1`$ and $`s\nmid p-1`$, consider $`(2b^2)`$th powers $`x`$ of order $`R>p^{1/2+1/\sqrt n}`$. There are exactly $`b`$ solutions of $`y^u=x`$. Every solution is a $`(2b)`$th power. At least $`b-1`$ have the same exact order $`bR`$.

Test only fibers where, at every member $`y`$, the following equivalence holds for all integers $`|v_i|\le C`$. Both sides are in $`\mathbb F_p`$.

~~~math
 \sum_{i=0}^{n-1} v_i y^i=0
 \quad\Longleftrightarrow\quad
 \sum_{\substack{j\ge0\\ r+uj\lt n}}v_{r+uj}x^j=0
 \quad\text{for every }0\le r\lt u .
 \tag{1}
~~~

In particular the full endpoint count is identical at every member and equals

~~~math
                    Y_n(y)=Y_m(x)^{u-t}Y_{m+1}(x)^t .
 \tag{2}
~~~

The map from row endpoints to their sum weighted by $`1,y,\ldots,y^{u-1}`$ is onto. Binary differences in (1) make it injective. Also $`Y_m\le Y_{m+1}\le2Y_m`$, so the two log rates $`\ln Y_n(y)/n`$ and $`\ln Y_m(x)/m`$ differ by $`O(1/m)`$.

**Reduction.** The full positive-exponent assertion is equivalent to existence of $`c>0`$ such that, on an unbounded sequence of widths $`n`$, every fiber satisfying (1) has $`Y_n(y)\ge e^{cn}`$ after deletion of a fraction $`o(n^{-1/25})`$ of the primes in each tested interval. The widths can also be prescribed in advance. It suffices to test one member of each such fiber. One may further restrict to fibers where no member has a nonzero polynomial relation of degree below $`a=\lfloor\log_2 n\rfloor`$ and coefficient magnitudes at most $`a^6`$.

On every sequence of fibers satisfying (1) with widths tending to infinity, there is already the unconditional estimate

~~~math
 \liminf_{n\to\infty}
 \left(\frac{\ln k}{\ln\ln k}\right)^3\frac{\ln Y_n(y)}{n}
 \ \ge\ \frac94 .
 \tag{3}
~~~

The constant may be replaced by the lower limit of $`(\ln d/\ln\ln d)^3\ln M(\alpha)`$ over nontorsion algebraic units of degrees $`d`$ tending to infinity. In (3) the logarithms use the chosen row scale, for example $`k=\lceil\ln\ln n\rceil`$. A constant positive lower bound for the unnormalized rate on this restricted family remains open.

## Finding the prime and the fiber at the prescribed width

Fix a nontorsion unit $`\alpha`$ of degree $`d`$ with $`H=\ln M(\alpha)<\ln2`$ and minimal polynomial $`P`$. At every sufficiently large $`n`$ we shall construct such a fiber, with $`x`$ a reduction of $`\alpha`$, at a proportion $`\gg_\alpha n^{-1/25}`$ of the primes in the interval.

Take a fixed normal field $`F/\mathbb Q`$ containing $`\alpha`$, put $`M=2b^2`$ and let $`E=F(\zeta_M,\alpha^{1/M})`$. The extension is normal over $`F`$ and $`D=[E:\mathbb Q]\ll_F b^4`$. Its log discriminant is $`O_\alpha(D\ln(2D))`$. Indeed the products of a fixed integral rational basis of $`F`$ with powers of the two generators of exponents below $`M`$ span $`E`$. They are integral with bounded archimedean conjugates. Hadamard's inequality on a basis subset gives the bound. Only primes dividing $`2b\,\mathrm{disc}(F)`$ can ramify, by the discriminants of $`T^M-1`$ and $`T^M-\alpha`$ and the unit condition.

Write $`X=2^{n-1}`$. Apply the effective prime ideal theorem to the trivial extension $`E/E`$ at $`X`$ and $`2X`$. Its relative error tends to zero since $`\ln|\mathrm{disc}(E)|+D\ln D=o(n)`$. An exceptional zero with $`1-\beta\ge1/(16\ln|\mathrm{disc}(E)|)`$ satisfies $`(1-\beta)\ln X\to\infty`$. Any closer exceptional zero descends by Stark's lemma for the normal tower $`\mathbb Q\subset F\subset E`$ to a quadratic subfield. Its conductor $`f`$ is $`O_F(b)`$ since the odd part is squarefree with ramified primes dividing $`2b\,\mathrm{disc}(F)`$ and the two-part is at most eight. The effective bound (1-4) of Thorner and Zaman in degree two gives $`(1-\beta)^{-1}\ll\sqrt f+\ln(2f)`$, so the exceptional logarithmic integral is negligible. Subtraction gives $`(1+o(1))X/\ln X`$ prime ideals in the interval. [Thorner and Zaman, Theorem 1.1 and (1-4)](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf) · [Stark's Lemma 10 for almost-normal fields](https://gaati.org/zykin/zykin/2005_BS.pdf#page=4)

At most $`D\sqrt{2X}`$ of these ideals have residue degree greater than one. Each rational prime accounts for at most $`D`$ ideals. Thus a fraction $`\gg_\alpha b^{-4}`$ of rational primes have $`M\mid p-1`$ and give an $`M`$th power $`x`$ reducing $`\alpha`$. Brun–Titchmarsh bounds the proportion congruent to one modulo $`s`$ by $`O(1/s)=o(b^{-4})`$, since $`s\gg n^{2/3-1/100}`$. At the remaining primes the $`s`$th power map is bijective. In cyclic exponent coordinates the exponent $`j`$ of any solution $`y`$ satisfies $`sj\equiv2b h\bmod((p-1)/b)`$ for some integer $`h`$. Hence $`2b\mid j`$. Taking a $`b`$th root of an element of order $`R`$ gives order $`bR`$ except for at most one root of order $`R`$ when $`b\nmid R`$. The inverse $`s`$th power map preserves order. [Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)

Put $`V=\sqrt X/n`$ and $`Z=(2X)^{1/2+1/\sqrt n}`$. A prime admitting a reduction of $`\alpha`$ of order at most $`V`$ divides the product of the nonzero norms of $`\alpha^j-1`$ through that index. Its log absolute value is $`O_\alpha(V+V^2)`$, so the deleted proportion is $`O_\alpha(n^{-2})`$. Orders in $`(V,Z]`$ give a divisor of $`p-1`$ in this interval. Here $`V\le\sqrt{2X}`$, $`2V\le Z\le V^2`$ eventually and $`v=\ln(Z/V)/\ln V\asymp n^{-1/2}`$. Ford's Theorems 1(v) and 6 bound the relative proportion removed by

~~~math
 O\!\left(\frac{v^{\delta_F}}{(\ln(2/v))^{3/2}}\right)=o(n^{-1/25}),
 \qquad \delta_F=1-\frac{1+\ln\ln2}{\ln2}>\frac{2}{25}.
~~~

Thus a fraction $`\gg_\alpha n^{-1/25}`$ remains. [Ford's divisor and shifted-prime estimates](https://arxiv.org/pdf/math/0401223#page=5)

## Counting distinct relations across the rows

For all sufficiently large $`n`$, $`P(T^u)`$ is irreducible. The unit $`\alpha`$ can be a $`q`$th power in $`K=\mathbb Q(\alpha)`$ for only finitely many primes $`q`$. Such a root would be a unit of degree $`d`$ and log measure $`H/q`$, while bounded degree and measure give a finite coefficient box. The two prime factors of $`u`$ tend to infinity and $`u`$ is odd. Apply the binomial criterion over $`K`$ and the degree tower. A root $`\gamma`$ with $`\gamma^u=\alpha`$ has degree $`du`$, log measure $`H`$, and its first $`u`$ powers are linearly independent over $`K`$. [Capelli's criteria, Theorems 8.1 and 8.2](https://arxiv.org/pdf/0904.3057#page=27)

Count the **distinct nonzero values** $`W(\gamma)`$ with $`\deg W<n`$ and coefficient magnitudes at most $`C`$. A row of $`j`$ positions takes at most $`e^{(j-1)H}(C_0 Cj)^d`$ values at $`\alpha`$, with $`C_0`$ absolute. At a conjugate $`z`$ the modulus is at most $`Cj\max(1,|z|^{j-1})`$. Partition the real coordinates, including both coordinates of each complex place, into intervals of length $`1/3`$. Two distinct integral endpoints in one cell would have a nonzero integer norm of modulus below one. Multiplying the row bounds gives at most

~~~math
             \exp\!\left(nH+O(du\ln(2Ck))\right)
                 =\exp\!\left(nH+o_\alpha(n)\right)
 \tag{4}
~~~

values, since $`u\asymp n/k`$ and $`\ln(2Ck)=O(\sqrt k+\ln(2k))`$. Each nonzero value has log absolute norm at most $`du\ln(nC)+(n-1)H=O_\alpha(n\ln(2n))`$. It excludes at most $`O_\alpha(\ln(2n))`$ primes in the interval. As $`H<\ln2`$, (4) therefore removes $`o(n^{-1/25}X/\ln X)`$ primes. This is where one may let $`k`$ diverge arbitrarily slowly.

For every remaining prime and every $`y^u=x`$, evaluation at $`y`$ factors through $`\mathbb Z[\gamma]`$ since $`P(y^u)=0`$. A return $`W(y)=0`$ implies $`W(\gamma)=0`$, as otherwise $`p`$ divides a norm just excluded. Independence over $`K`$ forces every row to vanish at $`\alpha`$, hence at $`x`$. The converse of (1) follows by substitution.

The optional short-relation condition costs another $`o(n^{-1/25}X/\ln X)`$ primes. There are at most $`(2a^6+1)^a`$ short polynomials. Every nonzero one is nonzero at $`\gamma`$ since $`a<du`$, and each log norm is $`O_\alpha(n\ln(2n))`$. On those primes the proportion of frequencies with $`|\sum_{j<a}e^{2\pi i\xi y^j/p}|\ge a-1`$ equals $`(1+O(1/a))`$ times its value for $`a`$ independent uniform phases at every member $`y`$. For the base $`x`$ at that same prime the proportion is at least $`\exp(-(a-1)H-O_\alpha(\ln a))`$. The first estimate uses agreement of short Fourier modes and smoothing, the second the conjugate ellipsoid at $`\alpha`$. [Short Fourier comparison](../2026-12-16/independent-short-fourier-phases-at-unusually-slow-binary-multipliers.md#keeping-the-relative-error-at-a-rare-boundary-event) · [Phase ellipsoid](../2026-12-14/the-degree-and-measure-cost-of-a-near-maximal-frequency-count.md#a-lower-bound-from-any-marked-unit-polynomial)

## Passing back to the exponential bound

The full assertion implies the test. Conversely, failure of the full assertion gives a sequence with $`\ln Y_n/n\to0`$, so the all-prime inverse theorem supplies nontorsion units of arbitrarily small log measure. For any proposed $`c>0`$ fix one with $`H<\min(c,\ln2)`$. By (2) and the embedding bound at $`\alpha`$, all $`b`$ readings at every constructed prime have

~~~math
                     \ln Y_n(y)\le nH+O_\alpha(u\ln(2k))\lt cn
~~~

at every sufficiently large $`n`$. The allowed deletion cannot remove all such primes on any unbounded sequence of widths. [All-prime inverse estimate, (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

For (3), use (2) and $`(\ln k/\ln\ln k)^3/k\to0`$. It suffices to consider sequences where the normalized rate is bounded, so $`\ln Y_m(x)/m\to0`$. A nontrivial binary collision at width $`m`$ gives a trimmed monic signed polynomial with unit constant. Choose an irreducible factor marking $`x`$. Its degree $`d'\le m`$ and log measure $`H'\le(\ln m)/2`$ follow from Parseval and Jensen. An order above $`p^{1/2}`$ excludes a cyclotomic factor, since $`\varphi(t)\ge\sqrt{t/2}`$ and the order of a reduction divides the order of the root of unity. Every binary equality at $`x`$ at width $`m`$ lifts to the chosen unit. Otherwise the log absolute value of a nonzero norm divisible by $`p`$ would be at most $`d'\ln m+mH'=O(m\ln m)<\ln p`$. Thus $`Y_m(x)`$ equals the native count. Its log rate is at least $`I(H')`$ by the largest-atom bound, where $`I`$ is increasing, positive on the positive axis and satisfies $`I(h)/h\to1`$ at zero. Hence $`H'\to0`$ and $`d'\to\infty`$. Apply the definition of the arithmetic lower limit, eventual monotonicity of $`(\ln t/\ln\ln t)^3`$, and $`\ln m/\ln k\to1`$. This gives (3). [Native largest-atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Louboutin's constant as recorded by Voutier](https://arxiv.org/pdf/1211.3110#page=2)

## The improved constant from the size of a digit box

The cap in (1) raises the constant $`9/4`$ in (3) to **18**. More generally the constant is at least eight times the arithmetic lower limit specified after (3). For an exponential cap the same argument gives a positive ordinary binary exponent.

To see the improvement it suffices as above to consider slow binary rows. Let $`P`$ be the marked factor of a nontrivial binary collision in the short row, of degree $`d'\le m`$ and log measure $`H'\le(\ln m)/2`$. For every integer $`1\le B\le C`$ with $`d'\ln(d'B)+(d'-1)H'<\ln p`$, the first $`d'`$ sites in that row distinguish all digit vectors in $`[0,B]^{d'}`$. Indeed a nonzero difference polynomial of degree below $`d'`$ cannot vanish at a root of $`P`$, and its nonzero integral norm has modulus below $`p`$. Apply (1) to these digit differences in all $`u`$ rows. They distinguish all $`(B+1)^{ud'}`$ tuples in the prime field. Thus

~~~math
                    d'\le\frac{\ln p}{u\ln(B+1)}.                        \tag{5}
~~~

For $`B=\lfloor e^{\sqrt k}\rfloor`$, the norm condition holds uniformly because $`k\le n^{1/3}`$ and its left side is $`O(k^{3/2}+k\ln k)=o(n)`$. Also $`n/u\le k`$. Hence $`d'\le(\ln2+o(1))\sqrt k`$. In the last step of the preceding proof let $`F(v)=(\ln v/\ln\ln v)^3`$. Now $`F(k)/F(d')\ge8-o(1)`$ by eventual monotonicity and the degree bound. This proves the factor of eight.

At any sequence of fibers satisfying (1) with $`C\ge e^{\delta m}`$ for fixed $`\delta>0`$, take $`B=\lfloor e^{\delta m}\rfloor`$. The norm cost is $`O_\delta(m^2+m\ln m)=o(n)`$. Equation (5) gives $`d'\le(1+o(1))(\ln2)/\delta`$, since $`n/u<m+1`$. If the ordinary rates had a subsequence tending to zero, native transfer and the largest-atom estimate in the preceding proof would give $`H'\to0`$ at these bounded degrees. Bounded-degree finiteness rules this out. Thus such fibers have a positive lower rate depending only on $`\delta`$, including when the first short row has all its binary words distinct, in which case (2) gives rate $`\ln2+O(1/m)`$. This proves exponential growth in the entire exponential-cap range. The cap $`e^{\sqrt k}`$ in the equivalent unrestricted test still gives a rate tending to zero in its unconditional lower estimate.

For a fixed source the exponential cap has a sharp threshold. Fix $`\alpha`$ as in the prime construction, with degree $`d`$ and $`H<\ln2`$. Maximize the integer cap $`C`$ in (1) over the dyad and fibers in the finite group test with $`P(x)=0`$, where $`P`$ is its minimal polynomial. Call this maximum $`C_n(\alpha)`$. Then

~~~math
       \lim_{n\to\infty}\frac{u}{n}\ln(1+C_n(\alpha))
                              =\frac{\ln2-H}{d}.
~~~

For the lower bound use $`C=\lfloor\exp(\delta n/u)\rfloor`$ with fixed $`0<\delta<(\ln2-H)/d`$. The row embedding count in (4), before its error is absorbed, is at most $`\exp(n(H+d\delta)+O_\alpha(u\ln(2k)))`$. This still leaves exponential room in the prime sieve. The log norm per excluded value is at most $`du\ln(nC)+(n-1)H=O_\alpha(n\ln(2n))`$. Thus a proportion $`\gg_\alpha n^{-1/25}`$ of the original dyad realizes the cap, with the same high-order cosets.

For the upper bound test the same formula for $`C`$ at any fixed $`\delta>(\ln2-H)/d`$. Native width-$`j`$ words with digits between zero and $`C`$ have at least $`(C-\|P\|_1-2)^d M(P)^{j-d}`$ distinct endpoints for $`j\ge d`$ and large $`C`$, by the rounded zonotope and shift-determinant estimate. For both $`j=m,m+1`$ these endpoints stay distinct at every marked $`x`$, since a nonzero row difference has log norm at most $`d\ln(Cj)+(j-1)H=o(\ln p)`$. If (1) held, multiplying the counts on the $`u`$ rows would put $`\exp(n(H+d\delta)-o_\alpha(n))>p`$ distinct residues in the field. It therefore fails at this cap and at every larger cap. [Native digit volume and Gram determinant](../2026-12-15/isolating-the-least-unit-measure-through-a-degree-by-shortening-the-prime-word.md#native-volume-and-reduction-including-nonmonic-sources)
