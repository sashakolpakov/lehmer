# Additive doubling of every large subset of the original endpoints

Let $`p`$ be prime, $`n=\lceil\log_2 p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have multiplicative order at least $`n`$. Write $`S`$ for the set of binary subset sums of $`1,x,\ldots,x^{n-1}`$ and put $`Y=|S|`$ and $`g=(\log Y)/n`$. For any $`E\subseteq S`$ of size at least two, put

~~~math
 \eta=\frac{\log|E|}{\log Y},\qquad D=\frac{|E+E|}{|E|},\qquad
 J=\frac{|E|^3}{\#\{(a,b,c,d)\in E^4:a+b=c+d\}}.
~~~

There is an absolute $`c>0`$ and a density-one set of primes on which every eligible $`x`$ and every such $`E`$ satisfy

~~~math
 g\ \ge\ c\left(\frac{\log\log(4+K)}{\log(4+K)}\right)^3,
 \qquad K=\frac{\log(2D)}{\eta}\quad\text{or}\quad K=\frac{\log(2J)}{\eta}.       \tag{1}
~~~

For example, a single subset with $`|E|\ge Y^\eta`$ and doubling at most $`D`$ implies exponential growth of the original binary support, with a positive rate depending only on $`\eta,D`$. The subset can be chosen after all the residues have been observed. On any sequence with $`g\to0`$, (1) implies for all sufficiently small $`g`$ that

~~~math
 \min\{\log(2D),\log(2J)\}\ \ge\ \eta\exp\!\left(c_1 g^{-1/3}\log(1/g)\right).    \tag{2}
~~~

These are conditions on arbitrary subsets of distinct endpoints, including subsets accounting for a fixed fraction of the *logarithm* of the support size. For the doubling of the whole endpoint set, more precise all-prime degree bounds are available. [Full-set doubling and degree](how-far-one-ordinary-binary-doubling-lifts-the-digit-alphabet.md#choosing-the-slope-from-the-binary-observations)

## Lifting all pair-sum equalities at once

Fix $`0<\delta<1/\log_2 5`$. On a dyad $`X<p\le2X`$ set $`B=(2X)^\delta`$ and treat each possible width $`n`$ separately. Outside $`o(X/\log X)`$ primes, every eligible $`x`$ with $`Y\le B`$ is marked by a monic irreducible nontorsion unit polynomial $`P`$ of degree $`d<n`$ and bounded $`H=\log M(P)`$. Marking means $`P(x)=0\pmod p`$. The list of possible $`P`$ has size $`\exp(O(\log X/\log\log X))`$. Indeed the inverse fair collision probability at width $`\lfloor\log_2p\rfloor`$ is at most $`Y`$, and $`B`$ lies below the square-root inverse threshold. The totient exclusion for divisors of $`p-1`$ rules out cyclotomic sources at all eligible marks on the retained primes. [Bounded-measure catalogue](../2026-12-11/four-of-six-consecutive-powers-give-a-multiplier-with-many-binary-sums.md#transfer-from-a-complex-conjugate-to-the-finite-field) · [Totient exclusion](the-typical-binary-collision-exponent-at-every-exact-order.md#the-first-moment-within-one-order)

Fix one catalogue polynomial and take a root $`\alpha`$. Write $`S_j(\alpha)`$ for its binary sums at width $`j`$. Stop at the first $`j\le n`$ with $`|S_j(\alpha)|>B`$, or at $`n`$ if there is no crossing. The set $`S_j(\alpha)`$ has size at most $`2B`$. All native differences of two pair sums belong to $`2S_j(\alpha)-2S_j(\alpha)`$, a translate of $`4S_j(\alpha)`$ by central symmetry. The sharp digit comparison therefore bounds the number of distinct differences by $`(2B)^{\log_2 5}`$. Represent each nonzero difference by one polynomial $`V`$ of degree below $`j`$ and coefficient height at most two. Its absolute norm is a positive integer with logarithm at most $`d\log(2n)+(n-1)H`$. Only $`O(\log n)`$ primes in the dyad can divide it. [Sharp digit comparison](../../research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md#counting-the-larger-words) · [Stopping the native binary count](one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve)

Across the catalogue these norm deletions cost at most $`X^{\delta\log_2 5+o(1)}`$ primes. At every surviving mark reduction preserves every pair-sum equality on the stopping set, including every binary-endpoint equality by adjoining zero. Thus $`Y\le B`$ excludes a crossing, and reduction is a bijection from $`S_n(\alpha)`$ to $`S`$, preserving pair-sum equalities in both directions. Every subset $`E`$ now has a bijective lift $`\widetilde E`$ with the same doubling and additive energy. Summing dyadically gives relative prime density one. For the rest of the proof fix, for example, $`\delta=1/3`$.

## Packing a subset of small additive doubling

In the additive group $`\mathbb Z[\alpha]\simeq\mathbb Z^d`$, the weak polynomial Freiman–Ruzsa theorem gives a subset $`F\subseteq\widetilde E`$ with $`|\widetilde E|\le (2D)^{C}|F|`$ and rational affine dimension $`r\le C\log(2D)`$ for an absolute $`C`$. The same conclusion with $`J`$ in place of $`D`$ follows by first applying the polynomial Balog–Szemerédi–Gowers theorem. Its subset has size at least $`(2J)^{-O(1)}|\widetilde E|`$ and difference-set ratio at most $`(2J)^{O(1)}`$, hence also sumset ratio at most $`(2J)^{O(1)}`$ by the Ruzsa sum-difference inequality. [Gowers–Green–Manners–Tao, Theorem 1.3](https://arxiv.org/pdf/2311.05762#page=2) · [Reiher–Schoen, quantitative Balog–Szemerédi–Gowers theorem](https://arxiv.org/abs/2308.10245)

Use one real coordinate for each real embedding $`\sigma`$ and one complex coordinate for each conjugate pair. Scale each by $`\max(1,|\sigma\alpha|)^{-(n-1)}`$ and use the maximum of the resulting absolute values as a real norm. Every native binary endpoint has norm at most $`n`$. Any nonzero algebraic integer in $`\mathbb Z[\alpha]`$ has scaled norm at least $`u=\exp(-(n-1)H/d)`$, since its unscaled field norm has absolute value at least one, counting complex absolute values twice. Fix $`f_0\in F`$. The real span of $`F-f_0`$ has dimension $`r`$ by invertibility of the real Minkowski embedding on the power basis. The open balls centered at the points of $`F-f_0`$ of radius $`u/2`$ in this span are disjoint, and all fit in the ball of radius $`2n+u/2`$. Volume comparison gives $`|F|\le (1+4n/u)^r`$, including the singleton case. Consequently

~~~math
 \log |E|\ \le\ C'\log(2Q)\left(1+\log(2n)+\frac{nH}{d}\right),\qquad Q\in\{D,J\}.       \tag{3}
~~~

## Removing the source degree

If $`Y>B`$, then $`g`$ is bounded below by an absolute positive constant for the chosen $`\delta`$, which suffices for (1). At $`Y\le B`$, the native support is exactly $`Y`$. The native dissociation bound gives $`g\gg\min(1,H)`$ at every width, by taking binary subsums of a dissociated sublist. We may therefore assume $`g`$ is below an absolute threshold and $`H\ll g`$. For $`t\ge 0`$ put $`f(t)=(\log\log(4+t)/\log(4+t))^3`$. Dobrowolski's degree bound, with bounded-degree finiteness for the remaining degrees, gives $`H\gg f(d)`$. Since $`d<n`$ and $`f`$ is eventually decreasing, $`g\gg f(n)`$. [Native dissociation](../../research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md#erasing-positions-from-prescribed-supports) · [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

Substituting $`\log|E|=\eta ng`$ and $`H\ll g`$ in (3) gives

~~~math
 K\ \gg\ \min\!\left(d,\frac{ng}{\log(2n)}\right).
~~~

If the minimum is $`d`$, then $`d\ll K`$ and $`g\gg f(d)\gg f(K)`$. Otherwise $`K\gg ng/\log(2n)\gg n/\log^4(2n)`$ and hence $`K\ge\sqrt n`$ for sufficiently large $`n`$. In that case $`f(K)\ll f(n)`$, giving (1) again. For (2), write $`v=\log(4+K)`$. As $`g\to0`$, (1) forces $`v\to\infty`$ and $`v/\log v\gg g^{-1/3}`$. First $`v\gg g^{-1/3}`$ and then $`v\gg g^{-1/3}\log(1/g)`$. Exponentiation and adjustment of the absolute constant prove (2).

## A range at every sufficiently large prime

Fix $`0<\epsilon<2`$. The conclusions also hold at every sufficiently large prime whenever

~~~math
              g\log n\le (2-\epsilon)(\log 2)^2.                         \tag{4}
~~~

Indeed $`\log|2S|\le (\log_2 3)ng`$. Since $`(\log p)/n\to\log 2`$, (4) implies, for some $`\epsilon'>0`$ depending on $`\epsilon`$,

~~~math
 \frac{\log|2S|}{\log p}\le (1-\epsilon')\frac{\log3}{\log3+\tfrac12\log n}.
~~~

The all-prime resultant criterion at digit cap two now produces an irreducible marked factor $`P`$ of degree $`d=O(n/\log n)`$ and lifts every ternary-digit equality at the original width. These include all binary pair-sum equalities. Since $`Y<2^n`$, a nonzero binary difference vanishes at $`x`$ and is divisible by $`P`$. Removing initial zero coefficients gives a signed polynomial with leading and constant coefficients of absolute value one. Its primitive factor $`P`$ is a unit polynomial and can be taken monic. If $`P`$ were cyclotomic of conductor $`m`$, then $`\varphi(m)=d`$, whence $`m\ll d\log\log(3d)=o(n)`$ by the standard totient lower bound. Since the order of $`x`$ would divide $`m`$, eligibility excludes this case. We therefore have the nontorsion model needed for (3), and the rest of the proof applies verbatim. [All-prime resultant criterion (1) and degree estimate](../../research/lehmer-mahler-measure/exact-word-relations-from-a-reflected-resultant-bound.md#an-auxiliary-alphabet-at-the-same-multiplier)

The unconditional estimate allows every large subset to have growing doubling and decreasing normalized additive energy. A uniform positive lower bound on $`g`$ still requires control in that case.
