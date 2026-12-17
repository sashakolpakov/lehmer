# The support gain from wide digit sums on a fifth-power row

Let $`S_j(z)`$ be the set of all $`\sum_{i=0}^{j-1}e_i z^i`$ with $`e_i\in\{0,1\}`$, and write $`Y_j(z)=|S_j(z)|`$. For a positive integer $`m`$ put $`K_m=|mS_j(z^k)|`$, so $`K_m`$ counts distinct sums on that row with digits $`0,\ldots,m`$. Write $`K=K_1`$. Work in a field and take $`z\ne0`$, $`k\ge2`$, $`j=\lfloor n/k\rfloor\ge1`$.

**Finite-group inequality.** At every prime, for every nonzero multiplier, and also in characteristic zero,

~~~math
 Y_n(z)\ \ge\ K^{1-w}K_m^w,\qquad
 w=1-(1-1/m)^{k-1}.                                               \tag{1}
~~~

For example, if all ternary sums on the fifth-power row are distinct, then $`Y_n(z)\ge(2^{1/16}3^{15/16})^j`$. At the prime width $`n=\lceil\log_2 p\rceil`$ this gives a lower exponent of $`(1+15\log_2 3)/80-O(1/n)`$ in base $`p`$. With collisions, the same inequality uses the actual ternary count. In particular, if $`K=2^j\exp(-o(j))`$ and $`K_2\ge(2+\delta)^j`$ for fixed $`\delta>0`$, it improves the original binary exponent by a positive constant above $`1/5`$.

To prove (1), put $`A=S_j(z^k)`$ and $`X_r=\sum_{i=0}^{r-1}z^i A`$ for $`1\le r\le k`$. The rows use disjoint sites, so $`X_k\subseteq S_n(z)`$. Plünnecke's inequality with base $`X_r`$ and increment $`z^r A`$ gives $`K_m\le |X_r|(|X_{r+1}|/|X_r|)^m`$. Indeed a nonempty subset of the base achieves this expansion bound for $`m`$ additions and its sum contains a translate of $`m z^r A`$. Thus $`\ln |X_{r+1}|\ge (1-1/m)\ln|X_r|+(\ln K_m)/m`$. Iterating from $`|X_1|=K`$ proves (1). [Petridis, Plünnecke-type estimates](https://arxiv.org/abs/1101.3507)

There is also a test allowing arbitrary collisions on the binary row. The cube alphabet inequality gives $`K_m\le K^{\log_2(m+1)}`$. Substituting this in (1) yields

~~~math
 Y_n(z)\ge K_m^\gamma,\qquad
 \gamma=1-(1-1/m)^{k-1}\left(1-\frac1{\log_2(m+1)}\right).
~~~

At $`k=5`$ and $`m=2`$, $`\gamma=(15+\log_3 2)/16`$. Thus it suffices to prove $`K_2\ge p^{1/(5\gamma)}`$ to obtain $`Y_n(x)\ge p^{1/5}`$ at the same prime. Every smaller original word forces at least $`3^j/p^{1/(5\gamma)}`$ ternary representations per occupied endpoint on average. The argument also applies to $`k`$ disjoint consecutive length-$`j`$ blocks, by taking $`A=S_j(z)`$ and using $`z^{rj}`$ for their scalings. [Sharp comparison of digit alphabets](../../research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md) · [Earlier iteration with variable alphabets](../2026-12-16/how-many-disjoint-binary-blocks-match-a-larger-digit-alphabet.md#comparing-arbitrary-dilates-of-a-binary-box)

### Quantifiers for the ternary formulation

At an odd prime take $`n=\lceil\log_2 p\rceil`$ and $`j=\lfloor n/5\rfloor`$. Define $`K_2(p,x)`$ using exactly those $`j`$ powers of $`x^5`$ and digits $`0,1,2`$. Conversely to the last lower bound for the binary word, splitting its first $`5j`$ sites into rows leaves at most four extra bits, so $`Y_n(x)\le 16K^5\le16K_2(p,x)^5`$. Together, at every sufficiently large prime,

~~~math
 K_2(p,x)^{(15+\log_3 2)/16}\ \le\ Y_n(x)\ \le\ 16K_2(p,x)^5 .
~~~

In particular the positive-gap conjecture is equivalent to the following single-count assertion in the published prime-counting quantifiers. For every $`\epsilon>0`$ there exists $`\delta>0`$ such that the number of primes $`p\le X`$ admitting an $`x`$ with
$`\mathop{\mathrm{ord}}_p(x)\ge (\log_2 p)\log_2\log_2\log_2 p`$ and $`K_2(p,x)\le p^\delta`$ is $`O_\epsilon(X^\epsilon)`$. Indeed the binary count in Breuillard and Varjú's Theorem 4(c) tests all degrees up to $`\log_2 p`$. The endpoints are nested, so testing just the largest degree gives exactly $`Y_n`$. The two displayed inequalities transfer its small-count condition in both directions after changing the positive exponent, absorbing the factor $`16`$ at large primes. The same two inequalities apply directly to the research formulation with order at least $`n`$ on a set of primes of relative natural density one. Proving an absolute positive exponent for that ternary count still requires an arithmetic estimate. [Published finite-field quantifiers, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3) · [Density-one binary formulation at order at least n](the-rate-of-the-ratio-of-two-consecutive-block-subset-counts.md)

## A Gaussian bound for the row with digits up to m

Let $`\alpha`$ be a nontorsion algebraic unit, $`\beta=\alpha^k`$, $`d=\deg\beta`$, $`T=M(\beta)`$, and use $`z=\alpha`$ in (1). Define

~~~math
 \Theta(t)=\sum_{v\in\mathbb Z}e^{-t v^2},\qquad
 F_m(T)=\ln\frac{\Theta(1/m)}{\Theta(T^2/m)}.
~~~

For $`j\ge d`$ and every $`m\ge1`$ one has

~~~math
 \ln K_m\ \ge\ j F_m(T)+d\ln\Theta(T^2/m).                         \tag{2}
~~~

Sum $`m`$ independent fair binary words on the row. The collision probability is at least $`1/K_m`$ by Cauchy–Schwarz. On the torus dual to the additive group $`\mathbb Z[\beta]`$, that probability is the integral of the product of $`\cos^{2m}(t_h/2)`$, where $`t_h`$ is the character argument at $`\beta^h`$. At each principal argument $`|t|\le\pi`$, the factor is at most $`e^{-mt^2/4}`$. The normalized characteristic function of the discrete Gaussian with masses proportional to $`e^{-v^2/m}`$ is at least $`e^{-mt^2/4}`$. Indeed Poisson summation gives the periodized Gaussian in $`t`$, and pairing the terms shifted by $`\pm2\pi l`$ gives the inequality by $`\cosh u\ge1`$. These upper factors are real and positive.

Integrating the upper product gives the probability that a length-$`j`$ integer word with independent discrete Gaussian digits vanishes at $`\beta`$. Its coefficient polynomial is a multiple $`PQ`$ of the monic minimal polynomial $`P`$ of $`\beta`$, with $`Q`$ integral of degree less than $`j-d`$. In $`P`$ replace each factor $`U-a`$ for $`|a|<1`$ by $`1-\overline a U`$. The new polynomial has constant term of absolute value $`T`$ and the same modulus on the unit circle. Parseval preserves the squared coefficient norm of every multiple. In the first $`j-d`$ coefficients of the new multiple, the coefficient at position $`i`$ is the new constant times $`Q_i`$ plus a term determined by earlier coefficients. Drop the nonnegative contributions to the squared norm from the remaining positions and sum the $`Q_i`$ in descending order. At each step the sum of a shifted Gaussian is at most $`\Theta(T^2/m)`$ by Poisson summation. Normalizing by $`\Theta(1/m)^j`$ proves (2). [Finite Gaussian inequality for a progression](the-entropy-rate-and-measure-at-a-five-block-decoding-exception.md#four-groups-of-power-progressions)

## When the full word barely enlarges a nearly free fifth-power row

Take $`k=5`$ and set $`b=j\ln2-\ln K`$, $`A=\ln(Y_n(\alpha)/K)`$ and $`v=\ln(n/(1+b))`$. Consider any sequence of widths tending to infinity with $`b=o(n)`$ and $`A=o(n)`$. The unit can vary at every width. Uniformly along such a sequence, eventually

~~~math
 [\mathbb Q(\alpha):\mathbb Q(\beta)]=1,\qquad d\le A/\ln3,\qquad
 1\le T\le3,\qquad |2-T|\ll \frac{1+b+A\ln(2n)}{n}.                \tag{3}
~~~

Indeed if the relative field degree exceeds one, the first two rows have independent coefficients $`1,\alpha`$ over $`\mathbb Q(\beta)`$ and give $`Y_n\ge K^2`$, contrary to $`A=o(n)`$. Thus $`\alpha`$ and $`\beta`$ have the same degree $`d`$. Since $`\ln Y_n\le j\ln2+o(n)`$, necessarily $`d<j`$ eventually. If $`d>n/4`$, the first $`\min(d,n)`$ powers already give $`2^{\min(d,n)}`$ values. If $`j\le d\le n/4`$, four consecutive length-$`d`$ basis cubes give at least $`5^d`$ values. Indeed adding a basis cube increases the $`d`$th root of cardinality by at least one, by thickening lattice points and applying Brunn–Minkowski.

Within each full fifth-power row, reserving its first $`d`$ sites leaves at least $`K/2^d`$ distinct values in their lattice. The same thickening inequality for a cube plus a set in its lattice shows that adding this full row increases the $`d`$th root of cardinality by at least $`(K/2^d)^{1/d}`$. This works separately on each occupied coset of the lattice. Starting with one row and adding four gives $`Y_n\ge3^d K`$. [Thickening proof, including different lattice cosets](neutral-conjugates-and-the-deficit-of-a-fifth-power-row-at-a-salem-number.md#forcing-the-degree-from-below-and-above)

Equations (1) and (2) give $`j F_m(T)\le \ln K+A/w\le j\ln2+mA`$ since $`w\ge1/m`$. The increasing function $`F_m`$ satisfies

~~~math
 F_m(t)=\ln t+\ln\frac{\Theta(\pi^2m)}{\Theta(\pi^2m/t^2)}
~~~

by Poisson summation. Fixing $`m`$ large enough that $`F_m(3)>\ln2`$ first gives $`T<3`$ eventually. For $`1\le t\le3`$ the theta tails give $`0\le\ln t-F_m(t)\ll e^{-m}`$. Taking $`m=\lceil2\ln(2n)\rceil`$ bounds $`\ln T-\ln2`$ from above by $`O((1+A\ln(2n))/n)`$. For the other direction the box count gives $`K\le(8j)^d T^j`$. At each embedding at $`z`$, a row value has modulus at most $`j\max(1,|z|^{j-1})`$. Partition each real coordinate and each real and imaginary part of a complex coordinate into intervals of length $`1/2`$. Distinct algebraic integers cannot occupy the same box, since their nonzero difference has integer norm. This gives $`\ln T\ge\ln2-(b+d\ln(8j))/j`$ and proves (3).

In particular if $`A=O(v^2)`$ then $`|2-T|\le \exp(-v+O(\ln(2v)))`$. For $`b\le\sqrt n`$ one has $`\ln n=O(v)`$, and for $`b>\sqrt n`$ one has $`v^2\ln n=o(b)`$. Let $`D=[\mathbb Q(T):\mathbb Q]`$. Since $`T`$ is a signed product of conjugates of a unit it is itself a unit, so $`T\ne2`$. Every conjugate of $`T`$ has modulus in $`[1/T,T]`$. Indeed it is another subset product, the exterior product bounds its modulus above, and the product of all interior moduli is $`1/T`$. For these conjugates the sum of their log moduli is zero. By the chord bound for the convex function $`y\mapsto\ln(2+e^y)`$ on $`[-\ln T,\ln T]`$,

~~~math
 1\le |N(2-T)|\le\frac{|2-T|}{2+T}
                   \big((2+T)(2+T^{-1})\big)^{D/2},\qquad
 D\ge (2/\ln10-o(1))v .                                           \tag{4}
~~~

The last bound uses $`T\to2`$ and $`v\to\infty`$. All signatures are included.

## Consequences at the original prime width

At $`n=\lceil\log_2 p\rceil`$, call $`x\in\mathbb F_p^\times`$ eligible if its order is at least $`n`$. On a set of primes of relative natural density one, every eligible $`x`$ with $`Y_n(x)<p^{2/5}`$ has a nontorsion algebraic unit source $`\alpha`$ reducing to $`x`$ for which the width-$`n`$ binary endpoint map is bijective onto the finite-field endpoints. This bijection also preserves the fifth row. Estimates (1) and (2) can therefore be combined on the algebraic side using only these two matched **binary** counts. [Faithful endpoint sieve](../2026-12-15/one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve)

Put $`\ell_n=\lceil e^{(\ln(2n))^2}\rceil`$. If $`Y_n(x)^5/Y_{5n}(x)<\ell_n`$, then $`Y_n(x)<(p\ell_n)^{1/5}<p^{2/5}`$ eventually and $`A\le b+(\ln\ell_n)/5+\ln2`$. Two consequences apply on this density-one set.

* If $`b=O((\ln n)^2)`$, (3) gives $`M(\alpha^5)=2+O((\ln n)^3/n)`$, and (4) gives $`[\mathbb Q(M(\alpha^5)):\mathbb Q]\ge(2/\ln10-o(1))\ln n`$ for every faithful source.
* If $`[\mathbb Q(M(\alpha^5)):\mathbb Q]\le D_0`$ for one such source, then $`b\gg 4^{-D_0}n/\ln n`$ for all sufficiently large $`n`$ depending on $`D_0`$, with an absolute implied constant. Indeed, were $`b\le c\,4^{-D_0}n/\ln n`$ for a sufficiently small absolute $`c`$ along a sequence, (3) would give $`|2-T|\le Cc\,4^{-D_0}+o(1)`$. Dubickas's integer-separation theorem gives $`|2-T|>4^{-D_0}`$, since the unit $`T`$ cannot equal two. [Dubickas, Theorem 2](https://doi.org/10.4153/CMB-2002-022-8)

There is a direct positive margin if the fifth powers of a faithful source have distinct binary sums **at every width**. Let $`h(z)=\lim_{q\to\infty}q^{-1}\ln Y_q(z)`$ for a unit $`z`$. The limit equals the infimum by concatenation. Dividing (1) and (2) by $`j`$ and taking $`n=kj\to\infty`$ at a fixed source gives

~~~math
 k h(\alpha)\ge(1-w)h(\beta)+w F_m(T).
~~~

This inequality also characterizes equality in the elementary restriction to one row. For each fixed nontorsion algebraic unit and every $`k\ge2`$,

~~~math
 k h(\alpha)=h(\alpha^k)
 \quad\Longleftrightarrow\quad
 [\mathbb Q(\alpha):\mathbb Q(\alpha^k)]=1
 \ \text{ and }\ h(\alpha^k)=\ln M(\alpha^k).
~~~

Indeed, at equality the last rate inequality gives $`h(\beta)\ge F_m(T)`$ for every $`m`$, so $`h(\beta)\ge\ln T`$ by sending $`m`$ to infinity. The box bound gives the opposite inequality. Also $`h(\beta)>0`$ by (2) at $`m=1`$ since $`T>1`$. If the relative degree exceeded one, the first two rows would give $`k h(\alpha)\ge2h(\beta)`$, contradicting equality. Conversely, at relative degree one we have $`\ln M(\beta)=k\ln M(\alpha)`$ by taking powers of all conjugates. The box upper bound for $`h(\alpha)`$ and the single-row lower bound now give equality whenever $`h(\beta)=\ln M(\beta)`$.

For a collision-free power $`h(\beta)=\ln2`$ and the box estimate gives $`T\ge2`$. By Dubickas, $`T>2+4^{-D}`$ where $`D=[\mathbb Q(T):\mathbb Q]`$. Choose $`m=\lceil C(D+1)\rceil`$ for a sufficiently large absolute $`C`$. Monotonicity and the uniform theta tail on $`[1,3]`$ give $`F_m(T)\ge F_m(2+4^{-D})\ge\ln2+4^{-D}/6`$. As $`w\ge1/m`$, this proves $`k h(\alpha)\ge\ln2+c\,4^{-D}/(D+1)`$ for an absolute $`c>0`$. Specializing to $`k=5`$ and using the native infimum bound at the given finite width yields

~~~math
 Y_n(x)\ \ge\ p^{\,1/5+c'\,4^{-D}/(D+1)}
~~~

whenever there is such a faithful source, with an absolute $`c'>0`$. The finite-width results allow collisions at later widths. None gives a uniform positive exponent for all eligible multipliers with large losses on their power rows. [Rate and five-block reduction](the-rate-of-the-ratio-of-two-consecutive-block-subset-counts.md)
