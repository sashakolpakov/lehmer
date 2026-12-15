# A degree bound for two binary words related by a growing power

At a prime $`p`$ write $`n=\lceil\log_2p\rceil`$ and let $`Y(z)`$ be the number of distinct sums of subsets of $`1,z,\ldots,z^{n-1}`$ in $`\mathbb F_p`$. Fix any function $`U(p)\ge1`$ with $`U(p)=p^{o(1)}`$. On a set of primes of relative density one the following holds simultaneously. Suppose $`x`$ has order at least $`n`$, $`1\le k\le U(p)`$, and either $`y=x^k`$ or $`y^k=x`$ in the field. There is no order hypothesis on $`y`$.

* For any fixed $`c,\epsilon>0`$ with $`\epsilon<1`$, if $`k\ge cn`$ and $`Y(y)\le p^{1-\epsilon}`$, then $`Y(x)>p^{\delta(c,\epsilon)}`$ for a constant $`\delta(c,\epsilon)>0`$ and all sufficiently large retained primes.
* For a varying stride, put $`R=n/k`$. Along any sequence on the retained primes with $`R\to\infty`$ and $`Y(y)\le p^{1-\epsilon}`$ for fixed $`\epsilon>0`$,

~~~math
         \frac{\log Y(x)}n\ \ge \left(\frac14-o(1)\right)
            \left(\frac{\log\log R}{\log R}\right)^3 .
~~~

For example a stride comparable to $`n/(\log n)^A`$, $`A>0`$ fixed, replaces the usual degree scale by a power of $`\log n`$. The bound in this example is $`(1/(4A^3)-o(1))(\log\log\log n/\log\log n)^3`$ for the normalized log support.

Equivalently, consider any sequence with $`g=(\log Y(x))/n\to0`$ and set $`v=\log(1/g)`$. For every fixed $`0<b<1/(3\sqrt[3]{4})`$, **all** powers $`x^k`$ and **all** roots satisfying $`y^k=x`$ have $`Y(y)=p^{1-o(1)}`$ simultaneously throughout

~~~math
            n\exp(-b v/g^{1/3})\le k\le U(p).
~~~

This concerns the full binary word at both multipliers. The case of a possibly slow $`x`$ whose neighbours throughout this range have nearly full binary support remains open.

## A relative norm in the smaller field

For an algebraic number $`z`$ write $`H(z)=\log M(z)=[\mathbb Q(z):\mathbb Q]h(z)`$, where $`h`$ is the absolute logarithmic height. Suppose $`\gamma^k=\beta`$ for nontorsion algebraic units. Let $`D=\deg\gamma`$, $`t=\deg\beta`$, $`e=D/t`$, and

~~~math
                \nu=N_{\mathbb Q(\gamma)/\mathbb Q(\beta)}\gamma,
                \qquad m=\deg\nu .
~~~

The equality $`\nu^k=\beta^e`$ shows that $`\nu`$ is nontorsion and $`k h(\nu)=e h(\beta)`$. Since $`m\le t`$ and $`e\le k`$, one gets $`H(\nu)\le H(\beta)`$. Also $`h(\nu)=e h(\gamma)`$ and $`me\le D`$, so $`H(\nu)\le H(\gamma)`$. The crucial bound keeps the degree of the lower-power input and the measure of the higher power on opposite sides of the field extension:

~~~math
                 m H(\nu)=m^2 h(\nu)
                       \le t^2 h(\nu)=\frac{D H(\beta)}k.             \tag{1}
~~~

In particular bounded $`H(\beta)`$, $`D\le n`$ and $`k\ge cn`$ leave only a finite set of possible minimal polynomials of $`\nu`$. Indeed Voutier's height bound $`H(\nu)\gg1/\log^3(3m)`$ gives an effective degree bound from (1). At bounded degree and bounded measure, elementary symmetric functions bound every coefficient. The resulting finite list is independent of $`n`$, including when $`D`$ and $`t`$ both grow. [Voutier's effective height theorem](https://arxiv.org/abs/1211.3110)

## Identifying the two native words

It suffices to treat sequences with $`g\to0`$. For the first assertion a failure of every positive exponent at arbitrarily large primes would give precisely such a sequence. For the second assertion its right side tends to zero.

At every such $`x`$ the inverse estimate provides a marked root $`\alpha`$ of a monic irreducible nontorsion unit polynomial $`P`$ of degree at most $`n`$, with $`H(\alpha)\le(1+o(1))g`$. This is the source at the given reduction. In particular all possible labels belong eventually to the census of degree at most $`n`$ and log measure at most one. Its cardinality on a dyad $`X=2^h<p<2X`$ is $`\exp(O(\log X/\log\log X))`$. [Inverse theorem at the original multiplier](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Bounded-measure census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

For every such $`P`$ and every positive $`k`$ up to the dyadic maximum of $`U`$, form the irreducible factors over $`\mathbb Z`$ of $`P(T^k)`$ and the minimal polynomial of $`\alpha^k`$. Their total degrees and total log measures, summed over the entire list, are $`X^{o(1)}`$. For the substitutions the degree is $`k\deg P`$ and the product measure is $`M(P)`$. For the powers the degree is at most $`\deg P`$ and the log measure at most $`kH(\alpha)`$. All factors are monic. A root $`y`$ of $`y^k=x`$ reduces one of the factors of $`P(T^k)`$; a root of that factor has its $`k`$th power conjugate to $`\alpha`$. In the forward direction $`x^k`$ reduces the minimal polynomial of $`\alpha^k`$, since the marked evaluation takes $`\alpha^k`$ to $`x^k`$.

The representative-word estimate applies to this entire dyadic list. Outside a density-zero set of primes, the normalized log native support differs from the normalized log support at each of its scalar reductions by $`o(1)`$ uniformly, both at the full width $`n`$. In particular at an endpoint satisfying $`Y(y)\le p^{1-\epsilon}`$ the native support is at most $`2^{(1-\epsilon/2)n}`$ eventually. The prime set used here is independent of $`c`$ and $`\epsilon`$. [Representative-word estimate, equation (2)](the-full-width-binary-count-at-radicals-of-the-golden-ratio.md#comparing-full-width-supports-at-many-polynomials-at-once)

In the forward direction take $`\gamma=\alpha`$, $`\beta=\alpha^k`$. We have $`D\le n`$. The native fair-word collision probability at $`\beta`$ is at least the reciprocal of its native support and at most $`2^{-n}\vartheta(M(\beta)^2\log 2)^n`$, with $`\vartheta(s)=\sum_{j\in\mathbb Z}\exp(-sj^2)\to1`$. Thus $`H(\beta)\le C_\epsilon`$ for a fixed constant. In the reverse direction take $`\gamma`$ from the marked factor of $`P(T^k)`$ and $`\beta=\gamma^k`$ conjugate to $`\alpha`$. Now $`H(\beta)\le1`$. A source of degree at least $`n`$ has all $`2^n`$ words distinct, so the subfull native count at $`\gamma`$ gives $`D<n`$. Consequently (1) yields in both directions

~~~math
        H(\nu)\le(1+o(1))g,\qquad
        m H(\nu)\le C_\epsilon n/k.                                 \tag{2}
~~~

[Native fair-word Gaussian estimate](../../research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md)

## The effective degree and the shrinking stride threshold

Bounded $`n/k`$ in (2) leaves finitely many polynomials for $`\nu`$. Their positive measures in logarithmic units have a positive minimum, contradicting $`g\to0`$. This proves the first assertion.

If $`R\to\infty`$, then $`m/\log^3(3m)\ll_\epsilon R`$, whence $`m\ll_\epsilon R\log^3(3R)`$, by eventual monotonicity of $`t/\log^3(3t)`$. Along a sequence with $`g\to0`$, $`m\to\infty`$ by finiteness in bounded degree. Now $`H(\nu)>(1/4)(\log\log m/\log m)^3`$. The function on the right decreases for large $`m`$ and the upper bound on $`m`$ has logarithm $`(1+o(1))\log R`$. Inserting it in (2) proves the second assertion with its leading constant.

For the last form, the same height estimate implies $`\log m\ge(1/(3\sqrt[3]{4})-o(1))v/g^{1/3}`$. Indeed $`\log m>(4H(\nu))^{-1/3}\log\log m`$, first giving $`\log\log m\ge(1/3-o(1))v`$ and then the claimed inequality. Equation (2) and $`H(\nu)\gg1/\log^3(3m)`$ imply $`\log R\ge\log m-O_\epsilon(\log\log(3m))`$. This contradicts the stated stride threshold at any fixed deficit $`\epsilon>0`$. A subsequence argument gives uniformity over all powers and roots in the range.
