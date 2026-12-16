# The two-sided near-maximal frequency count at every prime

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, $`a=\lfloor\log_2 n\rfloor`$, and write $`e(u)=\exp(2\pi i u)`$. At each $`x\in\mathbb F_p`$ put

~~~math
 F_p(x)=\frac1p\#\left\{\xi\in\mathbb F_p:
       \left|\sum_{j=0}^{a-1}e(\xi x^j/p)\right|\ge a-1\right\},
 \qquad H_a=\Pr\left(\left|\sum_{j=1}^a e(U_j)\right|\ge a-1\right),
~~~

where the $`U_j`$ are independent and uniform on the circle of turns. There are absolute constants $`C,c_0>0`$ such that for every sufficiently large prime and every real $`1\le L\le\log a`$,

~~~math
 \#\{x: |F_p(x)/H_a-1|>C/L\}
       \le H_a^{-1}\exp(c_0 a L).                                      \tag{1}
~~~

In particular, taking $`L=\sqrt{\log a}`$, outside at most $`a^{(1/2+o(1))a}`$ multipliers at each prime one has the two-sided estimate

~~~math
 F_p(x)=(1+O(1/\sqrt{\log a}))\,e^{1/4}\sqrt a
                   \left(\frac{e}{\pi a}\right)^{a/2}.                 \tag{2}
~~~

At every exact order $`r\mid p-1`$ the proportion of exceptions is at most the bound (1) divided by $`\varphi(r)`$. This applies, for example, simultaneously at all orders with $`\varphi(r)\ge a^{(1/2+\epsilon)a}`$ for fixed $`\epsilon>0`$. A uniform bound at every eligible multiplier remains open. The earlier direct moment bound on every prime gave a one-sided upper estimate with a factor of order $`\sqrt a`$ compared with the independent value. [Independent-phase asymptotic and the earlier primewise bound](../2026-12-14/the-independent-phase-count-at-every-order-through-the-square-root-on-typical-primes.md)

## Localizing the independent distribution

In the independent model let $`R=|\sum_j e(U_j)|`$, $`s=a-R`$ and set

~~~math
 V=(R/a)^{2a},\qquad v_b=(1-b/a)^{2a},\qquad m=\lfloor a/4\rfloor.
~~~

Write $`\nu`$ for the positive measure with density $`(V/v_1)^m`$ relative to the independent law. In angle coordinates $`\theta=\arccos(2V-1)`$ the restriction of $`\nu`$ to $`1/2\le s\le3/2`$ has density at most $`CaH_a`$. The total $`\nu`$-mass outside that interval is at most $`H_a e^{-c a}`$ for an absolute $`c>0`$.

For the density assertion, let $`f`$ be the density of the real part of the phase sum and let $`A(s)=\Pr(R\ge a-s)`$. The Abel inversion and the real-deficit convolution in the linked independent-phase calculation give

~~~math
 A(s)=\int_0^s
   \frac{2(a-v) f(a-v)}{\sqrt{(s-v)(2a-s-v)}}\,dv,\qquad
 f(a-v)=C_a v^{a/2-1} D_a(v),
 \quad D_a(v)=\mathbb E\prod_{j=1}^a(1-v Z_j/2)^{-1/2},
~~~

where $`C_a=(2\pi)^{-a/2}/\Gamma(a/2)`$ and the $`Z_j`$ have the Dirichlet law with parameters $`1/2`$. The convolution identity applies up to any $`v<2`$, since the one-coordinate densities are supported on $`[0,2]`$ and their sum is $`v`$. Throughout $`0\le v\le3/2`$ the product is between one and an absolute constant. Its logarithmic derivative is $`\sum_j Z_j/(4-2vZ_j)\le1`$. These statements follow from $`\sum_j Z_j=1`$ and $`-\log(1-y)\le 4y`$ for $`0\le y\le3/4`$.

Substitute $`v=su`$ in the Abel integral. This extracts exactly $`s^{(a-1)/2}`$ and leaves a positive integral against $`u^{a/2-1}(1-u)^{-1/2}\,du`$. Its remaining factor is $`C_a D_a(su)2(a-su)/\sqrt{2a-s-su}`$. On $`1/2\le s\le3/2`$ this factor is comparable to $`C_a\sqrt a`$ and its absolute derivative in $`s`$ is $`O(C_a\sqrt a)`$, uniformly over $`u\in[0,1]`$. Differentiation under the integral and normalization at $`A(1)=H_a`$ give

~~~math
                    0\le A'(s)\le C a H_a s^{(a-3)/2}.
~~~

The weight is $`\exp(-a(s-1)/2+O(1))`$ uniformly there. Since $`\log s\le s-1`$, the weighted density in $`s`$ is $`O(a H_a)`$. On this compact interval $`V=v_s`$ is bounded away from zero and one and $`|dV/ds|`$ is bounded above and below by absolute positive constants. The same bound holds in the angle coordinate.

For the tails write $`M_k^\circ=\mathbb E(R/a)^{2k}`$. The elementary direction-grid bound is $`M_k^\circ\ll\sqrt k\,J(2k/a)^a`$ where $`J(t)=\int_0^1\exp(-t(1-\cos(2\pi u)))\,du=(2\pi t)^{-1/2}(1+O(1/t))`$. Choose $`b=1/2`$ for the lower tail $`s\le b`$ and $`b=3/2`$ for the upper tail $`s\ge b`$, and set $`m_b=\lfloor a/(4b)\rfloor`$. On either specified tail $`V^{m-m_b}\le v_b^{m-m_b}`$, interpreting the product with $`V^{m_b}`$ by continuity at zero. Its weighted mass is therefore at most

~~~math
 v_1^{-m}v_b^{m-m_b} M_{a m_b}^\circ
 \ \le\ H_a\exp\left(\tfrac a2(1-b+\log b)+O(\log a)\right).
~~~

Indeed $`\log v_b=-2b+O(1/a)`$ and $`J(2m_b)^a=(\pi a/b)^{-a/2}\exp(O(1))`$. Both choices have $`1-b+\log b<0`$. This proves localization. [Abel inversion, independent asymptotic and direction-grid moment estimate](../2026-12-14/the-independent-phase-count-at-every-order-through-the-square-root-on-typical-primes.md#the-independent-phases-and-abel-inversion)

## A polynomial sandwich for the threshold

Take $`D=\lceil a L\rceil`$. In $`0\le v\le1`$ the function $`f_0(v)=\mathbf1_{v\ge v_1}(v_1/v)^m`$, defined to be zero at zero, takes values in $`[0,1]`$. For $`0<t<1`$ its superlevel set is the interval $`[v_1,\min(1,v_1t^{-1/m})]`$ up to endpoints. Use closed intervals in the layer-cake integral so its value at $`v_1`$ is one. Under $`v=(1+\cos\theta)/2`$ this interval gives at most two arcs in the full angle circle. Cover each by the degree-$`D`$ Beurling–Selberg interval majorant and minorant. When the arcs meet, take the union as a single arc. Their integrals differ by $`O(1/D)`$ in normalized angular measure and they sandwich the closed-interval indicator, including endpoints by continuity of the one-sided inequalities from the two sides. Symmetrize and integrate in $`t`$ to obtain even trigonometric polynomials $`P_-(v)\le f_0(v)\le P_+(v)`$, viewed as polynomials of degree at most $`D`$ in $`v`$. Their nonnegative difference has angular integral $`O(1/D)`$ and supremum $`O(D)`$, since each Fourier coefficient of a trigonometric polynomial is bounded by its absolute integral and the majorant and minorant have bounded absolute integrals. For the latter assertion use the pointwise sandwiches and their integral errors against the bounded arc indicator. [Interval polynomials, properties (a)–(c)](https://dms.umontreal.ca/~mlalin/ASordinary-BDFL.pdf#page=18)

The localization gives $`\int(P_+-P_-)\,d\nu\ll a H_a/D+D H_a e^{-c a}\ll H_a/L`$. In particular the two polynomials $`Q_\pm(v)=(v/v_1)^m P_\pm(v)`$ bracket $`\mathbf1_{v\ge v_1}`$ with independent expectations each within $`O(H_a/L)`$ of $`H_a`$. They also have monomial coefficient sums in absolute value at most $`\exp(CD)`$. Indeed the cosine coefficients of $`P_\pm`$ are $`O(1)`$, and $`T_j(2v-1)`$ has coefficient sum at most $`7^j`$ by the Chebyshev recurrence and the triangle inequality. The factor $`v_1^{-m}`$ costs $`\exp(O(a))`$.

## Counting the exceptional multipliers

Use the same scalar variable $`V`$ at $`z_j=e(\xi x^j/p)`$ with $`j`$ from zero to $`a-1`$, averaging over uniform $`\xi`$. For every integer $`1\le k<p`$, the excess of the $`2k`$th moment of $`R/a`$ over its independent value is nonnegative at every $`x`$, and its sum over $`x\in\mathbb F_p`$ is at most $`a-1`$. To verify this, expand the moment as the average over two ordered lists of $`k`$ indices. Equal multiplicity vectors contribute the independent value. Every other pair contributes one at a root of the nonzero polynomial given by the difference of multiplicities, and zero elsewhere. This polynomial has degree less than $`a`$, and no nonzero coefficient vanishes modulo $`p`$, since its magnitude is at most $`k`$.

Each monomial $`V^j`$ uses $`k=aj\le a(m+D)<p`$ for sufficiently large $`p`$. Thus for either sign the sum over $`x`$ of absolute differences between the cyclic and independent expectations of $`Q_\pm`$ is at most $`a\exp(CD)`$. Excluding at most $`2aL\exp(CD)/H_a`$ multipliers makes both differences at most $`H_a/L`$. Applying the pointwise sandwich at each remaining multiplier proves (1). The displayed asymptotic in (2) then follows from the independent-phase formula.
