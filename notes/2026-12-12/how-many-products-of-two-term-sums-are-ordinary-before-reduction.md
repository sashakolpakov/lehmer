# Which products of two-term sums fit in an ordinary word?

Let $\mathcal C_n$ consist of all polynomials

```math
        \prod_{j\in B}(1+T^j), \qquad B\subseteq\{1,\ldots,n-1\},
```

whose coefficients are binary and whose degree is below $n$. Thus all integer subset sums of the exponents in $B$ must be distinct, and $\sum_{j\in B}j<n$. Write $\mathcal C_n(x)$ for their evaluations at a prescribed minimizing multiplier in the prime cycle $C_p$, $2^n<p<2^{n+1}$. The empty product is included. Then

```math
 0\le \log|\mathcal C_n|-\log|\mathcal C_n(x)|
                 \ll \log n\log\log(3n),
```

and, at every sufficiently large prescribed prime,

```math
 \frac{(\log n)^2}{\log3}-O(\log n\log\log(3n))
 \ \le\ \log|\mathcal C_n(x)|
 \ \le\frac{(\log n)^2}{\log2}+O(\log n).
```

In this family the reduction retains the leading logarithmic count allowed by the integer masks, even if Lehmer fails. Both sides grow subexponentially in the number $n$ of available positions. The coefficient requirement here is imposed on the expanded product before taking a residue. A modular equality between a product with larger coefficients and an ordinary word is a different source of ordinary endpoints. [Modular power and product tests](how-many-distinct-ordinary-sums-can-return-after-powering.md)

Allowing arbitrary carries in the algebraic field changes the count. At every prescribed mark, **at most**
$\exp((\pi/\sqrt3+o(1))\sqrt n)$ subsets of the binomials have a product representable at their algebraic lift by any ordinary word of width $n$. The logarithmic bound is sharp at each fixed Salem number $1<\beta<\sqrt2$, where the same asymptotic counts distinct values. In the original prime field, any additional match must have total exponent at least $(1-o(1))\log p/H$, where $H$ is the logarithmic Mahler measure of the lift. The proofs below keep the ordinary output width fixed.

## A bound allowing arbitrary algebraic carries

Let $\alpha$ be a nontorsion algebraic unit and let $h>0$ be the log modulus of its largest conjugate. For $B\subseteq[1,n)$ put $D=\sum_{j\in B}j$. At a conjugate $z$ with $|z|=e^h$, reverse triangle inequality gives

```math
 \log\left|\prod_{j\in B}(1+z^j)\right|
       \ge hD+\sum_{j\ge1}\log(1-e^{-hj})
       \ge hD-\frac{\pi^2}{6h}.
```

The last bound follows by comparing the decreasing function $-\log(1-e^{-s})$ with its integral on $[0,\infty)$, equal to $\pi^2/6$ by the logarithm series. Every ordinary output has modulus at most $e^{(n-1)h}/(1-e^{-h})$. Since $\log(1/(1-e^{-h}))\le1/(e^h-1)\le1/h$, a necessary condition for equality at $\alpha$ is

```math
                 D\le n-1+(1+\pi^2/6)h^{-2}.
```

At a selected mark, $h\gg1/d$ and $d\le\log n$, giving $D\le n+O(\log^2 n)$ uniformly. To count the subsets of distinct positive integers with sum at most $L$, bound their number by $e^{uL}\prod_{j\ge1}(1+e^{-uj})$ for $u>0$. The logarithm of the product is at most $\pi^2/(12u)$ by the same decreasing-integral comparison with $\log(1+e^{-s})$. Taking $u=\pi/\sqrt{12L}$ gives the claimed constant. This upper bound counts every input subset, even when different subsets could have the same product. [Dimitrov's house bound](https://arxiv.org/abs/1912.12545)

Now let the product agree modulo $p$ with an ordinary word of width $n$. If this is an additional equality, its nonzero native difference has absolute norm divisible by $p$. At the embeddings the triangle inequality gives

```math
     \log p\le H\max(D,n-1)+ d\log(2^{|B|}+n).
```

For $D\le2\log p/H$, distinctness of the indices gives $|B|\le\sqrt{2D}$, and the second term is $o(\log p)$ uniformly since $d\le\log n$, $H\gg1/d$ and $\log p\asymp n$. For larger $D$ the asserted lower bound on $D$ already holds. The bound $(n-1)H\le(25/44)\log p$ therefore proves the claim. In particular, with any fixed $0<\eta<1$, every modular match among products of total degree at most $(1-\eta)\log p/H$ is native for sufficiently large widths. This applies to all inputs in this range simultaneously, at the actual selected prime.

## Where additional matches can occur in the prime cycle

There is a much narrower range for almost all primes in $2^n<p<2^{n+1}$. Fix $A_0>2$. Outside $O(2^n/n^{A_0})$ primes, the following holds simultaneously at every reducing root of every nontorsion factor $P$ of a signed unit host of degree at most $\log n$ with $\log M(P)\le(25/44)\log2$. Write $K$ for the measured ordinary width-$`n`$ support at that root. Any product that becomes ordinary only after reduction satisfies

```math
 \left|D-\frac{n(n-1)}4\right|
 \le \sqrt{\tfrac12\!\left(\sum_{j=1}^{n-1}j^2\right)
                              (\log K+C_{A_0}\log n)}.
```

For every interval $`I\subseteq\{1,\ldots,n-1\}`$ its mask also satisfies

```math
 \left||B\cap I|-\frac{|I|}{2}\right|
       \le\sqrt{\tfrac12 |I|(\log K+C_{A_0}\log n)}.
```

To see this, fix a candidate $P$ and keep one ordinary representative of every native endpoint. This list has size $K$ at every reducing prime in the dyad, since the norm bound on differences is below $p$ at width $n$. Under independent fair mask bits the weighted sum $D$ has mean $n(n-1)/4$. Its two-sided deviation probability at distance $u$ is at most $2\exp(-2u^2/\sum j^2)$, by the independent Bernoulli concentration bound. The same estimate for a given interval replaces $\sum j^2$ by $|I|$. Thus the number of masks violating one of the bounds is $O(2^n n^{2-C_{A_0}}/K)$ after summing the intervals. For each such mask and each representative, a nonzero native difference has integer norm of log magnitude $O(n^2)$ and hence at most $O(n)$ prime divisors in the dyad. Count these prime divisors over the $K$ representatives, then over all candidates $P$. There are only $n^{O(1)}$ candidates, by counting signed hosts on at most $\log n+1$ sites. A sufficiently large $C_{A_0}$ proves the estimates. All the statements within a retained prime hold for every mask and interval, including ones chosen after inspecting that prime.

The same estimates can be imposed on a deterministic sequence still attaining the original short-prefix minima. Require, for each minimizing eligible root, that every match violating either observable inequality have $D\le 2n$. This is a finite test in the prime cycle. For each fixed sufficiently large candidate prefix width the original passing primes have positive relative density in each large dyad. Their minimizers have the required height ceiling and hence pass this added test outside the exceptional primes, since a native match has $D\le n+O(\log^2 n)$. The full binomial product-support test can be imposed at the same time, since at each fixed prefix width its exceptional primes also have relative density tending to zero. With the smaller diverging cap used for that test, the products give at least $p/n^C$ distinct residues for an absolute $C$ on this same sequence. The maximal passing width still diverges. [Full product-support selection](a-single-product-of-two-term-sums-at-the-minimizing-prime.md#independent-products-of-the-ordinary-two-term-sums)

On any sequence so selected with $H\to0$, the earlier norm bound applies even at $D\le2n$, so every additional match obeys both inequalities. In this case $\log K=o(n)$; hence such a mask uses $(1/2+o(1))n$ binomials, has $D=(1/4+o(1))n^2$, and has density tending to $1/2$ on every interval with $|I|\gg\log K+\log n$ and $(\log K+\log n)/|I|\to0$. Its formal polynomial has some coefficient at least $2^{|B|}/(D+1)$ by evaluation at one. The original minimizing sequence has only the unconditional degree threshold in the preceding section without the extra selection or prime exception. [Positive-density choice at each fixed width and preservation of the original rate](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md#choosing-the-prime-and-the-short-prefix)

## Sharpness for a fixed small Salem number

For fixed $1<\beta<\sqrt2$ Salem, the logarithm of the number of distinct native values of the accepted products is

```math
                     \left(\frac{\pi}{\sqrt3}+o(1)\right)\sqrt n .
```

The same holds on every sufficiently large reducing prime at width $n=\lfloor\log_2p\rfloor$ if one counts only inputs of total degree $D\le n+O_\beta(1)$, with any fixed nonnegative additive allowance. Indeed all the products constructed below have $D<n$ and all polynomial comparisons in this range are faithful by the norm bound, since $H=\log\beta<\log 2$. The estimate for arbitrary large-degree products modulo $p$ is one-sided.

Write $\zeta_1,\ldots,\zeta_s$ for one root from each neutral conjugate pair. Their arguments equidistribute jointly under integer multiples on the $s$-torus. One way to see independence is to apply an automorphism sending a specified $\zeta_i$ to $\beta$. Its inverse is sent to $\beta^{-1}$ and the other selected roots stay on the unit circle. Taking moduli rules out a nonzero exponent of $\zeta_i$ in any root-of-unity relation. Thus there is a set of indices of positive density $\gamma_\beta$ on which every $|1+\zeta_i^j|<1/2$. Take a fixed $J$ beyond the finite primitive-divisor exceptions for this field and large enough that $\exp(\sum_{j\ge J}\beta^{-j})<1/(1-\beta^{-1})$.

Set $A=\pi^2/12$, take any $a>\sqrt A$, and fix $0<\epsilon<1<M$. For $J\le j<\epsilon\sqrt n$ include exactly the indices just described with all neutral factors small. For $\epsilon\sqrt n\le j\le M\sqrt n$ select each index independently with probability $p_j=(1+e^{aj/\sqrt n})^{-1}$. Use no other indices. The deterministic prefix costs at most $\epsilon^2 n/2+O(\sqrt n)$ in total degree. The expected degree of the sampled part divided by $n$ tends to the integral of $v/(1+e^{av})$ over $[\epsilon,M]$, at most $A/a^2<1$. The integral over the whole positive line is $A/a^2$, by integration by parts. The variance is $O_M(n^{3/2})$. Hence for sufficiently small fixed $\epsilon$ the total degree is less than $n$ with probability tending to one.

Each neutral log modulus in the prefix is at most $-(\gamma_\beta\epsilon\log2+o(1))\sqrt n$ after summation. On the sampled part, majorize the log of each neutral factor by the continuous function $f_R(\theta)=\max(-R,\log|1+e^{2\pi i\theta}|)$. Its circle mean decreases to zero by integrability and Jensen's formula. For each fixed $R$ and each neutral coordinate, weighted equidistribution gives the sum's expected majorant divided by $\sqrt n$ tending to $(\int f_R)\int_\epsilon^M(1+e^{av})^{-1}dv$. This follows first for step functions of $j/\sqrt n$, then for the continuous weight. Choose $R$ so this is less than half the fixed prefix saving. The variance is $O_{R,M}(\sqrt n)$ by independence. There are only finitely many neutral coordinates at this fixed field. With probability tending to one all the full products have neutral moduli at most one.

For a chosen set of indices its contracting reading and its expanding reading divided by $\beta^D$ are both exactly $\prod_{j\in B}(1+\beta^{-j})$. These lie in a fixed compact subinterval of $(0,1/(1-\beta^{-1}))$ by the choice of $J$. Also $D\to\infty$ from the prefix. The interior representation theorem on $[0,D]$ now gives an ordinary word for every product satisfying the preceding bounds. Distinct chosen sets give distinct values by the primitive valuations. [Fixed-source interior representation on an interval](which-ordinary-salem-sums-have-ordinary-binary-powers.md#representing-the-powers-and-their-products)

Finally the negative log probability of the sampled set, divided by $\sqrt n$, converges in probability to

```math
      \int_\epsilon^M\left(\log(1+e^{-av})+
                                \frac{av}{1+e^{av}}\right)dv .
```

Its random term is $a/\sqrt n$ times the sampled degree, whose variance was just bounded. Since the accepted event has probability tending to one, the number of its distinct sets has normalized logarithmic lower limit at least this integral. At fixed $a>\sqrt A$, let $\epsilon\downarrow0$ and $M\to\infty$; the integral tends to $2A/a$. Finally let $a\downarrow\sqrt A$ to obtain $2\sqrt A=\pi/\sqrt3$. This establishes the lower bound with actual ordinary outputs after carrying.

## Reading off the factors from primes of specified order

At a selected mark, equality of complete ordinary words of width $n$ is identical to equality at a nontorsion algebraic unit $\alpha$ of degree $d\le\log n$ in characteristic zero. Apart from $O((\log(3n))^{24})$ exceptional indices $j\in[1,n)$, there is a prime ideal of the field of $\alpha$ where its reduction has multiplicative order exactly $2j$. For every $j\in[n/(C\log n),n)$ this holds with no exception, for any fixed positive $C$. [Faithfulness of the prime reduction](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md#what-a-short-minimizer-guarantees-at-full-width) · [Prime ideals of exact order and the exceptional indices](a-single-product-of-two-term-sums-at-the-minimizing-prime.md#independent-products-of-the-ordinary-two-term-sums)

For clarity, the estimate follows by taking $N=2j$. The log norm of $\Phi_N(\alpha)$ is $\varphi(N)H+O(2^{\omega(N)}d^3\log(2d)\log(2N))$ for $H=\log M(\alpha)$. For all but at most $d(d+1)$ indices the total contribution from ideals above the primes dividing $N$ is at most $d\log N$. Indeed the one exceptional binomial valuation can occur at most once per prime ideal and only in residue characteristic at most $d+1$. It always requires $N\le2d2^d$. For $j\ge(\log(3n))^{24}$, the displayed error and $d\log N$ are $o(\varphi(N)H)$ by $2^{\omega(N)}=O(N^{1/4})$, $\varphi(N)\ge\sqrt{N/2}$, and $H\gg1/d$. This leaves a prime ideal of order $N$ at all remaining indices. For the asserted interval $N\gg n/\log n>2d2^d$ as well. [Norm, ramification, and size estimates](a-single-product-of-two-term-sums-at-the-minimizing-prime.md#points-of-exact-period-and-primes-of-exact-multiplicative-order)

Each such ideal divides $1+\alpha^j$ and divides no $1+\alpha^i$ for $1\le i<j$, by its exact order in the residue field. A multiplicative relation between these good factors is impossible: take the largest index of nonzero exponent and apply its prime valuation. Consequently two admissible products with the same subset of exceptional indices have distinct values at $\alpha$ unless their entire index sets agree. Their expansions are ordinary, so the same conclusion holds at $x$. Any admissible index set has $2^{|B|}\le n$. There are at most $\exp(O(\log n\log\log(3n)))$ ways to choose at most $\log_2 n$ exceptional indices from a polylogarithmic list. This proves the claimed loss bound. Distinct index sets also give distinct formal products, by the same greatest-index argument evaluated at a complex primitive root of unity of order $2j$ after cancelling common factors.

## The number of integer masks

The bound $|B|\le\log_2 n$ gives the upper estimate immediately. For the lower estimate put $k=\lfloor(\log n-4\log\log n)/\log3\rfloor$. Independently sample $k$ integers uniformly from $[n/(4k),n/(2k)]$, which contains $L\asymp n/k$ integers. Any fixed nontrivial signed relation on these $k$ sampled sites has probability at most $1/L$, by conditioning on all but one site with nonzero coefficient. There are fewer than $3^k$ relations. Thus a proportion at least $1-3^k/L=1-o(1)$ of all samples have distinct binary subset sums, including distinct singleton sums. Their total span is below $n$. All their indices have a prime of exact order by the preceding argument, so every unordered sample yields a different ordinary endpoint in the prescribed cycle. Taking logarithms of $(1-o(1))L^k/k!$ proves the lower estimate.

## A necessary large factor when more than two terms are allowed

There is a combinatorial constraint valid at every multiplier in any prime field. Allow factors with any binary coefficient patterns and require just that their formal product is again binary of width $n$. Remove monomial shifts, recording their combined shift in $[0,n)$. The remaining nonmonomial factors have positive constant term. If their respective numbers of terms are $r_1,\ldots,r_b\ge2$, then

```math
            \prod_i r_i\le n.
```

This follows by evaluating the binary polynomial at one. Apart from one largest factor, the **sum** of all remaining $r_i$ is $O(\sqrt n)$. If the largest exceeds $\sqrt n$, the other factors have product at most $\sqrt n$ and their sum is at most that product when at least one remains. If the largest is at most $\sqrt n$, the inequality $r/\log r\le C\sqrt n/\log n$ on $2\le r\le\sqrt n$ gives the bound by summing $\log r_i$. These smaller factors together have only $\exp(O(\sqrt n\log n))$ possible descriptions, recording their exponent lists and separators. The shift costs at most an additional factor $n$. The case of a sole monomial adds at most $n$ possibilities.

In particular if every factor is restricted to at most $s=o(n)$ terms, the number of different products of this kind is $\exp(o(n))$, already over the integers. The largest factor can be chosen in at most $\sum_{i\le s}\binom ni=\exp(o(n))$ ways. More precisely, for any fixed desired output rate $a>0$, choose $0<\delta<1/2$ with binary entropy $-\delta\log\delta-(1-\delta)\log(1-\delta)<a$. If a family has at least $\exp(an)$ distinct product values at a multiplier, all but an exponentially smaller number of these values must have a representation with a factor containing more than $\delta n$ terms. For these representations the product of the other term counts is at most $1/\delta$. Their descriptions and the shift take only $n^{O_\delta(1)}$ choices. It follows that the possible values of these individual large factors already number at least $\exp(an)/n^{O_\delta(1)}$ for large $n$. This conclusion concerns the ordinary factors themselves in the original prime field.

The general description cost $O(\sqrt n\log n)$ for smaller factors can be attained in order of magnitude. Let $s=\lfloor\sqrt n/3\rfloor$, fix the factor with support $[0,s)$, and multiply by a factor with one site at zero and one site in each $[2sj,2sj+s)$ for $1\le j<s$. The translates of $[0,s)$ are disjoint and separated by gaps, their starts are recoverable, and the product has degree below $n$. There are $s^{s-1}$ such polynomials even with the first factor fixed. They also give different values at $x=2$ in any prime $p>2^n$, by binary integer expansion. No assertion about this lower example requires selecting a minimizing multiplier.

## A graph on the prime cycle with a uniform one-step count

On the strengthened sequence above, let $V\subset C_p$ be all distinct values of the subset products of $1+x^j$, without a degree restriction. For every fixed $A_1>0$ one can choose a single nonzero ordinary sum $a$ such that, uniformly for every $s\in C_p$,

```math
 \#\{(u,v,u',v')\in V^4:u-u'+a(v-v')=s\}
       =\frac{|V|^4}{p}\left(1+O(n^{-A_1})\right).
```

The sampled factors here are uniform over distinct product values. The resulting weighted Cayley graph has one-step nonconstant eigenvalues that are nonnegative with **sum** at most $n^{-A_1}$. The scalar $a$ can be required to have a bounded number of nonzero bits, depending only on $A_1$ and the product-support exponent $C$. In particular the one-step probability of hitting the ordinary word set is $K_n(x)(1+O(n^{-A_1}))/p$. This calculation controls the walk at every vertex regardless of the unresolved size of the ordinary word set.

Indeed, choose the uniform probability $\mu$ on $V$ and use unnormalized Fourier transforms of probability masses on the additive prime cycle. Set $b_\xi=|\widehat\mu(\xi)|^2$. Parseval gives $\sum_{\xi\ne0} b_\xi=p/|V|-1\le n^C$. For any set $E$ of distinct nonzero scalars one has

```math
        \sum_{a\in E}\sum_{\xi\ne0}b_\xi b_{a\xi}
              \le \left(\sum_{\xi\ne0}b_\xi\right)^2 .
```

For each nonzero frequency the arguments $a\xi$ are distinct. Take $|E|\ge n^{2C+A_1}$ and minimize the inner sum. Its summands are precisely the nonconstant eigenvalues for the stated increment. Fourier inversion includes the constant eigenvalue one and proves the uniform relative error.

To construct $E$, use the integer stride $q=8w$ on the first $n$ sites. At the expanding conjugate of the lift, the log modulus is at least $(\log 2)/(4d)$ by the house theorem. Thus $|z|^q>2$ and all binary sums along this stride are distinct, since the largest differing power dominates the sum of all smaller ones in absolute value. These words transfer faithfully. The nonempty sums with exactly $k$ such bits give $\binom{\lfloor(n-1)/q\rfloor}{k}=n^{k-o(1)}$ distinct nonzero scalars at each fixed $k$. Any integer $k>2C+A_1$ suffices for large $n$.

## Three small prime cycles

At the first three examples of the prescribed selection the native factor is $T^2+T-1$. Enumerating every subset of the $n-1$ binomials gives the following counts. The last column counts distinct ordinary endpoints attained by either type of product, so repeated representations count only once there.

| Width | Prime | Multiplier | Ordinary endpoints | Products accepted natively | Additional products accepted modulo the prime | Distinct endpoints attained |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 21 | 2097169 | 234275 | 46367 | 394 | 23893 | 18246 |
| 22 | 4194409 | 749395 | 75024 | 471 | 38035 | 29242 |
| 23 | 8388841 | 1280530 | 121392 | 562 | 60020 | 43893 |

The maximum native input degrees were $22,23,24$ respectively. The smallest additional modular degrees were $29,31,32$. The enumeration uses exact integer pairs in the quadratic order, together with a Gray code changing one binomial at a time for the modular test. Its radial cutoff uses only the elementary bound above at the fixed log house $\log((1+\sqrt5)/2)>0.4$. [Reproduce the counts](verify_binomial_product_returns.py)
