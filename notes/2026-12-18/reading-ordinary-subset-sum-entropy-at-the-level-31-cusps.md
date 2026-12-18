# Reading ordinary subset-sum entropy at the level-31 cusps

Take $x\ne0$ in a prime field and give each subset of $1,x,\ldots,x^{m-1}$ equal probability. Let $H_m$ be the Shannon entropy in nats of its sum, $H_0=0$, and $b_m=H_m-H_{m-1}$. Up to a chosen width $n$ form

```math
 E_n(q)=\prod_{\substack{1\le m\le n\\31\nmid m}}
             (1-q^m)^{24b_m/\ln2}.
```

Take the logarithms vanishing at $q=0$ in the disk. When all sums at width $n$ are distinct this is the truncation of the Euler factors of $\Delta(z)/\Delta(31z)$, where $q=e^{2\pi i z}$. For general $x$ its exponents record the fair binary sums directly. The construction also works over a characteristic-zero field. [Angular tail for the product weighted by the minimum-score parities](the-angular-tail-of-the-first-drop-euler-product.md)

**Theorem.** For each primitive $`31`$st root of unity $\zeta$, the radial boundary value gives

```math
 \ln|E_n(\zeta)|=\frac{24\ln31}{31\ln2}\,H_n+O(1).
```

The implied constant is absolute. There is also a uniform estimate on whole arcs inside the disk. At $q=\zeta\exp(-(1-iu)/n)$ with $|u|\le1/100$,

```math
 \ln|E_n(q)|\ge \frac{24\ln(5/4)}{31\ln2}\,H_n-O(1).
```

At every angle and radius $|q|<1$ one has $\ln|E_n(q)|\le24H_n$. Thus linear entropy produces peaks of linear logarithmic height throughout each of thirty arcs, while $H_n=o(n)$ forces $\sup_{|q|<1}\ln|E_n(q)|=o(n)$. Neither estimate needs a condition on the order of $x$.

## Proof

The sequence $b_m$ decreases and lies between zero and $\ln2$. By invariance of entropy under multiplication by $x$, $b_m$ is the mutual information between the bit in the first position and the sum of all $m$ bits. Enlarging the observed sum by one independent summand can only decrease this information. In particular a bounded partial-sum error can be summed against $b_m$ at cost at most $b_1=\ln2$ times its bound.

At $q=\zeta$, assign residue class zero weight zero and each class $r\ne0$ the weight $\ln|1-\zeta^r|$. Their sum is $\ln31$, by evaluating $(X^{31}-1)/(X-1)$ at one. After subtracting the mean $(\ln31)/31$, the resulting periodic sequence has bounded partial sums. Summation by parts gives the first formula.

Inside the disk use the following functions for $0\le t\le1$:

```math
 f_0(t)=0,\qquad f_r(t)=\ln|1-\zeta^r e^{-(1-iu)t}|
       \quad(1\le r\le30),\qquad
 K_u(t)=\ln\left|\sum_{j=0}^{30} e^{-j(1-iu)t}\right|.
```

At each $t$ their residue mean is $K_u(t)/31$ by the same cyclotomic identity. The functions $f_r$ and their first derivatives are uniformly bounded for all allowed $u,t,\zeta$, since every nonzero residue stays away from the factor's zero. Write $g_r=f_r-K_u/31$. The partial sums of $g_{m\bmod31}(m/n)$, for $1\le m\le k\le n$, are uniformly bounded. In each complete block of 31, freezing the argument at the first site gives sum zero, and the bounded derivatives give error $O(1/n)$ per block. An incomplete block costs $O(1)$. Summation by parts now gives

```math
 \ln|E_n(q)|=\frac{24}{31\ln2}\sum_{m=1}^n b_m K_u(m/n)+O(1).
```

The real part of the sum defining $K_u(t)$ is at least $\cos(3/10)(1+e^{-1})>5/4$. Its modulus is at most 31. This proves the arc estimate. Finally $\ln|1-q^m|\le\ln2$ and $\sum_m b_m=H_n$ give the global upper bound.

## What the cusps certify at a prime

Write $Y_n$ for the number of distinct subset sums and $k$ for the largest number of positions with all their subset sums distinct. Conditioning on the complementary bits gives $H_n\ge k\ln2$, and $H_n\le\ln Y_n$. Bedert's multiset bound gives $Y_n\le(4n/k)^{2k}$ for $k\ge1$. Consequently a uniform positive rate for any one of the cusp values, for the entropy, or for $\ln Y_n$ gives a uniform positive rate for each of the three. In particular even a peak detected elsewhere in the disk forces exponential support if its logarithmic height is a fixed positive fraction of $n$. [Bedert, Proposition 1 and Corollary 1](https://doi.org/10.1007/s00493-023-00069-w)

For fixed $C_0>0$, the dissociation-rank estimate gives $k\gg_{C_0}n(\ln\ln n/\ln n)^3$ for $n\to\infty$, $n\le C_0\ln p$, and every multiplier of order at least $n$. The lower bound on the arcs is therefore unconditionally of this order at every sufficiently large eligible prime. A uniform bound of order $n$ for these arcs remains open. The generating function here uses the entropy increments of one multiplier. Identifying these increments with the minimum-score parities in the separate first-drop product would require an additional arithmetic theorem. [All-prime dissociation-rank bound](../../research/lehmer-mahler-measure/three-fixed-block-constructions-for-every-prime-cycle.md#an-unconditional-product-at-logarithmic-width)

## The same angular tail reads the entropy rate

Fix a nontorsion algebraic unit $\alpha$ and use its fair subset-sum entropies. Put $h=\lim H_n/n$. Let $V_0(z)=\Delta(z)/\Delta(31z)$, $q=e^{2\pi iz}$, $y_n=(\ln n)/(2\pi n)$ and $T_n=n^{1/3}$. There is a uniform comparison over all angles on the circle $\Im z=y_n$:

```math
 \sup_{\Im z=y_n}\left|\log E_n(q)-\frac{h}{\ln2}\log(q^{30}V_0(z))\right|
       =O_\alpha((\ln n)^2).
```

Here both analytic logarithms have value zero at $q=0$. In particular the angular tail from the first-drop product now has an unconditionally determined coefficient for each fixed source,

```math
 \lim_{n\to\infty}T_n\left|\{x\in[0,1]:
   \ln|E_n(e^{2\pi i(x+iy_n)})|>60\pi T_n\}\right|
       =\frac{3}{32\pi}\frac{h}{\ln2}.
```

Indeed the decreasing increments tend to $h$, and the fair entropy bound for two adjoining blocks gives $0\le H_n-nh=O_\alpha(\ln(2n))$. The total excess $\sum_{m\le n}(b_m-h)$ is therefore $O_\alpha(\ln(2n))$. On the chosen circle each factor satisfies $|\log(1-q^m)|\le-\ln(1-|q|)=O(\ln n)$, while $\sum_{m>n}-\ln(1-|q|^m)=O(1/\ln n)$ since $|q|^n=1/n$. Comparing Euler products proves the uniform bound. Also $h>0$: at a conjugate of modulus greater than one, choose a stride whose power has modulus at least two. The selected powers have distinct subset sums by the triangle inequality. Conditioning on the other bits gives a positive entropy rate. [Fair entropy excess, equation (2)](../2026-12-17/the-neutral-dimension-in-the-fair-entropy-cost-of-a-carry.md)

The logarithmic error is $o(T_n)$ and $\ln|q^{30}|=o(1)$. Thus the displayed event lies between the two benchmark events at thresholds $(\ln2/h)(T_n\pm O_\alpha((\ln n)^2))$, measured in units of $60\pi$. Both thresholds tend to infinity and their products with $y_n$ tend to zero. The angular-tail theorem for $V_0$ gives the limit. [Moving-threshold angular distribution](the-angular-tail-of-the-first-drop-euler-product.md)

If $M(\alpha)<2$, both assertions hold for the actual sums modulo every sufficiently large degree-one reducing prime, with $n=\lceil\log_2p\rceil$. For any difference of two width-$`n`$ words, a nonzero value at $\alpha$ has nonzero integer norm of magnitude at most $n^{\deg\alpha}M(\alpha)^{n-1}<p$ eventually. Thus reduction preserves every equality and its fiber size through width $n$, hence each $b_m$. The error in the modular comparison depends on the fixed unit. A uniform lower bound on its leading coefficient as the unit varies remains open.

## A uniform comparison on many widths at the original multiplier

Let the prime and multiplier vary arbitrarily with a horizon $N\to\infty$. Put $K=\lfloor\log_2 N\rfloor$ and $J=\ln K$. Give the integers $\lceil\sqrt K\rceil\le k\le K$ probability proportional to $1/k$. For all except $O(J^{-1/2})$ of this probability, the following asymptotic holds uniformly. At $n=2^k$, let $A=J^{1/8}$, $y=A/(2\pi n)$ and $T=n/J^{1/4}$. Then

```math
 T\left|\{x'\in[0,1]:\ln|E_n(e^{2\pi i(x'+iy)})|>60\pi T\}\right|
           =\frac{3}{32\pi}\frac{H_n}{n\ln2}+o(1).
```

The widths can be selected just from two ordinary entropies. Put $D_n=2H_{n/2}-H_n$. Over dyadic $n$ the quantities $D_n/n$ are nonnegative and sum to at most $\ln2$, since each is the preceding entropy per site minus the current one. Thus the sum of $1/k$ on the indices with $kD_n/n>J^{-1/2}$ is at most $\sqrt J\ln2$. The total weight is asymptotic to $J/2$. Retain all other indices.

For $0\le m\le n$ the sequence $H_m-mH_n/n$ is concave with endpoints zero. Its maximum is at most twice its midpoint value, hence at most $D_n$. Its total variation is twice its maximum, so $\sum_{m\le n}|b_m-H_n/n|\le2D_n$. With $s_n=H_n/(n\ln2)$ the same Euler-product comparison now gives

```math
 \sup_{\Im z=y}\bigl|\log E_n(q)-s_n\log(q^{30}V_0(z))\bigr|
       \ll D_n\ln(2n)+(n/A)e^{-A}=o(T)
```

uniformly on the retained widths. Here $1\le A\le n$ eventually. Since $yT\to0$, every sequence on which $s_n$ tends to a positive limit obeys the claimed angular asymptotic by the threshold comparison above. If $s_n\to0$, the benchmark tail at threshold $60\pi t$ has length $O(1/t)$ uniformly for $t\to\infty$ and small $y$. Indeed the sum of Ford-arc lengths is bounded by $O(\sqrt{y/t}\sum_{c\ll1/\sqrt{yt}}\varphi(c)/c)=O(1/t)$ and it is empty once the denominator bound falls below one. Taking $t=(1-o(1))T/s_n$ shows that the normalized angular length tends to zero. Compactness of $0\le s_n\le1$ gives uniformity. This supplies a modular approximation on the stated set of scales even when their entropy per site tends to zero.
