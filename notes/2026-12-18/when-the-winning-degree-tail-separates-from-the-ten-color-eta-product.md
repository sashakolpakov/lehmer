# When the winning-degree tail separates from the ten-color eta product

At width $m$, let $d_m$ be the least degree attaining the minimum of $`2^{\deg P}\|P^{[m]}\|_1`$ over minimal polynomials of nontorsion algebraic units. The powered polynomial raises each root to power $m$, with multiplicities. Let $e_m$ be the least winning degree when the candidates have degree at most 20. One has $d_m\ge e_m$ everywhere and $e_m=10$ for $m\ge4096$. The baseline product with $e_m$ colors differs from the ten-color partition product by finitely many Euler factors. Its coefficients have logarithm $(2\sqrt C+o(1))\sqrt N$, where $C=10\pi^2/6$. [Restricted degrees](../2026-12-17/the-exact-modular-approximation-error-for-the-winning-degree-partition-product.md) · [Coefficient asymptotic](../2026-12-16/the-growth-order-of-the-winning-degree-partition-coefficients.md#the-exact-square-root-constant)

To isolate the contribution from widths at least $M\ge4096$, set

~~~math
 B_{M,N}=[q^N]\prod_{m\lt M}(1-q^m)^{-e_m}
                 \prod_{m\ge M}(1-q^m)^{-d_m}.
~~~

If $M$ is the first width at which the two winning degrees differ, this is the original unrestricted product. At any other $M$, the smaller widths use the baseline. The separate parity product detects persistence of the sharp benchmark by an exact level-31 identity. [Level-31 modular unit](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)

## The transition at a prescribed coefficient

Put $\delta=\limsup_{m\to\infty}\ln(d_m)/\ln m$, so $0\le\delta\le1$. Fix $v>0$, take $M=2^j$, and set $N=\lfloor vM^2/(\ln M)^2\rfloor$. Then

~~~math
 \limsup_{j\to\infty}\frac{\ln B_{M,N}}{\sqrt N}
 =\begin{cases}
    2\sqrt C,&\delta\sqrt v\le\sqrt C,
    \\ \delta\sqrt v+C/(\delta\sqrt v),&\delta\sqrt v>\sqrt C .
  \end{cases}                                                        \tag{1}
~~~

In particular the ratio **converges** to the ten-color constant for every $v\le C$, whatever the infimum of the Mahler measures. Agreement to this order is automatic there. If the infimum is one, the degree-height bound gives $\delta=1$. For **any one** $v>C$, an independent strict upper bound below $\sqrt v+C/\sqrt v$ in (1) would therefore prove a positive uniform gap. The required saving is open.

For instance take $v=4C$ and let $b_N^{(20)}$ be the baseline coefficient. A vanishing gap forces

~~~math
       \limsup_{j\to\infty}\frac{\ln B_{M,N}}{\ln b_N^{(20)}}=\frac54 .
~~~

The unconditional upper bound is $5/4$. A fixed saving from this ratio at all sufficiently large dyadic widths would suffice. For $v\le C$ the same ratio tends to one even if the gap vanishes.

For the upper bound take $s=\ln M/M$, $b>\delta$ and $\delta<\sigma<b$. We have $d_m\ll_\sigma m^\sigma$. At $q=e^{-bs}$ the log of the baseline product equals $C/(bs)+O_b(\ln(1/s))$ by eta inversion and the finite initial correction. For large $M$ each extra color costs at most $2e^{-bsm}$ in the log product. Since $(m/M)^\sigma\le e^{\sigma(m-M)/M}$, the total extra cost is

~~~math
 O_{b,\sigma}\!\left(M^\sigma e^{-bsM}/s\right)=o(1/s).
~~~

Coefficient positivity gives $\ln B_{M,N}\le Nbs+C/(bs)+o(1/s)$. Taking the infimum of $(vb+C/b)/\sqrt v$ over $b>\delta$ proves the upper bound. The baseline alone gives the lower bound $2\sqrt C$. [Eta transformation law](https://dlmf.nist.gov/23.18.E5)

For the other lower bound use $d_n\ge2d_m/7$ whenever $n\ge4m$. Choosing a dyad $4m\le n<8m$ shows that $\delta$ is also the upper limit along dyadic widths. If $\delta\sqrt v>\sqrt C$, take dyadic $M$ with $\ln d_M/\ln M\to\delta$. For $d=d_M$, the moving-interval estimate gives $\gg Md/(\ln d)^2$ distinct colored parts beyond the reserved baseline colors, all of weights between $M$ and $(1+3/\ln d)M$. These parts lie entirely in the actual tail. For fixed $0<u\le1$, choose $\lfloor uN/((1+3/\ln d)M)\rfloor$ distinct such parts and fill the remaining weight with baseline colors. The logarithm of the binomial count, divided by $\sqrt N$, has lower limit at least $u\delta\sqrt v$. The remaining colors supply at least $2\sqrt{C(1-u)}$ on the same scale. At $u=0$ use only the baseline. Maximizing the sum gives (1). [Local colored-part bound and injection](the-winning-degree-partition-coefficient-at-the-square-of-a-winning-width.md) · [Two-width estimate and the degree exponent under a vanishing gap](../2026-12-16/the-growth-order-of-the-winning-degree-partition-coefficients.md)

## The transition for an individual tail

There is also a scale giving a limit instead of an upper limit. Set

~~~math
 s_M=\sup_{m\ge M}\frac{\ln(d_m/10)}m .
~~~

Whenever $s_M>0$ it is attained at a finite width since $d_m=O(m)$. Along any sequence $M\to\infty$ with $Ms_M\to\infty$, put $N=\lfloor v/s_M^2\rfloor$. Then

~~~math
 s_M\ln B_{M,N}\longrightarrow
 \begin{cases}2\sqrt{Cv},&v\le C,\\ v+C,&v>C.\end{cases}              \tag{2}
~~~

Indeed $s_M\to0$. For each fixed $b>1$, the definition gives $d_m\le10e^{s_Mm}$ on the tail. At $q=e^{-bs_M}$ the extra colors cost $O_b(e^{-(b-1)Ms_M}/s_M)=o(1/s_M)$. This gives the upper bound $\inf_{b>1}(vb+C/b)$. At a maximizing width $m$, write $d=d_m$. Then $ms_M=\ln(d/10)\ge Ms_M\to\infty$. All extra colors furnished just above $m$ belong to the tail starting at $M$. The same binomial lower bound applies, now with $N(\ln d)^2/m^2\to v$, giving (2).

An unattained infimum forces $d_M\to\infty$. Otherwise there is a subsequence of winners of bounded degree and bounded measure. Their integer coefficients are bounded, so a single polynomial recurs. Its log measure must equal the limit of $m^{-1}\ln G_m$, where $G_m$ is the minimum score. Hence the infimum would be attained. It follows that $Ms_M\ge\ln(d_M/10)\to\infty$ in the unattained case. If a degree-$`D`$ unit attains the infimum, the upper and lower score bounds give $d_m\le2D$ everywhere and $Ms_M$ stays bounded. A first drop to a smaller attained minimum is compatible with these results. [Score comparison and limit](../2026-12-16/the-growth-order-of-the-winning-degree-partition-coefficients.md#a-block-of-winning-degrees-gives-a-single-coefficient)
