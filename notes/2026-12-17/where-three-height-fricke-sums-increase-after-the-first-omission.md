# Where the three-height Fricke sum increases after the first omission

Write $`S(t)`$ for the positive odd $`m`$ at which the minimum powered-polynomial score $`G_m`$ satisfies $`G_m\ge e^{tm}`$, with $`0<t\le\ln2`$. If the first omitted odd index is $`M<\infty`$, then every odd index below $`M`$ belongs, and none at or above $`2M`$ does. At prime denominators $`r>2M`$ the three-height Fricke sum of the actual threshold product therefore extends to the smooth real function

~~~math
 F(r)=24\sum_{m\in S(t)} K(8m/r),\qquad
 K(y)=\ln\frac{1+e^{-y}}{1+e^{-2y}} .
~~~

[Definition of the product, the averages at heights 8, 16 and 32, and the kernel identity](three-heights-recover-the-size-of-ordinary-subset-sums-at-the-same-width.md)

Define $`a_*`$ as the unique positive solution of

~~~math
                 \int_0^{a_*}K(y)\,dy=a_*K(a_*),\qquad c_*=8/a_* .
~~~

**Every sufficiently late omission still gives an increasing interval after its last possible surviving coefficient.** More precisely, $`c_*>2`$ and, for each $`\varepsilon>0`$ with $`c_*-\varepsilon>2`$, the derivative is bounded below by a positive constant depending only on $`\varepsilon`$ throughout $`2M<r\le(c_*-\varepsilon)M`$ for sufficiently large $`M`$. This includes any pair of prime denominators in that interval. Eventually $`F`$ decreases to zero for each finite selector.

When $`t`$ decreases to the unattained infimum of the log measures, $`F`$ has exactly one critical point on $`r>2M`$ for all sufficiently late omissions. It is a strict maximum at $`(c_*+o(1))M`$. In particular this conclusion applies if the measure gap fails and $`t\downarrow0`$. For the full selector the original sum instead grows linearly in the prime denominator. The normalization by $`M`$ in these statements refers to the index in the product, not a polynomial degree.

## The sign change

The odd prefix $`m<M`$ alone gives, uniformly in the $`C^2`$ norm for $`c`$ in any fixed compact subinterval of $`(0,\infty)`$,

~~~math
       \frac{24}{M}\sum_{m\lt M,\ m\ {\rm odd}}K(8m/(cM))
       = f(c)+O(1/M),\qquad
       f(c)=\frac{12c}{8}\int_0^{8/c}K(y)\,dy .
~~~

Indeed apply the Riemann sum error bound to the function of $`m/M`$ and to its two $`c`$ derivatives. Each has bounded first derivative in the integration variable on the indicated compact set. Set $`L(a)=\int_0^a K(y)\,dy-aK(a)`$. Then $`f'(c)=(12/8)L(8/c)`$ and $`L'(a)=-aK'(a)`$. Direct differentiation shows that $`K`$ increases up to $`a_0=\ln(1+\sqrt2)`$ and decreases thereafter. Thus $`L`$ starts at zero, decreases to $`a_0`$, and subsequently increases. Also $`L(4)>0`$. In fact $`\int_0^\infty K=\pi^2/24`$ by expanding the two logarithms and integrating; the tail from four is at most $`e^{-4}`$, and $`4K(4)\le4e^{-4}`$. This gives $`a_0<a_*<4`$, $`f''(c_*)<0`$, and $`f'>0`$ on $`[2,c_*)`$. Every extra survivor $`m\ge M`$ has $`8m/r\ge a_*>a_0`$ when $`r\le c_* M`$, hence contributes a positive $`r`$ derivative. The lower bound from the prefix proves the first assertion.

In the unattained limit there are $`o(M)`$ extra survivors. Their contribution to $`F(cM)/M`$ and its first two $`c`$ derivatives is $`o(1)`$ on the same compact sets, since $`m<2M`$. On a compact neighborhood of $`c_*`$, $`f''`$ is strictly negative. Away from a smaller neighborhood, $`f'`$ is bounded away from zero on both remaining portions of $`[2,17/a_0]`$. Thus the actual derivative has exactly one zero on that compact interval and it tends to $`c_*`$. For $`r>16M/a_0`$ all arguments of $`K`$ lie below $`a_0`$, so every term decreases strictly. Together these facts establish the global assertion on the specified half-line. [Vanishing relative density of extra survivors, equation (1)](../2026-12-16/where-the-odd-index-score-selector-ends-in-a-moving-window.md)

## Ordinary subset counts give increasing sums at all late prime denominators

Let $`b_k`$ be the minimum number of distinct sums of subsets of $`1,\alpha,\ldots,\alpha^{k-1}`$ over nontorsion algebraic units and put $`h_k=\ln b_k`$, $`u_k=h_k/k`$. These minima can be read exactly in prime fields. Write $`T_r(u;v)`$ for the three-height sum in the first reference at heights $`v,2v,4v`$ with weights $`u_m`$ on the odd parts. With $`v_r=4\ln\ln r`$, for all sufficiently large odd primes $`r<s\le2r`$,

~~~math
 T_s(u;v_s)-T_r(u;v_r)\gg (s-r)\frac{(\ln\ln r)^2}{(\ln r)^3}.       \tag{1}
~~~

The score selector at any fixed threshold with a finite first omission gives an eventually strictly **decreasing** sum under this same height law: beyond $`2M`$ it is $`24\sum_{m\in S(t)}K(v_r m/r)`$, whose arguments decrease to zero. Estimate (1) concerns the unthresholded ordinary weights. Transferring its sign at arbitrarily late primes to one fixed positive threshold remains open. [Exact finite cyclic definition of the minimum](../../research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md)

First, $`h_{2k}-h_k\gg k(\ln\ln k/\ln k)^3`$ for all sufficiently large $`k`$. Take an optimizer $`\alpha`$ for $`b_{2k}`$, let $`A`$ be its native width-$`k`$ support, put $`y=\alpha^k`$, and let $`D=|A+yA|/|A|`$. The consecutive-block inequality gives $`|A+yA+\cdots+y^{l-1}A|\le |A|D^{1+4(l-2)}`$ for integers $`l\ge2`$. It holds for the additive group of the number field and its automorphism given by multiplication by $`y`$. On the other hand the finite-word largest-atom bound gives log support at least $`lkI(H)`$, where $`H=\ln M(\alpha)`$ and $`I(H)`$ is increasing with $`I(H)\sim H`$ at zero. Letting $`l\to\infty`$ gives $`h_{2k}-h_k\ge\ln D\ge kI(H)/4`$. If $`\deg\alpha\ge2k`$ the native support is $`2^{2k}`$ and the assertion follows directly. Otherwise Dobrowolski's bound in degrees below $`2k`$ gives $`I(H)\gg(\ln\ln k/\ln k)^3`$, with bounded degrees covered by finiteness below a fixed measure cap. [Consecutive-block inequality (4)](../2026-12-09/what-one-slow-doubling-determines-about-all-binary-collisions.md#chaining-consecutive-blocks) · [Largest-atom estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Dobrowolski](https://doi.org/10.4064/aa-34-4-391-401)

The same increment controls the unthresholded score: $`h_{2k}-h_k\gg\ln G_k`$ at all sufficiently large $`k`$. Indeed the fixed cubic unit with polynomial $`T^3-T-1`$ has measure less than $`4/3`$, giving $`h_{2k}\le 2k\ln(4/3)+O(\ln k)`$ by the embedding-box estimate. Thus the optimizer has degree $`d\le k`$ by independence of its first $`\min(d,2k)`$ powers. Also $`H\le\ln2`$ since $`I(\ln2)\ge3/8>\ln(4/3)`$. Hence $`\ln D\gg kH`$. In the power basis $`A`$ contains the vertices of the unit cube. Thickening $`A`$ by this cube has volume $`|A|`$. Brunn–Minkowski gives $`|2A+\{0,1\}^d|\ge2^d|A|`$, by thickening the sum by the unit cube. The left side is at most $`|3A|`$. Plünnecke's inequality with base $`yA`$ gives $`|3A|\le D^3|A|`$. Consequently $`\ln D\gg d+kH`$, whereas testing the same polynomial for $`G_k`$ gives $`\ln G_k\le 2d\ln2+kH`$. [Embedding boxes and the cubic benchmark](the-fricke-threshold-from-ordinary-subset-counts-at-the-same-width.md#the-two-threshold-bounds) · [Plünnecke's inequality](https://arxiv.org/abs/1101.2532)

For real $`x`$ large set $`v=4\ln\ln x`$, $`t=v/x`$ and $`J(x)=\sum_{m\ {\rm odd}}(h_m/m)K(tm)`$. The formula for the three-height kernel shows that $`T_r(u;v_r)/24`$ equals $`J(r)`$ plus the following two terms.

~~~math
 \sum_{j\ {\rm odd}}u_{rj}K(v_r rj)
              -\sum_{j\ {\rm odd}}\frac{h_{rj}}j K(v_r j).
~~~

We use this expression at every integer denominator as an interpolation; the twist formula is needed only at the odd primes.

To bound $`J'(x)`$, let $`\Delta_m=h_m-h_{m-2}\ge0`$ at odd $`m\ge3`$ and $`\Delta_1=h_1`$. Differentiating and summing by parts gives $`J'=t'\sum_{m\ {\rm odd}}\Delta_m\sum_{k\ge m,\ k\ {\rm odd}}K'(tk)`$. The inner tails satisfy, uniformly for odd $`m\ge1`$,

~~~math
      2t\sum_{k\ge m,\ k\ {\rm odd}}K'(tk)
                      =-K((m-1)t)+O(t^2).
~~~

This is midpoint quadrature on intervals of length $`2t`$; its total error is bounded by a constant times $`t^2\int_0^\infty |K'''(y)|\,dy`$, which is finite by the explicit kernel. Every tail at $`m\ge3`$ is nonpositive when $`t`$ is sufficiently small. For $`mt\ge a_0`$ this follows termwise. In the remaining range $`K((m-1)t)\gg(m-1)t`$ dominates the quadrature error. For $`m=1`$ the tail is $`O(t)`$. In the range $`1\le(m-1)t\le4`$ the tail is at most $`-c/t`$ with $`c>0`$ absolute. The sum of the $`\Delta_m`$ there is at least $`h_{2k}-h_k`$ for $`k=\lceil 3/(2t)\rceil`$ and $`t`$ small, by monotonicity and telescoping. The differentiated series and rearrangements converge absolutely locally in $`x`$ since $`h_m\le m\ln2`$ and the kernel derivatives decay exponentially at infinity.

Since $`-t'/t=(1-o(1))/x`$, these bounds give $`J'(x)\gg (\ln\ln x)^2/(\ln x)^3`$. In fact $`k\asymp x/v`$ in the doubling estimate. For adjacent integer denominators $`r,r+1`$, the first alias term changes by $`O(e^{-rv_r})`$. For the second term use $`0\le h_{j(r+1)}-h_{jr}\le j\ln2`$, by appending bits at an optimizer for the shorter width. The weights $`K(jv_r)`$ decrease as $`r`$ increases. Consequently the signed change in the second term is bounded below by $`-(\ln2)\sum_{j\ {\rm odd}}K(jv_r)`$, whose magnitude is $`O(e^{-v_r})`$. This error is $`O((\ln r)^{-4})`$. The derivative lower bound dominates it. Summing the integer increments proves (1).
