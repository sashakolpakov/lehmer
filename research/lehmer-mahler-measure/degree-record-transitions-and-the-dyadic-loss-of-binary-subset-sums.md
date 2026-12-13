# Degree records and the doubling loss of the smallest binary subset sum

Let $`S_N(\alpha)`$ be the set of sums of subsets of $`1,\alpha,\ldots,\alpha^{N-1}`$. All sources below are nontorsion algebraic units. Write $`b_N=\min_\alpha |S_N(\alpha)|`$, $`g_N=(\log b_N)/N`$, $`h(\alpha)=\lim_N(\log|S_N(\alpha)|)/N`$ and $`h_*=\inf_\alpha h(\alpha)`$. The degree records for support growth and logarithmic Mahler measure are
```math
 f(D)=\inf_{\deg\alpha\le D} h(\alpha),\qquad
 H_D=\min_{\deg\alpha\le D}\log M(\alpha),\qquad D\ge2.
```

A strict drop in $`f`$ gives an explicit width beyond which **every** minimizing source has passed the old degree bound. If Lehmer's conjecture fails, this happens infinitely often at degrees within a factor $`O((\log N)^5/(\log\log N)^3)`$ of the width. The degree records also give an upper bound on the largest doubling loss across a whole interval of widths.

## When a degree range is permanently excluded

For $`2\le D_0<D`$, let $`\Delta=f(D_0)-f(D)>0`$. Every exact minimizer at every integer width
```math
 N\ge \frac{8D}{\Delta}\log\frac{24D}{\Delta}
```
has degree strictly greater than $`D_0`$. In fact $`g_N\le f(D_0)-\Delta/2`$. A unit of degree at most $`D`$ has support rate within $`\Delta/4`$ of $`f(D)`$, and for any unit of degree $`d`$,
```math
 0\le\frac{\log|S_N(\alpha)|}{N}-h(\alpha)
        \le \frac{d\log(6N)}{N}.
```
At the displayed threshold the error is at most $`\Delta/4`$, since $`48t\log(24t)\le(24t)^2`$ for $`t=D/\Delta\ge2`$. The error decreases thereafter. Every source of degree at most $`D_0`$ has finite-width rate at least $`f(D_0)`$. [Carry bound for one unit](why-exact-subset-sum-minimizers-mix-exponent-classes.md#how-often-a-minimizer-can-descend-to-a-smaller-measure)

Put $`E_j=f(2^j)`$. If $`h_*=0`$, infinitely many $`j`$ satisfy $`E_{j-1}-E_j\gg (\log j)^3/j^4`$ with an absolute positive constant. Indeed $`E_j\downarrow0`$, and Dobrowolski's theorem and the support-growth bound give $`E_j\gg(\log j/j)^3`$. The sum of $`(\log i)^3/i^4`$ over $`i>j`$ is asymptotic to $`(\log j)^3/(3j^3)`$. An eventual upper bound on the decrements with a sufficiently small constant would contradict the lower bound on $`E_j`$. Thus for these $`j`$, every minimizer has degree greater than $`2^{j-1}`$ at all $`N\ge N_j=\lceil C2^j j^5/(\log j)^3\rceil`$ for one absolute $`C`$. Throughout $`[N_j,2N_j]`$ this gives degree $`\gg N(\log\log N)^3/(\log N)^5`$. [Dobrowolski's measure bound](https://doi.org/10.4064/aa-34-4-391-401) · [Breuillard and Varjú, Theorem 1](https://arxiv.org/abs/1810.13363)

## Bounding the total loss across whole intervals

Write $`L_N=\log(b_N^2/b_{2N})`$ and $`U_j=\max_{2^j\le N<2^{j+1}}L_N/(2N)`$. At widths $`N\ge3`$ a minimizing source has degree at most $`N`$. A collision implies this bound, and the golden ratio gives a collision already in the first three positions. Consequently, for every integer $`2\le t\le N`$,
```math
 f(N)\le g_N\le f(t)+\frac{t\log(6N)}{N},\qquad
 0\le\frac{L_N}{2N}=g_N-g_{2N}
   \le f(t)-f(2N)+\frac{t\log(6N)}{N}.
```

Fix $`A>3`$ and put $`k_j=\lceil A\log_2(j+2)\rceil`$. Taking $`t=2^{j-k_j}`$ gives $`U_j\le E_{j-k_j}-E_{j+2}+O_A(j^{1-A})`$ for all sufficiently large $`j`$. In particular, for sufficiently large $`J`$,
```math
 \sum_{j\ge J}\frac{U_j}{\log(j+2)}
 \ll_A E_{J-k_J}-h_*+J^{2-A}.
```
Expand each difference of records into its nonnegative successive decrements. The function $`j-k_j`$ is eventually nondecreasing. A decrement $`E_i-E_{i+1}`$ can occur only for $`i-1\le j\le i+O_A(\log(i+2))`$, so its total weight is bounded. Without the logarithmic weight the same count gives $`\sum_j U_j<\infty`$ whenever $`\sum_j(E_j-h_*)/j<\infty`$, by summation by parts. For example this condition holds on failure if $`H_D\ll(\log D)^{-\delta}`$ for some $`\delta>0`$, since $`f(D)\le H_D`$. The bounds include every width in each interval. [The exact loss identity](the-smallest-geometric-subset-sum-in-a-prime-cycle.md#how-much-growth-can-be-lost-on-doubling-the-width)

## The loss at the Dobrowolski scale

Suppose $`h_*=0`$. Write $`W(t)=(\log t/\log\log t)^3`$ for $`t>e^e`$. The sequences $`W(D)H_D`$ and $`W(N)g_N`$ have identical lower and upper limits in the extended reals. Both statements still hold if $`N`$ is restricted to powers of two.

To prove this, write $`H=\log M(\alpha)`$. Uniformly in the degree, $`h(\alpha)\le H`$, small $`h(\alpha)`$ implies small $`H`$, and $`h(\alpha)\ge H-O(H^3)`$ there. It follows that $`H_D\to0`$ and $`f(D)=H_D(1+O(H_D^2))`$: take approximate minimizers for $`f(D)`$ and use $`H\le h(\alpha)+O(h(\alpha)^3)`$. Set $`t=\lfloor N/(\log N)^6\rfloor`$ in the preceding comparison. Its error times $`W(N)`$ tends to zero and $`W(t)/W(N)\to1`$. This proves the upper comparison for the upper limit and the lower comparison for the lower limit. The lower comparison for the upper limit uses $`g_N\ge f(N)`$: monotonicity of $`H_D`$ and $`W(2D)/W(D)\to1`$ preserve its normalized upper limit at dyadic degrees. For the upper comparison for the lower limit, for each $`D`$ use the first power of two $`N\ge 2D(\log D)^6`$. Then $`t\ge D`$ eventually and $`W(N)/W(D)\to1`$. [Cubic small-measure entropy bound](coupling-degree-and-shannon-entropy-in-the-count-of-small-binary-supports.md#an-entropy-inequality-for-one-algebraic-unit)

Let $`C_*=\limsup_{D\to\infty}W(D)H_D`$, which is positive by Dobrowolski's bound and may be infinite. Failure of the gap requires
```math
 \limsup_{\substack{N\to\infty\\N=2^j}}
 \frac{(\log N)^4 L_N}{N(\log\log N)^3}
 \ \ge\ 6\log(2)\,C_*.
```
Indeed $`g_{2^j}=\sum_{i\ge j}L_{2^i}/(2\cdot2^i)`$ on failure. By integral comparison,
```math
 \sum_{i\ge j}\frac{(\log\log 2^i)^3}{(\log 2^i)^4}
 \sim \frac{1}{3\log2}\,\frac{(\log\log 2^j)^3}{(\log 2^j)^3}.
```
An eventual finite upper bound on the normalized losses therefore gives an upper bound on $`C_*`$ equal to that bound divided by $`6\log2`$. The coefficient is attained in this summation step by the numerical profile $`g_{2^j}=1/W(2^j)`$. Whether exact subset-sum minima satisfy a sufficiently small upper bound remains open.

There is a further degree restriction when $`L=\liminf_D W(D)H_D`$ is finite. Along any widths $`N\to\infty`$ with $`W(N)g_N\to L`$, every exact minimizer of degree $`d`$ and logarithmic measure $`H`$ satisfies $`\log d/\log N\to1`$ and $`W(d)H\to L`$. Here $`d\to\infty`$ by the positive bounded-degree gap and $`H\le(1+o(1))g_N`$. If $`d\le N^{1-\sigma}`$ for fixed $`0<\sigma<1`$, then $`W(d)/W(N)\le(1-\sigma)^3+o(1)`$. This would give $`W(d)H_d\le(1-\sigma)^3L+o(1)`$, contradicting $`L>0`$. The two bounds $`H_d\le H\le(1+o(1))g_N`$ now give the asserted normalized measure.
