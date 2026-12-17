# A first-drop test at every Fourier index and the prime width it certifies

Let $`P`$ range over minimal polynomials of nontorsion algebraic units. Raise the roots to their $`m`$th powers with multiplicity to form $`P^{[m]}`$. Put $`g_m=\min_P\ln(2^{\deg P}\|P^{[m]}\|_1)`$, where the norm sums absolute coefficients. Let $`\tau_0`$ be the degree-ten Lehmer number, $`\lambda=\ln\tau_0`$, and $`u_m=2g_m-g_{2m}`$. At $`N=2^vw`$ with $`w`$ odd, the Fourier coefficient of the doubling difference and its level-two Eisenstein normalization are

~~~math
 b_N=\sum_{d\mid w}u_{2^vd},\qquad c_N=\tau(w),\qquad A_N=b_N/c_N .
~~~

Here $`\tau(w)`$ counts divisors. [Generating series and Eisenstein coefficients](the-benchmark-score-on-the-divisors-of-almost-every-odd-integer.md#the-eisenstein-series-giving-the-normalization)

**Theorem.** If the benchmark has least measure, then $`A_N\le27\ln2`$ at every index and $`\limsup_{N\to\infty}A_N\le26\ln2`$. If any unit has smaller measure, then $`\liminf_{N\to\infty}A_N\ge29\ln2`$. Thus a smaller measure exists if and only if $`A_N>27\ln2`$ at even one index. On any prescribed unbounded sequence of indices it suffices to prove $`A_N\le28\ln2`$ infinitely often to exclude a drop. That upper estimate remains open.

Let $`L_N`$ be the largest sampled width $`2^vd`$ with at least half the sampled widths greater than or equal to it. If $`A_N<29\ln2`$ and $`n=\lceil\log_2p\rceil`$, then at every prime $`p`$ and every $`x\in\mathbb F_p^\times`$ of order at least $`n`$,

~~~math
 |\{\textstyle\sum_{j=0}^{n-1}\epsilon_jx^j:\epsilon_j\in\{0,1\}\}|>e^{n/55}
 \quad\text{whenever}\quad
 n\le \frac{6(\lambda-3/160)}{(\ln2)^2}\,L_N .
 \tag{1}
~~~

The constant exceeds $`3/2`$. One has $`L_N\ge\sqrt{2^vN}`$, with $`L_N=N`$ at primes and at powers of two.

## Pointwise bounds before averaging

A competitor of degree $`D`$ and log measure $`H`$ has log score between $`mH+D\ln2`$ and $`mH+2D\ln2`$, by the Mahler measure and by multiplying the one-norms of the linear factors. Take a winner at $`2m`$, let $`D,H`$ be its degree and log measure, and test it at $`m`$. This gives $`u_m\le3D\ln2`$. Conversely a winner of degree $`d_m`$ at $`m`$ gives $`u_m\ge d_m\ln2`$ by root squaring. In particular $`u_m\ge2\ln2`$.

Let $`h=\inf_P\ln M(P)`$. The benchmark has two roots $`\tau_0,\tau_0^{-1}`$ off the unit circle and eight on it. Consequently $`g_m\le m\lambda+18\ln2+2\ln(1+\tau_0^{-m})`$. Subtracting the lower bound for the winner at $`2m`$ gives

~~~math
 u_m\le(36-D)\ln2+4\ln(1+\tau_0^{-m})+2m(\lambda-H).
 \tag{2}
~~~

For $`m\ge16`$ and $`D\ge10`$ the first two terms sum to less than $`27\ln2`$, since $`\tau_0>7/6`$, $`(7/6)^{16}>8`$ and $`(9/8)^4<2`$. For $`D\le9`$ use $`u_m\le3D\ln2`$. For $`m\le15`$ testing the golden ratio $`\phi`$ gives $`u_m\le30\ln\phi+6\ln2<27\ln2`$, since $`\phi^{10}=55\phi+34<128`$. Thus at every width

~~~math
                  u_m\le27\ln2+2m(\lambda-h).
 \tag{3}
~~~

When $`h=\lambda`$, the ordinary-width comparison gives the benchmark scores themselves for every $`m\ge4096`$. Write $`V_m`$ for the monic polynomial of its eight powered neutral roots. Its one-norm lies between 2 and 256 by its two extreme coefficients and its linear factors. The remaining factor is $`T^2-(\tau_0^m+\tau_0^{-m})T+1`$. The triangle and reverse triangle inequalities bound the one-norm of their product divided by $`\tau_0^m\|V_m\|_1`$ between $`(1-\tau_0^{-m})^2`$ and $`(1+\tau_0^{-m})^2`$. It follows that

~~~math
 u_m=10\ln2+\ln(\|V_m\|_1^2/\|V_{2m}\|_1)+o(1)\le25\ln2+o(1).
~~~

After a drop, testing a smaller-measure unit shows that every sufficiently late winner has measure below $`\tau_0`$. The low-degree census and the nonreciprocal bound give $`d_m\ge56`$ there. If the infimum is unattained, $`d_m\to\infty`$ by bounded-degree finiteness. [Ordinary-width comparison and census](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md) · [Small Mahler measures, Mossinghoff, Rhin and Wu](https://doi.org/10.1080/10586458.2008.10128872)

Pair $`2^vd`$ with $`2^vw/d`$. Their product is $`2^vN`$, so at least half the sampled widths exceed or equal $`\sqrt{2^vN}`$. On the benchmark branch use the upper bounds $`25\ln2+o(1)`$ on this half and $`27\ln2`$ elsewhere. After a drop use the lower bounds $`56\ln2`$ and $`2\ln2`$ respectively. This proves the separation and gives $`A_N\to\infty`$ across all indices if the infimum is unattained.

## One inequality on a dyadic sequence

Write $`G_m=\exp(g_m)`$ for the minimum integer score. At $`N=2^j`$ the Fourier coefficient has just one summand, $`u_N=\ln(G_N^2/G_{2N})`$. On the benchmark branch (3) gives $`G_{2m}\ge2^{-27}G_m^2`$ for every $`m`$. After a drop $`G_{2m}\le2^{-56}G_m^2`$ for all sufficiently large $`m`$. Hence the benchmark is optimal if and only if

~~~math
 G_{2^{j+1}}\ge 2^{-55}G_{2^j}^{\,2}
 \qquad\text{for infinitely many }j .
~~~

At one width $`m`$, even $`G_{2m}>2^{-56}G_m^2`$ forces $`d_m<56`$. The proof of (4) below then uses that very width in place of $`L_N`$, giving (1) with $`L_N=m`$. This supplies the exponential finite-field conclusion before taking any limit.

## The measure margin and the prime widths

Write $`\bar m_N=2^v\sigma_1(w)/\tau(w)`$ for the average sampled width. If $`A_N>27\ln2`$, a unit of degree at most $`20+2N\lambda/\ln2`$ has log measure below $`\lambda`$ by at least

~~~math
 \max\left\{\frac{A_N-27\ln2}{2\bar m_N},\frac{A_N+19\ln2}{2N}\right\}.
~~~

For the first bound rerun (3) with the least log measure among the finitely many winners chosen at the widths $`2m`$ contributing to $`A_N`$. If that least measure were at least $`\lambda`$, the proof would bound every term by $`27\ln2`$. It is therefore smaller, and averaging proves the claim. All these winners have $`D\ln2\le g_{2m}\le2m\lambda+20\ln2`$ by testing the benchmark. For the second bound choose $`m`$ with $`u_m\ge A_N`$. Then $`m\ge16`$, $`D\ge10`$, and (2) first gives $`H<\lambda`$, hence $`D\ge56`$. Using (2) again yields $`2m(\lambda-H)>A_N+19\ln2`$.

Conversely, if $`A_N<29\ln2`$, at some sampled $`m\ge L_N`$ a winner has degree at most 55. Otherwise $`u_m\ge56\ln2`$ on at least half the widths and $`u_m\ge2\ln2`$ elsewhere. This winner has log measure at least $`\lambda`$. Testing any unit of degree $`d`$ and log measure $`H`$ gives

~~~math
 m\lambda+2\ln2\le g_m\le mH+2d\ln2,\qquad
 H\ge\lambda-\frac{(2d-2)\ln2}{L_N}.
 \tag{4}
~~~

If the support in (1) had at most $`e^{n/55}`$ elements, the all-prime inverse theorem excludes $`n<256`$ and supplies a unit of degree $`d\le(\ln p)/12`$ and log measure $`H<3/160`$. Since $`\ln p\le n\ln2`$, (4) gives $`H\ge\lambda-n(\ln2)^2/(6L_N)`$, contradicting the stated range. [Fixed-scale inverse for ordinary subset sums](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)
