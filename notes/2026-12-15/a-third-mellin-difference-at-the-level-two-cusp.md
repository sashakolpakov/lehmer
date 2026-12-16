# A third Mellin difference at the level-two cusp

A positive gap follows from a local regularity estimate at one real point of the Mellin transform of the Graeffe minima. The transform converges at this point unconditionally. If the gap vanishes, its normalized third finite difference grows at least as fast as the fourth power of a logarithm. This gives a test that allows the third derivative to be unbounded.

Let $`G_j`$ minimize $`2^{\deg P}L(P^{[j]})`$ over monic irreducible integer unit polynomials with nontorsion roots. Here $`P^{[j]}`$ raises the roots to the power $`j`$, retaining multiplicity, and $`L`$ is the sum of the absolute coefficients. Write $`h=\inf_P\log M(P)`$ for the infimum of log Mahler measure. Fix $`m=4096`$, and for positive odd $`n`$ put

~~~math
 v_n=\log(G_{mn}^2/G_{2mn}),\qquad A(s)=\sum_{n\ {\rm odd}} v_n n^{-s}.
~~~

The coefficients are positive. A minimizer of degree $`d`$ at $`mn`$ gives $`G_{2mn}\le2^{-d}G_{mn}^2`$ by root squaring. The series converges absolutely on $`\Re s\ge2`$. For $`u>0`$ put

~~~math
 D(u)=\frac{A(2)-3A(2+u)+3A(2+2u)-A(2+3u)}{u^3}.
~~~

If $`h=0`$, then

~~~math
                          D(u)\gg_m (\log(1/u))^4
                          \qquad (u\downarrow0).
~~~

In particular, $`D(u_j)=o((\log(1/u_j))^4)`$ on even one sequence $`u_j\downarrow0`$ proves $`h>0`$. A finite third one-sided Taylor expansion at $`2`$, or meromorphic continuation to any neighborhood of $`2`$, would suffice. In the latter case the bounded limit $`A(2+u)\to A(2)`$ excludes a pole. A positive gap can hold with a smaller benchmark than the degree-ten polynomial, so the conclusion here is the positive-gap assertion.

## From the radial cusp to a positive measure

The odd-index Lambert series of $`v_n`$ is the difference between two widths of the series approximated by the weight-two form $`2E_2(2z)-E_2(z)`$. At $`q=-e^{-t}`$ its negative is $`B(t)=\sum_{n\ {\rm odd}}v_n/(e^{nt}+1)`$. Its Mellin transform on $`\Re s>2`$ is

~~~math
 \int_0^\infty B(t)t^{s-1}\,dt
       =\Gamma(s)(1-2^{1-s})\zeta(s)A(s).
~~~

This follows by absolute integration. The prefactor is analytic and nonzero near $`2`$, so local meromorphic continuation can equally be tested on the cusp transform itself. For $`Z(t)=\sum_{n\ {\rm odd}}1/(e^{nt}+1)`$ and $`I(t)=\int_0^t B(s)/Z(s)\,ds`$, the previous cusp estimate gives $`A(2)<\infty`$, $`Z(t)\ge1/(12t)`$ on $`0<t\le1`$, and, if $`h=0`$,

~~~math
 I(t)\gg_m\left(\frac{\log\log(1/t)}{\log(1/t)}\right)^3.
~~~

The last estimate uses the degree height bound on actual minimizing polynomials. The modular transformation of the comparison series by itself gives no such lower bound. [Cusp integral, shell summation and height estimate](a-level-two-eisenstein-series-and-the-first-drop-at-minus-one.md#how-much-control-at-this-cusp-suffices-for-a-positive-gap)

Give the point $`\log n`$ mass $`w_n=v_n/n^2`$, and write $`T(L)=\sum_{\log n\ge L}w_n`$. Positivity and the bound on $`Z`$ give

~~~math
 I(t)\le12\sum_n w_n\int_0^{nt}\frac{v\,dv}{e^v+1}
      \le 12\sum_n w_n\min\{(nt)^2,1\}.
~~~

Indeed the integral on the full half-line is at most $`\int_0^\infty ve^{-v}dv=1`$. At $`t=e^{-2L}`$ the terms with $`\log n<L`$ contribute at most $`12e^{-2L}A(2)`$. Thus $`h=0`$ forces $`T(L)\gg_m (\log L)^3/L^3`$ for every sufficiently large $`L`$.

The numerator defining $`D`$ factors coefficient by coefficient. For $`y\ge0`$ one has $`1-e^{-y}\ge(1-e^{-1})\min\{y,1\}`$. Therefore

~~~math
 D(u)=\sum_n w_n\left(\frac{1-e^{-u\log n}}u\right)^3
 \ge (1-e^{-1})^3\,3\int_0^{1/u} L^2T(L)\,dL.
~~~

Inserting the forced tail and integrating $`(\log L)^3/L`$ proves the fourth power. Every sum used in the test is taken on its side of absolute convergence.

## The same transform at the sharp benchmark

On the real interval $`1<\sigma<2`$ use the positive series for $`A(\sigma)`$, allowing the value $`+\infty`$. If the benchmark always wins, then

~~~math
 \frac{11}{2}\log2\ \le\ \lim_{\sigma\downarrow1}(\sigma-1)A(\sigma)
                          \ <\ 8\log2.
~~~

In fact the mean of $`v_n`$ over odd indices exists in this case by equidistribution of the four benchmark angles, and lies in $`[11\log2,16\log2)`$. Partial summation gives half this mean as the displayed limit since the odd indices have density one half. If a first drop occurs, the degree inequality instead gives $`v_n\ge56\log2`$ at every sufficiently large odd index. From $`\sum_{n\ {\rm odd}}n^{-\sigma}=(1-2^{-\sigma})\zeta(\sigma)`$ we obtain

~~~math
                \liminf_{\sigma\downarrow1}(\sigma-1)A(\sigma)
                \ \ge\ 28\log2 .
~~~

This distinguishes the two goals for the same cusp transform. Regularity at two would prove a positive gap. A bound strictly below $`28\log2`$ on the last liminf would identify the optimal measure with the degree-ten benchmark. The latter assertion uses the positive series on the real axis, so analytic continuation past an intervening singularity cannot supply it by itself. [Benchmark mean and eventual degree after a first drop](a-level-two-eisenstein-series-and-the-first-drop-at-minus-one.md#the-test-at-one-cusp)

## The fourth power from the comparison sequence

For the comparison integer scores $`\widetilde G_j=2^{\lceil j\ell(j)/\log 2\rceil}`$, with $`\ell(j)=(\log\log j/\log j)^3`$ at large $`j`$, the same cusp calculation gives $`\widetilde v_n\asymp_m n(\log\log n)^3/(\log n)^4`$. Their tail on logarithmic coordinates is $`\widetilde T(L)\asymp_m(\log L)^3/L^3`$ by integral comparison on the odd integers. Since $`1-e^{-y}\le\min\{y,1\}`$, the integral in the last display also gives an upper bound up to a constant. Finite initial terms change the finite difference by $`O(1)`$. Consequently $`\widetilde D(u)\asymp_m(\log(1/u))^4`$. This example has the exact odd-divisor doubling identity and zero limiting slope. Improving on the fourth power for the actual scores requires information about their minimizers. [Integer comparison and the asymptotic for its dyadic defect](a-level-two-eisenstein-series-and-the-first-drop-at-minus-one.md#how-much-control-at-this-cusp-suffices-for-a-positive-gap)
