# A positive cusp integral for the remaining decrease of the minimum score

Let $`g_m`$ be the logarithm of the minimum of $`2^{\deg P}\|P^{[m]}\|_1`$ over minimal polynomials of nontorsion algebraic units. Powering the roots retains multiplicities, and the norm sums absolute coefficients. Write $`h=\inf_P\ln M(P)`$, $`b_N=g_N/N`$, and

~~~math
 B(q)=\sum_{m\ge1}g_m\frac{q^m}{1+q^m},\qquad
 D(t)=B(e^{-t})-\tfrac12 B(e^{-t/2})-\tfrac12 B(-e^{-t/2}).
~~~

Replacing each $`g_m`$ by $`m`$ gives the nonconstant part of the weight-two Eisenstein series $`(2E_2(2z)-E_2(z))/24`$ and gives $`D(t)=0`$. For the actual minima, expansion in odd cofactors gives $`D(t)=\sum_m u_m/(2\sinh(mt))`$, where $`u_m=2g_m-g_{2m}`$. Testing a winner at twice its width gives $`u_m\ge(\deg P)\ln2>0`$. [Three-value identity](whole-circle-eisenstein-approximation-from-three-real-score-values.md#controlling-every-angle) · [Weight-two Eisenstein series](https://wstein.org/books/modform/modform/eisenstein.html)

For integers $`N\ge2`$ define

~~~math
 I_N=2\int_0^{1/N}t\big(D(t)-2D(2t)\big)\,dt,\qquad P_N=N^{-2}B(e^{-1/N}).
~~~

The integrand is positive and the integral measures the remaining decrease in the slope at width $`N`$. With absolute comparison constants,

~~~math
                          I_N\asymp b_N-h.                                 \tag{1}
~~~

There is an exact separation using only the unrestricted generating function,

~~~math
 \lim_{J\to\infty}\frac1J\sum_{j=1}^J\frac{I_{2^j}}{P_{2^j}}
 =\begin{cases}0 & h>0,\\ 3\ln2 & h=0.\end{cases}                        \tag{2}
~~~

If $`h=0`$, at most $`O_\epsilon(\ln(2+J))`$ of the first $`J`$ ratios differ from $`3\ln2`$ by more than a fixed $`\epsilon>0`$. Thus an independent bound $`I_{2^j}/P_{2^j}\le3\ln2-\epsilon`$ on a set of indices whose counting function is unbounded relative to $`\ln(2+J)`$ would suffice for a positive gap. Each integral includes heights arbitrarily close to zero.

## The integral at one width

Put

~~~math
 K(z)=\int_0^z\frac{v}{2\sinh v}\,dv,\qquad W(z)=2K(z)-K(2z),\qquad
 T(M)=\sum_{m\ge M}\frac{u_m}{m^2}.
~~~

Then $`W'(z)=z(1-1/\cosh z)/\sinh z>0`$, $`W(z)\sim z^3/6`$ at zero, and $`W(\infty)=\pi^2/8`$ by integrating the odd exponential expansion of $`1/(2\sinh v)`$. The same positivity holds term by term in $`D(t)-2D(2t)`$. Tonelli's theorem gives

~~~math
 I_N=\sum_m\frac{u_m}{m^2}W(m/N)=\int_0^\infty W'(z)T(\lceil Nz\rceil)\,dz. \tag{3}
~~~

Write $`\rho(x)=\min_P(\ln M(P)+(\deg P)\ln2/x)`$ for $`x>0`$. The score bounds give $`\rho(m)\le b_m\le\rho(m/2)`$. The proved critical tail inequalities are $`(\rho(N)-h)/8\le T(4N)`$ and $`T(M)\le12(\rho(M/2)-h)`$. The upper bound includes $`M=1`$ by the same sum over dyadic blocks. For $`x\le y`$, testing a minimizer at $`y`$ gives $`\rho(y)-h\le\rho(x)-h\le(y/x)(\rho(y)-h)`$. Hence (3) is bounded by $`24(\rho(N)-h)\int_0^\infty W'(z)\max(1,1/z)\,dz`$. Keeping only $`m\ge4N`$ gives $`I_N\ge W(4)(\rho(N)-h)/8\ge W(4)(b_N-h)/16`$. These bounds prove convergence and (1). [Critical tail estimates, equation (6)](upper-and-lower-estimates-for-the-real-hecke-cusp-from-individual-winning-units.md#the-critical-dirichlet-sum-and-a-bound-along-one-sequence-of-cusp-tails)

Also $`\rho(N)/(1+e^2)\le P_N\le3\rho(N)`$. For the lower bound use $`N\le m<2N`$, where $`g_m\ge N\rho(N)`$ by monotonicity of $`x\rho(x)`$. For the upper bound use $`g_m\le2\max(m,N)\rho(N)`$, the kernel bound $`1/2`$ for $`m\le N`$, and $`\sum_m m e^{-m/N}\le N^2`$ for the remaining sum. In particular $`h\ge P_N/3-8I_N/W(4)`$. A bound $`I_N/P_N<W(4)/24`$ at even one width would suffice for positivity.

## Why the number in the dyadic average is exact

Set $`k(z)=z/(e^z+1)`$. In this section extend $`\rho(x)`$ by $`\rho(1)`$ for $`0<x<1`$. Put $`E_N=N^{-2/5}(\ln(2N))^{4/5}`$. The block and tail estimates for the actual scores give

~~~math
 \begin{aligned}
 P_N&=\int_0^\infty k(z)\rho(Nz)\,dz+O(E_N),
 \\ I_N&=2\int_0^\infty W'(z)\int_1^2(\rho(Nzv)-h)\,\frac{dv}{v}\,dz+O(E_N).
 \end{aligned}                                                          \tag{4}
~~~

For the first line the total difference between $`g_m`$ and $`m\rho(m)`$ on $`M\le m<2M`$ is $`O(M^{8/5}(\ln(2M))^{4/5})`$. Sum over dyadic $`M`$ with weight at most $`N^{-2}e^{-M/N}`$. The Riemann sum for the remaining integral has error $`O(1/N)`$ since $`k(z)\rho(Nz)`$ has uniformly bounded total variation. For the second line insert $`T(M)=2\int_1^2(\rho(Mv)-h)\,dv/v+O(E_M)`$ for $`M=\lceil Nz\rceil\ge2`$ in (3). On $`z\ge2/N`$, rounding $`Nz`$ costs $`O(1/(Nz))`$ by the scaling inequality for $`\rho`$. The integrated error is $`O(E_N)`$ because $`W'(z)=O(z^2)`$ at zero and decays exponentially times a linear factor at infinity. The part with $`z<2/N`$ is $`O(N^{-3})`$. [Block estimate and critical tail asymptotic, equations (1) and (3)](a-power-saving-for-the-phase-error-in-the-unrestricted-real-hecke-cusp.md)

The masses of the two kernels in (4) are $`\pi^2/12`$ and $`2(\ln2)W(\infty)=\pi^2\ln2/4`$. To estimate the error from replacing $`\rho(Nz)`$ by $`\rho(N)`$, write $`r_j=\rho(2^j)`$, with $`r_j=r_0`$ at negative indices. For $`2^a\le z<2^{a+1}`$, monotonicity and $`r_j/r_{j+1}\le2`$ give

~~~math
 \sum_{j=1}^J\left|\frac{\rho(2^j z)}{r_j}-1\right|
 \ll \max(1,2^{-a})(|a|+2)\big(\ln(r_0/r_J)+(|a|+2)\ln2\big).           \tag{5}
~~~

Indeed the absolute ratio error is at most its absolute log ratio times $`\max(1,2^{-a})`$. Bound the log ratio by the sum of adjacent log decreases between the indicated indices. Each decrease occurs at most $`|a|+2`$ times. Extending the upper index beyond $`J`$ adds at most $`(|a|+2)\ln2`$ to the sum of distinct decreases. The same estimate applies to $`zv`$ with $`1\le v\le2`$ after shifting the band by at most one.

The bound in (5) is summable over bands against both kernels. At small $`z`$ their band masses are $`O(2^{2a})`$ and $`O(2^{3a})`$. At large $`z`$ both decay exponentially in $`z`$ up to polynomial factors. Also $`\sum_{j\ge1}E_{2^j}/r_j<\infty`$. Indeed the degree-height bound and the linear degree bound for envelope minimizers give $`r_j\gg(1+j)^{-3}`$ unconditionally. Using (4), (5), $`0\le1-h/r_j\le1`$, and $`P_{2^j}\gg r_j`$ therefore gives

~~~math
 \sum_{j=1}^J\left|\frac{I_{2^j}}{P_{2^j}}-
       3\ln2\left(1-\frac{h}{r_j}\right)\right|
          \ll 1+\ln(r_0/r_J).                                           \tag{6}
~~~

When $`h=0`$, the right side is $`O(\ln(2+J))`$, proving the exceptional-scale estimate and (2). When $`h>0`$, (1) and $`P_N\gg\rho(N)\ge h`$ give convergence to zero at every large width since $`b_N\to h`$. [Degree-height bound](https://arxiv.org/abs/1211.3110) · [Application to the envelope](upper-and-lower-estimates-for-the-real-hecke-cusp-from-individual-winning-units.md#a-decrease-that-forces-high-degrees-at-all-later-widths)

## Separating the first-drop outcomes

The same integral distinguishes a smaller positive measure from the degree-ten benchmark. Integration by parts gives

~~~math
 \int_0^\infty\frac{W(z)}{z^2}\,dz
 =\int_0^\infty\left(\frac1{\sinh z}-\frac{2}{\sinh(2z)}\right)dz
 =\ln2.
~~~

For the last equality start the integral at $`\epsilon`$. The difference reduces to $`\int_\epsilon^{2\epsilon}dz/\sinh z`$. Thus $`NI_N`$ averages $`u_m`$ with weights $`N^{-1}W(m/N)/(m/N)^2`$. If $`u_m`$ is bounded with ordinary Cesàro mean $`U`$, the average tends to $`U\ln2`$. Approximation by interval step functions proves this on compact subintervals of $`(0,\infty)`$. The kernel is $`O(z)`$ at zero and $`O(z^{-2})`$ at infinity, giving uniform control of both tails. If $`u_m\to\infty`$, positivity on $`1\le z\le2`$ gives divergence.

| Behavior of the minimum | Limit of $`NI_N`$ |
| --- | --- |
| The degree-ten benchmark is optimal | In $`[11(\ln2)^2,16(\ln2)^2)`$ |
| Some nontorsion unit has smaller measure | At least $`56(\ln2)^2`$, allowing infinity |
| No unit attains the infimum | Infinity |

Indeed at an attained infimum the actual $`u_m`$ are bounded and have an ordinary Cesàro mean. In the unattained case $`u_m\to\infty`$. After a drop every sufficiently late winning degree is at least 56 by the low-degree census. A limit inferior strictly below $`56(\ln2)^2`$ would rule out the first drop. The upper estimate for the unrestricted minimum remains open. [Cesàro theorem, benchmark torus integral and census input](a-real-cusp-value-of-the-hecke-difference-at-the-first-drop.md)
