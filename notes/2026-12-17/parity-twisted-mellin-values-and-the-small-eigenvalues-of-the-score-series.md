# Parity-twisted Mellin values and the small eigenvalues of the score series

For each minimal polynomial $`P`$ of a nontorsion algebraic unit, set $`d_P=\deg P`$ and $`H_P=\ln M(P)`$. The polynomial $`P^{[m]}`$ has the $`m`$th powers of its roots with multiplicity. Define

~~~math
 g_m=\min_P\ln(2^{d_P}\|P^{[m]}\|_1),\qquad
 r(x)=\min_P\left(H_P+\frac{d_P\ln2}{x}\right),\qquad
 h=\inf_P H_P,\qquad u_m=2g_m-g_{2m}.
~~~

The norm is the sum of absolute coefficients. All minima exist because testing one polynomial bounds the candidates' degrees and measures and hence their coefficients. For every integer $`k`$ take one sample of the parity-twisted series,

~~~math
 A(s)=\sum_{m\ge1}\frac{(-1)^m g_m}{m^s},\qquad
 \tau_k=\frac{2\pi k}{\ln2},\qquad
 c_k=-2A(2+i\tau_k).
~~~

**Theorem.** These samples are the Fourier coefficients of the finite positive measure

~~~math
 \nu=2h\ln2\,d\theta+
       \sum_{m\ge1}\frac{u_m}{m^2}\,\delta_{\log_2 m\bmod 1}
 \qquad(\theta\in\mathbb R/\mathbb Z),                                     \tag{1}
~~~

where $`d\theta`$ has total mass one. Let $`\lambda_K`$ be the least eigenvalue of the Hermitian Toeplitz matrix $`(c_{j-\ell})_{0\le j,\ell<K}`$. With absolute positive comparison constants,

~~~math
 \lambda_K-2h\ln2\asymp r(K)-h
 \qquad(K\ge2),\qquad
 \lambda_K\downarrow 2h\ln2.                                                \tag{2}
~~~

In particular every finite matrix is strictly positive definite. For a reference polynomial $`P_0`$ with $`\lambda=\ln M(P_0)`$, a unit of smaller measure exists exactly when $`\lambda_K<2\lambda\ln2`$ at some finite size. An absolute positive lower bound on $`\lambda_K`$ for all sizes would instead prove $`h>0`$. No such lower bound follows from strict positivity at individual sizes.

## Ordinary convergence at the sample points

Write $`F(x)=xr(x)`$. The coefficient inequalities $`mH_P\le\ln\|P^{[m]}\|_1\le mH_P+d_P\ln2`$ give $`r(m)\le g_m/m\le r(m/2)`$. Thus $`r(x)\downarrow h`$ and $`g_m/m\to h`$. The function $`F`$ is increasing and $`F(x)=O(x)`$ for $`x\ge1`$. Its alternating partial sums are $`O(N)`$ through $`N`$ by summation by parts. The nonnegative errors $`g_m-F(m)`$ sum to $`O(M^{8/5}(\ln(2M))^{4/5})`$ on $`[M,2M)`$ by the mean estimate for the ordinary scores. Summing by dyadic intervals gives the same bound, with $`M`$ replaced by $`N`$, for the alternating partial sums of $`g_m`$. [Mean error in the ordinary scores](a-power-saving-for-the-phase-error-in-the-unrestricted-real-hecke-cusp.md#estimating-all-the-switching-minima-on-a-dyadic-interval)

Partial summation now gives a holomorphic $`A(s)`$ on $`\mathop{\mathrm{Re}}s>8/5`$. On the full vertical line through the sample points, truncating in ordinary order at $`N\ge2`$ gives error $`O((1+|t|)N^{-2/5}(\ln(2N))^{4/5})`$ at $`s=2+it`$. The parity twist acts on the coefficients of the score series. For comparison, the radial level-two difference $`D(X)`$ of the Lambert series $`B(q)=\sum_{m\ge1}g_mq^m/(1+q^m)`$ has Mellin transform, initially for $`\mathop{\mathrm{Re}}s>2`$,

~~~math
 \int_0^\infty t^{s-1}D(1/t)\,dt
 =2^{1-s}(1-2^{-s})\Gamma(s)\zeta(s)
            \sum_{m\ge1}\frac{u_m}{m^s}.
~~~

Indeed $`D(1/t)=2B(e^{-2t})-B(e^{-t})-B(-e^{-t})=\sum_m u_m/\sinh(2mt)`$. Expand the reciprocal hyperbolic sine into exponentials of odd multiples to obtain the formula. [Three-value identity](the-sharp-error-of-modular-approximation-for-the-ordinary-score-series.md#the-three-values)

## The atom sum and the constant mode

Take any minimizer of the score at $`m`$, of degree $`d_m`$. Testing it at $`2m`$ and using the coefficient norm inequality for the product of $`P^{[m]}(T)`$ and $`P^{[m]}(-T)`$ shows that $`u_m\ge d_m\ln2`$. In the other direction the envelope bounds give

~~~math
 0\le u_m\le 2m(r(m/2)-r(2m)),\qquad
 T(M)=\sum_{m\ge M}\frac{u_m}{m^2}\ll r(M/2)-h\quad(M\ge1).                \tag{3}
~~~

Indeed each block $`[2^jM,2^{j+1}M)`$ contributes at most a constant times $`r(2^{j-1}M)-r(2^{j+2}M)`$. Summing telescopes. The atomic measure $`\mu`$ in (1) is therefore finite.

Use $`\widehat\nu(k)=\int e^{-2\pi ik\theta}\,d\nu(\theta)`$. For every integer $`k`$ put $`s=2+i\tau_k`$, so that $`2^s=4`$. Splitting into even and odd indices gives the exact finite identity

~~~math
 \sum_{m\le N}\frac{u_m+2(-1)^m g_m}{m^s}
       =-4\sum_{\substack{N\lt n\le2N\\2\mid n}}\frac{g_n}{n^s}.            \tag{4}
~~~

On the right $`g_n/n=h+o(1)`$ uniformly throughout the interval. The sum of $`n^{-1-i\tau_k}`$ over those even indices differs from half the integral of $`x^{-1-i\tau_k}`$ from $`N`$ to $`2N`$ by $`O_k(1/N)`$, by integrating its derivative over the mesh. The integral is zero for $`k\ne0`$ and equals $`\ln2`$ for $`k=0`$. The two series on the left converge by (3) and ordinary convergence of $`A`$. Consequently

~~~math
 \widehat\mu(k)+2A(2+i\tau_k)=-2h\ln2\,\mathbf1_{k=0}.
~~~

This proves (1), including the constant mode. Negative indices satisfy $`c_{-k}=\overline{c_k}`$. The density $`2h\ln2`$ and the explicit atom sum exhaust the measure since Fourier coefficients determine a finite measure on the circle.

## Upper and lower estimates for the least eigenvalue

For a polynomial $`Q(\theta)=\sum_{\ell=0}^{K-1}v_\ell e^{2\pi i\ell\theta}`$ with $`\sum_\ell |v_\ell|^2=1`$, its Rayleigh quotient is $`2h\ln2+\int |Q|^2\,d\mu`$. The minimum decreases with $`K`$ by inclusion of polynomial spaces. For $`M=\lfloor K/2\rfloor`$, impose vanishing at every $`\log_2m\bmod 1`$ with $`m<M`$. Their common kernel has dimension at least $`K-M+1`$. The matrix for the tail $`m\ge M`$ is positive with trace $`KT(M)`$, since each of its $`K`$ diagonal entries equals $`T(M)`$. Its compression to the common kernel has no greater trace. Some unit vector in that kernel therefore has quotient for the atomic part at most $`2T(M)`$. To apply (3), observe that for $`b\ge1`$,

~~~math
 b^{-1}(r(x)-h)\le r(bx)-h\le r(x)-h.                                     \tag{5}
~~~

This follows term by term from $`H_P-h\ge0`$. Since $`K/(M/2)`$ is bounded, (3) and (5) give the upper bound in (2).

For the lower bound choose a power of two $`M\ge CK`$, with $`C`$ a sufficiently large absolute constant. At every $`M\le m<2M`$ a winning polynomial has $`H_{P_m}\le g_m/m\le r(M/2)`$. Testing it in $`r(M/4)`$ gives

~~~math
 u_m\ge d_m\ln2\ge \frac M4\left(r(M/4)-r(M/2)\right).                     \tag{6}
~~~

The points $`\theta_m=\log_2(m/M)`$ run from zero to within $`1/(M\ln2)`$ of one. Appending the endpoint one gives mesh at most $`1/(M\ln2)`$. The total variation of $`|Q|^2`$ is at most $`2\|Q\|_2\|Q'\|_2\le4\pi K`$ by Parseval. The error in the left Riemann sum is at most the mesh times this variation. Its mesh weights are $`\log_2(1+1/m)\le1/(m\ln2)`$, so, on taking $`C`$ large enough,

~~~math
 \sum_{M\le m<2M}\frac{|Q(\theta_m)|^2}{m}\ge\frac{\ln2}{2}.
~~~

Multiply by (6) and use $`M/m\ge1/2`$ to bound the atomic contribution of this block below by $`(\ln2)(r(M/4)-r(M/2))/16`$. Summing over successive powers of two from $`M_0\in[CK,2CK)`$ telescopes to $`(\ln2)(r(M_0/4)-h)/16`$. Equation (5) bounds this below by an absolute positive multiple of $`r(K)-h`$. This proves (2) for every unit vector. In particular $`r(K)-h\ge2\ln2/K`$ since the nontorsion units have degree at least two.

## What the rate of convergence detects

If $`h`$ is attained in least degree $`d_0`$, its polynomial gives $`r(K)-h\le d_0\ln2/K`$. Any envelope minimizer therefore has degree at most $`d_0`$ and bounded measure. This leaves a fixed finite pool and for all large $`K`$ the minimum equals $`h+d_0\ln2/K`$. If $`h`$ is unattained the degrees of these minimizers tend to infinity, since a bounded-degree subsequence has bounded measure and would have an attaining polynomial recurring infinitely often. Thus $`K(r(K)-h)\to\infty`$. By (2) the spectral error is $`O(1/K)`$ exactly when the infimum is attained.

For the first-drop test, (2) gives $`h=\inf_K\lambda_K/(2\ln2)`$. Since $`h\le\lambda`$, a single strict upper test $`\lambda_K<2\lambda\ln2`$ implies a drop and every drop eventually passes that test. Ruling a drop out requires $`\lambda_K\ge2\lambda\ln2`$ for every $`K`$. The Fourier identity identifies the positive absolutely continuous mass to be bounded below; the atomic estimates quantify its effect on finite matrices.
