# The cubic asymptotic for the actual level-31 cusp coefficient

Let $`G_j`$ be the minimum of $`2^{\deg P}\lVert P^{[j]}\rVert_1`$ over minimal polynomials of nontorsion algebraic units. The roots of $`P^{[j]}`$ are the $`j`$th powers of the roots of $`P`$, with multiplicity. Put

~~~math
 c_m=(G_{64m^6}/1024)\bmod 2,\qquad S=\{m\ge1:c_m=1\}.
~~~

Suppose a measure below the degree-ten benchmark $`\tau=1.1762808\ldots`$ exists. The set $`S`$ is then finite. Let $`M`$ be the least positive integer prime to 31 missing from $`S`$, and let $`d`$ be the degree of **any** polynomial attaining $`G_{64M^6}`$. Write $`I=\sum_{m\in S}m^2`$. This integer is the quadratic cusp coefficient of the unrestricted score product, and $`12I`$ is the index of its Jacobi theta block. [Cusp coefficient and theta block](a-quadratic-cusp-coefficient-and-a-jacobi-index-for-the-first-drop.md)

**Theorem.** With absolute implied constants and $`\gamma=1/1600`$,

~~~math
 \#\{m\in S:m\ge M\}\ll M d^{-\gamma},\qquad
 I=\frac{10}{31}M^3+O\!\left(M^2+M^3 d^{-\gamma}\right).
                                                                    \tag{1}
~~~

In particular $`I=(10/31)M^3+O(M^3/(\log\log(16M))^\gamma)`$, uniformly in the possible first omission. If the winner has at most $`s`$ roots outside the unit disk, with $`s`$ fixed, the error improves to $`O_s(M^3/(\log(2M))^{\gamma/s})`$. This applies with $`s=1`$ to a Salem winner. These statements concern the size of the index at a hypothetical drop. The existence of a drop remains open.

## Excess coefficient length on sixth-power indices

Fix a monic irreducible unit polynomial $`P`$ of degree $`d\ge2`$ with $`0<H=\log\mathcal M(P)\le\log 2`$, where $`\mathcal M`$ denotes Mahler measure. Set $`E_j=\log\lVert P^{[j]}\rVert_1-jH\ge0`$. For any interval $`J_0`$ of $`W\ge2`$ consecutive positive integers, put $`D_0=\log(2d)/\sqrt d`$. Uniformly in the position of the interval, for large $`d`$,

~~~math
 \frac{1}{Wd}\sum_{m\in J_0}E_{64m^6}
 \ll D_0^{1/385}
       +\left(\frac{\log(2W)}{W}\right)^{1/64}\log(2d).
                                                                    \tag{2}
~~~

To prove this let the roots be $`\alpha_i=|\alpha_i|e^{2\pi i\theta_i}`$ and write $`w_i=\min(|\alpha_i|,|\alpha_i|^{-1})e^{2\pi i\theta_i}`$. The discrepancy $`\Delta`$ of the angles on arcs is $`O(D_0)`$ by the integral discriminant bound and the Erdős–Turán inequality. The same reflected-root estimate, obtained by smoothing $`\log|1-z|`$ on the disk and using Parseval, gives, for $`0<\delta<1/2`$,

~~~math
 \frac{E_{64m^6}}{d}
 \ll\frac{\log(2d)}d+\delta
       +\sum_{k\ge1}\frac{(1-\delta)^k}{k}|b_k(m)|,\qquad
 b_k(m)=\frac1d\sum_i w_i^{64km^6}.
~~~

Both input inequalities allow repeated roots after powering. [Proof of the discriminant and smoothing estimates](../2026-12-16/the-fifth-hecke-digit-in-the-transition-of-the-actual-square-width-scores.md#a-uniform-finite-estimate-on-square-windows)

For each $`k\ge1`$ we claim

~~~math
 \frac1W\sum_{m\in J_0}|b_k(m)|
 \ll (kD_0)^{1/384}+
        \left(\frac{\log(2W)}W\right)^{1/64}.                       \tag{3}
~~~

Expand the mean of $`|b_k|^2`$ over pairs $`i,j`$. The factor $`|w_iw_j|^{64km^6}`$ decreases in $`m`$ on positive indices, so summation by parts bounds the absolute pair contribution by the maximum over subintervals of the unweighted phase sum, divided by $`W`$. Denote this normalized maximum by $`A_{ij}`$. For each integer $`1\le J\le W`$, five van der Corput differences give

~~~math
 A_{ij}^{32}\ll\frac1J+
 \frac1{J^5}\sum_{1\le h_1,\ldots,h_5\le J}
        \min\left(1,\frac{1}{W\|v(\theta_i-\theta_j)\|}\right),
 \qquad v=64\cdot720 k\prod_{\ell=1}^5 h_\ell .                    \tag{4}
~~~

Use one for the minimum at integral arguments. Indeed, after one difference the squared normalized sum is bounded by $`O(1/J)`$ plus $`O(1)`$ times the average of the normalized absolute shifted correlations. Zero padding outside the current subinterval removes endpoint conditions and keeps the shifted domains intervals of length at most $`W`$. Raise to the next power using Jensen on the averages and iterate. At the fifth difference the remaining phase is linear with slope $`v(\theta_i-\theta_j)`$, so its normalized sum is bounded by the displayed geometric-sum estimate. This argument is uniform over the starting subinterval. [Van der Corput differencing](https://websites.umich.edu/~hlm/math775/ch17.pdf#page=9)

For each $`j`$ and $`0<u\le1/2`$, the fraction of $`i`$ with $`\|v(\theta_i-\theta_j)\|\le u`$ is at most $`2u+O(v\Delta)`$, since the preimage consists of $`v`$ arcs of total length $`2u`$. Integrating the level sets of the truncated reciprocal in (4) bounds its mean over pairs by $`O(\log(2W)/W+kJ^5D_0)`$. Take $`J=\max(1,\lfloor\min(W,(kD_0)^{-1/6})\rfloor)`$ when $`kD_0\le1`$. Jensen bounds the average $`A_{ij}`$ by the $`1/32`$ power of the bound for the average of $`A_{ij}^{32}`$. Cauchy–Schwarz bounds the mean of $`|b_k|`$ by the square root of its mean square, giving (3). For $`kD_0>1`$ the trivial bound suffices.

Finally $`\sum_{k\ge1}(1-\delta)^k k^{-1+1/384}\ll\delta^{-1/384}`$ by comparison with the exponential integral, whereas $`\sum_{k\ge1}(1-\delta)^k/k=\log(1/\delta)`$. At sufficiently large $`d`$ take $`\delta=D_0^{1/385}`$. This proves (2).

## The winning polynomial at the first omission

Choose a minimizer $`P`$ at $`64M^6`$. Write $`\mu=\mathcal M(P)`$ and $`g=\log(\tau/\mu)`$. The arithmetic comparison gives $`d\ge56`$, $`g>0`$, and

~~~math
 64M^6g>(d-20)\log2,\qquad
 S\cap[M,\infty)\subseteq [M,(17/6)^{1/6}M).
~~~

Indeed the winner scores strictly below the benchmark at the first omission. At an eligible surviving index the benchmark gives the unrestricted score. At width $`j`$ the benchmark score is between $`2^{10}\tau^j`$ and $`2^{20}\tau^j`$. [Arithmetic comparison and transition interval](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

In particular $`M\gg d^{1/6}`$ since $`g<\log\tau`$. All possible later survivors lie among the $`M`$ consecutive indices starting at $`M`$. Applying (2) to that interval of length $`W=M`$ gives mean $`E_{64m^6}/d=O(d^{-1/800})`$. Indeed the first term in (2) is $`O(d^{-1/770}(\log(2d))^{1/385})`$ and the second is $`O(d^{-1/384}(\log(2d))^{1+1/64})`$. Bounded degrees are absorbed in the constant by $`E_j/d\le\log2`$.

If $`m\ge M`$ survives, the score of $`P`$ is at least the lower benchmark bound at $`64m^6`$. Consequently

~~~math
 \frac{E_{64m^6}}d
 \ge\frac{64m^6 g-(d-10)\log2}{d}
 \ge\left[\left(1-\frac{20}{d}\right)(m/M)^6-1+\frac{10}d\right]\log2 .
~~~

For $`m\ge M(1+d^{-\gamma})`$ this is $`\gg d^{-\gamma}`$ for sufficiently large $`d`$. Markov's inequality bounds the number of such survivors by $`O(Md^{-1/800+\gamma})`$. The intervening interval has at most $`1+Md^{-\gamma}`$ indices, and $`Md^{-\gamma}\gg1`$. This proves the first estimate in (1). All indices prime to 31 below $`M`$ survive and every survivor is prime to 31. Their squared sum below $`M`$ is $`(10/31)M^3+O(M^2)`$, while each later survivor costs at most $`4M^2`$. This gives (1).

To remove the degree parameter, take a positive $`m<M`$ prime to 31 with $`m\ge M/2`$ for $`M\ge4`$, choosing either $`M-1`$ or $`M-2`$. At this benchmark width, the upper score $`4^d\mu^{64m^6}`$ for $`P`$ is at least $`2^{10}\tau^{64m^6}`$. Thus $`g\ll d/M^6`$. On the other hand $`\mu`$ is a signed product of the $`s`$ exterior roots of $`P`$. It is an algebraic integer of degree at most $`\binom ds`$, and every conjugate has absolute value at most $`\mu`$. Every conjugate of $`\tau`$ has absolute value at most $`\tau`$. The nonzero norm of $`\tau-\mu`$ in their compositum, of degree at most $`10\binom ds`$, therefore gives

~~~math
 g\ge(\tau-\mu)/\tau\ge \tau^{-1}3^{1-10\binom ds}.
~~~

We used $`2\tau<3`$ for every factor apart from the specified one. Hence $`\log M\ll \binom ds+\log(2d)`$, giving $`d\gg \log\log(16M)`$ by $`\binom ds\le 2^d`$ and $`d\gg_s(\log(2M))^{1/s}`$ for fixed $`s`$. Substitution in (1) proves both stated estimates.

## A stronger estimate when the winning measure improvement is substantial

Let $`A=S\cap[M,\infty)`$ and $`K=|A|`$. With the actual improvement $`g=\log(\tau/\mu)`$, one also has

~~~math
 \frac{K}{M}\ll\frac{\log(2d)}d+
          \left(\frac{\log(2dM)\log(2d)}{Mg}\right)^{1/3}.           \tag{5}
~~~

In particular if $`g\ge g_0>0`$, the number of survivors after the first omission is $`O_{g_0}(M^{2/3}(\log(2M))^{2/3})`$. The excess of $`I`$ over the known prefix sum is then $`O_{g_0}(M^{8/3}(\log(2M))^{2/3})`$. The lower cutoff on $`g`$ is only used for this last specialization.

Indeed the lower bound on $`E_{64m^6}`$ at a survivor, together with $`(1+x)^6\ge1+6x`$ and $`d\ge56`$, gives

~~~math
 E_{64m^6}\ge\big(3d(m-M)/M-10\big)\log2 .
~~~

Since $`M`$ is missing, the sum of $`m-M`$ over the $`K`$ distinct survivors is at least $`K(K+1)/2`$. Apply the discriminant bound for weighted sums of $`E_j`$ with weight one at exactly the widths $`j=64m^6`$ for $`m\in A`$. It gives

~~~math
 \sum_{m\in A}E_{64m^6}\ll K\log(2d)+
          \sqrt{d\log(2dM)\log(2d)
                   \sum_{m,n\in A}\gcd(m,n)^6}.
~~~

Here the largest width is $`O(M^6)`$ and the factor 64 in each gcd is absolute. For each $`m\in A`$ the row sum of the sixth powers of the gcds is $`O(M^6)`$. In fact, for each $`a\mid m`$ there are at most $`2Ma/m`$ positive multiples of $`m/a`$ through $`2M`$. Summing $`(m/a)^6(2Ma/m)`$ over $`a\mid m`$ costs at most $`2Mm^5\zeta(5)`$. [Weighted discriminant bound, inequality (5)](../2026-12-16/where-the-odd-index-score-selector-ends-in-a-moving-window.md#a-finite-gcd-bound-and-relative-accuracy-near-the-square-root-of-the-degree)

Combining the two estimates gives $`dK^2/M\ll K\log(2d)+M^3\sqrt{dK\log(2dM)\log(2d)}`$. When $`K>0`$, one of the two summands dominates. This bounds $`K/M`$ by a constant times $`\log(2d)/d+(M^5\log(2dM)\log(2d)/d)^{1/3}`$. Use $`g\ll d/M^6`$ from the preceding eligible index to obtain (5), enlarging the absolute constant for $`M<4`$. If $`g\ge g_0`$ then $`d\asymp_{g_0}M^6`$ by the comparisons at $`M`$ and its predecessor, which yields the claimed power saving.

## Locating the first omission from the measure improvement per degree

The preceding indices determine where the transition begins. Write

~~~math
      \delta_d=\left(\frac{\log(2d)}{\sqrt d}\right)^{1/385}.
~~~

For **every** polynomial of degree $`d`$ giving the winning score at the first omission, its improvement $`g=\log(\tau/\mu)`$ satisfies

~~~math
        1-\frac{20}{d}
        < \frac{64M^6 g}{d\log2}
        \le 1+O(\delta_d).                                             \tag{6}
~~~

The upper bound holds for every competitor of measure below the benchmark, regardless of whether it wins there. For the winner, when $`g\ge g_0>0`$, the relative error in (6) improves to $`O_{g_0}(M^{-1/3}\log^{2/3}(2M))`$.

Indeed write $`\rho=64M^6g/(d\log2)`$. To prove the upper bound we may take $`\rho\ge1`$, which forces $`M\gg d^{1/6}`$ because $`g<\log\tau`$. Every eligible index in $`[M-W,M)`$ survives, for any $`1\le W\le M/2`$. On each such index $`m`$ the score of this competitor is at least the benchmark score, whence

~~~math
       E_{64m^6}/d\ge [\rho(1-W/M)^6-1+10/d]\log2 .
~~~

Take $`W=\lfloor M^{2/3}\rfloor`$ at large $`M`$. At least $`30W/31-1`$ indices are eligible there. Nonnegativity and (2) bound their mean by $`O(\delta_d+(\log(2W)/W)^{1/64}\log(2d))`$. Consequently $`\rho\le1+O(\delta_d)`$: the second term is $`O(d^{-1/576}(\log(2d))^{1+1/64})`$ and $`W/M\ll d^{-1/18}`$. The lower bound in (6) is the strict winning inequality. Bounded $`d`$ and small $`M`$ are covered by increasing an absolute constant, using the score comparison at a preceding eligible width for $`M\ge4`$, and $`g<\log\tau`$ otherwise.

For the fixed-improvement estimate use the weighted discriminant bound from (5) on the eligible indices in the preceding window. The same gcd row sum bounds their mean of $`E_{64m^6}/d`$ by

~~~math
 O\left(\frac{\log(2d)}d+
      \sqrt{\frac{M^6\log(2dM)\log(2d)}{dW}}\right).
~~~

For $`g\ge g_0`$ at a winner one has $`d\asymp_{g_0}M^6`$. Choose $`W`$ of order $`M^{2/3}\log^{2/3}(2M)`$ to balance this bound with $`W/M`$. This proves the stated relative error.

The same short-interval argument improves the error in (1). For $`s\ge\delta_d`$ on successive dyadic bands $`M(1+s)\le m<M(1+2s)`$ through $`2M`$, the interval length is comparable to $`sM`$ and its mean of $`E_{64m^6}/d`$ is $`O(\delta_d)`$ by (2). Indeed $`sM\gg\delta_d d^{1/6}`$ makes the second term there $`O(\delta_d)`$ uniformly. Every survivor on that band has $`E_{64m^6}/d\gg s`$ for large $`d`$. Thus at most $`O(M\delta_d)`$ survive on each band. The initial interval has $`O(1+M\delta_d)`$ sites and there are $`O(\log(2d))`$ bands. The total is $`O(M\delta_d\log(2d))`$.

There is a version with no winner in the formula. In the branch with a smaller measure let

~~~math
 B_*=\max_{\mathcal M(P)<\tau}
         \frac{\log(\tau/\mathcal M(P))}{\deg P},\qquad
 L_*=\left(\frac{\log2}{64B_*}\right)^{1/6}.
~~~

Here $`P`$ ranges over the same minimal polynomials of nontorsion units. The maximum is attained: the ratio is at most $`\log\tau/\deg P`$, and there are finitely many polynomials of bounded degree and measure. At a hypothetical late omission,

~~~math
 \frac M{L_*}=1+O\big((\log\log(16M))^{-1/780}\big),\qquad
 I=\frac{10}{31}\sqrt{\frac{\log2}{64B_*}}\,
         \left(1+O\big((\log\log(16M))^{-1/780}\big)\right).           \tag{7}
~~~

For the lower bound on $`M/L_*`$ apply the lower bound in (6) to a winner and use $`g/d\le B_*`$. For the upper bound apply (6) to an optimizer for $`B_*`$. The norm argument above applies to any competitor below the benchmark using the preceding eligible index. Both degrees are therefore $`\gg\log\log(16M)`$. Now $`\delta_d\log(2d)=O(d^{-1/780})`$. The improved survivor estimate and the explicit prefix sum give the second formula in (7). These asymptotics are uniform comparisons among the possible data. They supply no absolute lower bound on $`B_*`$ when it is positive.
