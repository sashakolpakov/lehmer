# Individual powered coefficients and sixth-power windows at the first omission

Use the unrestricted minimum $`G_j`$ of $`2^{\deg P}\|P^{[j]}\|_1`$ over minimal polynomials of nontorsion algebraic units. The roots of $`P^{[j]}`$ are the $`j`$th powers of the roots with multiplicity, and the norm sums absolute coefficients. Write $`\tau=1.1762808\ldots`$ for the degree-ten benchmark and $`S`$ for the indices $`m`$ at which $`G_{64m^6}/1024`$ is odd. Suppose a smaller measure exists. Let $`M`$ be the first missing index prime to 31 and take any winner $`P`$ at $`64M^6`$. Write $`d=\deg P`$, $`H=\log\mathcal M(P)`$ and $`g=\log\tau-H`$. Then $`d\ge56`$, $`g>0`$ and $`S`$ is finite. All indices prime to 31 below $`M`$ survive, and every later survivor is below $`2M`$. [Arithmetic input and previous cubic estimate](the-cubic-asymptotic-for-the-actual-level-31-cusp-coefficient.md)

For $`0<\epsilon<1/43`$ one has

~~~math
 1-\frac{20}{d}<\frac{64M^6g}{d\log2}\le1+O_\epsilon(d^{-1/43+\epsilon}),
 \qquad \#(S\cap[M,\infty))\ll_\epsilon M d^{-1/43+\epsilon}.
                                                                    \tag{1}
~~~

In particular the integer $`I=\sum_{m\in S}m^2`$ obtained at the real cusp is $`(10/31)M^3+O_\epsilon(M^2+M^3d^{-1/43+\epsilon})`$. The upper bound on the first ratio holds for any competitor below $`\tau`$ with its own $`d,H,g`$. There is also a pointwise exclusion. Every surviving $`m`$ obeys

~~~math
  \left(\frac mM\right)^6<
   \frac{2-10/d-u(1-u/4)/(16\log2)}{1-20/d},
               \qquad u=2^{-4H/g}.                                  \tag{2}
~~~

In particular an improvement $`g\ge g_0>0`$ puts even the last survivor a fixed distance below $`2^{1/6}M`$ relative to $`M`$ as $`d`$ tends to infinity. The estimates do not bound the first omission itself by an absolute constant.

## A pointwise deficit for every coefficient norm

Let $`R`$ be a monic real integer polynomial of degree $`d\ge2`$ with nonzero roots and $`R(1)R(-1)\ne0`$. Put $`u_R=\mathcal M(R)^{-2/d}`$. Then

~~~math
 \log\frac{\|R\|_1}{\mathcal M(R)}
       \le d\log2-\frac d{16}u_R(1-u_R/4).                          \tag{3}
~~~

Write the roots as $`z_i=r_ie^{i\theta_i}`$, put $`t_i=\max(1,r_i)`$, $`s_i=\min(r_i,1/r_i)`$ and $`b_i=s_ie^{i\theta_i}`$. With two linear factors the difference between the product of their normalized norms $`(1+s_i)(1+s_j)`$ and the normalized norm of their product equals
$`(r_i+r_j-|z_i+z_j|)/(t_it_j)`$. Rationalizing this difference and using $`r_i+r_j\le2t_it_j`$ bounds it below by $`s_i s_j(1-\cos(\theta_i-\theta_j))/2`$. Since $`(1+s_i)(1+s_j)\le4`$, grouping these two factors therefore saves at least $`s_i s_j(1-\cos(\theta_i-\theta_j))/8`$ in the logarithm.

Take a uniform matching of the factors leaving one singleton when $`d`$ is odd. Each pair is included with probability at least $`1/d`$. Submultiplicativity bounds the logarithm of the norm by the sum of the log norms of the products in every matching. Write $`a=d^{-1}\sum_i s_i`$ and $`v=d^{-1}|\sum_i b_i|`$. Summing over all unordered pairs gives $`\sum_{i<j}s_i s_j(1-\cos(\theta_i-\theta_j))=d^2(a^2-v^2)/2`$. Also $`\log((1+s_i)/2)\le-(1-s_i)/2`$. The total log saving from $`d\log2`$ is thus at least

~~~math
     d\big((1-a)/2+(a^2-v^2)/16\big)\ge d(1-v^2)/16 .
~~~

The mean of the $`b_i`$ is real by conjugacy. At the closer of $`w=1,-1`$, the mean of $`|w-b_i|^2`$ is at most $`2-2v`$. Its geometric mean is at least $`u_R`$, since $`|w-b_i|=|w-z_i|/t_i`$ on the circle and $`|R(w)|\ge1`$. Hence $`v\le1-u_R/2`$, proving (3).

Apply this to $`R=P^{[j]}`$ at $`j=64m^6`$. At a survivor the benchmark score is at least $`2^{10}\tau^j`$ and at most the score of $`P`$. The elementary norm bound first gives $`jg\le(2d-10)\log2`$. Thus $`u_R=\exp(-2jH/d)\ge u`$, and $`u_R(1-u_R/4)`$ increases on $`[0,1]`$. Bound (3) gives $`jg/(d\log2)\le2-10/d-u(1-u/4)/(16\log2)`$. At $`M`$ the strict winning inequality is $`64M^6g>(d-20)\log2`$. Dividing proves (2).

## Mean coefficient length on a sixth-power window

Let $`P`$ be any monic irreducible nontorsion unit polynomial of degree $`d`$ with $`H=\log\mathcal M(P)\le\log2`$. Define $`E_j=\log\|P^{[j]}\|_1-jH\ge0`$. For fixed $`c>0`$, uniformly on intervals $`J`$ of $`W`$ positive consecutive integers with $`\min J\ge c d^{1/6}`$ and $`W`$ between fixed positive constant multiples of $`d^{7/43}/\log(2d)`$,

~~~math
             \frac1{Wd}\sum_{m\in J}E_{64m^6}
                       \ll_{\epsilon,c} d^{-1/43+\epsilon}.          \tag{4}
~~~

The constant may depend on the two comparison constants for $`W`$. Write $`e(z)=e^{2\pi i z}`$, $`w_i=\min(|\alpha_i|,1/|\alpha_i|)e(\theta_i)`$ for the reflected roots and $`b_k(m)=d^{-1}\sum_i w_i^{64km^6}`$. The discriminant and logarithm-smoothing estimates give

~~~math
 \sum_{v\ge1}\frac{e^{-v/d}}v
      \left|d^{-1}\sum_i w_i^v\right|^2\ll\frac{\log(2d)}d,\qquad
 \frac{E_{64m^6}}d\ll\frac{\log(2d)}d+\delta+
                   \sum_{k\ge1}\frac{(1-\delta)^k}k|b_k(m)|.
~~~

These estimates apply to every $`0<\delta<1/2`$. [Discriminant energy and circle smoothing](../2026-12-16/the-fifth-hecke-digit-in-the-transition-of-the-actual-square-width-scores.md#a-uniform-finite-estimate-on-square-windows)

Put $`h=W^{-6}`$ and $`l=64k`$. For $`1\le k\le d^{1/43}(\log(2d))^2`$, one has $`lW^6\le d`$ at sufficiently large $`d`$. Call a root near if $`|w_i|^l\ge e^{-h}`$. The others contribute $`O(\exp(-c^6d/W^6))`$ to each $`b_k(m)`$. Let $`\mu_B`$ be the number of near roots with $`l\theta_i`$ in the grid cell $`B`$ of length $`h`$ modulo one, divided by $`d`$. Then

~~~math
                   \sum_B\mu_B^2\ll h+\frac{l\log(2d)}d.             \tag{5}
~~~

To see this smooth each of the $`d`$ points by the circle Poisson kernel centered at $`l\theta_i`$ of radius $`e^{-h}|w_i|^l`$, and let $`f`$ be the normalized sum of these densities. For a near root this radius lies between $`e^{-2h}`$ and $`e^{-h}`$, so a fixed positive portion of the kernel lies within angular distance $`h`$ of its center. This follows by integration of $`(1-r^2)/(1-2r\cos(2\pi x)+r^2)`$ on $`[-h,h]`$. Therefore $`\mu_B\ll\int_{3B} f`$, where $`3B`$ adjoins the two neighboring cells. Cauchy–Schwarz and bounded overlap give $`\sum_B\mu_B^2\ll h\|f\|_2^2`$. By Fourier expansion

~~~math
 \|f\|_2^2=1+2\sum_{t\ge1}e^{-2th}
                 \left|d^{-1}\sum_i w_i^{lt}\right|^2
             \ll 1+lW^6\log(2d)/d .
~~~

Indeed $`l/d\le h`$ and $`lt e^{-th}\ll lW^6`$. The discriminant bound on frequencies $`v=lt`$ proves (5).

Dualize the mean $`\sum_{m\in J}|b_k(m)|`$ by complex weights of absolute value at most one. A near root gives a weighted sixth-power phase sum with a decreasing nonnegative radial weight at most one. Summation by parts bounds its modulus by the maximum of unweighted radial-prefix sums with the complex weights retained. Write $`m=A+s`$ for $`1\le s\le W`$. For the resulting fixed coefficients $`|c_s|\le1`$ define

~~~math
 T(a_1,\dots,a_6)=W^{-1}\sum_{s=1}^W c_s
                         e\!\left(\sum_{j=1}^6 a_js^j\right).
~~~

Every normalized partial sum for this root is bounded by $`O(\log(2W))`$ times $`\sup_{a_1,\ldots,a_5}|T(a_1,\ldots,a_5,l\theta_i)|`$. The shift $`A`$ changes only lower coefficients and a constant phase. To complete any prefix, expand its indicator on the cyclic group of order $`W`$; the geometric-sum estimate gives sum of absolute normalized Fourier coefficients $`O(\log(2W))`$ and the added twists change only $`a_1`$.

Grid coordinate $`j`$ in cells of length $`W^{-j}`$, giving $`W^{21}`$ boxes $`C`$. The critical Vinogradov mean value theorem gives

~~~math
        \sum_C \sup_C |T|^{42} \ll_\epsilon W^\epsilon .               \tag{6}
~~~

Indeed the torus integral of $`|T|^{42}`$ is at most $`W^{-42}J_{21,6}(W)\ll_\epsilon W^{-21+\epsilon}`$, since each coefficient product in the orthogonality expansion has modulus at most one. For $`P_1=T^{21}`$ the sum of squared suprema over the boxes is at most a fixed multiple of $`W^{21}\int|P_1|^2`$. In a unit cube iterating the elementary inequality $`\sup|u|^2\le2\int(|u|^2+|u'|^2)`$ in each coordinate bounds the supremum by the sum of the integrals of the mixed first derivatives squared, including order zero. Rescale each box, sum and apply Parseval; in coordinate $`j`$ differentiation costs at most $`2\pi\cdot21W^j`$, canceled by the side length $`W^{-j}`$. This proves (6) uniformly in the weights. [Bourgain, Demeter and Guth, Vinogradov's mean value theorem](https://annals.math.princeton.edu/2016/184-2/p07)

For a leading cell $`B`$ write $`v_B=\sup_{a_6\in B,\,a_1,\ldots,a_5}|T|`$. Then $`\sum_B v_B^{42}`$ is bounded by (6). Hölder on the $`W^6`$ leading cells and Cauchy–Schwarz with (5) give

~~~math
  \sum_B\mu_B v_B\ll_\epsilon
    W^{-1/7+\epsilon}(1+lW^6\log(2d)/d)^{1/2}.
~~~

This bounds the near-root contribution to the mean of $`|b_k(m)|`$, with the prefix completion logarithm absorbed by changing $`\epsilon`$. In the range of $`k`$ above the factor in parentheses is bounded. Take $`\delta=d^{-1/43}`$. The tail beyond $`d^{1/43}(\log(2d))^2`$ in the smoothed series is negligible, by $`|b_k|\le1`$. Also $`d/W^6\gg d^{1/43}`$, and $`W^{-1/7}\ll d^{-1/43}(\log(2d))^{1/7}`$. Summation over $`k`$ costs at most $`\log(1/\delta)`$. This proves (4). A longer interval can be partitioned into comparable windows with the same bound.

## Uniformity at the first omission

For clarity, take a large $`d`$ and put $`e_d=d^{-1/43}`$ and $`\rho=64M^6g/(d\log2)`$. For the upper bound on $`\rho`$ assume $`\rho\ge1`$, so $`M\gg d^{1/6}`$. The winner has this order of magnitude as a lower bound for $`M`$ even when $`\rho<1`$, by the strict comparison at $`M`$. Among the $`W'`$ indices just before $`M`$, all those prime to 31 survive. There are at least $`30W'/31-1`$ of them. At each such index

~~~math
        E_{64m^6}/d\ge [\rho(1-W'/M)^6-1+10/d]\log2 .
~~~

If $`M\ge d^{8/43}`$, use an interval of width $`W'\asymp d^{7/43}/\log(2d)`$, so $`W'/M=O(e_d)`$. Its left endpoint is $`\gg d^{1/6}`$, and (4) bounds the eligible mean since $`E_j\ge0`$. Thus $`\rho\le1+O_\epsilon(d^{-1/43+\epsilon})`$. For the survivor count use dyadic bands $`M(1+s)\le m<M(1+2s)`$ starting at $`s=e_d`$, through $`2M`$. The strict winning inequality gives $`E_{64m^6}/d\gg s`$ at each survivor for large $`d`$. Each full band has length of order $`sM\gg d^{7/43}`$, so (4) bounds its mean. Each contributes $`O_\epsilon(Md^{-1/43+\epsilon})`$ survivors. Extend the final band if necessary, and absorb the number $`O(\log(2d))`$ of bands by reducing $`\epsilon`$ in (4). The initial interval costs $`O(1+Me_d)`$.

For $`M\le d^{8/43}`$ use the weighted gcd estimate instead. At a winner it already bounds the survivor proportion by

~~~math
 \ll\frac{\log(2d)}d+
       \left(\frac{M^5\log(2dM)\log(2d)}d\right)^{1/3}
 \ll_\epsilon d^{-1/43+\epsilon}.
~~~

For $`\rho\ge1`$ take $`W'=\lceil M e_d\rceil`$ predecessors. The same weighted inequality bounds their eligible mean $`E_{64m^6}/d`$ by

~~~math
 O\left(\frac{\log(2d)}d+
     \sqrt{\frac{M^6\log(2dM)\log(2d)}{dW'}}\right)
       \ll_\epsilon d^{-1/43+\epsilon},
~~~

since $`M^5/d\le d^{-3/43}`$. Also $`W'\to\infty`$ and $`W'/M=O(e_d)`$ since $`M\gg d^{1/6}`$. Substitution into the lower bound at a predecessor proves the upper bound on $`\rho`$. Bounded degrees and small $`M`$ use the elementary score bound at a preceding eligible width ($`g\ll d/M^6`$ for $`M\ge4`$). The prefix square sum is $`(10/31)M^3+O(M^2)`$ and every other survivor is below $`2M`$, giving the stated result for $`I`$. [Weighted gcd estimate and lower bound at survivors](the-cubic-asymptotic-for-the-actual-level-31-cusp-coefficient.md#a-stronger-estimate-when-the-winning-measure-improvement-is-substantial)
