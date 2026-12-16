# A level-two Eisenstein series and the first drop at minus one

Let $`G_j`$ be the minimum of $`2^{\deg P}L(P^{[j]})`$ over monic irreducible integer unit polynomials with nontorsion roots. The polynomial $`P^{[j]}`$ has the $`j`$th powers of the roots of $`P`$ as its roots, with multiplicities. The norm $`L`$ is the sum of the absolute coefficients. Write $`g_j=\log G_j`$, $`b_j=g_j/j`$, and $`h=\inf_P\log M(P)`$, where $`M(P)`$ is Mahler measure. Let $`T_j`$ be the score of the degree-ten benchmark, of measure $`\tau`$. A first drop is the first dyadic width $`D\ge64`$ at which $`G_D<T_D`$. Such a width exists exactly when $`h<\log\tau`$. [Score comparison and persistence](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

There are two different orders of growth at the same cusp. The leading term of an odd-index Lambert series of $`g_j`$ has the shape of a weight-two Eisenstein series on almost all dyadic scales. Subtracting the series at two widths cancels the part linear in the width. At $`q=-e^{-t}`$, the resulting series is a positive weighted mean up to a known negative factor. Its value separates the two first-drop alternatives.

For the raw series $`\sum G_jq^j`$, the lower bound on coefficient growth already excludes weakly holomorphic modular forms of fixed weight and congruence level. [Coefficient bound for the unmodified scores](a-theta-lift-of-the-first-dyadic-drop-and-its-modular-weight.md#the-generating-function-of-the-unmodified-integer-scores)

## The test at one cusp

Fix $`m=4096`$. For $`n\ge1`$ and $`t>0`$ put

~~~math
v_n=2g_{mn}-g_{2mn},\qquad
S(t)=\frac{\displaystyle\sum_{n\ge1,\ n\ {\rm odd}}v_n/(e^{nt}+1)}
           {\displaystyle\sum_{n\ge1,\ n\ {\rm odd}}1/(e^{nt}+1)}.
~~~

* If there is no drop, $`S(t)<24\log 2`$ for **every** $`t>0`$, and its limit as $`t\downarrow0`$ lies in $`[11\log 2,16\log 2)`$.
* If the first drop is at $`D`$, put $`N=\lceil17D/(6m)\rceil`$. Then $`S(t)>49\log 2`$ for **every** $`0<t\le1/(8N)`$, and $`\liminf_{t\downarrow0} S(t)\ge56\log 2`$.
* If the infimum $`h`$ is unattained, $`S(t)\to+\infty`$.

In particular, an independent bound $`\liminf_{t\downarrow0}S(t)<56\log 2`$ would prove that the benchmark attains the sharp infimum. A value at least $`24\log 2`$ at any height would prove that some unit has smaller measure. These are statements about the unrestricted minima.

For the proof, a winner of degree $`d`$ at $`mn`$ gives $`v_n\ge d\log 2`$, since $`L(A^{[2]})\le L(A)^2`$. With no drop the benchmark wins at every ordinary width $`j\ge4096`$. At $`j=mn`$ its powered polynomial is $`(X^2-(T+T^{-1})X+1)Q(X)`$, where $`T=\tau^j>10`$ and $`Q=\prod_{i=1}^4(X^2-2c_iX+1)`$, with $`-1\le c_i\le1`$. Set $`u=\prod_i|c_i|`$. Since $`(1+a)(1+b)\le2(1+ab)`$ on $`[0,1]^2`$, we have $`L(Q)\le16\prod_i(1+|c_i|)\le128(1+u)`$. The two end coefficients and evaluation at $`-1`$ give $`L(Q^{[2]})\ge\max(2,256u^2)`$. Consequently

~~~math
 \frac{L(Q)^2}{L(Q^{[2]})}\le8192(1+\sqrt{2}/16)^2<10000.
~~~

The upper bound is largest where $`256u^2=2`$. Including the outer quadratic in the ratio increases this bound by at most $`((T+1)/(T-1))^2`$, by the triangle inequality in the numerator and the reverse triangle inequality in the denominator. The result is smaller than $`2^{14}`$. Restoring the degree factor $`2^{10}`$ gives $`v_n<24\log 2`$.

For the cusp limit, the benchmark has four independent unit-circle root angles $`\theta=(\theta_1,\ldots,\theta_4)`$. Write

~~~math
f(u)=10\log2+\log L\!\left(\prod_{j=1}^4(X^2-2\cos u_j\,X+1)\right).
~~~

Then $`v_n=2f(mn\theta)-f(2mn\theta)+o(1)`$. Both angle sequences on odd $`n`$ are equidistributed on the four-torus, so their difference with these weights has mean $`\int f`$ for normalized Haar measure. Partial summation gives the same limit for $`S(t)`$, since $`1/(e^u+1)`$ is decreasing and integrable with integral $`\log 2`$. The bound on $`\int f`$ comes from Parseval for the degree-eight product. [Benchmark torus integral and bounds](the-cusp-limit-of-the-dyadic-defect-of-the-score.md#separation-at-the-degree-ten-benchmark)

At a first drop, take a winning polynomial of degree $`d\ge56`$ and measure $`\mu`$. The score bounds give $`D\log(\tau/\mu)>(d-20)\log2`$. Since $`(2d-10)/(d-20)\le17/6`$, the same polynomial beats $`T_j`$ at every integer $`j\ge17D/6`$. At such widths $`j\ge4096`$ the ordinary-width comparison and degree bound force every winning degree to be at least 56. Hence $`v_n\ge56\log2`$ for $`n\ge N`$. [Ordinary-width comparison](a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves) · [Persistence at ordinary widths](how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

Write $`k(u)=1/(e^u+1)`$. Monotone integral comparison on the odd mesh gives $`t\sum_{n\ {\rm odd}} k(nt)\ge(\log2)/2-t/2`$ (integrating from $`t`$ gives the stronger error $`t/4`$). The part from $`n<N`$ is at most $`tN/4`$, by counting the odd indices and using $`k(0)=1/2`$. For $`t\le1/(8N)`$ the missing fraction is at most $`(1/32)/((\log2)/2-1/16)<1/8`$. This gives the stated finite-height lower bound. At fixed $`N`$ the missing fraction tends to zero. For unattained $`h`$, the least winning degree tends to infinity. Otherwise some bounded-degree, bounded-measure polynomial would win infinitely often and attain $`h=\lim b_j`$, by finiteness of the corresponding coefficient box. This proves divergence.

## The exact level-two relation

For any fixed width $`m\ge1`$ put $`q=e^{2\pi iz}`$ and define

~~~math
F_m(z)=1+24\sum_{n\ge1,\ n\ {\rm odd}}
 \frac{g_{mn}}{g_m}\frac{q^n}{1-q^n},\qquad
E(z)=2E_2(2z)-E_2(z)=1+24\sum_{n\ge1,\ n\ {\rm odd}}n\frac{q^n}{1-q^n}.
~~~

Here $`E_2`$ is the normalized weight-two quasimodular Eisenstein series. Its transformation law makes $`E`$ a holomorphic weight-two modular form on $`\Gamma_0(2)`$. For both $`F_m`$ and $`E`$ the Fourier coefficients at $`r`$ and $`2r`$ are equal, since the two indices have the same odd divisors. Thus the actual series satisfies the exact $`U_2`$ eigenvalue-one identity $`(F_m(z)+F_m(z+1/2))/2=F_m(2z)`$. The first coefficient discrepancy from $`E`$ occurs at $`q^3`$, where it equals $`24(3-g_{3m}/g_m)>0`$ for $`E-F_m`$. Indeed raising a winning polynomial's roots to the third power gives $`G_{3m}\le2^{-2d}G_m^3`$. [Weight-two Eisenstein series at higher level, §3.5](https://websites.math.leidenuniv.nl/algebra/modularforms.pdf#page=41)

The series in the first section is exactly the difference of the two actual series. Restoring the normalization, subtract their constant terms and form

~~~math
B_m(z)=\frac{2g_m(F_m(z)-1)-g_{2m}(F_{2m}(z)-1)}{24}
      =\sum_{n\ge1,\ n\ {\rm odd}} v_n\frac{q^n}{1-q^n}.
~~~

At $`q=-e^{-t}`$ its negative is the numerator of $`S(t)`$. Any common slope term $`g_j=Hj`$ cancels identically in $`B_m`$. The odd-index restriction then makes all the remaining contributions have the same sign at this cusp.

## How close the unrestricted generating function is to the modular form

There is a single set of positive integers $`k`$ of natural density one such that, for every fixed $`m`$, with $`y=2^{-k}`$ and $`s_m(y)=F_m(iy)/E(iy)>0`$,

~~~math
 \frac{\|F_m(\cdot+iy)-s_m(y)E(\cdot+iy)\|_{L^2(0,1)}}
      {s_m(y)\|E(\cdot+iy)\|_{L^2(0,1)}}
 \ll_m \frac{(\log k)^3}{k}.
~~~

Thus the value at the single point $`iy`$ fixes the scale for approximation on the entire horizontal period. The scalar itself satisfies $`s_m(y)=(b_{2^k}/b_m)(1+O_m((\log k)^3/k))`$ on these scales. Its limit as $`y\downarrow0`$ is $`h/b_m`$ even without restricting the heights, by $`b_{mn}\to h`$ and the positive Lambert kernel at $`x=0`$.

Here are details of the approximation. The score inequalities give $`b_v\le b_u`$ for $`v\ge2u`$, by testing a winner at $`u`$ with the bounds $`M(P)^v\le L(P^{[v]})\le2^{\deg P}M(P)^v`$. The height estimate gives $`b_{2^k}\gg k^{-3}`$. Consequently $`h_j=\log(b_{2^j}/b_{2^{j+1}})\ge0`$ and $`\sum_{j\le K}h_j=O(\log(2K))`$. [Height bound for the winning polynomials](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes)

On each dyadic block $`K\le k<2K`$ take $`L=\lceil20\log_2 K\rceil`$. The sum over $`k`$ of $`\sum_{|j-k|\le L}h_j`$ is $`O((\log K)^2)`$. Discard the $`O(K/\log K)`$ indices at which the inner sum exceeds $`(\log K)^3/K`$. This gives a density-one set independent of $`m`$. For $`U=2^k`$, whenever $`U/k^{10}\le n\le Uk^{10}`$, the separated-width inequality sandwiches $`b_{mn}`$ between dyadic values within this window of indices for all sufficiently large $`k`$ at fixed $`m`$. Thus $`b_{mn}/b_U=1+O((\log k)^3/k)`$ there. At every other index $`b_{mn}/b_U=O(k^3)`$ suffices.

Compare $`(b_m/b_U)F_m`$ with $`E`$. On the middle range the absolute errors in the Fourier coefficients are bounded term by term by $`O((\log k)^3/k)`$ times the positive coefficients of $`E`$. For the low range set $`S=U/k^{10}`$. By expanding in multiples and applying Parseval, the squared norm of the positive Lambert sum with numerators $`n\le S`$ is at most

~~~math
 \sum_{d,e\le S}\frac{de}{\exp(4\pi [d,e]/U)-1}
 \le \frac{U}{4\pi}\sum_{d,e\le S}\gcd(d,e)
 \ll U S^2\log(2S).
~~~

The last bound follows on summing common divisors. Meanwhile $`\|E\|_2\gg U^{3/2}`$ at this height, since every odd $`r\in[U,2U]`$ has Fourier coefficient at least $`24r`$ before radial damping. Even after the factor $`O(k^3)`$, the normalized low-range error is $`O(k^{-6})`$. Above $`Uk^{10}`$ the additional damping relative to height $`y/2`$ is at most $`\exp(-\pi k^{10})`$. The elementary divisor bound $`\sigma_1(r)\le r(1+\log r)`$ gives $`\|E(\cdot+iy/2)\|_2\ll U^{3/2}\log(2U)`$. The constant term contributes $`O(k^3/U^{3/2})`$ in relative norm. This proves the bound with the scalar $`b_U/b_m`$.

There is also a uniform absolute estimate on this same set,

~~~math
 \sup_{x\in\mathbb R} y^2\left|(b_m/b_U)F_m(x+iy)-E(x+iy)\right|
 \ll_m (\log k)^3/k.
~~~

Indeed $`y^2\sum n/(e^{2\pi ny}-1)=O(1)`$ by integral comparison. Its part below $`S`$ is $`O(yS)`$, and the high tail is exponentially small. These estimates majorize the absolute values at every $`x`$. At $`x=0`$, $`y^2E(iy)\to1/2`$, giving the claimed normalization by the observed value. More generally, at a reduced rational $`a/c`$ the weight-two transformation law gives

~~~math
 \lim_{y\downarrow0}y^2E(a/c+iy)=\frac{1-\gcd(2,c)^2/2}{c^2}.
~~~

Thus at every fixed rational angle the normalized actual series has the same nonzero leading cusp coefficient on the selected scales. Since $`b_U\gg k^{-3}`$, the unnormalized series diverges in magnitude there. Every root of unity is a singularity of $`F_m`$ as a function of $`q`$, so its unit circle is a natural boundary.

The actual $`F_m`$ cannot itself be a holomorphic weight-two form on a congruence subgroup with trivial character. Indeed let $`\rho=h/b_m<1`$, where strictness follows from the positive winning-degree cost at $`m`$. By $`b_{mn}\to h`$ and the same absolute Lambert estimate, $`y^2(F_m-\rho E)(x+iy)\to0`$ uniformly in $`x`$ at all heights. A modular form on a common principal subgroup with constant term $`1-\rho`$ would instead give a nonzero limit in absolute value along the image of $`it`$, $`t\to\infty`$, under $`z\mapsto z/(Nz+1)`$ at a multiple $`N`$ of the common level. The leading profile and the exact $`U_2`$ identity therefore give unconditional modular structure. An upper bound on the surviving term $`S(t)`$ below the drop threshold at arbitrarily small heights remains open.

## How much control at this cusp suffices for a positive gap

Keep $`m=4096`$ and set $`I(t)=\int_0^t S(s)\,ds`$. This improper integral **converges unconditionally**. If $`h=0`$, it must obey

~~~math
 I(t)\gg_m\left(\frac{\log\log(1/t)}{\log(1/t)}\right)^3
 \qquad(t\downarrow0).
~~~

Thus $`I(t)=O((\log(1/t))^{-3})`$ along **one** sequence tending to zero would prove a positive gap. For instance it would suffice to have $`S(t)=O(1/[t(\log(1/t))^4])`$ at all small heights. This allows an unbounded cusp remainder. A bounded $`S(t)`$ along one sequence would imply that the infimum is attained, by the divergence result above. Conversely an attaining unit of degree $`d`$ gives $`g_j\le jh+2d\log2`$ and hence $`S(t)\le4d\log2`$.

To prove integrability, write $`Z(t)=\sum_{n\ {\rm odd}}k(nt)`$. For $`0<t\le1`$ we have $`1/(12t)\le Z(t)\le 1/(2t)`$. The lower bound follows from the preceding integral estimate with error $`t/4`$ in $`tZ(t)`$, and the upper bound from $`\sum_{n\ {\rm odd}}e^{-nt}=1/(2\sinh t)`$. Also $`v_n=2mn(b_{mn}-b_{2mn})`$. For $`2^i\le n<2^{i+1}`$, $`i\ge1`$, the separated-width inequality bounds this last difference by $`b_{m2^{i-1}}-b_{m2^{i+3}}`$. Summing the resulting shell bounds on $`\sum_n v_n/n^2`$ telescopes to a finite number. Positivity and $`\int_0^1 s\,k(ns)\,ds\le n^{-2}`$ now give $`I(1)<\infty`$.

Let $`t_j=4^{-j}`$ and $`j\ge1`$. Among the $`4^j/2`$ odd indices in $`[4^j,2\cdot4^j]`$, some $`n_j`$ has $`v_{n_j}\le(e^2+1)S(t_j)`$, by $`Z(t_j)\le 4^j/2`$ and $`k(n_jt_j)\ge1/(e^2+1)`$ throughout that block. Put $`u_j=mn_j`$. The least winning degree at $`u_j`$ is at most $`v_{n_j}/\log 2`$. We have $`u_{j+1}\ge2u_j`$. Testing a winner at $`u_{j+1}`$ also at $`u_j`$ gives

~~~math
 0\le b_{u_j}-b_{u_{j+1}}\le \frac{2v_{n_{j+1}}}{u_j}.
~~~

For $`t_j/4\le s\le t_j`$ positivity and the bounds on $`Z`$ give $`S(s)\ge[Z(t_j)/Z(s)]S(t_j)\ge S(t_j)/24`$. Hence $`t_jS(t_j)\le32\int_{t_j/4}^{t_j}S(s)\,ds`$. Telescoping the preceding width comparison yields, for $`J\ge2`$,

~~~math
 b_{u_{J-1}}-h\le\frac{8(e^2+1)}{m}\sum_{j\ge J}t_j S(t_j)
 \le\frac{256(e^2+1)}{m}\,I(t_J).
~~~

If $`h=0`$, the height bound for winning polynomials gives $`b_{u_{J-1}}\gg(\log J/J)^3`$, since $`\log u_{J-1}=J\log4+O_m(1)`$. Monotonicity of $`I`$ extends the result to every sufficiently small $`t`$. The proved convergence gives $`I(t)\to0`$. Its decay at the rate in the sufficient condition is open.

The size of the missing estimate can be seen within the same Lambert transform. As a comparison sequence, take positive integer scores $`\widetilde G_n=2^{\lceil n\ell(n)/\log2\rceil}`$ for sufficiently large $`n`$, with $`\ell(n)=(\log\log n/\log n)^3`$ and any positive initial scores. These have zero limiting slope and the exact odd-divisor $`U_2`$ identity. Differentiating $`(\log u/u)^3`$ at $`u=\log(mn)`$ gives $`\widetilde v_n\sim6m(\log2)n(\log\log n)^3/(\log n)^4`$. The rounding changes this by $`O(1)`$. With tildes denoting the same cusp transforms, this yields

~~~math
 \widetilde S(t)\sim\frac{m\pi^2}{2t}\frac{(\log\log(1/t))^3}{(\log(1/t))^4},
 \qquad \widetilde I(t)\sim\frac{m\pi^2}{6}
                  \left(\frac{\log\log(1/t)}{\log(1/t)}\right)^3.
~~~

Indeed the odd-mesh Riemann sums for the numerator and denominator use $`\int_0^\infty u k(u)\,du=\pi^2/12`$ and $`\int_0^\infty k(u)\,du=\log2`$. For the numerator one may first restrict to $`t^{-1}/(\log(1/t))^6\le n\le t^{-1}(\log(1/t))^6`$, where the logarithmic factor has relative error $`o(1)`$. The lower tail costs $`O(t^{-2}/(\log(1/t))^{12})`$ before normalization and the upper tail is exponentially suppressed. Integrating the first asymptotic gives the second. The example exhibits the critical tail size for integer inputs with the exact doubling identity. The arithmetic of the actual score minimizers is needed to improve it.
