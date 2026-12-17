# The size of the first omission at the two types of level-31 cusps

The unrestricted product has two possible logarithmic means on the prime translates of the Fricke fixed point. The mean is exactly $`6\log31`$ at every prime different from 31 if the degree-ten benchmark persists. After any first omission it tends to zero. Near an omission of size $`M`$, the change in the logarithm at a rational of denominator $`b`$ also has a dilogarithm profile of size $`M/b`$. Its sign distinguishes the two cusp types. At primes of order $`M\log M`$ the mean of the change reverses sign at the explicit ratio $`60/(31\log31)`$.

Let $`G_j`$ minimize $`2^{\deg P}\Vert P^{[j]}\Vert_1`$ over minimal polynomials of nontorsion algebraic units. The superscript powers roots with multiplicity and the norm sums absolute coefficients. Set $`A=\{m\ge1:31\nmid m\}`$ and $`S=\{m\ge1:G_{64m^6}/1024\text{ is odd}\}`$. If the degree-ten benchmark $`\tau=1.1762808\ldots`$ persists, $`S=A`$. If any smaller measure exists, $`S\subset A`$ is finite. In this case set $`M=\min(A\setminus S)`$, $`N=|S|`$, $`K=|S\cap[M,\infty)|`$ and take the degree $`d`$ of any polynomial attaining $`G_{64M^6}`$. Then

~~~math
 \max S<2M,\qquad N=\frac{30}{31}M+O(1+K),\qquad
 K\ll_\epsilon M d^{-1/43+\epsilon}.
 \tag{1}
~~~

Here $`M\gg d^{1/6}`$ and $`d\gg\log\log(16M)`$. For a winner with $`\log(\tau/\mathcal M(P))\ge g_0>0`$, one also has $`K\ll_{g_0}M^{2/3}\log^{2/3}(2M)`$. [Uniform survivor estimate](individual-powered-coefficients-and-sixth-power-windows-at-the-first-omission.md) and [degree bounds and fixed improvement](the-cubic-asymptotic-for-the-actual-level-31-cusp-coefficient.md)

For $`q=e^{2\pi iz}`$, $`\Im z>0`$, use

~~~math
 V(q)=q^{-30}\prod_{m\in S}(1-q^m)^{24},\qquad
 V_0(q)=q^{-30}\prod_{m\in A}(1-q^m)^{24}
       =\frac{\Delta(z)}{\Delta(31z)},\qquad R=V/V_0 .
~~~

Write $`L=\log R`$ for the analytic branch with $`L(0)=0`$. At persistence $`L=0`$ identically. After a first omission its series on the disk is

~~~math
 L(q)=24\sum_{k\ge1}\frac1k\sum_{m\in A\setminus S}q^{mk}.
 \tag{2}
~~~

## The two dilogarithms

Let $`\xi`$ have order $`b\ge1`$, put $`h=\gcd(b,31)`$, $`b'=b/h`$, and write $`\mathrm{Li}_2(x)=\sum_{j\ge1}x^j/j^2`$. For every $`t>0`$ after an omission,

~~~math
 \left|\frac{L(\xi e^{-t/M})}{M}
 -\frac{24}{t}\left(\frac{\mathrm{Li}_2(e^{-bt})}{b^2}
       -\frac{\mathrm{Li}_2(e^{-b't})}{31b'^2}\right)\right|
 \ll\frac{b+K}{M}\log\frac1{1-e^{-t}} .
 \tag{3}
~~~

The implied constant is absolute. For fixed $`s>0`$, taking $`t=s/b`$ gives

~~~math
 \frac bM L(\xi e^{-s/(bM)})
 =C_h(s)+ O_s\!\left(\frac{b^2+bK}{M}\log(2b)\right),\qquad
 C_h(s)=\frac{24}{s}\left(\mathrm{Li}_2(e^{-s})
      -\frac{h^2}{31}\mathrm{Li}_2(e^{-s/h})\right).
 \tag{4}
~~~

In (4), $`C_1(s)>0`$ and $`C_{31}(s)<0`$ by positivity and monotonicity of the defining series. The error tends uniformly to zero as $`d\to\infty`$ for all $`b\le d^{1/43-\delta}`$ at every fixed $`0<\delta<1/43`$. This follows from (1) with $`\epsilon<\delta`$ and $`M\gg d^{1/6}`$. With fixed improvement $`g_0>0`$ the range extends to $`b\le M^{1/3-\delta}`$ for $`0<\delta<1/3`$ as $`M\to\infty`$. These statements hold uniformly in the numerator and locally uniformly in $`s>0`$.

To prove (3), replace the inner sum of (2) by the sum over $`m\ge M`$ prime to 31. The $`K`$ extra survivors just inserted cost at most $`K e^{-kt}`$ at harmonic $`k`$. Subtract the progression of multiples of 31 from the progression of all integers. For the progression of multiples of $`c\in\{1,31\}`$ the sum before subtraction is

~~~math
 T_c(k)=\frac{(\xi^k e^{-kt/M})^{c\lceil M/c\rceil}}
                 {1-\xi^{ck}e^{-ckt/M}} .
~~~

If $`\xi^{ck}=1`$, comparison of the decreasing function $`e^{-cktu/M}`$ on integers $`u\ge\lceil M/c\rceil`$ with its integral starting at $`M/c`$ gives $`T_c(k)=e^{-kt}(M/(ckt)+O(1))`$. Otherwise the denominator is $`\gg1/b`$. Indeed $`|1-\omega|\le2|1-v\omega|`$ for $`0\le v\le1`$ and $`|\omega|=1`$, and every nontrivial $`b`$th root is at distance $`\gg1/b`$ from one. Thus $`T_c(k)=O(be^{-kt})`$ for every nonresonant harmonic. The resonant harmonics are the multiples of $`b/\gcd(b,c)`$. Summing their main terms with weight $`24/k`$ gives the two dilogarithms in (3). Summing the errors uses $`\sum_{k\ge1}e^{-kt}/k=-\log(1-e^{-t})`$.

## Exact averages on fibers at the level prime

For $`D=31^j`$, $`j\ge1`$, every $`|\xi_0|=1`$ and $`0<v<1`$, one has exactly

~~~math
               \sum_{\xi^D=\xi_0} L(\xi v)=L(\xi_0 v^D).
 \tag{5}
~~~

Indeed the sum of $`\xi^{mk}`$ on the fiber is zero unless $`D\mid k`$, since every missing $`m`$ is prime to 31. For $`k=D\ell`$ it is $`D\xi_0^{m\ell}`$, and (2) gives (5). If the order $`b_0`$ of $`\xi_0`$ is divisible by 31, every lift has order $`b=Db_0`$. Thus the fiber average of $`(b/M)L(\xi e^{-s/(bM)})`$ is exactly $`(b_0/M)L(\xi_0e^{-s/(b_0M)})`$. The error in (4) evaluated at $`b_0`$ applies to this average at every height of the tower.

There is a strict sign at all pure powers of 31 after an omission. Subtract the sum over roots of order dividing $`D/31`$ from the sum over all $`D`$th roots in (5), with $`v=e^{-s/(DM)}`$. The result is

~~~math
 \sum_{\mathrm{ord}\,\xi=D}L(\xi e^{-s/(DM)})
       = L(e^{-s/M})-L(e^{-s/(31M)})<0.
 \tag{6}
~~~

The right side is independent of $`j`$ and is strictly negative by the nonnegative coefficients of (2) and its positive coefficient at the missing index $`M`$.

## Prime denominators of order the first omission times its logarithm

For a prime $`r>2M`$, $`r\ne31`$, write $`\zeta_r=e^{2\pi i/r}`$. Fix $`s>0`$. Define the sum over primitive fractions

~~~math
 B_r(s)=\sum_{a=1}^{r-1}\log|R(\zeta_r^a e^{-s/(rM)})|.
~~~

Uniformly in such primes and all possible first omissions,

~~~math
 B_r(s)=24 N\log r-12r\log31+
         O_s\!\left(M+r/M+r e^{-c_s M}\right),\qquad c_s>0.
 \tag{7}
~~~

For $`r/(M\log M)\to a\in(0,\infty)`$ as $`M\to\infty`$, equations (1) and (7) give

~~~math
             \frac{B_r(s)}{r-1}
                   =\frac{720}{31a}-12\log31+o(1).
 \tag{8}
~~~

The limiting mean is positive below $`a=60/(31\log31)`$ and negative above. Equation (8) is a uniform estimate for a hypothetical large first omission.

Put $`f(u)=\log V(e^{-u})`$ and $`f_0(u)=\log V_0(e^{-u})`$. The full product over $`a=0,\ldots,r-1`$ for $`V(\zeta_r^a e^{-u/r})`$ is $`V(e^{-u})`$, since every member of $`S`$ is smaller than $`r`$ and $`\prod_a(1-\zeta_r^{am}x)=1-x^r`$ for $`r\nmid m`$. For the benchmark the full product is $`V_0(e^{-u})^{r+1}/V_0(e^{-ru})`$ at every prime $`r\ne31`$. Indeed the eligible multiples $`rn`$ have precisely $`n\in A`$, and their factors multiply to $`(1-e^{-nu})^{24r}`$. The other eligible indices supply the ordinary factors with multiples of $`r`$ removed. The pole monomials on both sides agree. Taking logs of absolute values and removing $`a=0`$ gives, at $`u=s/M`$,

~~~math
 B_r(s)= f(u)-f(u/r)-(r+1)f_0(u)+f_0(ru)+f_0(u/r).
 \tag{9}
~~~

The positive real factors satisfy uniformly

~~~math
         f(s/M)=O_s(M),\qquad
         f(s/(rM))=-24N\log r+O_s(M).
~~~

For the first bound, on $`1\le m<2M`$, $`1-e^{-sm/M}`$ is comparable to $`m/M`$ with constants depending on $`s`$. For the second, $`r(1-e^{-sm/(rM)})`$ is likewise comparable to $`m/M`$. In each case the sum of $`|\log(m/M)|`$ over the range is $`O(M)`$ by integral comparison. With $`C=4\pi^2(1-1/31)`$, the benchmark satisfies

~~~math
 f_0(v)=12\log31-C/v+O(e^{-4\pi^2/(31v)})\quad(v\downarrow0),
 \qquad f_0(v)=30v+O(e^{-v})\quad(v\to\infty).
 \tag{10}
~~~

The large-argument estimate follows from the product. For the first apply the weight-twelve inversion to the numerator and denominator, obtaining $`f_0(v)=12\log31-f_0(4\pi^2/(31v))`$. Substitution in (9) cancels the two terms of size $`rM`$, giving (7), since $`ru>2s`$. [Dedekind eta transformation and inversion](https://dlmf.nist.gov/23.18.E5)

## A positive mean at one fixed imaginary quadratic height

Let $`w=2\pi/\sqrt{31}`$ and for a prime $`r\ne31`$ define

~~~math
 D_r=\frac1{r-1}\sum_{a=1}^{r-1}\log|V(\zeta_r^a e^{-w/r})|.
~~~

If $`S=A`$, then $`D_r=6\log31`$ at **every** such prime. If $`S`$ is finite, then $`D_r=(24N\log r+O_S(1))/(r-1)`$ as $`r\to\infty`$. Every point used here corresponds to $`z=(a+i/\sqrt{31})/r`$.

Indeed at persistence the primitive sum equals $`(r+1)f_0(w)-f_0(rw)-f_0(w/r)`$, by the benchmark norm identity and removal of the real factor. The Fricke inversion formula preceding this section gives $`2f_0(w)=12\log31`$ and $`f_0(w/r)+f_0(rw)=12\log31`$ exactly. Division by $`r-1`$ proves the first assertion. If $`S`$ is finite, all sufficiently large primes exceed $`\max S`$. The primitive sum equals $`f(w)-f(w/r)`$ by the finite norm identity. Each of the $`N`$ factors in $`f(w/r)`$ contributes $`-24\log r+O_{m,w}(1)`$, proving the second assertion.

Consequently a strictly positive limit superior for this mean of the unrestricted product would prove persistence of the benchmark. The required positivity remains open. [Earlier finite-prime norm identities on a complex multiplication orbit](../2026-12-16/the-first-drop-product-on-a-complex-multiplication-orbit.md#the-norm-at-a-good-prime)

## Accuracy of the fixed-height mean before and after the first omission

The same fixed-height mean locates a late omission on the scale of prime denominators. Write $`\delta_0=30/31`$, keep $`w=2\pi/\sqrt{31}`$, and put

~~~math
 \Psi(t)=24\delta_0\int_0^t-\log(1-e^{-wv})\,dv,\qquad t\ge0 .
~~~

In the finite case, with absolute implied constants, the following estimates hold uniformly over the indicated primes:

~~~math
 |D_r-6\log31|\ll e^{-wM/r} \qquad (r\le M,\ r\ne31),
~~~

~~~math
 |D_r-\Psi(M/r)|\ll \frac{\log(2r)+K\log(2r/M)}{r}
                    \qquad (r>2M,\ r\ne31).
~~~

In particular the largest prime at which the mean reaches at least half its benchmark value is $`(1/t_*+o(1))M`$ at a late omission, where $`t_*`$ is the unique solution of $`\Psi(t_*)=3\log31`$. Under persistence the full mean equals $`6\log31`$ at every prime different from 31.

For the first estimate, take the primitive average of $`-\log|1-\zeta_r^{am} v_m|`$ for each omitted part, with $`v_m=e^{-wm/r}`$. If $`r\mid m`$ the average is $`-\log(1-v_m)`$. Otherwise it is $`[\log(1-v_m)-\log(1-v_m^r)]/(r-1)`$, by multiplying the primitive factors. For $`m\ge M\ge r`$ the logarithms are bounded by a constant times $`v_m`$. The sum of $`v_m`$ over eligible multiples of $`r`$ is $`O(e^{-wM/r})`$, and its sum over every $`m\ge M`$ is $`O(re^{-wM/r})`$. The factor $`1/(r-1)`$ cancels the latter cost. This estimate uses only the first missing index.

For $`r>2M`$ the exact identity above gives $`(r-1)D_r=f(w)-f(w/r)`$. Since the parts belong to $`A`$, the fixed value $`f(w)`$ is absolutely bounded. Write $`H(v)=-\log(1-e^{-wv})`$. Replacing $`\sum_{m\in S}H(m/r)`$ by $`\sum_{m<M,\,31\nmid m}H(m/r)`$ costs $`O(K\log(2r/M))`$: every extra term has $`m\ge M`$ and $`H`$ is decreasing. The latter sum equals

~~~math
                 r\delta_0\int_0^{M/r}H(v)\,dv+O(\log(2r)).
~~~

Indeed the prefix indicator of $`31\nmid m`$ has bounded cumulative error from its mean. Summation by parts costs $`O(H(1/r))=O(\log(2r))`$. For the full unweighted Riemann sum use monotonicity and $`r\int_0^{1/r}H(v)\,dv=O(\log(2r))`$. The integral through $`M/r\le1/2`$ is bounded, so replacing $`r-1`$ by $`r`$ in the normalization costs another $`O(1/r)`$. This proves the second estimate. Its error is $`o(1)`$ uniformly for $`r>2M`$, since $`K=o(M)`$ and $`\log(2x)/x`$ is bounded for $`x\ge2`$.

Finally $`\Psi`$ is strictly increasing, and $`\Psi(1/2)\ge12\delta_0[1-\log(w/2)]>3\log31`$, using $`1-e^{-wv}\le wv`$, $`w<2`$, and $`4\delta_0>\log31`$. Hence $`0<t_*<1/2`$. For any fixed small $`\eta>0`$, all primes above $`(1/t_*+\eta)M`$ eventually have $`D_r<3\log31`$. Primes in $`[(1/t_*-\eta)M,(1/t_*-\eta/2)M]`$ exist for large $`M`$ by the prime number theorem and have $`D_r>3\log31`$. Letting $`\eta`$ tend to zero proves the location of the last crossing. An independent positive lower bound along arbitrarily late primes still requires information on the score minima.
