# Exposed degree records and the Tauberian threshold

If the minimizing degrees in the [energy test](the-sharp-energy-cost-at-small-logarithmic-rates.md#the-threshold-at-all-indices) come close to their smallest possible upper limit under failure of uniform growth, the record degrees must be frequent. We give quantitative bounds even when their count is small only along a subsequence of degree cutoffs. We also express the upper limit exactly by drops between consecutive vertices of a convex hull.

## Degree records

Use $`c_1=\ln(3\sqrt3/4)`$, $`\tau=10^{-5}`$, and write $`H_\theta=\ln M(\theta)`$ for the log Mahler measure of a nontorsion algebraic unit. For $`D\ge0`$ let

~~~math
           h(D)=\min\big(\{\tau\}\cup
                  \{H_\theta:\deg\theta\le D\}\big).
~~~

Consider the point $`(0,\tau)`$ and all points $`(D,h(D))`$ where $`h`$ drops strictly at the positive integer $`D`$. Call a point **exposed** if it uniquely minimizes $`k h(D)+c_1 D`$ for some real $`k>0`$. Use the distinct points only. These are the lower convex hull vertices visited as $`k`$ increases. A point in the interior of a straight edge is omitted. Write the exposed points in increasing degree as $`(D_i,h_i)`$, starting at $`(0,\tau)`$. These definitions involve only degrees and measures.

For large $`x,s`$ put

~~~math
     L(x)=\left(\frac{\ln\ln x}{\ln x}\right)^3,\qquad
     \lambda(x)=\frac{L(x)}{\ln x},\qquad
     \ell(s)=\lambda(e^s)=\frac{(\ln s)^3}{s^4}.
~~~

Let $`d_k`$ be the degree of any winner in the energy minimum

~~~math
       F_k=\min\big(\{\tau k\}\cup
                       \{kH_\theta+w_\theta:H_\theta\le\tau\}\big),
        \qquad
       A_*=\limsup_{k\to\infty}\frac{d_k}{k\lambda(k)} ,
~~~

over positive integers $`k`$, using degree zero for the clip. Here $`w_\theta`$ is minus the log of the limiting additive energy probability of the distinct binary sums. We use the [energy bounds (5)](a-tauberian-bound-from-the-additive-energy-of-distinct-sums.md#the-limiting-probability-at-one-unit) and the [sharp asymptotic (1)](the-sharp-energy-cost-at-small-logarithmic-rates.md),

~~~math
      c_1\deg\theta\le w_\theta\le\deg\theta,\qquad
      w_\theta=(c_1+o(1))\deg\theta
      \quad\text{if }\deg\theta\to\infty,\quad H_\theta\ln\deg\theta\to0.
~~~

Throughout the implications below suppose uniform exponential growth of ordinary binary sums in prime cycles fails, equivalently $`h(D)\to0`$ by the [fixed-unit criterion](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit). There are infinitely many exposed points, and we have the exact formula

~~~math
   \boxed{\displaystyle
      A_*=\limsup_{i\to\infty} P_i,\qquad
      P_i=\frac{h_i-h_{i+1}}
                 {c_1(1-D_i/D_{i+1})\lambda(D_{i+1})}.}               \tag{1}
~~~

Here and below discard any finite initial segment on which the logarithms are not defined. The formula allows an infinite upper limit and is independent of all energy ties.

## A higher threshold for sparse records

Set $`A_0=27/(4c_1)`$ and

~~~math
       \beta=\liminf_{X\to\infty}
                      \frac{\#\{i:1\le D_i\le X\}}{\ln X},
       \qquad f(t)=t(1-e^{-1/t})\quad(0\lt t<\infty),
          \quad f(0)=0,\quad f(\infty)=1 .
~~~

Then

~~~math
                  \boxed{\displaystyle
                         A_*\ \ge\ \frac{A_0}{f(\beta)^{3/4}}.}       \tag{2}
~~~

A zero denominator means $`A_*=\infty`$. In particular even along a subsequence, an upper bound of $`o(\ln X)`$ on the number of strict records through degree $`X`$ is incompatible with a finite $`A_*`$. Counting all strict records in place of the exposed ones gives the same inequality with the resulting larger $`\beta`$.

For $`A_*<\infty`$ write $`r=A_0/A_*`$, so $`0<r\le1`$ by the [threshold at all indices (6)](the-sharp-energy-cost-at-small-logarithmic-rates.md#the-threshold-at-all-indices). Close to equality one also has

~~~math
                       \boxed{\displaystyle
                          (2\beta+1)(1-r)\ge8/9}                     \tag{3}
~~~

when $`\beta<\infty`$. In particular for $`A_*\le(1+\epsilon)A_0`$ with $`\epsilon>0`$ one needs at least $`(4(1+\epsilon)/(9\epsilon)-1/2-o(1))\ln X`$ exposed records through every large degree cutoff $`X`$.

There is rigidity in the values, too. For each $`0<\eta<1`$,

~~~math
   \boxed{\displaystyle
     \limsup_{X\to\infty}\frac1{\ln X}
       \sum_{\substack{k\le X\\ d_k\le(1-\eta)A_*k\lambda(k)}}\frac1k
                       \le\frac{1-r^{4/3}}{\eta}.}                    \tag{4}
~~~

At the threshold $`A_*=A_0`$ all the following are necessary.

* The number of exposed records through $`X`$, divided by $`\ln X`$, tends to infinity.
* The ratio $`d_k/(k\lambda(k))`$ tends to $`A_0`$ in logarithmic density, in the sense of (4).
* We have $`h(D)\sim(9/4)L(D)`$ through **all** degrees.
* For every fixed $`\delta>0`$ and $`0<\eta<1`$, the intervals $`[D_i,D_{i+1})`$ with $`D_{i+1}\ge e^\delta D_i`$ or $`P_i\le(1-\eta)A_0`$ together have logarithmic density zero. This density uses the measure $`dD/D`$ through $`X`$, divided by $`\ln X`$.

We prove these statements next. A strict upper bound on $`A_*`$ below either necessary threshold for a known record frequency would rule out failure. We do not prove such an upper bound.

## Transferring the upper limit to degrees alone

For real $`k>0`$ define $`G_k`$ by replacing $`w_\theta`$ in $`F_k`$ by $`c_1\deg\theta`$, also extending $`F_k`$ to real arguments. On every compact interval of $`k`$ the two minima use only finitely many lines. Indeed the degree is bounded by $`\tau k/c_1`$, and at bounded degree the coefficient bounds for measure at most $`e^\tau`$ give finitely many polynomials. Both ratios $`F_k/k,G_k/k`$ decrease to zero by comparison with fixed units of arbitrarily small positive measure. Thus both minimizing degrees tend to infinity and the exposed list for $`G_k`$ is infinite.

Choose any minimizing degree $`D(k)`$ for $`G_k`$ at integer indices. We first prove

~~~math
               A_*=\limsup_{k\to\infty}\frac{D(k)}{k\lambda(k)} .    \tag{5}
~~~

If either side is finite then $`F_k/k,G_k/k=O(L(k))`$. For the left side this follows from the [all-index tail bound](the-sharp-energy-cost-at-small-logarithmic-rates.md#the-threshold-at-all-indices) and $`G_k\le F_k`$. For the right side the same summation with intercept $`c_1D(k)`$ gives $`G_k/k=O(L(k))`$, and testing its winner in $`F_k`$ gives $`F_k\le G_k+D(k)`$. Hence the sharp asymptotic applies to both choices of winners since $`L(k)\ln k\to0`$. In particular

~~~math
                 0\le F_k-G_k=o(D(k)).
~~~

Fix $`a>1`$, put $`v=\lfloor ak\rfloor`$ and $`t=v/k`$. Testing the winner of $`G_k`$ in $`F_v`$, and that of $`F_v`$ in $`F_k`$, gives

~~~math
     ((t-1)c_1-o(1))D(k)
         \le tF_k-F_v\le (t-1)(c_1+o(1))d_v .
~~~

Conversely use $`G_k\ge F_k-o(D(k))`$ and $`G_v\le F_v`$ to get

~~~math
      (t-1)c_1 d_k-o(D(k))
         \le tG_k-G_v\le (t-1)c_1D(v).
~~~

These inequalities first give finiteness of the other upper limit, then bound each by $`a`$ times the other since $`\lambda(v)/\lambda(k)\to1`$. Letting $`a`$ decrease to one proves (5).

Consecutive exposed lines of $`G`$ meet at

~~~math
                 k_i=c_1\frac{D_{i+1}-D_i}{h_i-h_{i+1}}.
~~~

These entry times increase strictly to infinity by local finiteness. The upper limit in (5) equals the upper limit of $`D_{i+1}/(k_i\lambda(k_i))`$. In fact $`k\lambda(k)`$ eventually increases, and between consecutive entries a degree has its largest normalized value at the left endpoint. At a tie all choices lie between the adjacent degrees. Conversely the integer $`\lfloor k_i\rfloor+1`$ has winning degree at least $`D_{i+1}`$, and changing the denominator to this index costs a factor $`1+o(1)`$ even if several entries were passed.

At each entry $`c_1D_{i+1}\le\tau k_i`$. On subsequences where $`\ln k_i/\ln D_{i+1}\to1`$ the two evaluations of $`\lambda`$ are asymptotically equal. On any subsequence where that ratio stays away from one, $`D_{i+1}/k_i`$ decays at least as a fixed negative power of $`k_i`$, so both normalized values tend to zero. This proves (1) by substitution.

## A weighted tail estimate

Suppose $`A_*<\infty`$. We give an elementary estimate used twice. Let

~~~math
             T(s)=\int_s^\infty\ell(t)\,dt
                    \sim \frac{(\ln s)^3}{3s^3}=\frac13 L(e^s).
~~~

Suppose $`a(s)`$ is nonnegative, locally bounded and measurable for all sufficiently large $`s`$, with $`a(s)\le1+o(1)`$ and

~~~math
           \int_s^\infty a(t)\ell(t)\,dt\ \ge\ (r-o(1))T(s).          \tag{6}
~~~

Then for any sufficiently large fixed $`s_0`$,

~~~math
                 \liminf_{S\to\infty}
                    \frac1S\int_{s_0}^S a(t)\,dt\ge r^{4/3}.        \tag{7}
~~~

For the proof let $`0<\gamma\le1`$, $`y=\gamma S`$, and $`W_y(t)=\min(1,\ell(t)/\ell(y))`$ for $`t\ge s_0`$, where $`\ell`$ decreases. Integrate (6) against $`(1/\ell(s))'`$ from $`s_0`$ to $`y`$. By interchanging integrals, the left side is at most $`\int_{s_0}^\infty a(t)W_y(t)\,dt`$. Since $`T(s)(1/\ell(s))'\to4/3`$, we get

~~~math
         \int_{s_0}^\infty a(t)W_y(t)\,dt\ge(4r/3-o(1))y .
~~~

The part past $`S`$ is at most $`(1+o(1))T(S)/\ell(y)\sim\gamma^4 S/3`$. This yields $`(4r\gamma-\gamma^4)/3`$ as a lower bound in (7). Take $`\gamma=r^{1/3}`$. The total weight is $`y-s_0+T(y)/\ell(y)\sim4y/3`$. Consequently

~~~math
         \int_{s_0}^S (1-a(t))W_y(t)\,dt
                      \le (4(1-r)/3+o(1))y .                         \tag{8}
~~~

Indeed the negative part of the omitted tail is at most $`o(1)T(S)/\ell(y)=o(y)`$.

## Applying the tail estimate to the gaps

Write $`z_i=\ln D_i`$, $`\Delta_i=z_{i+1}-z_i`$ and $`\psi(u)=1-e^{-u}`$. Use sufficiently large indices throughout. On each interval $`[z_i,z_{i+1})`$ put

~~~math
        b(t)=\frac1{\Delta_i},\qquad
        a(t)=\frac{P_i}{A_*}\,
           \frac{\psi(\Delta_i)}{\Delta_i}
           \frac{\ell(z_{i+1})}{\ell(t)}.
~~~

Then $`0\le a(t)\le(1+o(1))f(b(t))\le1+o(1)`$ by (1). At each endpoint the weighted tail telescopes.

~~~math
           \int_{z_i}^\infty a(t)\ell(t)\,dt
                   =\frac1{c_1 A_*}\sum_{j\ge i}(h_j-h_{j+1})
                   =\frac{h_i}{c_1 A_*}.
~~~

For $`z_i\le s<z_{i+1}`$ the lost portion of the first interval is at most $`(1+o(1))\ell(z_{i+1})\le(1+o(1))\ell(s)`$, since $`\psi\le1`$. This is $`o(T(s))`$. By monotonicity $`h_i\ge h(e^s)`$, and the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives $`h(e^s)\ge(9/4-o(1))L(e^s)`$. Thus (6) holds with $`r=27/(4c_1A_*)`$.

Each complete interval contributes one to $`\int b(t)\,dt`$ and a partial interval contributes at most one. Therefore $`\liminf S^{-1}\int_{s_0}^S b(t)\,dt=\beta`$. The function $`f`$ is increasing and concave, since $`f'(v)=1-(1+1/v)e^{-1/v}`$ and $`f''(v)=-e^{-1/v}/v^3`$ for $`v>0`$. Using (7) and Jensen along a subsequence realizing the lower limit for $`b`$ gives

~~~math
               r^{4/3}\le f(\beta),
~~~

which proves (2). This also proves divergence of the record frequency at $`r=1`$.

For the sharper estimate near $`r=1`$, the elementary bound

~~~math
                       1-f(v)\ge\frac1{2v+1}
~~~

follows from $`e^{-u}\ge(2-u)/(2+u)`$ for $`u\ge0`$, by setting $`u=1/v`$. For $`0\le u<2`$ this last inequality follows on differentiating $`\ln((2+u)/(2-u))`$, and beyond that interval it is immediate. Use $`a(t)\le f(b(t))+o(1)`$ and (8) to get

~~~math
         \int_{s_0}^S \frac{W_y(t)}{2b(t)+1}\,dt
                    \le (4(1-r)/3+o(1))\gamma S .
~~~

Cauchy–Schwarz bounds the square of $`\int_{s_0}^S\sqrt{W_y(t)}\,dt`$ by this integral times $`\int_{s_0}^S(2b(t)+1)\,dt`$. On $`[y,S]`$ the square root of the weight is $`(1+o(1))(y/t)^2`$ uniformly for fixed $`\gamma`$. Thus the integral of the square root is $`(\gamma(2-\gamma)+o(1))S`$. Taking the lower limit along the same subsequence gives

~~~math
             (2\beta+1)(1-r)\ \ge\ \tfrac34\gamma(2-\gamma)^2 .
~~~

The choice $`\gamma=2/3`$ proves (3).

Each interval with $`\Delta_i\ge\delta`$ or $`P_i\le(1-\eta)A_*`$ has $`a(t)\le1-\kappa+o(1)`$ throughout it, where $`\kappa=\min(\eta,1-\psi(\delta)/\delta)>0`$. By (7) their union therefore has upper logarithmic density at most $`(1-r^{4/3})/\kappa`$. At $`r=1`$ it has density zero. Also at $`r=1`$ the exact tail and first-interval bound give, for every $`s\in[z_i,z_{i+1})`$,

~~~math
               h(e^s)\le h_i\le(c_1 A_0+o(1))T(s)
                                 \sim(9/4)L(e^s).
~~~

The degree bound gives the reverse asymptotic. This proves the stated rigidity for the arithmetic records.

## Applying the tail estimate to the actual winners

To obtain (4) use instead the step function

~~~math
               a(t)=\frac{w_{\theta_k}}{c_1 A_* k\lambda(k)}
                    \qquad(\ln(k-1)\le t<\ln k).
~~~

The clip has disappeared for large $`k`$. The sharp energy estimate and the definition of $`A_*`$ give $`a(t)\le1+o(1)`$. At every large integer $`N`$, testing the $`k`$ winner also at $`k-1`$ gives

~~~math
       \frac{F_N}{N}
          \le\sum_{k>N}\frac{w_{\theta_k}}{k(k-1)}
          =(1+o(1))c_1 A_*\int_{\ln N}^\infty a(t)\ell(t)\,dt .
~~~

The bound telescopes since $`F_k/k\to0`$, and the weight is asymptotically constant on each indicated interval with relative error uniform over the tail. The [energy lower bound (3)](a-tauberian-bound-from-the-additive-energy-of-distinct-sums.md#one-finite-statistic) gives $`F_N/N\ge(9/4-o(1))L(N)`$. Hence (6) holds at $`\ln N`$ and then everywhere by using the next integer endpoint, since successive $`T(\ln N)`$ have ratio tending to one. Apply (7). On the intervals counted in (4) we have $`a(t)\le1-\eta+o(1)`$, and replacing the lengths $`\ln(k/(k-1))`$ by $`1/k`$ costs a bounded total error. This proves (4).
