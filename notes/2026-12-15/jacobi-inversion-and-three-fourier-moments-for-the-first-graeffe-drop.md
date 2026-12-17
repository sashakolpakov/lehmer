# Jacobi inversion and three Fourier moments for the first Graeffe drop

For a nontorsion unit polynomial $`P`$, let $`S_m(P)=2^{\deg P}\sum_i|[X^i]P^{[m]}|`$, where the roots of $`P^{[m]}`$ are the $`m`$th powers of the roots of $`P`$. Take $`G_m`$ to be the minimum of this score over monic irreducible integer unit polynomials with nontorsion roots. Write $`P_0`$ for the degree-ten Lehmer polynomial and set

```math
 r_0=1,\qquad r_j=G_{2^{j+5}}/S_{2^{j+5}}(P_0)\quad (j\ge1).
```

One has $`0<r_j\le1`$ and $`r_1=r_2=r_3=1`$. The first unknown is $`r_4`$, at width 512. If $`J`$ is the first index with $`r_J<1`$, then $`J\ge4`$ and $`r_{J+s}\le 2^{-26(2^s-1)}r_J^{2^s}`$ for every $`s\ge1`$. In particular, $`\sum_{s\ge1}r_{J+s}<2^{-25}`$. Equality at all widths in this grid is equivalent to $`P_0`$ minimizing Mahler measure among nontorsion units. [Exact prefix, persistence estimate and equivalence](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

## One modular identity

Form the Jacobi series of the actual score ratios and its value at zero elliptic argument,

```math
 K(z,t)=1+2\sum_{j\ge1}r_j e^{-\pi j^2t}\cos(2\pi jz),\qquad F(t)=K(0,t),\quad t>0.
```

For every $`t>1`$, $`F(1/t)\le\sqrt t F(t)`$. Equality at **any single** $`t>1`$ holds precisely when every $`r_j=1`$. Indeed for the unweighted theta function the two sides agree. Subtracting gives

```math
 \sqrt t F(t)-F(1/t)=2\sum_{j\ge1}(1-r_j)
 \big(e^{-\pi j^2/t}-\sqrt t\,e^{-\pi j^2t}\big).
```

Each bracket is positive because $`t-1/t\ge 2\log t`$ for $`t\ge1`$. At the self-dual point the equivalent local test is $`F(1)+4F'(1)=0`$. Its left side equals $`2\sum_{j\ge1}(1-r_j)(4\pi j^2-1)e^{-\pi j^2}`$ by differentiation of Jacobi inversion for the unweighted series. [Jacobi's transformation for the third theta function](https://dlmf.nist.gov/20.7.E32)

The two cases also have different behavior at the cusp. After a first drop, the series $`1+2\sum_{j\ge1}r_j q^{j^2}`$ is entire in $`q`$ by the double-exponential bound. In particular $`F(t)`$ has a finite, strictly positive limit at $`t=0`$. Without a drop, $`F(t)\sim t^{-1/2}`$ there. Thus any positive-weight holomorphic modular interpretation of this *same* series on a congruence subgroup, with a finite-order multiplier and holomorphy at the cusp zero, would force absence of a drop. The usual expansion at that cusp makes $`F(t)`$ either asymptotic to a nonzero multiple of $`t^{-k}`$ for weight $`k>0`$, or exponentially small times $`t^{-k}`$. Neither is a finite positive limit.

## A rational elliptic argument detecting width 512

If the first drop occurs at $`J`$, then

```math
 K\left(\frac{3}{4J-2},\frac1{1000J^2}\right)<-\frac13. \tag{1}
```

Consequently $`K(3/14,1/16000)\ge-1/3`$ suffices to prove $`G_{512}=S_{512}(P_0)`$. The bounds $`K\ge-1/3`$ at the displayed points for all $`J\ge4`$ are equivalent to absence of a drop. In the absence of a drop, Gaussian Poisson summation gives $`K(z,t)=t^{-1/2}\sum_{k\in\mathbb Z}e^{-\pi(k-z)^2/t}>0`$.

To prove (1), put $`z=3/(4J-2)`$ and $`s=\sin(\pi z)`$. Before damping, the sum through $`J-1`$ is the Dirichlet kernel $`\sin((2J-1)\pi z)/\sin(\pi z)=-1/s`$. The $`J`$th term is at most $`2s`$, since $`\cos(2\pi Jz)=s`$. The absolute contribution of all later terms is less than $`2^{-24}`$. Damping the first $`J`$ terms at $`t=1/(1000J^2)`$ changes them by at most $`2\pi t\sum_{j=1}^J j^2`$. For $`J=4`$, $`s=\sin(3\pi/14)<5/8`$, so $`-1/s+2s<-7/20`$ and the damping error is below $`3/200`$. The sine bound follows already from $`\pi<22/7`$ and the degree-five upper Taylor polynomial. For $`J\ge5`$, $`s\le1/2`$ and $`1/s\ge(4J-2)/(3\pi)`$. Using $`\pi<4`$ gives an overall upper bound $`1-(4J-2)/12+8J/1000+2^{-24}<-1/3`$.

## A finite positive-moment test with a fixed tolerance

It suffices at width 512 to realize just three approximate moments. Suppose a probability measure on the circle has cosine moments $`c_j=\int\cos(2\pi jz)\,d\mu(z)`$ satisfying

```math
 |c_j-r_j|\le 1/5\qquad (j=2,3,5).
```

Then $`r_4=1`$. Indeed, for any $`a,b`$ the Gram matrix of $`1,e^{-2\pi iaz},e^{2\pi ibz}`$ in the symmetrized measure gives

```math
 c_{a+b}\ge c_a c_b-\sqrt{(1-c_a^2)(1-c_b^2)}.
```

For $`a=2,b=3`$ both lower moments are at least $`4/5`$, so $`c_5\ge7/25`$ and $`r_5\ge2/25>2^{-26}`$. Persistence excludes a drop at $`r_4`$. For the all-width version, at each $`J\ge4`$ take $`a=\lfloor(J+1)/2\rfloor`$ and $`b=J+1-a`$. The same tolerance at $`a,b,J+1`$ suffices, even with a different probability measure at each $`J`$. At a putative first drop the two earlier ratios equal one, and the next ratio is at most $`2^{-26}`$.

The inversion identity, the elliptic lower bound and the positive-moment hypothesis for the score ratios still require an arithmetic proof. The classical modularity statement supplies the comparison with the unweighted kernel.

## A convergent Mellin integral with a uniform separation

For the score ratios above define

```math
 B(t)=F(t)-2F(4t)+1,\qquad
 I=\frac{\pi^{1/4}}{2\Gamma(1/4)}
       \int_0^\infty B(t)t^{-3/4}\,dt .
```

This integral converges absolutely in both cases. If all the ratios are one, then

```math
 I=\eta(1/2)=\sum_{k\ge1}\big((2k-1)^{-1/2}-(2k)^{-1/2}\big)>0 .
```

If a first drop occurs at any index, then

```math
 I=(1-\sqrt2)\sum_{j\ge1}\frac{r_j}{\sqrt j}
     \ \le\ (1-\sqrt2)\left(1+\frac1{\sqrt2}+\frac1{\sqrt3}\right)
     <-\frac9{10}.
```

Thus a lower bound $`I\ge-1/2`$ for the actual ratios would exclude every first drop, however late it occurs.

To prove convergence, $`0<r_j\le1`$ gives $`B(t)=O(e^{-\pi t})`$ as $`t\to\infty`$. When all ratios are one, Jacobi inversion gives $`F(t)=t^{-1/2}(1+O(e^{-\pi/t}))`$ at zero. The leading terms of $`F(t)`$ and $`2F(4t)`$ cancel, so $`B(t)\to1`$. After a drop the summable tail of the ratios gives $`F(t)\to F(0)=1+2\sum_j r_j`$ and $`B(t)\to1-F(0)`$ at zero. Both finite limits are integrable against $`t^{-3/4}\,dt`$ there. [Jacobi inversion](https://dlmf.nist.gov/20.7.E32)

For the value at the benchmark, pair the terms of $`B(t)/2`$ as $`e^{-\pi(2k-1)^2t}-e^{-\pi(2k)^2t}`$. Each pair is positive, so Tonelli's theorem allows termwise integration. Substituting $`u=\pi j^2t`$ gives the integral of a single Gaussian against $`t^{-3/4}\,dt`$ as $`\Gamma(1/4)\pi^{-1/4}/\sqrt j`$. This proves the formula for $`\eta(1/2)`$. After a drop, $`\sum_j r_j/\sqrt j<\infty`$ allows both Gaussian series to be integrated separately. Dilation by four multiplies their Mellin integral by $`4^{-1/4}`$, yielding the factor $`1-\sqrt2`$. The first three ratios are one. For the last strict inequality, use $`\sqrt2-1>2/5`$, $`1/\sqrt2>7/10`$ and $`1/\sqrt3>11/20`$. If the first drop is at $`J`$, the sum through $`J-1`$ and the uniform tail bound also give $`I=-2(\sqrt2-1)\sqrt J+O(1)`$.

## A fixed positive gap without a computed prefix

The same integral tests a weaker, explicit measure threshold. Fix $`b=2^{1/128}`$ and, throughout the preceding integral, use the ratios

```math
 w_j=2^{j+5},\qquad r_j=\min\{1,G_{w_j}/b^{w_j}\},\qquad j\ge1 .
```

Then $`I\ge-1/2`$ is equivalent to $`M(P)\ge b`$ for every nontorsion algebraic unit with minimal polynomial $`P`$. The first three ratios equal one purely from $`b^{256}=4`$ and $`G_m\ge4`$, since nontorsion units have degree at least two.

Indeed, multiplying $`P^{[m]}(X)`$ by $`P^{[m]}(-X)`$ gives $`P^{[2m]}(X^2)`$ up to sign. The coefficient one-norm is submultiplicative, so a degree-$`d`$ minimizer at $`m`$ gives $`G_{2m}\le2^{-d}G_m^2\le G_m^2/4`$. Once $`r_J<1`$ the cap stays inactive and $`r_{J+k}\le4^{1-2^k}r_J^{2^k}`$ for every $`k\ge0`$. This is a summable tail with a bound independent of $`J`$, so both integral evaluations and their separation apply.

Finally, $`2^dM(P)^m\le S_m(P)\le4^dM(P)^m`$. The first inequality uses $`M(P^{[m]})=M(P)^m\le\|P^{[m]}\|_1`$. The second follows by multiplying the one-norms of its linear factors. If every measure is at least $`b`$, all the ratios are one. If some fixed $`P`$ has measure below $`b`$, the upper estimate gives $`S_{w_j}(P)<b^{w_j}`$ for all sufficiently large $`j`$, forcing a first drop. This proves the equivalence. An independent lower bound $`I\ge-1/2`$ for these threshold ratios remains open.

## The height at which Jacobi inversion loses a given fraction

Write $`\Theta(t)=1+2\sum_{j\ge1}e^{-\pi j^2t}`$ and measure inversion for the actual ratios by

~~~math
 Q(t)=\frac{F(1/t)}{\sqrt t\,F(t)},\qquad t\ge1 .
~~~

If the benchmark persists, Jacobi inversion gives $`Q(t)=1`$ everywhere. After a first drop at index $`J`$, the quotient decreases strictly from one to zero. Its transition has an explicit shape. Put $`\ell=\tfrac12+\sum_{j\ge1}r_j`$. For $`t\ge1`$ one has, with an absolute error constant,

~~~math
 Q(t)=\mathrm{erf}\!\left(\frac{\sqrt\pi\,\ell}{\sqrt t}\right)+O(1/t),
 \qquad
 \ell=J-\tfrac12+r_J+\sum_{j>J}r_j .
 \tag{2}
~~~

Here $`\mathrm{erf}(v)=(2/\sqrt\pi)\int_0^v e^{-s^2}\,ds`$. For each fixed $`0<\beta<1`$ there is a unique $`t_\beta>1`$ with $`Q(t_\beta)=\beta`$. As a uniform estimate for a putative first index $`J`$ tending to infinity,

~~~math
 \sqrt{t_\beta}=\frac{\sqrt\pi}{\mathrm{erf}^{-1}(\beta)}\,\ell
                + O_\beta(1/J).
 \tag{3}
~~~

Thus a fixed fractional failure of inversion occurs at height of order $`J^2`$. The same statements apply to the capped ratios for $`b=2^{1/128}`$ above. For those ratios persistence would prove the explicit measure gap $`M(P)\ge b`$.

**Monotonicity.** The ratios are nonincreasing. Before a drop they equal one. Afterwards the one-step squaring bound gives $`r_{j+1}\le r_j^2/4`$ for either choice of ratios. Give the integers $`k`$ probabilities $`e^{-\pi k^2t}/\Theta(t)`$. For $`C(t)=F(t)/\Theta(t)`$, differentiation gives

~~~math
 C'(t)=-\pi\,\mathrm{Cov}_t(r_{|k|},k^2).
~~~

The covariance is strictly negative after a drop. Indeed, for two independent indices, the difference of their squared indices and the difference of their ratios have opposite signs whenever the ratios differ. The Gaussian probabilities are all positive. Jacobi inversion gives $`Q(t)=C(1/t)/C(t)`$, hence strict decrease. The summability of the ratios after a drop gives $`F(1/t)\to 2\ell`$ as $`t\to\infty`$, while $`F(t)\to1`$.

**Uniform error.** Take a nonnegative integer random variable $`K`$ with $`\Pr(K\ge j)=r_j`$ for $`j\ge1`$. Such a variable exists after a drop by monotonicity and convergence to zero. It satisfies $`K\ge J-1`$ and $`\Pr(K\ge J+s)\le4^{1-2^s}`$ for $`s\ge1`$. In particular $`\mathbb E[(K-J)^2]`$ is absolutely bounded and $`\mathbb E(K+\tfrac12)=\ell`$. For $`f(x)=e^{-\pi x^2/t}`$ the weighted theta value is exactly the average of a finite Gaussian sum,

~~~math
 F(1/t)=\mathbb E\!\left[\sum_{k=-K}^{K} f(k)\right].
~~~

On the interval of length one centered at $`k`$, Taylor's formula about $`k`$ integrates its linear term to zero and bounds the remainder by the integral of $`|f''|`$ on that interval. Summing the disjoint intervals costs at most $`\int_{\mathbb R}|f''|=O(t^{-1/2})`$, uniformly in $`K`$. Put $`I(s)=2\int_0^s f(x)\,dx`$. The sum inside the expectation is therefore $`I(K+\tfrac12)+O(t^{-1/2})`$. Since $`\|I''\|_\infty=O(t^{-1/2})`$, Taylor's formula at the mean and the variance bound give

~~~math
 F(1/t)=I(\ell)+O(t^{-1/2})
       =\sqrt t\,\mathrm{erf}\!\left(\frac{\sqrt\pi\,\ell}{\sqrt t}\right)
         +O(t^{-1/2}).
~~~

As $`F(t)=1+O(e^{-\pi t})`$ for $`t\ge1`$, this proves (2). At heights $`t=c\ell^2`$, the main term is $`\mathrm{erf}(\sqrt{\pi/c})`$. Two fixed choices of $`c`$ bracket any fixed $`\beta`$ for all sufficiently large $`J`$. Thus $`t_\beta\asymp_\beta J^2`$, and inversion of (2) at $`\beta`$ gives (3).

One explicit bound also holds for the earliest possible indices. If $`J\le k`$ with $`k\ge4`$, then $`F(1/t)\le2J+1+2/3`$ because $`\sum_{s\ge1}4^{1-2^s}\le1/3`$. Consequently $`Q(16k^2)<2/3`$. A proof of $`Q(t)\ge2/3`$ on any unbounded sequence of real heights would exclude every first drop. The needed lower estimate concerns the actual minimizing polynomials. Jacobi inversion gives it for the unweighted theta function. [Jacobi's transformation](https://dlmf.nist.gov/20.7.E32)

At a fixed height, an initial stretch of equalities already guarantees an exponentially small error. If the first $`k`$ ratios equal one, the positive inversion identity above gives

~~~math
 0\le 1-Q(t)
 \le \frac{2}{\sqrt t}\sum_{j>k}e^{-\pi j^2/t}
 \le \mathrm{erfc}\!\left(\frac{\sqrt\pi\,k}{\sqrt t}\right)
 \qquad (t\ge1).
~~~

The last step bounds a decreasing sum by its integral, with $`\mathrm{erfc}(v)=1-\mathrm{erf}(v)`$. This estimate holds for every continuation allowed by the scores. It explains why agreement to high precision at a fixed height is compatible with a later drop.
