# One doubling inequality for two ordinary tail counts

We reduce uniform exponential growth to a comparison of three integers. The test uses a uniform sample, a fixed width and two fixed loss thresholds. It has no fitted parameter and needs no calculation of the transition point.

## The finite inequality

Let $p$ be an $n$-bit prime and $x$ have order at least $n$ modulo $p$. Fix an integer $D\ge2$. Set

~~~math
 m=\lfloor\log_2 n\rfloor,\qquad k=2m,\qquad W=Dk,\qquad
 \ell=\lfloor k/128\rfloor,\qquad N=\binom Wk .
~~~

Write $`Y_A`$ for the number of distinct subset sums of the powers $x^i$ modulo $p$ at positions $i\in A$. For $j=\ell,2\ell$ count the $k$-sets $T$ of $`\{0,\ldots,W-1\}`$ satisfying

~~~math
                 \sum_{A\subseteq T,\ |A|=m}Y_A
                          \le 2^{m-j}\binom km .
~~~

Call the count $`N_j`$. Here is the open inequality,

~~~math
               \boxed{\displaystyle
                   2^k N N_{2\ell}\ \le\ 2^k N_\ell^2+N^2 .}          \tag{1}
~~~

**Theorem.** Uniform growth is equivalent to (1) holding for arbitrarily large fixed $D$ at infinitely many bit lengths $n$ for each such $D$, simultaneously at every eligible $p,x$ of that bit length. One can restrict to order greater than $p^{1/3}$ and a collision between distinct binary words on the first $\lfloor\sqrt m\rfloor$ powers.

Put $`P_j=N_j/N`$. Inequality (1) says that $`P_{2\ell}\le P_\ell^2+2^{-k}`$. Thus, up to this error, losing twice as many bits in one sample must be at most as likely as losing the original number in two independent samples.

There is slack in both directions. Under uniform growth $`P_{2\ell}\le 2^{-k}`$ for all sufficiently large fixed $D$ and all sufficiently large $n$ depending on $D$. Under failure there is an absolute $\gamma>0$ such that for every sufficiently large fixed $D$ and all sufficiently large $n$ depending on $D$ some eligible input satisfies

~~~math
                  P_{2\ell}\ge e^{\gamma k}(P_\ell^2+2^{-k}).       \tag{2}
~~~

In particular, allowing a factor with zero exponential rate on the right of (1) would still suffice. The estimate (1) remains open.

## A specified jump size

Use $L=\ln 2$, $h=L/2$ and the positive root $`q_*`$ of $(2/3)^q=1-qh$. For $`q_*<q\le1`$ let $`\alpha_c(q)`$ and $u(q)$ be the [transition ratio and the positive slope](the-two-maximizers-at-the-critical-width.md#the-slopes-and-the-tilted-samples). We claim there is a fixed $q$ in this range with

~~~math
                         u(q)=L/64.                                \tag{3}
~~~

First, $u$ is continuous on $`(q_*,1]`$ and tends to zero at $`q_*`$. To see this, take any convergent sequence of exponents in this range. At their critical ratios the [two-point profiles](the-two-maximizers-at-the-critical-width.md#the-transition-and-uniqueness) have width $h$, with parameters $v,z\in[0,h]\times[0,1]$. The ratios are in $[1,3/2]$ by [bound (7)](a-balanced-cut-in-the-graph-of-samples.md#two-limiting-values-at-one-width). Pass to a convergent subsequence of all parameters. Both profiles still maximize in the limit by continuity of the objective on a compact domain.

If the limiting exponent is above $`q_*`$, the limiting ratio must exceed one by positivity at one. The nontrivial profiles cannot converge to the zero profile, since (7) would then be strictly negative for all sufficiently late members. Uniqueness of the transition and of its nontrivial maximizer gives continuity of the positive slope. At $`q_*`$ every maximizing profile has zero slope. Indeed at ratio one the tangent inequality $`(1+\tanh t)^{q_*}\le1+q_*t`$ and the log bound force mean zero and equality in that tangent inequality almost surely. It is strict at positive $t$, so the law must be concentrated at zero. A larger ratio can only decrease the objective and the zero profile stays available. This proves the limit assertion.

We give a rational check below that $u(1)>0.01138>L/64$. The intermediate value theorem now proves (3).

## Why the two probabilities separate

Write $Z(T)$ for the mean of the counts on the halves of $T$ and $X=k^{-1}\ln(2^m/Z(T))$. Then $`P_j=\Pr_U(X\ge jL/k)`$ for uniform $T$. Under uniform exponential growth, meaning $`Y_{[0,n)}\ge e^{cn}`$ at all sufficiently large eligible inputs for an absolute $c>0$, the [above-critical bound (6)](the-sharp-inverse-moment-threshold-over-all-prime-cycles.md#above-the-critical-rate) gives zero exponential rate for $`\mathbb E_U e^{akX}`$ at every fixed $a>0$ in the iterated upper limits. Take $a=128$ and use Markov's inequality at $2\ell L/k\to L/64$. This proves the asserted upper bound under growth.

Suppose growth fails and fix $q$ as in (3), writing $`\alpha=\alpha_c(q)`$ and $u=u(q)$. Take any sequence $D\to\infty$. The [choice of the rate before the bit length](a-doubling-test-on-a-prescribed-number-of-random-powers.md#choosing-the-rate-before-choosing-the-bit-length) gives nontorsion algebraic units with log measure $H$ such that $DH\to\alpha h$. Indeed in that construction round $`\alpha h/(D h_i)`$ to the nearest integer for the powering exponent, where $`h_i<D^{-2}`$ is the starting log measure. For each fixed unit, at all sufficiently large bit lengths we can choose prime reductions of order above $p^{1/3}$ preserving every binary equality and inequality through width $W$. Take bit lengths large enough that $d\ln(6W)=o(k)$ with $d$ the degree, and with the [short collision](two-harmonic-means-and-the-bias-of-one-extra-position.md#the-positive-obstruction-beyond-the-endpoint). Then $WH/(kh)\to\alpha$.

The [critical width pressure and concentration](the-two-maximizers-at-the-critical-width.md#the-slopes-and-the-tilted-samples) give

~~~math
   \mathbb E_U e^{qkX}=\exp(o(k)),\qquad
   \mathbb E_U[e^{qkX}\mathbf 1_{\{u/3\le X\le 2u/3\}}]\le e^{-ck}
~~~

for some $c>0$ eventually. On $X\ge\ell L/k=u/2+O(1/k)$ use this bound up to $2u/3$, then the first moment estimate beyond $2u/3$. Hence for some $c'>0$,

~~~math
                  P_\ell\le\exp[-k(qu/2+c')].                       \tag{4}
~~~

For the larger threshold we have

~~~math
                  \lim\frac1k\ln P_{2\ell}=-qu.                     \tag{5}
~~~

The upper bound is Markov's inequality. For the lower bound use the [prefix estimate (8)](the-two-maximizers-at-the-critical-width.md#the-pressure-at-a-moving-width) at the maximizing two-point profile with parameters $v,z,r$. Its score equals $u$ and $D(r\Vert z)=qu$ with binary relative entropy $D(r\Vert z)$. To avoid any issue with rounding or the error term, shorten the prefix fraction from $z$ to $z-\delta$ for fixed $`0<\delta<z`$, keeping the prescribed fraction $r$ of the sample and the multiplier $v$ unchanged. The same product estimate increases the lower bound for $X$ to $u+\alpha h\delta-o(1)$. This beats $2\ell L/k$. The uniform probability of that prefix event is $\exp[-kD(r\Vert z-\delta)+o(k)]$. Send $\delta$ to zero to obtain (5).

Since $`qu<L`$, (4) and (5) give a strictly positive lower rate for $`P_{2\ell}/(P_\ell^2+2^{-k})`$. If (2) failed for every absolute $\gamma>0$, we could follow a sequence $D\to\infty$ with arbitrarily large bit lengths at each fixed $D$ on which the maximum ratio had upper rate at most zero. The preceding construction on those bit lengths gives a contradiction.

## A lower bound for the jump at exponent one

For $q=1$ put $`p_0=\alpha h`$ and use the [one-variable objective](the-two-maximizers-at-the-critical-width.md#the-transition-and-uniqueness) $`M(r)=hr-C(r)-F_{p_0}(r)`$. Use $z,t\in[0,1]$ solving

~~~math
       z+p_0z(1-z)=r,\qquad t(3-(1-r)t)=r,\qquad
       s=(1-3t)/(3-t) .
~~~

Then $`M'=J-F_{p_0}'`$ where both terms are increasing in $r$ and

~~~math
 \begin{aligned}
      J&=h+\tfrac12\ln((1-s^2)/(1-t^2)),&
      F_{p_0}'&=\ln(1+p_0/(1-p_0z)),
      \\ -2C&=(1-r)\ln(1-t^2)+r\ln(1-s^2),&
      F_{p_0}&=p_0 z+r\ln(1+p_0-p_0z)+(1-r)\ln(1-p_0z).
 \end{aligned}
~~~

At $\alpha=1.007$ the following open intervals hold, with exact terminating decimals.

| $r$ | $z$ | $t$ | $J$ | $`F_{p_0}'`$ |
| --- | --- | --- | --- | --- |
| $0.76$ | $(0.684649,0.684650)$ | $(0.258686,0.258687)$ | $(0.37785,0.37786)$ | $(0.37745,0.37746)$ |
| $0.77$ | $(0.696182,0.696183)$ | $(0.261926,0.261927)$ | $(0.37903,0.37905)$ | $(0.37912,0.37914)$ |

Also $`M(0.76)<-0.00022`$. To check these bounds, use $`0.34657359<h<0.34657360`$, bracket the two increasing equations by substitution and use interval endpoints in the displayed formulas. For every log of $a$ including $\ln2$ use $b=(a-1)/(a+1)$ and

~~~math
     \left|\ln a-2\sum_{i=0}^8\frac{b^{2i+1}}{2i+1}\right|
                   \le\frac{2|b|^{19}}{19(1-b^2)} .
~~~

The derivative changes from positive to negative, so the only possible interior maximum lies in $(0.76,0.77)$ by the curvature calculation. Throughout this interval $`M'\le J(0.77)-F_{p_0}'(0.76)<0.002`$. Thus even that maximum is negative. This proves $`\alpha_c(1)<1.007`$.

For $1\le\alpha\le1.007$, $`F_{p_0}'`$ increases with $`p_0`$ at fixed $r$, since $`\partial_{p_0}F_{p_0}=z`$ and $`\partial_r z>0`$. Therefore $M'(0.76)>0$, and $`M'(0.82)<0`$ by the [sign at ratio one](the-mean-square-bias-at-one-sample-size.md#checking-the-rational-cutoff). At the transition we have $`0.76<r<0.82`$ and $`0.68<z<0.76`$ by the first equation for $z$. The same tangent estimate for the relative entropy as in that sign check gives

~~~math
  u(1)=D(r\Vert z)\ge z(1-z)\left(\frac{p_0^2}{2}
                      +(2z-1)\frac{p_0^3}{6}\right)
       \gt 0.76\cdot0.24\left(\frac{0.34657^2}{2}
                      +0.36\frac{0.34657^3}{6}\right)
       \gt 0.01138 .
~~~

For the [complex zero test](a-balanced-cut-in-the-graph-of-samples.md#variance-and-complex-zeros), this also shows that the disk $`|s-1|\le280/k`$ contains a zero on the balanced examples for all sufficiently large indices.

## A range where the inequality holds

Here is a positive bound directly in terms of ordinary counts. Require the short collision stated above. For all sufficiently large fixed $D$ and all sufficiently large $n$ depending on $D$,

~~~math
      \boxed{\displaystyle
           Y_{[0,W)}\le 2^{1.001m}
                 \quad\Longrightarrow\quad P_{2\ell}\le P_\ell^2 .}   \tag{6}
~~~

It suffices to establish (1) on the restricted interval

~~~math
                  2^{1.001m}\lt Y_{[0,W)}<2^{1.007m}.                \tag{7}
~~~

In particular, the needed increase in the upper bound on the **logarithm** of the full count is at most $0.6$ percent of $m$ bits. The estimate on (7) remains open.

To prove (6) by contradiction, take violations with $D\to\infty$, $n$ arbitrarily large at each fixed $D$, $m\ge D$ and $`\ln Y_{[0,W)}\le1.001mL`$. By the [short collision transfer](two-harmonic-means-and-the-bias-of-one-extra-position.md#upper-bound-including-the-endpoint) the counts agree on the entire interval with a unit of degree $d\le\sqrt m$ and log measure $H$. Pass to a subsequence where $WH/(kh)\to\alpha$ in $[0,\infty]$.

If $\alpha=\infty$ then [the above-critical bound](the-sharp-inverse-moment-threshold-over-all-prime-cycles.md#above-the-critical-rate) at the unit gives zero rate for every fixed inverse moment of $Z(T)/2^m$. We also need a bound on the full count. Apply the same estimate with $2k$ sampled positions and $k$ inner positions at unchanged $W$. Its hypotheses still hold, including $WH/(2k)\to\infty$ and $\ln W=o(k)$. Since every inner count is at most $`Y_{[0,W)}`$, this forces $`\ln Y_{[0,W)}\ge kL-o(k)`$, a contradiction.

For $\alpha=0$ the embedding upper bound gives $`\ln Y_{[0,W)}=o(k)`$, forcing $`P_\ell=1`$. For a finite positive limit, $H\to0$ and $d\ln(6W)=o(WH)$. Thus the [full count law](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement) gives $`\ln Y_{[0,W)}=\alpha mL+o(k)`$, so $\alpha\le1.001$. Put $\tau=L/128$ and $b=h(1-\alpha)$. Again $`P_\ell=1`$ if $b>\tau$. It remains to consider $63/64\le\alpha\le1.001$. We first handle the part through one.

### The moment derivative below ratio one

Use the maximum $`P_\alpha(q)`$ of [the profile objective (1)](the-two-maximizers-at-the-critical-width.md#the-pressure-at-a-moving-width), distinct from the tail probabilities $`P_j`$. We show that for $63/64\le\alpha\le1$ and $q\ge3/4$ the limit of $`k^{-1}\ln\mathbb E_U e^{qkX}`$ equals $`P_\alpha(q)`$, differentiable in $q$ with derivative starting at $b$ and tending to $h$. For $\alpha=1$ this is the [half-sample result](strict-convexity-and-the-unique-prefix-in-the-half-sample-rate.md#recovering-the-rate-from-the-moments).

Take $`\alpha<1`$. The list upper bound (5) in the profile proof uses only $`0<\alpha<\infty`$. For a point mass the objective is $q((1-\alpha)(t+v)-\ln\cosh t)$, maximized at $t=0$, $v=h$ with value $qb$. The lower bound for this value follows from $`Z(T)\le Y_{[0,W)}`$. For a maximizing pair the translation calculation (7) and the prefix proof (8) there are unchanged. Thus the limit holds.

A maximizing pair still uses the entire width $h$. Indeed write its points as $-v,w$, its upper mass as $z$, and $G(t)=e^{q(t-\ln\cosh t)}$, $A=(1-z)G(-v)+zG(w)$. Both $v,w$ are positive by the translation calculation. If $`v+w<h`$, stationarity in $w,v,z$ gives

~~~math
       G'(w)=q\alpha A,\qquad
       G'(-v)=qA\frac{1-\alpha z}{1-z}>G'(w),\qquad
       \frac{G(w)-G(-v)}{w+v}=G'(w).
~~~

This is impossible since $G'$ increases then decreases, allowing either part to be empty. It would strictly exceed $G'(w)$ throughout the open interval.

Consequently the maximum equals the maximum on $[0,1]$ of $`M(r)=q(hr-C(r))-F_{p_0}(r)`$ with $`p_0=q\alpha h`$. This includes the point-mass candidate at $r=1,z=1$. The [curvature proof](the-two-maximizers-at-the-critical-width.md#the-transition-and-uniqueness) uses only $`p_0>1/6`$ here, so $M'$ can only increase and then decrease. At the endpoints $`M(0)=0<qb`$ and

~~~math
      M'(1-)=
          \begin{cases}
           q\ln(3/2)+\ln(1-p_0),&p_0<1,
           \\ -\infty,&p_0\ge1 .
          \end{cases}
~~~

This follows from the formula for $`F_{p_0}'`$ above by letting $r$ increase to one. If the final derivative is nonnegative, there can be no interior local maximum, so the unique maximum is at one with $z=1$. Otherwise the unique maximum is interior. Thus the maximizing profile is unique throughout and the pressure is continuously differentiable by compactness. At $q=3/4$ the final derivative is positive since $`q h<1-(2/3)^q`$, giving initial slope $b$. Finally $`P_\alpha(q)/q\to h`$ by using $r=1$ and any fixed $z>0$ in (6) of the profile proof, then sending $z$ to zero. Convexity gives the derivative limit.

### Comparing the probabilities

For $63/64\le\alpha\le1$ first suppose $`b<\tau`$. Choose $q\ge3/4$ with $`P_\alpha'(q)=\tau`$. Then $`P_\alpha(q)>0`$, since for $\alpha=1$ a positive slope forces positive pressure and for $`\alpha<1`$ the pressure is at least $qb>0$. The maximizer is a two-point profile with score $\tau$ and relative entropy cost $`q\tau-P_\alpha(q)`$. The shortened-prefix argument of (5) gives

~~~math
       \liminf\frac1k\ln P_\ell\ge -q\tau+P_\alpha(q),\qquad
       \limsup\frac1k\ln P_{2\ell}\le-2q\tau+P_\alpha(q)
~~~

where the second estimate is Markov's inequality. Hence the ratio $`P_{2\ell}/P_\ell^2`$ has upper log rate at most $`-P_\alpha(q)<0`$.

If $b=\tau$, use $q=3/4$ to get upper rate at most $-3\tau/4$ for $`P_{2\ell}`$. For $`P_\ell`$ take slopes $\tau+\delta$ with $\delta\downarrow0$ and corresponding exponents $`q_\delta`$ in a bounded interval, possible by the derivative limits. The corresponding prefix events already exceed the threshold with a fixed margin for each $\delta$. Their cost is $`q_\delta(\tau+\delta)-P_\alpha(q_\delta)\le q_\delta\delta`$. Thus $`P_\ell`$ has zero log rate, again a contradiction.

### Extending the positive estimate above ratio one

For $1\le\alpha\le1.001$ we only need the first inverse power. At $\alpha=1$ the interior maximum for that power lies between $0.818$ and $0.82$. In fact the same interval calculation as above gives

| $r$ | $z$ | $t$ | $J$ | $`F_h'`$ |
| --- | --- | --- | --- | --- |
| $0.818$ | $(0.753655,0.753656)$ | $(0.277332,0.277333)$ | $(0.38468,0.38469)$ | $(0.38465,0.38466)$ |
| $0.82$ | $(0.756084,0.756085)$ | $(0.277969,0.277970)$ | $(0.38491,0.38492)$ | $(0.38501,0.38502)$ |

Also $`M(0.818)<0.001537`$. As $`M'<0.00027`$ in that interval, $`P_1(1)<0.00155`$. Since $`P_{1.007}(1)=0`$, convexity of the profile maximum in $\alpha$ gives

~~~math
                 P_\alpha(1)\le0.00155\frac{1.007-\alpha}{0.007}.
~~~

Take sample fraction $r=0.92$ in a prefix of population fraction $z=0.89181/\alpha$. The prefix score is

~~~math
             h(r-\alpha z)-C(r)>0.005417>\tau .
~~~

For this check use $`0.309216<t<0.309217`$ in the log bounds above. The relative entropy $D(r\Vert z)$ is below $0.004482$ at $\alpha=1$ and below $0.004746$ at $\alpha=1.001$, by the same log bounds. It is convex on this interval since its second derivative in $\alpha$ is

~~~math
               -\alpha^{-2}+(1-r)(\alpha-0.89181)^{-2}>0 .
~~~

At both endpoints the displayed bounds give $`2D(r\Vert z)+P_\alpha(1)<0.010822<2\tau`$. Hence this holds throughout by convexity. The prefix event gives lower log rate at least $-D(r\Vert z)$ for $`P_\ell`$, while Markov gives upper log rate at most $`-2\tau+P_\alpha(1)`$ for $`P_{2\ell}`$. Thus $`P_{2\ell}/P_\ell^2`$ again tends to zero exponentially. This completes the proof of (6).

Finally the critical ratio for (3) is at most $`\alpha_c(1)`$, since $`P_\alpha(q)\le qP_\alpha(1)`$ for $`0<q\le1`$ by convexity and zero value at $q=0$. Hence the inputs proving (2) have full log count strictly below $1.007mL$ eventually by the full count law and the rational check. By (6) their counts must also exceed the lower endpoint in (7). This proves sufficiency of the indicated interval.

## A narrower interval and arbitrary precision

We can sharpen (6) to $`Y_{[0,W)}\le 2^{1.0014m}`$ with the same hypotheses. More importantly the sufficient interval (7) can be replaced by

~~~math
                   \boxed{\displaystyle
                        2^{1.0031m}\lt Y_{[0,W)}<2^{1.0037m}.}            \tag{8}
~~~

For a second version allow $Dk\le W\le 2Dk$ and require (1) only at the first width in this range with $`Y_{[0,W)}\ge2^{\alpha_*m}`$, skipping the input if there is none. Here $`\alpha_*`$ is fixed strictly between the exponents in (8). It suffices to test only first crossings satisfying

~~~math
                  \left|\frac{\log_2 Y_{[0,W)}}{m}-\alpha_*\right|
                         <1/m .                           \tag{9}
~~~

Here $`\alpha_*`$ can be taken to be the critical ratio at the least $q\in[0.94,0.95]$ satisfying (3). Thus the relative precision can be made smaller than any prescribed positive tolerance depending on $D$ by taking $n$ large at that $D$. This still leaves unbounded sample sizes.

### Rational bounds for the critical ratios

Use $`p_0=q\alpha h`$, $`M=q(hr-C)-F_{p_0}`$, $`M'=qJ-F_{p_0}'`$ in the rational calculation above. In the table $`r_-,r_+`$ bracket the interior maximum and the pairs in the next columns give lower endpoints for $(z,t)$ at those two $r$ values. In each coordinate add $0.000001$ to obtain the upper endpoint. The last column bounds $`10^6M(r_-)`$.

| $q$ | $\alpha$ | $`(r_-,r_+)`$ | $(z,t)$ at $`r_-`$ | $(z,t)$ at $`r_+`$ | Bound |
| --- | --- | --- | --- | --- | --- |
| 0.94 | 1.0031 | (0.834,0.835) | (0.777460,0.282413) | (0.778682,0.282729) | (18,20) |
| 0.94 | 1.0033 | (0.833,0.834) | (0.776225,0.282096) | (0.777446,0.282413) | (-33,-31) |
| 0.95 | 1.0035 | (0.824,0.825) | (0.764518,0.279241) | (0.765731,0.279558) | (25,27) |
| 0.95 | 1.0037 | (0.823,0.824) | (0.763292,0.278923) | (0.764504,0.279241) | (-26,-24) |
| 0.95 | 1 | (0.849,0.851) | (0.795423,0.287150) | (0.797909,0.287779) | (925,927) |
| 0.95 | 1.0014 | (0.839,0.841) | (0.782974,0.283995) | (0.785435,0.284626) | (561,562) |

For each row substitute the endpoints in the two increasing equations for $z,t$ and use the nine-term log inequality above. The same substitutions give $`M'(r_-)>0.00001`$, $`M'(r_+)<-0.00001`$ and $`qJ(r_+)-F_{p_0}'(r_-)<0.0003`$. Thus the upper bound on the maximum exceeds the upper bound at the left endpoint by at most $0.0000006$ in unscaled units. The first four rows give

~~~math
       1.0031<\alpha_c(0.94)<1.0033,\qquad
       1.0035<\alpha_c(0.95)<1.0037 .
~~~

Since $M'$ decreases with $\alpha$ at fixed $q,r$, at the first transition $`0.833<r<0.835`$ and at the second $`0.823<r<0.825`$. Using $`r=z+p_0z(1-z)`$ gives $z>0.776$ at the first and $`z<0.766`$ at the second, both with $`0.76<z<0.78`$.

At fixed $z$ the relative entropy $`D(z+p_0z(1-z)\Vert z)`$ increases with $`p_0`$. At fixed $`p_0`$ it decreases with $z$ on this range. Indeed it equals

~~~math
       p_0^2 z(1-z)
        \int_0^1
          \frac{1-t}{(1+p_0(1-z)t)(1-p_0 zt)}\,dt .
~~~

The log derivative of the integrand including the prefactor is bounded above for $`t<1`$ by $`1/z-1/(1-z)+p_0+p_0/(1-p_0)<0`$, since $`p_0<0.34`$. Thus for an upper bound at $q=0.94$ use $z=0.776$, $`p_0=0.94\cdot 1.0033\cdot0.34657360`$. For a lower bound at $q=0.95$ use $z=0.766$, $`p_0=0.95\cdot1.0035\cdot0.34657359`$. Substitution in $D/q$ with the same log bounds gives

~~~math
                 u(0.94)<0.01058\lt L/64<0.01100\lt u(0.95).
~~~

Continuity gives the specified root, and monotonicity of $`\alpha_c`$ follows since $`P_\alpha(q)/q`$ is nondecreasing in $q$. This proves (8) by using that root in the proof of (2).

For the positive estimate repeat the convexity argument with $q=0.95$ and the same prefix $r=0.92$, $z=0.89181/\alpha$. The last two rows of the table give $`P_1(q)<0.000928`$ and $`P_{1.0014}(q)<0.000563`$. The corresponding relative entropies are below $0.004482$ and $0.004853$ by the nine-term bounds. Thus $`2D(r\Vert z)+P_\alpha(q)<1.9\tau`$ at both ends and throughout by convexity. This proves the extension of (6).

### Testing the first crossing

Choose the units in the proof of (2) with $`DH\to 2\alpha_*h/3`$, and take reductions preserving all equalities through $2Dk$. The full count law gives $`\log_2 Y_{[0,W)}/m\to 2\alpha_*/3`$ at $Dk$ and $`4\alpha_*/3`$ at $2Dk$. Thus the first crossing exists away from the left endpoint. One new position increases the count by at most a factor of two, proving (9). At this crossing $`WH/(kh)\to\alpha_*`$ by the same full count law, since $WH\asymp k$ and $d\ln(6W)=o(k)$. The proof of (2) requires only this ratio limit and these degree bounds, so the same violation occurs there. Conversely, under uniform growth the upper estimate leading to (1) is uniform over the enlarged width interval.
