# The mean square bias at one sample size

A bound of $1/300$ at a single sample size would prove uniform exponential growth. We prove this reduction and a range of parameters where the mean square already tends to zero.

## A finite experiment

Fix an integer $D\ge2$. Take an $n$-bit prime $p$ and a multiplier $x$ of order at least $n$, put $`m=\lfloor\log_2 n\rfloor`$ and $W=2Dm$. Use the positions $0,\ldots,W-1$. Write

~~~math
 Y_A=\#\left\{\sum_{i\in J}x^i\bmod p:J\subseteq A\right\},
 \qquad Z(T)=\binom jm^{-1}\sum_{A\subseteq T,\ |A|=m} Y_A
 \quad (|T|=j).
~~~

Take $2m\le j\le W$. Choose $T$ with probability proportional to $Z(T)^{-q}$ among the $j$-sets. Given $T$, choose uniformly a pair consisting of an $m$-subset $A$ of $T$ and one of its distinct sums. Define

~~~math
 p_i(T)=\Pr(i\in A\mid T),\qquad
 V_{j,q}=\mathbb E_{T}\frac1j\sum_{i\in T}(p_i(T)-m/j)^2 .
~~~

In the maxima below require a collision between two different binary sums on the first $\lfloor\sqrt m\rfloor$ positions, and take an empty maximum as zero. This restriction can be dropped in the sufficient condition

~~~math
   \boxed{\displaystyle
       \liminf_{D\to\infty}\liminf_{n\to\infty}
                 \max_{p,x} V_{2m,1}\ \le\ \frac1{300}.}             \tag{1}
~~~

Under uniform growth the corresponding upper limits vanish, even without the restriction. Uniform growth means $`Y_{[0,n)}\ge e^{cn}`$ for some absolute $c>0$ for all sufficiently large eligible inputs. Proving (1) remains open.

## The boundary for other sample sizes

Fix $`0<\theta\le1/2`$, set $`j_0=\lceil m/\theta\rceil`$, and take $D$ sufficiently large that $`j_0\le W`$. Let $`q_\theta`$ be the unique positive root of

~~~math
                   (1+\theta)^{-q}=1-q\theta\ln2 .
~~~

The following estimate is unconditional, with the short collision as above,

~~~math
 \boxed{\displaystyle
      \limsup_D\limsup_n\max_{p,x}
          \max_{\substack{j_0\le j\le W\\0\le q\le q_\theta}} V_{j,q}=0 .}   \tag{2}
~~~

If uniform growth fails then at **every fixed** $`q>q_\theta`$,

~~~math
 \boxed{\displaystyle
      \liminf_D\liminf_n\max_{p,x} V_{j_0,q}>0 .}                     \tag{3}
~~~

Under uniform growth (2) holds through any fixed finite exponent without a short collision. In particular for $q=1$ the unconditional range starts at $j=\lceil m/(1/\ln2-1)\rceil$, about $2.259m$. Any fixed reduction of that factor toward $2$ in the vanishing estimate would suffice, even at just that one size.

## How the last position controls the relative entropy

Let $`U_j`$ be uniform on the $j$-sets and $\nu$ the outer law in the experiment. Write $\vartheta=m/j$ and $`r_i=(1-p_i(T))/(1-\vartheta)`$. We claim the following finite bound for every list of elements of an abelian group,

~~~math
 \frac1j D(\nu\Vert U_j)
     \le \mathbb E_\nu\frac1j\sum_{i\in T}
            \left(q\ln r_i+r_i^{-q}-1\right)
     \le C_q V_{j,q},                                               \tag{4}
~~~

where $`C_q`$ is finite and independent of the list and the sizes. Here and below relative entropy uses natural logs.

Order the elements of $T$ uniformly under each law. This preserves relative entropy. The expected conditional relative entropies in the chain rule against uniform sampling without replacement are nondecreasing. Indeed, given a prefix leaving $a$ sites available, the next two sites have a common marginal $\rho$ and are distinct. Their mutual information is at least

~~~math
           -\ln(1-\textstyle\sum_i \rho_i^2)
                    \ge \ln(a/(a-1))
~~~

by comparing their joint law to the product law on the event of distinctness. Thus the expected drop in conditional entropy is at least the drop for uniform sampling. Averaging over prefixes proves the monotonicity. The total relative entropy is at most $j$ times the last expected conditional relative entropy.

For a fixed prefix $S$ of size $j-1$, the last site $i$ gives $`T=S\cup\{i\}`$. The [deletion identity](two-harmonic-means-and-the-bias-of-one-extra-position.md#reading-the-comparison-one-position-at-a-time) gives $`Z(S)/Z(T)=r_i`$. Thus the conditional law $P$ of $i$ weights the uniform law by $`w_i=r_i^q`$ before normalization. Its relative entropy against uniform is

~~~math
       \mathbb E_P\ln w_i+\ln \mathbb E_P w_i^{-1}
               \le \mathbb E_P(\ln w_i+w_i^{-1}-1).
~~~

Averaging and using the uniform order given $T$ proves the first inequality of (4).

Exchanging one site changes $`Y_A`$ by a factor between $1/2$ and $2$, by comparison with their common part. Counting the swaps removing $i$ gives $`(j-m)p_i\le2m(1-p_i)`$, so $`2/3\le1/(1+\vartheta)\le r_i\le2`$. Since $`|r_i-1|\le2|p_i-\vartheta|`$, we can take

~~~math
         C_q=4\max_{2/3\le r\le2}
                    \frac{q\ln r+r^{-q}-1}{(r-1)^2}
~~~

using the continuous value at one. At $q=1$ the quotient equals $`\int_0^1 t/(1+(r-1)t)^2\,dt`$ and decreases with $r$. Thus $`C_1=36(1/2-\ln(3/2))`$.

## The vanishing range

Write $L=\ln2$. Use the [short collision transfer and inner entropy bound](two-harmonic-means-and-the-bias-of-one-extra-position.md#upper-bound-including-the-endpoint). On a diagonal following the upper limits take $m\ge D$, with bit lengths arbitrarily large for each fixed $D$. For a lifting unit of log measure $H$ put $`B_0=\min(2^m,e^{WH})`$. Uniformly for $`j\ge j_0`$ and all $T$,

~~~math
    \ln Z(T)\le\ln B_0+o(m),\qquad
    2\sum_{i\in T}(p_i(T)-m/j)^2\le\ln(B_0/Z(T))+o(m).                 \tag{5}
~~~

Set $`f_j(a)=j_0^{-1}\ln\mathbb E_{U_j}(B_0/Z(T))^a`$. For each fixed $a>0$,

~~~math
   -o(1)\le f_j(a)\le f_{j_0}(a)\le P_\theta(a)+o(1),
   \quad
   P_\theta(a)=\max_{\mu}\left\{\ln\int G(t)^a\,d\mu-a\theta\int t\,d\mu\right\},
   \quad G(t)=\frac1{1-\theta+\theta e^{-t}},                          \tag{6}
~~~

where $\mu$ ranges over probability measures on $[-L,L]$. The first two bounds use (5) and Jensen on a uniform $`j_0`$-subset of $T$. The last uses [the block calculation (3)](two-harmonic-means-and-the-bias-of-one-extra-position.md#the-unconditional-range-for-a-harmonic-mean) with the log estimate multiplied by $a$ before exponentiating. This replaces $G$ by $G^a$ and $\theta\bar t$ by $a\theta\bar t$. The proof uses $`B_0`$ before comparison with the longer count. The regimes $DH\to0$ and $DH\to\infty$ have upper rate zero at every fixed exponent by the [prime cycle argument](the-sharp-inverse-moment-threshold-over-all-prime-cycles.md#the-uniform-upper-bound), which suffices since $`\mu=\delta_0`$ gives zero.

The equation for $`q_\theta`$ has a unique positive root by strict convexity and $\ln(1+\theta)>\theta L$, the latter by strict concavity on $[0,1]$. At $`a=q_\theta`$ one has

~~~math
                    G(t)^a\le1+a\theta t,
~~~

strictly except at $-L,0$. Indeed the second derivative has the sign of $a\theta e^{-t}-(1-\theta)$. It must be negative at zero, since otherwise strict convexity on $(-L,0)$ contradicts equality with the tangent at $-L$. On the concave part the tangent dominates, and on the convex part use the endpoint values. The log inequality in (6) now gives $`P_\theta(q_\theta)=0`$ with unique maximizer $`\delta_0`$. Equality requires support on the two equality points and mean zero. By compactness the maximizers at neighboring exponents converge to $`\delta_0`$. Bounding the right difference quotient by the one for the new maximizer and using continuity of the partial derivative gives $`P_\theta'(q_\theta+)=0`$.

For $`0\le q\le q_\theta`$, convexity gives

~~~math
    \frac1{j_0}\mathbb E_\nu\ln(B_0/Z(T))=f_j'(q)
       \le\frac{P_\theta(q_\theta+\epsilon)}{\epsilon}+o(1)
~~~

for every fixed $\epsilon>0$. Apply (5), then let $\epsilon$ decrease to zero to prove (2). Under uniform growth use $`B_0=2^m`$ without lifting. The [above-critical estimate](the-sharp-inverse-moment-threshold-over-all-prime-cycles.md#above-the-critical-rate) gives zero upper rate at every exponent by averaging over a uniform $m$-subset, so the same proof works up to any fixed exponent.

## Why any extension suffices

If uniform growth fails, follow the lower limits in (3) and take the [attaining inputs](the-sharp-inverse-moment-threshold-over-all-prime-cycles.md#attaining-the-bound-if-growth-fails) at the chosen $D$, with bit lengths large enough that the required short collision holds. This is possible by [the embedding estimate at the short length](two-harmonic-means-and-the-bias-of-one-extra-position.md#the-positive-obstruction-beyond-the-endpoint). Then $`\ln B_0=mL+o(m)`$. At $`j=j_0`$ and fixed $`0<\delta<1`$ the [prefix lower bound (5)](two-harmonic-means-and-the-bias-of-one-extra-position.md#a-lower-bound-above-the-threshold) gives

~~~math
     f_j(q)\ge q\theta L\delta
          +\ln\left(1-\delta(1-(1+\theta)^{-q})\right)-o(1).
~~~

Indeed, for $l$ sampled sites outside the prefix the factor $(1+m/j)^l$ in the upper bound on $Z$ now contributes $(1+m/j)^{-ql}$ to the inverse moment. When $`q>q_\theta`$ the displayed bound has positive derivative at $\delta=0$. Fix a small $\delta$ making its limiting lower bound positive. By (6), $`f_j(q_\theta)=o(1)`$. At this one size,

~~~math
   \frac1j D(\nu\Vert U_j)=q f_j'(q)-f_j(q)
       \ \ge\ \frac{q_\theta f_j(q)-q f_j(q_\theta)}{q-q_\theta}.
~~~

The identity follows by differentiating the finite sum, and the lower bound uses a secant. Its lower limit is positive. Now (4) proves (3).

## Checking the rational cutoff

Use the same construction following the lower limits in (1). At $`j=j_0=2m`$ the [exact moment law](the-exact-loss-in-the-mean-count-on-half-of-a-random-sample.md#the-law) gives $`f_j(a)\to\Lambda(a)`$ on the same sequence at every fixed $a>0$. Its [unique maximizer and derivative](strict-convexity-and-the-unique-prefix-in-the-half-sample-rate.md#recovering-the-rate-from-the-moments) for $`q>q_{1/2}`$ give, by squeezing between two secants,

~~~math
  \lim\frac1j D(\nu\Vert U_j)
       =q\Lambda'(q)-\Lambda(q)=D(r\Vert z)
       =r\ln(r/z)+(1-r)\ln((1-r)/(1-z)).
~~~

Here $r,z$ are the optimizing proportions at $q$. We verify $`D(r\Vert z)>C_1/300`$ for $q=1$ with rational bounds.

Set $h=L/2$. For a candidate $r$, let $z,t$ solve $z+hz(1-z)=r$ and $t(3-(1-r)t)=r$ in $[0,1]$, and put $s=(1-3t)/(3-t)$. By the [one-variable maximization](strict-convexity-and-the-unique-prefix-in-the-half-sample-rate.md#a-single-maximum), the derivative of $`M_1`$ is

~~~math
     h+\tfrac12\ln((1-s^2)/(1-t^2))-\ln((1+h-hz)/(1-hz)).
~~~

Its sign is that of $E=2(1-s^2)/(1-t^2)-((1+h-hz)/(1-hz))^2$. The following open intervals use exact terminating decimals.

| $r$ | $z$ | $t$ | $E$ |
| --- | --- | --- | --- |
| $0.81$ | $(0.74397,0.74401)$ | $(0.27477,0.27480)$ | $(0.0022,0.0024)$ |
| $0.82$ | $(0.75606,0.75611)$ | $(0.27795,0.27799)$ | $(-0.00052,-0.00035)$ |

For verification, use $`0.34657<h<0.34658`$ and substitute the endpoints into the two increasing equations. Then $E$ increases with $t$ and decreases with $h,z$ in these intervals. The bounds on $h$ follow from the first five terms of $`\sum_{a\ge0}3^{-2a-1}/(2a+1)`$ with a geometric remainder. The derivative changes from positive to negative and the interior maximum is unique, so the optimizer has $`0.81<r<0.82`$ and $`0.73<z<0.76`$.

Using the tangent at $z$ to the convex function $1/(y(1-y))$ and $r-z=hz(1-z)$ gives

~~~math
 \begin{aligned}
 D(r\Vert z)&=\int_z^r\frac{r-y}{y(1-y)}\,dy
      \ge z(1-z)\left(\frac{h^2}2+(2z-1)\frac{h^3}6\right)
    \\ &\ge 0.76\cdot0.24\left(\frac{0.34657^2}2+0.46\frac{0.34657^3}6\right)
      \gt 0.01153\gt 0.011352\gt C_1/300 .
 \end{aligned}
~~~

The final inequality uses $\ln(3/2)>0.4054$ from the first three terms of $`2\sum_{a\ge0}5^{-2a-1}/(2a+1)`$. Thus failure of uniform growth forces the left side of (1) strictly above $1/300$ by (4), proving the reduction.
