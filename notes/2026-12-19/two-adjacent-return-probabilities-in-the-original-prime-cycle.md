# Two adjacent return probabilities in the original prime cycle

Let $p$ be a prime, $x\in\mathbb F_p^\times$ and $n$ its window length. Write

~~~math
         Y=\#\left\{\sum_{j\lt n} b_j x^j : b_j\in\{0,1\}\right\},
            \qquad M=\ln Y,\qquad h=M/n .
~~~

For each step independently choose a uniform position $j\in[0,n)$ and a fair sign, then add $\pm x^j$ in $\mathbb F_p$. Write $a_k$ for the probability of being at zero after $k$ steps from zero. Positions can be chosen repeatedly.

## The test

Take the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform exponential growth, so $h\to0$, $M\to\infty$. For **any even** $k$ with $k/M\to1$, the following are equivalent.

1. The [single Abel average](one-abel-average-for-the-critical-return-and-a-central-frequency.md#the-prime-calculation) tends to zero.
2. $\ln a_k=-(1+o(1))M$.
3. $a_{k+2}/a_k\to1$.

In particular one can take $k=2\lfloor M/2\rfloor$. For the transition matrix $K$ of this walk, statement 3 means that the relative squared norm lost by one more averaging step tends to zero,

~~~math
 \frac{\langle v,(I-K^2)v\rangle}{\|v\|_2^2}
                  =1-\frac{a_{k+2}}{a_k},\qquad
                  v=K^{k/2}\mathbf1_{\{0\}} .                         \tag{1}
~~~

This follows from symmetry. The ratio test asks only for a vanishing relative loss, with no prescribed rate. We prove it is sufficient for the full critical pressure law. We do not yet know how to force it on every such input.

If any of the three conditions holds then for each fixed $0<u<1$,

~~~math
 \boxed{\displaystyle
 \frac1p\#\left\{\xi\in\mathbb F_p:
   \frac1n\sum_{j\lt n}\cos(2\pi \xi x^j/p)\ge u\right\}
                  =\exp(-(u+o(1))M).}                                 \tag{2}
~~~

Conversely the upper bound in (2) at **one fixed level**, for example $u=1/2$, implies all three conditions. At this level the required estimate simply asks whether at most $`p\,Y^{-1/2+o(1)}`$ eigenvalues of the normalized walk are at least $1/2$, counting multiplicities.

## What is needed from the generating function

Let $X_w$ be the average of the first $w$ cosines in (2) at a uniform frequency. Denote expectation by $\mathbb E$. For each $\lambda\ge0$ use

~~~math
        P_w(\lambda)=\frac1{wh}\ln\mathbb E e^{\lambda wh X_w}.
~~~

Take any subsequence on which $P_n$ converges locally uniformly to $P$. Such a further subsequence always exists since these functions vanish at zero and are 1-Lipschitz. They are convex and nondecreasing by centering. We use two facts,

~~~math
   \begin{aligned}
    P_w(\lambda)&\to P(\lambda)
                   &&\text{if } w/n\to b\in(0,1],\quad w\le n,
    \\ (\lambda-1)_+&\le P(\lambda)\le \lambda,\qquad
    P(\lambda)=\lambda-1+O(e^{-c_0\lambda})
                   &&\text{as } \lambda\to\infty .
   \end{aligned}                                                       \tag{3}
~~~

In the second line the inequalities hold on all of $[0,\infty)$. The estimate at infinity is important for the implication from the ratio alone.

For the first assertion, the [cut and lifting estimates](one-abel-average-for-the-critical-return-and-a-central-frequency.md#the-abel-comparison) give a unit $\alpha$ with $H=\ln M(\alpha)\sim h$. The $M(\alpha)$ here is Mahler measure. Uniformly up to width $n$ the signed returns with one digit $0,\pm1$ per site coincide in the field and at $\alpha$. At $z=\lambda h/2$ their log partition at width $w$ differs from $w$ times the native log rate by $O_\lambda(Q)$, with $Q=2\ln Y-\ln Y_{2n}=o(M)$. Indeed the same [general cut bound](the-pressure-loss-at-every-cut-of-a-sparse-return.md#a-bound-by-the-dependence-in-a-short-block) with its parameter $L=0$ works for every fixed $\lambda$, since eventually $z\le1/2$ and $\ln(1+2z)\le\lambda h$. Here $Y_{2n}$ uses the same multiplier. Replacing $1+\lambda h\cos y$ by $\exp(\lambda h\cos y)$ on each site changes the log integral by $O_\lambda(wh^2)$, by pointwise comparison. This works on both character groups. Hence $P(\lambda)$ is also the subsequential limit of the native exponential pressure at $\lambda h$ divided by $h$. The Abel average tends to $P(1)$ on this subsequence.

The [binary collision inequality](the-critical-pressure-at-one-real-expanding-conjugate.md#the-limit-at-a-salem-unit) gives the lower bound in (3). We give the estimate at infinity next.

## Large activity

For the native exponential pressure $\mathcal P(t)$ per site on $\mathbb Z[\alpha]$, set $r$ to the nearest integer to $1/(2H)$. Use the [progression argument for the Gaussian bound](../2026-12-18/a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor), with multiplicity one. For clarity, its application here gives

~~~math
       t-\mathcal P(t)\ge
             \frac1r\ln\frac{D_\sigma}{D_{\sigma e^{-rH}}},
       \qquad
       D_s=\sum_{j\in\mathbb Z}e^{-j^2/(2s^2)},\qquad
       \sigma^2=4rt/\pi^2 .                                           \tag{4}
~~~

Indeed take a stride $l=re$ with $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^l)]$, as obtained by iterating the degree formula starting at $l=r$. Each stride divides the next by field inclusion and the tower law, and they are bounded by $r\deg\alpha$. Group the residues modulo $l$ into $r$ groups of $e$ consecutive residues and use Hölder with exponent $r$. In each group the character restrictions to the $e$ progression lattices are independent by linear independence of $1,\ldots,\alpha^{e-1}$ over $\mathbb Q(\alpha^l)$. The progression unit has log measure $rH$.

For a phase $y$ in turns use

~~~math
       e^{rt(\cos(2\pi y)-1)}
       \le e^{-8rt\|y\|_{\mathbb R/\mathbb Z}^2}
       \le D_\sigma^{-1}\sum_{j\in\mathbb Z}
                       e^{-j^2/(2\sigma^2)}e^{2\pi\mathrm i j y}.
~~~

The last inequality is Poisson summation pairing the two translates equidistant from a nearest integer. On a progression of length $m$ integration now gives a Gaussian sum over the lattice of digit relations. Its basis consists of the available shifts of the progression minimal polynomial. Every orthogonalized length is at least $e^{rH}$ by Jensen and Parseval. Summing the integer coefficients from the first Gram–Schmidt direction onward, every translated Gaussian sum is bounded by the centered one. The integral is therefore at most $(D_{\sigma e^{-rH}}/D_\sigma)^m$. Multiply the Hölder bounds and pass to the width limit to get (4).

Put $t=\lambda h$. Then $rH\to1/2$ and $\sigma^2\to2\lambda/\pi^2$. Poisson summation gives $D_s=\sqrt{2\pi}s(1+O(e^{-2\pi^2s^2}))$ for $s\ge1$. Divide (4) by $h$ and take the subsequential limit first. This proves (3), with $c_0=4/\mathrm e$.

## Taking an individual even moment

We now use only (3) and the walk interpretation. At every even integer $k$,

~~~math
                      a_k=\mathbb E|X_n|^k .
~~~

For every $c>0$ and any even $k$ with $k/M\to c$ we claim

~~~math
 \boxed{\displaystyle
    \frac{\ln a_k}{M}\longrightarrow q(c)
      =\min_{\lambda>0}
           \big\{P(\lambda)-c+c\ln(c/\lambda)\big\}.}                 \tag{5}
~~~

The minimizer $\lambda_c$ exists by (3), is unique by strict convexity and satisfies

~~~math
           P'_-(\lambda_c)\le c/\lambda_c\le P'_+(\lambda_c).
~~~

For the upper bound, all the Taylor coefficients of $\mathbb E e^{\lambda M X_n}$ are nonnegative by Fourier inversion, including the odd ones. Its term of order $k$ and Stirling's formula give the asserted bound for every fixed $\lambda>0$.

For a lower bound first suppose $\lambda>0$ is a differentiability point of $P$ with $u=P'(\lambda)>0$. At any width $w$ as in (3) tilt by $e^{\lambda wh X_w}$. Under this probability $X_w$ concentrates in any fixed neighborhood of $u$. This follows by exponential Markov inequalities using $\lambda\pm\delta$ for sufficiently small fixed $\delta>0$ and the two secants in (3). Removing the tilt on $|X_w-u|<\epsilon<u$ gives, for any even $j$ with $j/(wh)\to d>0$,

~~~math
         \liminf\frac{\ln\mathbb E|X_w|^j}{wh}
                     \ge P(\lambda)-\lambda u+d\ln u .               \tag{6}
~~~

Here one sends $\epsilon\downarrow0$ last. Taking $\lambda=\lambda_c$ suffices in the differentiable case.

At a corner put $\lambda=\lambda_c$, $`u_-=P'_-(\lambda)`$, $`u_+=P'_+(\lambda)`$ and $d_\pm=\lambda u_\pm$. Write $c=\theta d_-+(1-\theta)d_+$ for $0\le\theta\le1$. For either positive $d_\pm$, take differentiability points approaching $\lambda$ from the indicated side in (6), keeping $d=d_\pm$ fixed. This gives the lower bound $P(\lambda)-d_\pm+d_\pm\ln u_\pm$ for that block. If $u_-=0$, then $P(\lambda)=0$ by convexity, and the zero-step walk gives the required bound zero.

Use two consecutive blocks of lengths $w_-\sim\theta n$ and $w_+\sim(1-\theta)n$ summing to $n$, omitting a block of proportion zero. Assign even step counts $j_-+j_+=k$ with $j_\pm/(w_\pm h)\to d_\pm$, assigning exactly zero steps if $d_-=0$. These roundings are possible since $c>0$. Require each block to return separately. With $\theta_n=w_-/n$ this gives

~~~math
      a_k\ge {k\choose j_-}\theta_n^{j_-}(1-\theta_n)^{j_+}
                       \mathbb E|X_{w_-}|^{j_-}
                       \mathbb E|X_{w_+}|^{j_+}.
~~~

Indeed the position choices give the binomial split, and multiplication by $x^{w_-}$ preserves the return event in the second block. With $\theta_-=\theta$, $\theta_+=1-\theta$, the log of the binomial factor divided by $M$ tends to

~~~math
                      c\ln c-\sum_{\pm}\theta_\pm d_\pm\ln d_\pm ,
~~~

using $0\ln0=0$. Adding the two block estimates gives exactly $P(\lambda)-c+c\ln(c/\lambda)$. This proves (5) even on the entire interval of slopes at a corner.

## From a moment to a ratio

The minimizers vary continuously for $c>0$ by uniqueness and local compactness of the minimizing range in (5). Comparing the formula at two nearby arguments using each minimizer in turn gives

~~~math
                           q'(c)=\ln(c/\lambda_c).
~~~

The logarithms of the even moments are convex in the order by Hölder. Sandwich the slope over $[k,k+2]$ between the two secant slopes to even orders nearest $(c\pm\epsilon)M$. Apply (5), then send $\epsilon\downarrow0$. This yields

~~~math
                  \boxed{\displaystyle
                 \frac{a_{k+2}}{a_k}\to(c/\lambda_c)^2.}             \tag{7}
~~~

At $c=1$, the lower function $`P_0(\lambda)=(\lambda-1)_+`$ in (3) gives minimum $-1$ in (5), attained only at $\lambda=1$. Thus $q(1)=-1$ exactly when $P(1)=0$. In this case $\lambda_1=1$. Conversely a limiting ratio one forces $\lambda_1=1$, so $`P'_+(1)=1`$ by optimality and the Lipschitz bound. Convexity forces $P(\lambda)=P(1)+\lambda-1$ thereafter. By the last estimate of (3) this implies $P(1)=0$. This proves the three equivalences by subsequence extraction.

There is also a quantitative comparison of subsequential limits. Set $s=\sqrt{\lim a_{k+2}/a_k}$ at $c=1$, so that $s=1/\lambda_1$. With the upper bound interpreted as zero at $s=1$,

~~~math
       \tfrac12(1-s)^2\le P(1)
                    \le C(1-s)\ln(\mathrm e/(1-s)) .                 \tag{8}
~~~

For the lower bound compare the minimum in (5) to its value at $\lambda=1$ and use $P(\lambda_1)\ge\lambda_1-1$. This gives $P(1)\ge1/s-1+\ln s\ge(1-s)^2/2$. For the upper bound $s$ is a subgradient at $\lambda_1$. Since $\lambda_1\ge1$ and $P$ is nondecreasing, for $L\ge\lambda_1$ we have $P(L)\ge P(\lambda_1)+s(L-\lambda_1)\ge P(1)+s(L-\lambda_1)$, giving

~~~math
            P(1)\le (1-s)L+O(e^{-c_0 L}) .
~~~

For $1/2\le s<1$ take $L$ a sufficiently large multiple of $\ln(\mathrm e/(1-s))$. For smaller $s$ use $P(1)\le1$, and at one use the equivalence just proved.

## Counting the positive eigenvalues at each level

In fact on any convergent subsequence as in (3), for $0<u<1$ we have

~~~math
       \boxed{\displaystyle
       \frac1M\ln\Pr(X_n\ge u)\longrightarrow -I(u),\qquad
       I(u)=\sup_{\lambda\ge0}\{\lambda u-P(\lambda)\}.}              \tag{9}
~~~

The exponential Markov bound gives one direction. For the other, $`P'_+(0)=0`$ by the [uniform small-activity estimate](a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#the-uniform-bound), applied to the lift with $H\sim h$. For any $u<v<1$, (3) now shows that the maximum defining $I(v)$ occurs at some $\lambda>0$. Put $c=\lambda v$, so $\lambda=\lambda_c$ in (5).

Take **odd** integers $j$ with $j/M\to c$. Then $M^{-1}\ln\mathbb E|X_n|^j\to q(c)$ by the neighboring even orders. Under the density proportional to $|X_n|^j$, $|X_n|$ concentrates at $v$. Indeed apply Markov bounds to its log using orders nearest $(c\pm\delta)M$ and $q'(c)=\ln v$. This argument is valid on the nonzero support of the tilted law. Moreover $\mathbb E X_n^j\ge0$ by its return interpretation. Hence at least half this tilted probability is on the positive side.

It follows that for each $0<\epsilon<\min(v-u,1-v)$, the tilted mass on $[v-\epsilon,v+\epsilon]$ is at least $1/2-o(1)$. Removing the tilt and letting $\epsilon\downarrow0$ gives

~~~math
        \liminf\frac1M\ln\Pr(X_n\ge u)
             \ge q(c)-c\ln v=P(\lambda)-\lambda v=-I(v).
~~~

The function $I$ is finite and convex on $(0,1)$ by (3), so we may send $v\downarrow u$. This proves (9) even for levels missed by ordinary exponential tilting.

When $P(1)=0$, convexity and (3) force $`P(\lambda)=(\lambda-1)_+`$, so $I(u)=u$. This proves (2). We can reverse this implication at any one level.

## One spectral cutoff is enough

On the closed interval $[0,1]$ set $D(u)=u-I(u)$. This is a nonnegative concave function by (3), with $D(0)=D(1)=0$. The endpoint at one uses the estimate at infinity. Its maximum is $P(1)$. Indeed $I(u)\ge u-P(1)$, with equality at any subgradient of $P$ at one. Joining a maximizer to the endpoints gives

~~~math
           \min(u,1-u)P(1)\le u-I(u)\le P(1).
~~~

In particular let $\mathcal A$ be the Abel average and let $L$ count the eigenvalues of $K$ at least $1/2$ with multiplicity. Along the **whole** selected sequence we get

~~~math
      \boxed{\displaystyle
       \tfrac12\mathcal A-o(1)\le
          \frac{\ln(L\sqrt Y/p)}{\ln Y}
                     \le\mathcal A+o(1).}                            \tag{10}
~~~

Indeed $K$ has one eigenvalue $X_n(\xi)$ for each frequency, and every subsequence has a further one to which (9) applies. In particular a positive critical pressure forces exponentially many extra frequencies at **every** interior level on the scale $M$.

Under the equivalent conditions (5) and (7) simplify for every fixed $c>0$ to

~~~math
       q(c)=
       \begin{cases}c\ln c-c & 0\lt c\le1,\\ -1 & c\ge1,\end{cases}
       \qquad
       \lim\frac{a_{k+2}}{a_k}=\min(c,1)^2,\qquad k/M\to c
~~~

at even orders. The ratio at $c=1$ alone forces all these limits. Establishing the ratio there is a remaining problem for the critical pressure. The uniform exponential lower bound on ordinary binary growth requires further work even on the branch where this ratio tends to one.
