# How long a frequency stays in the band

## A test with one orbit and one starting point

At an $n$-bit prime $p$ take $x$ of order greater than $p^{1/3}$ and put

~~~math
 T(u)=\sum_{i=0}^{n-1} e^{2\pi\mathrm i ux^i/p},\qquad
 A=\{u\bmod p:n/4\le |T(u)|\le n/3\},\qquad l=\lfloor3n/4\rfloor .
~~~

Use $`D=\{u\in A:x^lu\in A\}`$ or the smaller set

~~~math
                   D=\{u:x^iu\in A\text{ for every }0\le i\le l\}.
~~~

The following estimate for either choice is equivalent to uniform exponential growth of ordinary binary sums. Find absolute $\eta,\delta>0$ such that for all sufficiently large primes and every such multiplier,

~~~math
 \boxed{\displaystyle
      |A|\ge p e^{-\delta n}
               \quad\Longrightarrow\quad
           |D|\le |A| \left(\frac{|A|}p\right)^\eta .}              \tag{1}
~~~

The two tests have exactly the same limiting rates at a fixed unit. This lets one impose a linear number of requirements using just **one frequency**. We also prove a comparison with the short equal-sum count from the [return test](one-return-probability-determines-the-scale-of-every-band-energy.md#the-two-counts).

More generally replace the band endpoints by $0<s<\beta<1$ and the shift by $l=\lfloor(1-s)n\rfloor$. Let $\theta$ be a nontorsion algebraic unit with sufficiently small positive $H=\ln M(\theta)$ and let $p$ tend to infinity through primes where $\theta$ reduces to $x$. Put

~~~math
     I(s)=\lim_p\frac1n\ln\frac p{|A|},\qquad
     D(s)=\lim_p\frac1n\ln\frac{|A|}{|D|}.
~~~

Let $R_j$ denote the probability that two independent ordered lists of $j$ uniform draws with replacement from the first $n$ powers give the same sum. Take the first $k\ge1$ with $R_{4k}\ge e^{-4k}$. Then

~~~math
 \boxed{\displaystyle
        D(s)\asymp_s\lim_p \frac1n\ln((2e)^{2k}R_k)
                              \asymp_s J_4(s) .}                     \tag{2}
~~~

Here $J_4(s)$ is the log energy saving per position, the limit of $n^{-1}\ln(|A|^3/\mathcal E(A))$. The constants are independent of the number of expanding conjugates. In particular $H^2\ll_s D(s)=o(H)$ as $H\to0$ after the prime limit. If a real conjugate has modulus $e^H$, (7) of the [shifted moment calculation](the-overlap-law-for-shifted-band-moments.md#the-transition-at-a-real-conjugate) gives more precisely

~~~math
                D(s)=\frac{1-s}{8}H^2+O_{s,\epsilon}(H^{3-\epsilon})
                           \qquad (0<\epsilon<1/4).
~~~

For (1) this leading coefficient is $3/32$.

## Requiring every intervening shift

Write $P(z)$ for the scalar pressure, $f(z)=z-P(z)$. First consider just the two endpoints. In the [overlap formula](the-overlap-law-for-shifted-band-moments.md#a-formula-depending-only-on-the-two-extreme-shifts) take $m=2$, common fraction $c=s$ and shifts $0,l$. Since $A=-A$, orthogonality gives $S_p(0,l)=p|D|/|A|^2$. Thus

~~~math
 \begin{aligned}
   D(s)&=I(s)-K_2(s)
       \\ &=\sup_{z\ge0}\{s f(2z)-2(1-s)P(z)\}-I(s).
 \end{aligned}                                                        \tag{3}
~~~

In fact for any $0\le l\le n$ with $l/n\to1-c$ with $0\le c\le1$, the log cost per position of staying throughout equals that of the two endpoints. To see this use the minimum in the [interval proof of the formula](the-overlap-law-for-shifted-band-moments.md#cutting-a-zero-sum-constraint-into-intervals). The full span consists of a left part of length $l$, a common part of length $n-l$, and a right part of length $l$, taking $0\le l\le n$. Prescribe a complex average close to a real $v$ on the common part and close to a real $u$ on each outer part. Choose $u,v\in(0,1)$ with $s<cv+(1-c)u<\beta$ as in that proof. The cost per $n$ can be taken arbitrarily close to $cI(v)+2(1-c)I(u)$.

Divide each outer part into $L$ subintervals of equal lengths up to rounding. Require the average near $u$ on every one, using the independent-segment coupling and the prime-grid rounding on the whole span. At fixed $L$ this costs exactly the same in the limit of vanishing tolerances, since each outer piece has the same prescribed average. Omit all pieces of negligible total length. Each moving window includes the common part and a total of $l$ outer sites. At most two partial subintervals are used, changing its normalized average by at most $4/L+o(1)$ beyond the errors in the prescribed averages. Choose $L$ large enough for the fixed strict margins. This gives the same lower probability exponent even for all shifts, by approaching the minimizing pair. Inclusion gives the other direction. The proof applies also to real-part bands or tails.

## A quadratic comparison below a small pressure value

We need a bound for the pressure at fractions of one parameter, with no error term in the degree. There are absolute $c_0,c_1,C>0$ such that whenever $b>0$ and $P(b)\le c_0 b$,

~~~math
 \boxed{\displaystyle
    P(z)\le C(z/b)^2 P(b) \quad(0\le z\le b),\qquad
    P(b)-2P(b/2)\ge c_1 P(b).}                                      \tag{4}
~~~

Use the character torus of $\mathbb Z[\theta]$ in multiplicative notation with Haar probability. For $V_N(Y)=\sum_{i=0}^{N-1}\Re Y(\theta^i)$, let $P_N(z)=N^{-1}\ln\int e^{zV_N}$. Tilt Haar by $e^{zV_N-NP_N(z)}$ and let $Y$ have this law. We can first suppose $P$ is differentiable at $0<z<b/2$ and write $d=P'(z)$. Each $a_i=\mathbb E Y(\theta^i)$ is real nonnegative by Fourier expansion. In fact

~~~math
                \max_i a_i\le d,\qquad
           \frac1N\sum_i a_i=P_N'(z)\longrightarrow d.               \tag{5}
~~~

For the first assertion put the original interval at all positions inside an interval of length $M$ much larger than $N$. Adding sites only increases each mean by [cosine correlations](intervals-and-selected-powers-at-the-half-bit-bound.md#positive-correlations-and-the-interval-estimates) on the torus. Each translated copy of site $i$ therefore has mean at least $a_i$ under the longer tilt. Average and send $M$ to infinity. The derivatives converge by the secant bounds for convex functions.

Observe $Z=(Y Y_j)_{1\le j\le r}$ with $Y_j$ independent copies of $Y$ independent also of $Y$. Put $d_i=\mathbb E|\mathbb E(Y(\theta^i)\mid Z)|$. For some absolute $c_2,c_3>0$,

~~~math
                d_i\ge c_2\sqrt r\, a_i
                           \quad\text{if }\sqrt r\,a_i\le c_3 .      \tag{6}
~~~

Here is the uniform version of the [rotation estimator](an-energy-saving-linear-in-the-bit-length-at-a-selected-band.md#two-ways-to-read-the-same-observations). Independently multiply each observed phase at site $i$ by a fresh circle variable with density $1+\Re v$ against uniform probability. Given $Y$, the results have the law of $Y(\theta^i)$ times independent phases of density $1+a_i\Re v$. Use the direction of their sum as estimator, with zero at zero. Its real correlation with the target is bounded above by $d_i$. Under independent uniform phases $v_j$, writing $S=\sum_j v_j$, this correlation is

~~~math
      \mathbb E\left[\frac{\Re S}{|S|}\prod_j(1+a_i\Re v_j)\right].
~~~

The constant and linear terms give $a_i\mathbb E|S|/2$ by rotations, at least $a_i\sqrt{r/8}$ by the second and fourth moments $r,2r^2-r$. The squared $L^2$ norm of the remaining terms of the product is $(1+a_i^2/2)^r-1-ra_i^2/2=O((ra_i^2)^2)$ when $ra_i^2\le1$, by independence and orthogonality. This proves (6) by Cauchy–Schwarz.

Relative entropy against product Haar of $(Y,Z)$ equals $(r+1)N(zP_N'(z)-P_N(z))$, since the change of variables preserves product Haar. By the chain rule this bounds the mean relative entropy of the posterior of $Y$ against Haar. For each observation align the phases to make all posterior character means nonnegative. The log integral of the rotated exponential with tilt $b$ is at most $NP_N(b)$ by Fourier positivity. The entropy inequality, (5) and (6) therefore give, whenever $`\sqrt r\,d\le c_3`$,

~~~math
       P(b)\ge \big(c_2 b\sqrt r-(r+1)z\big)d+(r+1)P(z).             \tag{7}
~~~

Choose a small absolute $\kappa>0$ with $\kappa\le c_3$ and $2\kappa\le c_2/2$. Assume $z/b\le\kappa/4$. Since $d\le2P(b)/b$, taking $c_0$ sufficiently small gives $`D_*=\max(d,z/b)\le\kappa/4`$. Use $`r=\lfloor(\kappa/D_*)^2\rfloor`$. The coefficient of $d$ in (7) is at least $c_2 b\sqrt r/2$. If $d\ge z/b$, this gives $P(b)/b\ge c_2\kappa/4$, impossible by choice of $c_0$. Thus $`D_*=z/b`$, and (7) gives the quadratic bound. For larger $z/b$ use monotonicity, increasing $C$. Continuity extends the bound from differentiability points. Finally take a fixed $0<a<1/2$ with $Ca^2\le a/2$. Comparing $P(b/2)$ with the chord from $ab$ to $b$ gives the second inequality in (4).

## Comparing the losses

Use the [scalar calibration](one-return-probability-determines-the-scale-of-every-band-energy.md#where-to-evaluate-the-exponential-moment) at the positive $t$ with $f(2t)=t$. Put $E=P(t)$. Then $t\sim H$, $H^2\ll E=o(H)$, and $E$ is comparable with both quantities on the right of (2). We also have

~~~math
             \min(s,1-s)E\le st-I(s)\le E .
~~~

For an upper bound in (3), concavity of $f$ gives $f(2z)\le t+2E$ for $z\le2t$, using $f(2t)-f(t)=E$. For $z\ge2t$ the objective in (3) decreases, since the slopes of $f$ beyond $2t$ are at most $E/t$ and those of $P$ there are at least $1-E/t$. This proves $D(s)\le(1+2s)E$ at small $H$.

For the lower bound take a supporting parameter $b$ with $I(s)=sb-P(b)$. We have $b\sim H$ and $P(b)=o(H)$ by $I(s)\sim sH$ and the bounds on the supporting slope in the scalar calibration. Testing (3) at $z=b/2$ gives

~~~math
        D(s)\ge (1-s)(P(b)-2P(b/2))\ge c_1(1-s)P(b).                 \tag{8}
~~~

If $b\ge t$ this suffices. Otherwise $t-b\le E/s$ since $st-I(s)=s(t-b)+P(b)$. Thus $2b\in[t,2t]$ for small $H$, and the chord bound for $f$ gives $f(2b)\ge t-2E^2/(st)$. Testing (3) this time at $z=b$ yields

~~~math
           D(s)\ge \min(s,1-s)E-2E^2/t-2(1-s)P(b).
~~~

Combining with (8) gives $D(s)\gg_s E$. This proves (2).

Finally if uniform growth fails, use the [sequence of units and reducing primes](one-return-probability-determines-the-scale-of-every-band-energy.md#a-finite-statement) with $H\to0$ and order greater than $p^{1/3}$. Since $I(s)\sim sH$ and $D(s)=o(H)$, first taking the prime limit at each unit contradicts (1) for any absolute $\delta,\eta>0$. Conversely, uniform growth at order at least $n$ forces $|A|/p\le e^{-cn}$ for some $c>0$ by the [dissociated positions bound](counting-narrow-bands-of-exponential-sums-on-several-intervals.md#a-test-using-two-fixed-bands), so a smaller $\delta$ suffices. This proves the equivalence. The comparison still leaves open a lower bound proportional to $I(s)$ for the log loss per position.
