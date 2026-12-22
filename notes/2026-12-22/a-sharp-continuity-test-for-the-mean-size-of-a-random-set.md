# A sharp continuity test for the mean size of a random set

Can increasing a weight by an arbitrarily small fixed fraction cause a jump of order one in the normalized mean size? This question has an unconditional negative answer up to inner weight $1/2$. At any one fixed inner weight just above $1/2$, continuity would imply uniform exponential growth. We give the full modulus at the boundary and compute the necessary jump above it.

## A rational test on ordinary counts

Let $p$ be an $n$-bit prime, $x$ of order at least $n$, $`k=2\lfloor\log_2 n\rfloor`$ and $W=Dk$ with $D\ge2$ an integer. In the test require a binary collision among the first $\lfloor\sqrt{k/2}\rfloor$ powers. For $A\subseteq[0,W)$ let $`Y_A`$ count the distinct subset sums of the powers indexed by $A$. Put

~~~math
    Z_T(z)=\sum_{A\subseteq T}z^{|A|}Y_A,\qquad
    \mathcal Z_z(s)=\sum_{T\subseteq[0,W)}\frac{(s/D)^{|T|}}{Z_T(z)},
    \qquad s,z>0 .
~~~

Use the probability proportional to the outer summand. Write $`K=|T|`$ and

~~~math
     A_z(s)=\frac{\mathbb E_s K}{sk}
           =\frac1k\frac{d}{ds}\ln\mathcal Z_z(s).
~~~

All these numbers are rational at positive rational arguments.

**Open inequality.** At $z=1$, prove

~~~math
              \boxed{\displaystyle 100\cdot5\,\mathbb E_7 K
                               \le149\cdot7\,\mathbb E_5 K.}          \tag{1}
~~~

It suffices to do this for arbitrarily large fixed $D$ and for infinitely many bit lengths at each such $D$, simultaneously at all eligible $p,x$. This is equivalent to at least $e^{cn}$ distinct subset sums of the first $n$ powers, for some absolute $c>0$, at every sufficiently large bit length and every prime and multiplier as above without the collision restriction. In (1) one may also omit the collision restriction. We call this conclusion uniform growth.

Here is why the factor $149/100$ is of interest. Inserting a position into $A$ multiplies $`Y_A`$ by a factor in $[1,2]$. Summing over insertions in the outer sum gives

~~~math
    A_z(s)=\frac1W\mathbb E_s\sum_{i\notin T}
                    \frac{Z_T(z)}{Z_{T\cup\{i\}}(z)},\qquad
    \frac1{1+2z+s/D}\le A_z(s)\le\frac1{1+z+s/D}.                    \tag{2}
~~~

Indeed each ratio in the sum is between $1/(1+2z)$ and $1/(1+z)$, and the expected fraction of missing sites is $`1-(s/D)A_z(s)`$. Thus at $z=1$ the limiting upper bound on $`A_1(7)/A_1(5)`$ is $3/2$. **Any fixed saving** suffices, even for two fixed weights arbitrarily close together.

## A range with a proved modulus

For fixed $R>1$ and $s>0$ put

~~~math
        U_{D,n}(z,R;s)=\max\left(\{1\}\cup
                \left\{\frac{A_z(Rs)}{A_z(s)}:p,x\text{ eligible}\right\}\right).
~~~

Use the short collision restriction here. At $z=1/2$ we prove unconditionally

~~~math
     \boxed{\displaystyle
       \limsup_{D\to\infty}\limsup_{n\to\infty} U_{D,n}(1/2,R;s)
         \le \min\left(\frac43,1+\sqrt{1-1/R}\right).}               \tag{3}
~~~

This tends to one as $R\downarrow1$. The same continuity conclusion holds at every fixed $`0<z<1/2`$.

Here is the complete formula. Write $L=\ln2$ and

~~~math
    a(f)=\frac1{1+2z\,2^{-f}},\quad 0\le f\le1,\qquad
    a_0=a(0),\quad a_1=a(1).
~~~

Let $b$ maximize $`(a(f)-a_0)/f`$ on this interval, using $a'(0)$ at zero. Write $`1/\lambda_c`$ for the maximum. Define

~~~math
    M_z(R)=\frac1{a_0}
       \begin{cases}
          a_1 & b=1,
          \\ \displaystyle\min\left\{a_1,
             \frac{1+\sqrt{1-4/(LR\lambda_c)}}2\right\} & b<1 .
       \end{cases}
~~~

Then

~~~math
   \boxed{\displaystyle
      \limsup_D\limsup_n U_{D,n}(z,R;s)
       =\liminf_D\liminf_n U_{D,n}(z,R;s)
       =\begin{cases}
            1&\text{under uniform growth},
            \\ M_z(R)&\text{if uniform growth fails}.
        \end{cases}}                                                 \tag{4}
~~~

In particular, under failure, the limit as $R\downarrow1$ equals $`a(b)/a_0`$, which is strictly greater than one precisely when $z>1/2$. At $z=1$ it equals $3/2$. Thus (1) follows from uniform growth, and failure violates it for every sufficiently large $D$ and then every sufficiently large $n$.

## From positive sums to mean sizes

Follow a diagonal of increasing $D$ and arbitrarily large bit lengths at each $D$, with $k\ge 2D$. By the [short collision transfer](two-harmonic-means-and-the-bias-of-one-extra-position.md#upper-bound-including-the-endpoint), the width-$`W`$ equality partition is that of a nontorsion algebraic unit of degree $d\le\sqrt{k/2}$ and log measure $H$. We have $d\ln(6W)=o(k)$. Pass to a subsequence with $DH\to\alpha$ in $[0,\infty]$.

For each fixed $s>0$ the following limit holds along this subsequence.

~~~math
   k^{-1}\ln\mathcal Z_z(s)\longrightarrow P(s)=
      \begin{cases}
         \max_{0\le f\le1}\{s a(f)-\alpha f\} &\alpha<\infty,
         \\ s a_0 &\alpha=\infty .
      \end{cases}                                                    \tag{5}
~~~

Indeed, for $`0<\alpha<\infty`$ use the [pressure with random outer size](coefficients-and-variances-at-a-fixed-unit.md#the-pressure-with-random-outer-size) with $q=1$ and $\lambda=s/\alpha$. A varying $\lambda=s/(DH)$ tending to this value is allowed by monotonicity and continuity of the limit. The proof there applies verbatim to every fixed $z>0$ on taking $2v=\ln(2z)$. The only estimate there involving the size of $v$ in the list approximation is the Lipschitz bound on $`\ln(1+2z\,2^{-f})`$, whose derivative has magnitude at most $L$.

At $\alpha=0$ the embedding bound gives $`\ln Y_A=o(k)`$ uniformly. Bracket $`Z_T(z)`$ between $(1+z)^K$ and $(1+z)^K e^{o(k)}$ and apply the binomial theorem.

At $\alpha=\infty$ we have

~~~math
       (1+2z)^K\,Y_T/2^K\le Z_T(z)\le (1+2z)^K
~~~

by monotonicity of $`2^{-|A|}Y_A`$ under inclusion. At every fixed $C>0$ the [above-critical estimate](the-sharp-inverse-moment-threshold-over-all-prime-cycles.md#above-the-critical-rate) at sample size $\lceil Ck\rceil$ gives $`\mathbb E(2^K/Y_T)\le e^{o(k)}`$ uniformly at all fixed sizes $K\le Ck$ under uniform sampling, by coupling with that larger set. Here the ratio of width to larger sample size is asymptotic to $D/C$, so the proof of that estimate applies. For $K>Ck$ the sum of the outer weights is at most $\exp((es-C)k)$ by inserting $e^{K-Ck}$. Choose $C>es+1$ and use the binomial theorem on the remaining layers. This proves (5). Under uniform growth the same estimate holds directly at every prime by the signed relation argument at that link, with no need for a short collision. Thus in this case the limiting function is always $`s a_0`$.

The functions $`k^{-1}\ln\mathcal Z_z(e^t)`$ are convex in $t$ with derivatives $`e^t A_z(e^t)`$. Squeeze these derivatives between left and right secants in (5), then let the secant lengths tend to zero. At any fixed $s$ all subsequential limits of $`A_z(s)`$ lie between the smallest and largest active slopes $a(f)$ in (5). In particular they coincide at a unique maximizer. This is the step recovering a statistic of the sampled sets from the positive generating function.

## Optimizing the change of weight

We have $a'=La(1-a)$ and $a''=L^2a(1-a)(1-2a)$. If $z\le1/2$, the graph is strictly concave and $b=0$. If $z>1/2$, it starts strictly convex, with at most one change to concavity. The numerator $`f a'(f)-a(f)+a_0`$ of the secant derivative starts at zero, and its derivative $f a''(f)$ is first positive and then possibly negative. Thus $b$ is unique and positive in this case. If $`b<1`$ then $`1/\lambda_c=a'(b)`$ and $a(b)\ge1/2$. In particular the radical in the formula for $`M_z`$ is real. At $z\ge1$ we have $b=1$.

Take $`0<\alpha<\infty`$ and put $\lambda=s/\alpha$. For $`\lambda<\lambda_c`$ the unique maximizing $f$ in (5) is zero by the definition of the largest secant. At equality the maximizing slopes have endpoints $`a_0,a(b)`$. For $`\lambda>\lambda_c`$, the maximizer is at least $b$, since the value there dominates every smaller $f$ strictly. To the right of $b$ use strict concavity when $`b<1`$. The limiting value of $`A_z(s)`$ is now

~~~math
      u(\lambda)=
        \begin{cases}
           a_1& b=1,
           \\ \displaystyle\min\left\{a_1,
             \frac{1+\sqrt{1-4/(L\lambda)}}2\right\} & b<1.
        \end{cases}
~~~

The nonconstant branch solves $\lambda L u(1-u)=1$. It satisfies

~~~math
        \frac{d\ln u}{d\ln\lambda}=\frac{1-u}{2u-1}.
~~~

This decreases as $u$ increases, and the derivative is zero after saturation. Thus $u(R\lambda)/u(\lambda)$ is nonincreasing above $`\lambda_c`$. Below $`\lambda_c`$ the denominator is constant and the numerator nondecreasing. At either argument equal to $`\lambda_c`$ the slope bounds allow at most $`u(R\lambda_c)/a_0`$. This proves the upper bound $`M_z(R)`$ in (4), since the cases $\alpha=0,\infty$ give ratio one. At $z=1/2$ we have $`\lambda_c=4/L`$, giving (3).

If growth fails, [the prime reductions attaining a prescribed ratio](three-positive-arguments-for-the-subset-count-polynomial.md#lower-bound-and-the-extreme-ratios) realize any fixed $DH\to\alpha>0$ at arbitrarily prescribed increasing $D$, for all sufficiently large bit lengths at each $D$, with the short collision. Take $\lambda$ strictly between $`\lambda_c/R`$ and $`\lambda_c`$, and $\alpha=s/\lambda$. Both derivatives are now uniquely determined. The ratio tends to $`u(R\lambda)/a_0`$. Let $\lambda$ increase to $`\lambda_c`$ to obtain the lower bound even for the iterated lower limits. This proves (4).

## The first jump beyond one half

For a further rational test, put $`z_j=(1+1/j)/2`$ and $`R_j=1+1/j^4`$. At $z=1/2$ the right side of (3) is at most $1+1/j^2$. In contrast,

~~~math
                   M_{z_j}(R_j)=1+\frac{3}{4j}+O(1/j^2).             \tag{6}
~~~

Indeed put $\delta=\ln(2z)/2$. Then $2a(f)=1+\tanh(L f/2-\delta)$. By the [tangent calculation](three-positive-arguments-for-the-subset-count-polynomial.md#the-contact-point) at $q=1$, the contact coordinate $Lb/2-\delta$ equals $\delta/2+O(\delta^2)$ for small positive $\delta$. Consequently

~~~math
         \frac{a(b)}{a_0}
         =\frac{1+\tanh(\delta/2+O(\delta^2))}{1-\tanh\delta}
         =1+\tfrac32\delta+O(\delta^2).
~~~

Changing the multiplier from $1$ on the right of the jump to $`R_j`$ increases the square root in $`M_z`$ by at most $`\sqrt{1-1/R_j}`$, using $`4/(L\lambda_c)\le1`$. This proves (6).

It follows that an upper bound $1+1/(2j)$ on $`A_{z_j}(R_j)/A_{z_j}(1)`$ for arbitrarily large fixed $j$, with the quantifiers of (1) for each such $j$, suffices for uniform growth. The estimate at $`z_j`$ remains open.

## The overlap measured by the test

At $z=1$ and fixed $T$, draw $A\subseteq T$ with probability $`Y_A/Z_T(1)`$ and denote its set of sums by $`S_A`$. For $i\notin T$ put

~~~math
       O_i(T)=\mathbb E\left[\frac{|S_A\cap(S_A+x^i)|}{Y_A}
                                \,\middle|\, T\right].
~~~

Then $`Z_{T\cup\{i\}}(1)/Z_T(1)=3-O_i(T)`$ by taking the union of two translates. For $T$ drawn at $s$, draw $i$ uniformly from the full interval and set $`O_i(T)=0`$ when $i\in T$. The chance of this event is $`O_s(1/D)`$ by (2). Consequently

~~~math
   \frac{1}{9}\mathbb E_s O_i(T)
       \le A_1(s)-\frac{1-\mathbb E_s K/W}{3}
       \le\frac16\mathbb E_s O_i(T),
~~~

since $1/(3-u)-1/3=u/(3(3-u))$. Likewise the shortfall from $`(1-\mathbb E_s K/W)/2`$ is between $1/6$ and $1/4$ times $`\mathbb E_s[(1-O_i(T))\mathbf1_{\{i\notin T\}}]`$.

Under failure choose $\alpha=1$ in (5). Since $`\lambda_c=6`$, the same inputs force

~~~math
                  \mathbb E_5 O_i(T)\to0,\qquad
                  \mathbb E_7 O_i(T)\to1 .
~~~

In particular, a uniform positive lower bound for $`\mathbb E_5 O_i(T)+\mathbb E_7(1-O_i(T))`$ with the quantifiers in (1) would suffice. It would also follow from a positive lower bound, under any coupling of these two laws, on the probability that the overlap at five is at least the overlap at seven. Indeed their indicated sum is at least one on that event. This gives a formulation of the missing estimate in terms of one random translate.
