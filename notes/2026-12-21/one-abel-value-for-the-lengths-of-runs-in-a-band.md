# One Abel value for the lengths of runs in a band

## A test on the first exit time

At an $n$-bit prime $p$ take $x$ of multiplicative order greater than $p^{1/3}$. Put

~~~math
 T(u)=\sum_{i=0}^{n-1} e^{2\pi\mathrm i u x^i/p},\qquad
 A=\{u\bmod p:n/4\le |T(u)|\le n/3\},\qquad \alpha=|A|/p .
~~~

When $A$ is nonempty, start uniformly at $u\in A$. Write $J$ for the largest $j\le n$ such that $u,xu,\ldots,x^j u$ all lie in $A$. Thus $J$ counts successful steps up to and excluding the first exit, capped at $n$. Use the following normalized value.

~~~math
      q=\alpha^{1/(16n)},\qquad
      B=q^{-n/4}\mathbb E_{u\in A} q^{n-J}
         =\frac1{|A|}\sum_{u\in A}\alpha^{(3/4-J(u)/n)/16}.
~~~

The remaining inequality is to find absolute $\eta,\delta>0$ such that at all sufficiently large primes and every such multiplier

~~~math
                \boxed{\qquad \alpha\ge e^{-\delta n}
                        \quad\Longrightarrow\quad B\le\alpha^\eta .\qquad}    \tag{1}
~~~

This is equivalent to uniform exponential growth of ordinary binary subset sums. Indeed with $a_j=\Pr(J\ge j)$ one has the exact Abel average

~~~math
       q^{n/4} B=(1-q)\sum_{r\ge0}q^r a_{\max(0,n-r)} .              \tag{2}
~~~

For each outcome the summand indicator switches on at $r=n-J$. The series converges since $0<q<1$. If (1) holds, the terms with $J\ge\lfloor3n/4\rfloor$ give $a_{\lfloor3n/4\rfloor}\le q^{-1}B$. This implies the [persistence test](how-long-a-frequency-stays-in-the-band.md#a-test-with-one-orbit-and-one-starting-point) with exponent $\eta/2$ for sufficiently large $n$. Conversely, uniform growth implies $\alpha<e^{-\delta n}$ for sufficiently small $\delta$ by the dissociated positions argument in that test.

The point of the parameter in (2) is quantitative. We show that the logarithmic saving at this **single** parameter is comparable to the cost of persistence through $3n/4$ and to the gain in the shorter equal-sum count, uniformly in the unit. Averaging over shorter and longer runs preserves the quadratic scale.

## A formula uniform in the shift

Suppose $x$ is a reduction of a nontorsion unit of degree $d$ and small positive log Mahler measure $H$. For this calculation there is no order restriction. Put $s=1/4$, $L=d\ln(2n)$ and suppose $L\le c nH$ with $c>0$ sufficiently small. Use the [scalar pressure and rate](one-return-probability-determines-the-scale-of-every-band-energy.md#where-to-evaluate-the-exponential-moment) $P,f(b)=b-P(b)$ and $I=I(s)=\sup_{b\ge0}(sb-P(b))$. Write

~~~math
 U(b)=P(b)-2P(b/2),\qquad
 D_\lambda=\sup_{b\ge0}\{sb-P(b)-I+\lambda U(b)\},
                          \qquad 0\le\lambda\le1 .
~~~

Then uniformly in all the shifts,

~~~math
       -\ln\alpha=nI+O(L),\qquad
       -\ln a_j=nD_{j/n}+O(L)\qquad(0\le j\le n).                     \tag{3}
~~~

Here are details of uniformity in the [single-prime argument](a-single-prime-error-for-band-persistence-and-the-return-index.md#probability-of-staying-in-the-band). At shift $j$ the two endpoint windows have pieces of lengths $j,n-j,j$. Use tilts $b/2,b,b/2$ on those pieces. The endpoint upper bound on probability gives the displayed supremum since the log integral per site is $(1-j/n)P(b)+2(j/n)P(b/2)+O(L/n)$ for $b=O(H)$. All maximizers lie in $[0,2H/(1-s)]$ by $P(b)\ge b-H$ and the same bound at $b/2$.

For the lower bound, when $j$ is large the cost of an upper-cutoff violation at one window alone can be smaller than the cost we are estimating. We control the upper cutoff while constructing the windows. Fix a large integer $m$ and divide each outer piece into $m$ blocks of length $h=\lfloor j/m\rfloor$, leaving fewer than $m$ unused sites on each side. Let $L_i(z)$ denote the log of the Haar integral at length $i$ and tilt $z$, and $G=\lceil20L/H\rceil$. Choose $b$ with

~~~math
                 L_{n-j}'(b)+mL_h'(b/2)=sn+KG                            \tag{4}
~~~

for a large fixed $K$ depending on $m$. Such a $b$ exists in $[H/2,CH]$. At $H/2$ the left side is $o(n)+O_m(G)$ by secants to $H$, using $P(H)=o(H)$ and $L_i(H)=iP(H)+O(HG)$. At $CH$ it is at least $n(1-2/C)-O_m(G+1)$ by $L_i'(z)\ge L_i(z)/z$ and the log integral estimate. Take $c$ in the hypothesis sufficiently small after fixing the other constants.

Use the [central interval and rotation bounds](a-single-prime-error-for-band-persistence-and-the-return-index.md#log-integrals-and-a-central-interval-under-the-tilt) with tilt $z=b$ on the common piece, and $z=b/2$ on each outer block. Require the suffix bound on the left and the prefix bound on the right. On every piece of length $i$ we may also require the absolute imaginary sum to be at most $\epsilon n$, for any small fixed $\epsilon>0$. Indeed under its tilted law the probability of violating this bound is at most

~~~math
  2\exp\big(-z\epsilon^2 n+L_i(z\sqrt{1+\epsilon^2})-L_i(z)\big)
       \le 2 e^{-z\epsilon^2 n/2}.
~~~

Use both signs of the extra tilt $z\epsilon$ on the imaginary part and drop the phase by Fourier positivity. The required central and one-sided events have tilted probability at least $e^{-O(L)}$ by those bounds, converting back to the tilt on the central interval. Since $z\ge H/4$, take $c$ small enough in terms of $\epsilon,m$ to absorb the loss. Omit all zero-length pieces.

For a sliding window, the two outer parts have total length $j$. Each whole outer block has real sum within $O(G)$ of the same mean. A partial block has the required lower bound in proportion to its length, with error $O(G)$. The unused sites cost $O(m)$. The coupling that joins the pieces and rounds to the grid changes sums by $O_m(G)$. Thus every real sum is at least $sn$ by (4) on taking $K$ large. For an upper bound the at most two partial blocks cost an additional $4n/m$ in the real sum. The absolute imaginary sum is at most $(2m+1)\epsilon n+2n/m+O_m(G)$. Take $m$ large, then $\epsilon$ small, then $K$ large and $c$ small so the modulus never exceeds $n/3$.

By independence before joining, the log probability of this construction is at least

~~~math
  L_{n-j}(b)+2mL_h(b/2)-b(sn+KG)-O_m(L)
            \ge -n(I+D_{j/n})-O_m(L).
~~~

This proves (3). Even when the degree varies with the prime and $L=o(n)$ in the stated range, $D_{j/n}$ estimates the log cost per position to within $o(1)$ uniformly in $j$.

## The Abel transform and its inverse

Define for $t\ge0$

~~~math
  B(t)=\mathbb E_{u\in A} \exp(t[J-(1-s)n]),\qquad
  F(t)=\min_{0\le\lambda\le1}\{D_\lambda+(1-s-\lambda)t\}.
~~~

At every $0\le t\le H$ one has

~~~math
 \boxed{\begin{aligned}
     -\ln B(t)&=nF(t)+O(L),
      \\ -\ln a_j&=\sup_{0\le t\le H}
          \{-\ln B(t)+(j-(1-s)n)t\}+O(L).
 \end{aligned}}                                                       \tag{5}
~~~

Indeed $B(t)$ lies between the maximum of $e^{t(j-(1-s)n)}a_j$ and $n+1$ times that maximum. By convexity of $P$, $U(b)\ge0$, and $U(b)=2f(b/2)-f(b)\le H$. Thus $D_\lambda$ is convex, nondecreasing and $H$-Lipschitz. Rounding the optimizing $\lambda$ to the nearest mesh point costs at most $2H$ after multiplication by $n$. This and (3) prove the first estimate. For the second use a supporting slope $t\in[0,H]$ of $D$ at $j/n$, including a one-sided slope at either endpoint. This proves the inverse at the same precision. Positivity alone gives one direction of the inverse. The proof of (3) provides the convex rate needed for the other direction.

## The parameter read off from the size of the band

Take $t=I/16$. Since $-\ln q=t+O(L/n)$ and $|\ln B(t_1)-\ln B(t_2)|\le n|t_1-t_2|$, our original value satisfies $-\ln B=nF(t)+O(L)$. Choose $b>0$ with $U(b)=t$. Then

~~~math
 \boxed{\displaystyle
           F(t)=s f(b)-I-2(1-s)P(b/2) .}                              \tag{6}
~~~

To see existence, recall $P(H)=o(H)$ and $0\le f\le H$. By monotonicity of $f$ and $P$, we have $P(y)=(y-H)_++o(H)$ uniformly for $y\ge0$ as $H\to0$. Also $I\sim sH$. Hence there is a solution with $b/H\to1+s/16=65/64$. All supporting slopes at $b$ tend to one and those at $b/2$ tend to zero, by secants with increment a sufficiently small fixed multiple of $H$. In particular $U$ increases strictly there and is nondecreasing everywhere by convexity of $P$.

Testing $D_\lambda$ at $b$ bounds $D_\lambda+(1-s-\lambda)t$ below by the right side of (6) at every $\lambda$. Choose supporting slopes $v$ at $b$ and $u$ at $b/2$, and take $\lambda$ with $(1-\lambda)v+\lambda u=s$. Then $b$ attains the supremum for this $\lambda$, since the objective is concave in $b$. This proves (6).

## Comparison with the equal-sum count

Take the positive $\tau$ with $f(2\tau)=\tau$, and put $E=P(\tau)$. Then

~~~math
                    \boxed{ F(I/16)\asymp E. }                        \tag{7}
~~~

In particular $H^2\ll F(I/16)=o(H)$ in the small-measure limit. For the upper bound take $\lambda=1-s$ in (5)'s defining minimum and use [the persistence comparison](how-long-a-frequency-stays-in-the-band.md#comparing-the-losses).

For the lower bound take $a$ supporting $I$ at $s$, so $I=sa-P(a)$, $a\sim H$, $P(a)=o(H)$. First we claim

~~~math
            P(a/18)\le P(a)/33,\qquad
            P(a)-2P(b/2)\gg P(a).                                    \tag{8}
~~~

For the first estimate apply the [observation inequality (7)](how-long-a-frequency-stays-in-the-band.md#a-quadratic-comparison-below-a-small-pressure-value) with upper parameter $a$, $r=32$ and differentiability points $z$ approaching $a/18$. There $P'(z)=o(1)$ by the secant to $a$. In (6) of that argument the coefficient of each site mean is at least $\sqrt{r/8}-o(1)=2-o(1)$, since the remainder for fixed $r$ is quadratic in the site mean and all site means are at most $P'(z)$. Thus

~~~math
            P(a)\ge ((2-o(1))a-33z)P'(z)+33P(z).
~~~

The first term is nonnegative near $a/18$. Pass to the limit. For the second estimate in (8) interpolate on the chord from $a/18$ to $a$. With $y=b/(2a)\to65/128$,

~~~math
       \frac{2P(b/2)}{P(a)}
         \le 2\frac{(1-y)/33+y-1/18}{1-1/18},
~~~

whose limit on the right is strictly below one.

Rewrite (6) as

~~~math
          F(t)=s(f(b)-f(a))+(1-s)(P(a)-2P(b/2)).
~~~

The first term is nonnegative, and the second suffices if $a\ge\tau$ because $P(a)\ge E$. If $a<\tau$, then $\tau\sim H$ gives $\tau<b<2\tau$ and concavity gives

~~~math
       f(b)-f(a)\ge f(b)-f(\tau)
                    \ge (b/\tau-1)(f(2\tau)-f(\tau))
                    =(b/\tau-1)E .
~~~

The coefficient tends to $1/64$. This proves (7).

For the equal-sum count take $R_j$ the probability that two independent lists of $j$ uniform draws from the first $n$ powers, with replacement, give equal sums. Take the first $k\ge1$ with $R_{4k}\ge e^{-4k}$. Combine (3), (5) and (7) with the [single-prime comparison](a-single-prime-error-for-band-persistence-and-the-return-index.md#bounds-before-the-prime-limit). If $L\le c' nH^2$ with a sufficiently small absolute $c'>0$, then

~~~math
          -\ln B \asymp -\ln a_{\lfloor3n/4\rfloor}
                 \asymp \ln((2e)^{2k} R_k) \gg k^2/n .               \tag{9}
~~~

At a real conjugate of modulus $e^H$, for $0<\epsilon<1/4$ the [scalar transition estimate](../2026-12-20/the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#the-estimates) and [band expansion](the-overlap-law-for-shifted-band-moments.md#the-transition-at-a-real-conjugate) give

~~~math
 \begin{aligned}
    I&=sH-(1-s)H^2/4+O_\epsilon(H^{3-\epsilon}),
      & f(b)&=H+O_\epsilon(H^{3-\epsilon}),
    \\ b&=(65/64)H+O(H^2),
      & P(b/2)&=b^2/16+O_\epsilon(H^{3-\epsilon}).
 \end{aligned}
~~~

Indeed $b$ and $b/2$ lie on opposite sides of the transition by a fixed fraction of $H$. Use $U(b)=I/16$ to get the estimate for $b$. Consequently

~~~math
  \boxed{\displaystyle
    -\ln B=\frac3{32}\left(2-\left(\frac{65}{64}\right)^2\right)nH^2
              +O_\epsilon(nH^{3-\epsilon}+L).}                       \tag{10}
~~~

The saving required in (1) is of order $-\ln\alpha$, which is comparable to $nH$ in this regime. Formula (10) describes what any sequence of such units with $H\to0$ would force when $L=o(nH^2)$. It does not establish the existence or impossibility of that sequence.
