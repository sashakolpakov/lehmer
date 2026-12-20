# A sharp transition for the largest Fourier coefficient on the prime cycle

For an $n$-bit prime $p$ and $x$ of order at least $n$, use $`T_i(a)=\|a x^i/p\|`$ for distance to the nearest integer and $S_m(a)=\sum_{i<m}T_i(a)$ for $a\bmod p$. At weight $b\ge0$ take

~~~math
    Q_{m,b}(a)=\frac{e^{-b S_m(a)}}{\sum_y e^{-b S_m(y)}},
    \qquad R(b)=\max_{z\ne0}\left|
                  \sum_a Q_{n,b}(a)e^{2\pi\mathrm i az/p}\right|.
~~~

The Fourier coefficients are real and nonnegative. Equivalently $R(b)$ is the ratio of the largest probability off zero to the probability at zero for the [integer digit sum](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#a-ball-estimate-from-individual-digit-probabilities) with parameter $b>0$ at width $n$.

## Two possible behaviors

Exactly one of the following holds.

* Uniform exponential growth of the ordinary binary sums holds. Then $R(b)\ll b$ for $0<b\le1$ at every sufficiently large input, with the implied constant depending only on the growth constant.
* There are inputs with $n\to\infty$ and

~~~math
      s=\frac1n\ln\left|\left\{\sum_{i\lt n}\epsilon_i x^i:
                                   \epsilon_i\in\{0,1\}\right\}\right|
                                \longrightarrow0
~~~

on which, for every fixed $0<\eta<1$,

~~~math
     \boxed{\displaystyle
            R(4(1-\eta)s)\to0,\qquad R(4(1+\eta)s)\to1.}             \tag{1}
~~~

Above the transition **all** the frequencies $x^i$ with $n/3\le i<2n/3$ have coefficients tending uniformly to one. Below it the bound applies even to a frequency chosen after seeing the whole distribution. The same input sequence works for all fixed $\eta$.

Consequently it suffices to rule out a single change from $R(b)\le1/4$ to $R((1+\delta)b)\ge3/4$ for all sufficiently small $b$ and large inputs, for any one fixed $\delta>0$. One can use $\delta=1/100$, for example. The second alternative forces such a change by choosing $\eta$ sufficiently small and using monotonicity. The proof leaves the choice between the alternatives open.

## One coefficient from a longer interval

For $t\ge0$ write

~~~math
     C_m(a)=\sum_{i\lt m}\cos(2\pi a x^i/p),\qquad
     P_m(t)=\ln\mathbb E_a e^{t C_m(a)}
~~~

with uniform expectation. We claim for all $b\ge0$, $v>0$,

~~~math
               \boxed{\displaystyle
                    R(b)\le \frac{P_{3n}(b/4+v)}{2nv}.}              \tag{2}
~~~

In fact $`1/4-\|t\|`$ is a **positive** combination of cosines of odd frequencies, with coefficients $2/(\pi^2 l^2)$ summing to $1/4$. In particular for the upper bound we must account for the frequencies divisible by $p$. Their total coefficient is

~~~math
             \rho=\sum_{l\ {\rm odd},\ p\mid l}\frac{2}{\pi^2l^2}
                             =\frac{1}{4p^2}.
~~~

They contribute a constant and can be removed from the tilt. Set $D_m(a)=m(1/4-\rho)-S_m(a)$. The mean of $D_m$ is zero. For $z\ne0$ the log moment

~~~math
      K(v)=\ln\mathbb E_a\exp(bD_{3n}(a)+v C_{3n}(za))
~~~

is bounded above by $P_{3n}(b(1/4-\rho)+v)$. Indeed divide the couplings by their sum and apply convexity of the exponential, then average. Each nonzero multiplier permutes the cycle. Also $K(0)\ge0$ and $P_{3n}$ is nondecreasing by convexity and its zero derivative at zero.

Under a tilt by nonnegative cosine couplings all cosine means are nonnegative by Fourier expansion and increase weakly on adding couplings by the [two-copy covariance argument](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#diminishing-increments-on-the-prime-cycle). This also proves monotonicity of $R$ and removes the absolute values in its definition. For each $0\le i\le2n$ start with the window $[i,i+n)$ inside $[0,3n)$. By dilation, the expectation of the cosine at $z x^i$ in this window is the expectation at $z$ for $Q_{n,b}$. Adding the other sites cannot decrease it. The remaining terms in $K'(0)$ are nonnegative. Thus $K'(0)\ge 2n R(b)$ on choosing a maximizing $z$. Convexity bounds $vK'(0)$ by $K(v)-K(0)$, proving (2).

## The upper estimate under uniform growth

If the number of binary readings is at least $e^{cn}$, there is a set $I\subset[0,n)$ of at least $\kappa n$ positions with all its binary sums distinct, for some $\kappa>0$ depending only on $c$. Indeed retain the lexicographically first word for each sum. Every set shattered by these words has distinct binary sums, since two equal patterns would allow replacement of the later pattern on those sites while keeping all other sites fixed. Apply the Sauer–Shelah bound and choose $\kappa$ with binary entropy below $c$.

For $0\le t\le1/2$,

~~~math
                    \ln\mathbb E_a e^{t\sum_{i\in I}
                                  \cos(2\pi a x^i/p)}
                                      \le t^2|I|.
~~~

Indeed $e^{t y}\le e^{t^2}(1+t y)$ for $|y|\le1$. The product of the linear factors has mean one by the absence of signed relations. The same bound holds for subsets of translates. For $t\ge1/2$ use the trivial bound $2t^2|I|$.

Translate $I$ by all shifts from $1-n$ through $3n-1$, clipping to $[0,3n)$. Each position occurs $|I|$ times. Apply Hölder with all exponents equal to the number of translates, then the last estimates with weight at most $4nt/|I|$. This gives $P_{3n}(t)\ll nt^2/\kappa$. Now (2) with $v=b$ proves the first alternative.

## The lower and upper sides of the transition

Suppose uniform growth fails. Use $j=\lfloor\sqrt n\rfloor$ in the [fixed weight criterion](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#a-fixed-weight-and-an-exact-limit). There are inputs with $u=g_j(1)\to0$, where $g_j$ denotes the increment of the negative log of the normalized partition function. The [same-prime estimates (1)–(2)](the-fixed-weight-phase-cost-with-an-exponential-error-in-the-reciprocal.md#a-consequence-at-the-same-prime-and-multiplier) give a nontorsion algebraic unit $\alpha$ of degree $d\le j$ reducing to $x$. Its log measure $H$ tends to zero, $H\gg(\ln\ln j/\ln j)^3$, and $s/H\to1$.

We use the following bound from the [full limiting pressure theorem (1)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement). In the present notation, at the algebraic unit the log moment for the first $M$ cosines at any $0\le t\le H$ is at most $o(MH)$ uniformly in $M$. Indeed its log divided by $M$ is at most the limiting pressure by supermultiplicativity, and the pressure at $H$ is $o(H)$.

For $M\le3n$ the same bound holds modulo $p$. Expand the exponential as a positive series over signed steps. The coefficient of order $r$, after averaging, is $(Mt)^r/r!$ times the probability of return after $r$ independent uniform signed steps from these positions. For $r\le M$ the two return tests agree. A nonzero algebraic reading has log absolute norm at most $d\ln M+MH=o(n)$, too small for divisibility by $p$. For $r>M$ the total omitted weight is at most $2(eH)^{M+1}$ for small $H$, by the factorial bound and successive ratios. In particular

~~~math
                  P_{3n}(t)=o(nH)\qquad(0\le t\le H).
~~~

For $b=4(1-\eta)s$ choose $v=\eta H/2$ in (2). Its numerator uses a parameter below $H$ eventually. This proves the first limit.

For the opposite side set $m=\lfloor n/3\rfloor$ and

~~~math
                       F_m(b)=-\ln\mathbb E_a e^{-b S_m(a)}.
~~~

The same convexity argument as in (2) gives

~~~math
           F_m(4H)\ge 4Hm(1/4-\rho)-P_m(H)
                                      =(1-o(1))mH
~~~

where the last expression is a lower bound. For $b=4(1+\eta)s$ we also have $F_m(b)\le mH+O(d\ln n)$. Indeed the integer digit probabilities outside $[-n^2,n^2]$ sum to $O(1/n^2)$ for $0<b\le1$. Restricting all digits to that range captures at least half the probability. Their distinct sums at $\alpha$ number at most $e^{mH}(3n^3)^d$ by [norm packing (8)](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent). Reduction preserves this upper bound, and the probability at zero is maximal.

Since $b-4H\ge 2\eta H$ eventually, concavity gives

~~~math
        \frac1m\mathbb E_{Q_{m,b}} S_m
                   =\frac{F_m'(b)}m
                   \le\frac{F_m(b)-F_m(4H)}{m(b-4H)}=o(1).
~~~

Choose a site with mean at most this average, shift the shorter window to put it at any specified middle position of the full word, and add all other sites. As in (2), adding the couplings can only increase each cosine mean, so the mean distance can only decrease. Thus $\mathbb E_{Q_{n,b}}T_i=o(1)$ uniformly throughout the middle third. This gives the second limit by $`1-\cos(2\pi t)\le 2\pi\|t\|`$.

## A variance condition involving distant pairs only

Take expectations and variances under the full-width law $Q_{n,b}$. Along the same sequence there are weights $b\sim4s$ with

~~~math
    \frac1{16}\le\frac{\mathbb E_b S_n}{n}\le\frac3{16},\qquad
    \boxed{\displaystyle\frac b n\mathop{\rm Var}_b(S_n)\to\infty.}   \tag{3}
~~~

Indeed the low-side Fourier estimate forces every individual mean distance to tend to $1/4$ by the positive cosine expansion. For the high side apply the last secant argument directly with $m=n$ to see that the average tends to zero. Choose $\eta\downarrow0$ sufficiently slowly by a diagonal sequence. Between the two indicated mean levels the derivative of $\mathbb E_b S_n$ is $-\mathop{\rm Var}_b(S_n)$. The interval of weights has length at most $8\eta s$, proving (3) by averaging.

For every fixed $A>0$ we may delete from the variance sum all pairs of sites at distance at most $A/b$. Their contribution is $O_A(n/b)$ since the site costs are bounded. Thus a sufficient and necessary condition for uniform exponential binary growth is that for some $A,C,b_0>0$, at all sufficiently large eligible inputs and $0<b<b_0$ with mean in the range of (3),

~~~math
                 \sum_{|i-l|>A/b}\mathop{\rm Cov}_b(T_i,T_l)
                                         \le C n/b .
~~~

Necessity follows because under uniform growth the mean range is absent for small $b$ by the first alternative. The upper bound on long-range covariance is open.
