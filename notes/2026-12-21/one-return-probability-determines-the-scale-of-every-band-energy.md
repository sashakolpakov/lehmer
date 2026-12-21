# One return probability determines the scale of every band energy

## The two counts

Let $p$ be an $n$-bit prime and $x\ne0$ modulo $p$. Let $R_j$ be the probability that two independent ordered lists of $j$ powers chosen uniformly with replacement from $1,x,\ldots,x^{n-1}$ have the same sum modulo $p$. Thus $n^{2j} R_j$ counts ordered solutions of a single equation. Compute

~~~math
      k=\min\{j\ge1:R_{4j}\ge e^{-4j}\},\qquad
      W_p=\frac1n\ln\big((2e)^{2k}R_k\big).                           \tag{1}
~~~

The minimum exists since $R_j\ge1/p$. The longer return selects the index and the shorter return gives the value.

Put $T(u)=\sum_{i<n}\exp(2\pi\mathrm i ux^i/p)$, with indices starting at zero. Fix $0<s<\beta<1$ and $`A=\{u:sn\le |T(u)|\le\beta n\}`$. Let $\mathcal E(A)$ count ordered additive quadruples in $A$. Take a fixed nontorsion algebraic unit $\theta$ of sufficiently small positive log Mahler measure $H$ and let $p$ tend to infinity through primes at which $\theta$ reduces to $x$. Then

~~~math
 \boxed{\begin{aligned}
        W&=\lim_{p\to\infty} W_p,\qquad
        J(s)=\lim_{p\to\infty}\frac1n\ln\frac{|A|^3}{\mathcal E(A)},
        \\ J(s)&\asymp_s W,\qquad
        H^2\ll W=o(H),\qquad
        \lim_{p\to\infty}4k/n=(1+o(1))H .
 \end{aligned}}                                                       \tag{2}
~~~

The small errors use a second limit $H\to0$. The constants in the comparison are independent of degree and upper cutoff. Thus all fixed bands have comparable rates, even if the rate lies strictly between the previously available bounds. The same result holds for real-part bands and for tails.

The estimate that would suffice is a constant gain in the exponent of $R_k$ over $(2e)^{-2k}$ when $k/n$ is small. We give the exact quantifiers at the end.

## Where to evaluate the exponential moment

Use the [fixed-unit rates and pressures](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#two-scalar-transforms). In particular

~~~math
     P(z)=\lim_{p\to\infty}\frac1n\ln\mathbb E_u e^{z\Re T(u)},\qquad
     f(z)=z-P(z),\qquad I(s)=\sup_{z\ge0}(zs-P(z)).
~~~

Write $I_4$ for the cost of requiring the reading on all four elements of a uniform zero-sum quadruple. We have $J(s)=I_4(s)-3I(s)$. Both costs are convex, vanish at zero and have continuous extensions from the left to one. We use the left limits there throughout. The pressure satisfies $P(z)=\max_{0\le v\le1}(zv-I(v))$. Consequently $f$ is nondecreasing, concave and bounded above by $H$. Also $P(H)=o(H)$ by the [critical moment estimate](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#bounds-as-the-measure-decreases).

There is a unique positive $t$ with

~~~math
           f(2t)=t,\qquad E=P(t)=f(2t)-f(t).                          \tag{3}
~~~

Indeed $f(2u)-u$ is concave, zero at zero, positive at $H/2$ and nonpositive at $H$. The secant slope from $H/2$ to a positive root is strictly negative, proving uniqueness. Since $t\ge H/2$, we have $H-o(H)=f(H)\le t\le H$. Also $t^2\ll E\le P(H)=o(H)$ by keeping the constant term of each exponential in the [positive Fourier expansion](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#a-direct-improvement-on-the-straight-line).

One interpretation of (3) uses a walk making a Poisson number of jumps of mean $nz$, each jump an independent uniform signed power. The return probability is $e^{-nz}\mathbb E_u e^{z\Re T(u)}$. Thus $E$ is the limiting logarithmic ratio per position of the return probabilities at parameters $t$ and $2t$.

## Comparing the energy with a single pressure

For every fixed $0<s<1$ we claim

~~~math
     \boxed{\min(s,1-s) E\le st-I(s)\le E,\qquad
                      st-I(s)\ll_s J(s)\ll_s E.}                     \tag{4}
~~~

Choose a supporting slope $h$ of $I$ at $s$. Since $vH-P(H)\le I(v)\le vH$, comparison with the origin and the endpoint one gives $h=H+o_s(H)$. In particular $0<h\le2t$ for small $H$. Then $I(s)=sh-P(h)$. The upper bound $st-I(s)\le E$ follows by testing at $t$. If $h\le t$, then

~~~math
         st-I(s)=P(h)+s(t-h)\ge sP(t)
~~~

by $0\le P(t)-P(h)\le t-h$. If $t\le h\le2t$, then $h-P(h)=f(h)\le f(2t)=t$, giving $st-I(s)\ge(1-s)P(h)\ge(1-s)E$.

Apply the [finite energy inequality (1)](a-finite-energy-inequality-for-weighted-character-sums.md#one-scalar-test) at $t,h$ to the **real-part tail** with $v=ns$. In that notation $M/n\to I(s)$, $R/n\to J(s)$ and $B_h/n\to0$ by the supporting line. To see that $d(t)/n\to0$, take $b=n$ in the [interval estimate (5)](a-finite-energy-inequality-for-weighted-character-sums.md#one-interval-test-in-a-prime-cycle). We have

~~~math
        F_n(2t)/n\longrightarrow f(2t),\qquad
        F_{2n}(2t)/(2n)\longrightarrow f(2t).
~~~

For the second limit the [prime grid coupling](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#uniform-coupling-to-the-prime-grid) applies with orbit length $2n$ since $2H<\ln2$. Indeed the product of the diagonal factors there is $(2n)^d e^{2nH}=o(p)$ exponentially, so the same rounding gives phase errors $O_\theta(1/n)$. This proves $st-I(s)\ll_s J(s)$ after division by $n$.

For the reverse bound take $y$ attaining the minimum

~~~math
          t=f(2t)=2t(1-y)+I(y).
~~~

Since $I(y)\ge ty-E$, we have $1-y\le E/t$. Take three independent frequencies with real parts at least $n(y-\epsilon)$ and complete them to a zero-sum quadruple. For unit complex numbers,

~~~math
    1-\Re(z_1 z_2 z_3)\le3\sum_{i=1}^3(1-\Re z_i)
~~~

by the triangle inequality and Cauchy–Schwarz. Hence the **mean** of the four normalized real parts is at least $1-3(1-y+\epsilon)$. Its [scalar tail cost](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#from-a-scalar-tail-to-all-four-readings) is $I_4$. Letting $\epsilon$ decrease gives $I_4(1-3(1-y))\le3I(y)\le3t$. For small $H$ the argument on the left exceeds $s$. Convexity with the origin gives

~~~math
           I_4(s)\le\frac{3st}{1-3E/t}=3st+O_s(E).
~~~

Subtract $3I(s)\ge3st-3E$ to obtain (4).

## Recovering a coefficient and locating the first crossing

For $a>0$ put

~~~math
       b(a)=\min_{0\lt v\le1}(I(v)-a\ln v).
~~~

Orthogonality gives $R_j=\mathbb E |T/n|^{2j}$. Whenever $2j/n\to a>0$,

~~~math
                 -\frac1n\ln R_j\longrightarrow b(a).                \tag{5}
~~~

Indeed a lower estimate for $R_j$ follows by imposing any single modulus threshold $0<v<1$. For the upper estimate split the interval from a small positive cutoff to one by a finite mesh, bounding each contribution by the probability at the left endpoint times the power at the right. The contribution below the cutoff is at most its $2j$-th power. Refine the mesh and let the cutoff go to zero. This also explains why a left limit at one is enough.

First take the ideal index $2j/n\to t/2$. We get

~~~math
       E/2\le (t/2)(1+\ln2)-b(t/2)\le E .                            \tag{6}
~~~

For the lower bound use $v=1/2$ and (4). For the upper bound use $I(v)\ge tv-E$ and minimize $tv-(t/2)\ln v$ at $1/2$. More generally replacing $1/2$ by any fixed $s$ bounds $st(1-\ln s)-b(st)$ between $\min(s,1-s)E$ and $E$.

To find this scale with no parameter from the unit, solve $b(2q)=q$. The function $b$ is concave, continuous on the positive axis and extends continuously by zero at zero. For $0<q<t$,

~~~math
          b(2q)\ge f(2q)>q
~~~

by $-\ln v\ge1-v$ and the sign before the positive root of (3). At $q=t$ use the minimizing $y$ from the proof of (4). Since $1-y\le E/t$,

~~~math
      0\le b(2t)-t
            \le 2t(-\ln y-(1-y))\ll E^2/t .
~~~

Using this same $y$ at $q>t$ adds at most $2(q-t)(-\ln y)$ to the upper bound for $b(2q)$ over $t+O(E^2/t)$. The coefficient $2(-\ln y)$ is less than $1/2$ eventually. Thus the unique positive root $`q_*`$ satisfies

~~~math
                      t\le q_*\le t+O(E^2/t).                        \tag{7}
~~~

Uniqueness follows by concavity and strict positivity of $b(2q)-q$ on $(0,t)$.

The quantities $R_{4j}^{1/(4j)}$ are nondecreasing by the power mean inequality. For fixed $q$ just below and just above $`q_*`$ take $j$ nearest to $nq/4$. Equation (5) gives opposite strict signs in the crossing test at those two integers. Hence $`4k/n\to q_*`$. Finally $b$ is nondecreasing and has slopes at most $2H/t$ to the right of $t/2$ by concavity and $b(t/2)\le I(1)\le H$. Equations (5)–(7) give

~~~math
     W=(q_*/2)(1+\ln2)-b(q_*/2)
        \ \in\ [E/2,\,E+O(E^2/t)] .                         \tag{8}
~~~

For the lower endpoint without an error, use $v=1/2$ directly to obtain $`W\ge q_*/2-I(1/2)\ge E/2`$. The index error is $o(E)$ in the score. This proves (2).

## A universal lower bound including the cubic term

At every fixed unit under discussion put $`q=q_*=\lim 4k/n`$ and let $B(z)=\ln I_0^{\rm Bes}(z)$ as above. Take $\tau$ with $\tau-B(\tau)=q$. Then

~~~math
    \boxed{ W\ge B(\tau)+\frac q2\ln(q/\tau)
                =\frac{q^2}8+\frac{5q^3}{64}+O(q^4).}                \tag{8a}
~~~

Indeed the crossing gives $f(2q)\le b(2q)=q$. Thus throughout $0\le z\le2q$,

~~~math
                   P(z)\ge\max\{B(z),z-q\}.
~~~

Put $v=q/(2\tau)$, which tends to $1/2$. The supporting slopes of $I$ there are $H+o(H)$ uniformly by the earlier argument on any compact subinterval of $(0,1)$. In particular one can optimize for $I(v)$ on $[0,2q]$. Against the displayed lower bound the maximum is at $\tau$, since $B'(\tau)<v<1$. Thus $I(v)\le\tau v-B(\tau)$. Substitute this $v$ in the minimum defining $b(q/2)$ to get (10). The expansion uses $B(z)=z^2/4+O(z^4)$ and $\tau=q+q^2/4+q^3/8+O(q^4)$.

In terms of the finite parameters, for an absolute $C$ the bound reads

~~~math
   \liminf_{p\to\infty}
      \frac1n\left(\ln\big((2e)^{2k}R_k\big)
                 -2\frac{k^2}n-5\frac{k^3}{n^2}
                 +C\frac{k^4}{n^3}\right)\ge0 .
~~~

This limit is at the fixed unit. The [matching quadratic term for Salem units](the-critical-pressure-from-the-return-at-one-quarter-of-the-crossing.md#a-real-conjugate-carrying-all-the-expansion) shows why a strictly larger quadratic coefficient would suffice to exclude small Salem numbers. The bound (10) applies also when the expansion is distributed across many conjugates.

## A finite statement

Uniform exponential growth of binary subset sums is equivalent to the following assertion.

**Return estimate.** There exist $\delta,\eta>0$ such that for all sufficiently large $n$-bit primes and all multipliers of order greater than $p^{1/3}$, the index in (1) satisfies

~~~math
        k\le\delta n\quad\Longrightarrow\quad
                           R_k\ge (2e)^{-2k}e^{\eta k}.              \tag{9}
~~~

For sufficiency, failure of growth would give units with $H\to0$ by the [growth equivalence](the-time-to-recover-the-additive-energy-of-ordinary-subset-sums.md#the-two-directions-of-the-abel-test). For each fixed unit there are [arbitrarily large reducing primes of the requisite order](the-degree-and-measure-forced-by-one-large-sampling-probability.md#reductions-with-growing-degree). First take the limits (2) along these primes and then let $H$ decrease. We would have $k/n\to0$ and $nW_p/k\to0$ along a diagonal sequence, contradicting (9).

Conversely uniform exponential growth at order at least $n$ implies that the probability of $|T|\ge n/4$ is at most $e^{-c n}$ for some absolute $c>0$ by the [dissociated-site estimate](counting-narrow-bands-of-exponential-sums-on-several-intervals.md#a-test-using-two-fixed-bands). Hence $R_{4j}\le4^{-8j}+e^{-cn}<e^{-4j}$ for $1\le j\le\delta n$ with $\delta$ small enough and $n$ large. In this case the premise of (9) cannot hold.

What remains is the **linear** gain $\eta k$ in (9). Equation (2) supplies a gain of order at least $k^2/n$ along the indicated reductions, in the order of limits specified there. It does not prove (9).
