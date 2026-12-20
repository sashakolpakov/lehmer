# Poisson deviations for the covered fraction of a return

For the [experiment with one pair per window](one-pair-per-window-and-the-distribution-of-covered-positions.md#a-test-using-one-interval) we find the exponential cost of missing a random union in many independent trials. The universal estimate is sharp at every fixed positive multiple of the list length if uniform exponential growth fails. The same argument gives the optimal threshold for the generating function at and near one.

## The experiment and the estimates

Use any $m$ labels $v_i$ in a finitely generated abelian group, indexed by the cycle of $m$ positions. Take $B=[0,b)$ with $4\le b\le m$ and $j=\lceil m/b\rceil$. Choose $j$ independent uniform starts $Y_i$. In each $Y_i+B$ take two independent uniform positions $L_i,R_i$, independently across windows. Condition on the return $\sum_i v_{L_i}=\sum_i v_{R_i}$. Let $P$ be the fraction of the cycle covered by the union of the $j$ windows. Under this law write

~~~math
        c_l=\mathbb E(1-P)^l,\qquad
        F(z)=\sum_{l\ge0}c_l z^l
             =\mathbb E\frac1{1-z+zP}\qquad(0\le z\le1).
~~~

Thus $c_l$ is the probability of missing the same union at $l$ independent uniform test points. Since $P\ge b/m\ge1/j$, the series converges even at one.

**Universal bounds.** For $b\to\infty$ and $j/\sqrt b\to\infty$, for every fixed $t>0$ and $s\ge0$,

~~~math
  \boxed{\begin{aligned}
       -\frac{\sqrt b}{j}\ln c_{\lfloor tj\rfloor}
             &\ge 2\sqrt{t(1-e^{-t})}-o(1),
       \\ \frac1{\sqrt b}F(1-s/\sqrt b)&\le\frac1{s+2}+o(1).
  \end{aligned}}                                                       \tag{1}
~~~

Use $+\infty$ for the cost of a zero probability. At $s=0$ this bounds the mean waiting time to the first hit. The constants are uniform over the labels.

**At a small unit.** Put $v_i=\beta^i$ for a nontorsion algebraic unit of degree $d$ and log Mahler measure $H$. Assume

~~~math
     H\to0,\qquad bH^2\to\kappa\in(0,\infty),\qquad
                       d\ln(3m)=O(jH^2).
~~~

Write $\tau\sim H$ for the [pressure parameter (6)](the-sharp-covering-threshold-for-one-pair-per-window.md#a-quadratic-bound-touching-the-pressure) and $\theta=j/(m\tau)\sim1/(bH)$. Then

~~~math
 \boxed{\begin{aligned}
        -\frac1j\ln c_{\lfloor tj\rfloor}
             &=t\theta+(1-e^{-t})H+o(H),
        \\ \frac1{\sqrt b} F(1-s/\sqrt b)
             &\longrightarrow\frac1{s+\sqrt\kappa+1/\sqrt\kappa}.
 \end{aligned}}                                                       \tag{2}
~~~

More precisely, write $I(a)=a\ln a-a+1$. The fluctuations about the contribution $\theta$ have the following Poisson rates.

~~~math
   \boxed{\begin{aligned}
      \frac{\ln\Pr(P\le\theta+aH)}{jH}&\longrightarrow-I(a)
                                                   &&(0\lt a<1),
      \\ \frac{\ln\Pr(P\ge\theta+aH)}{jH}&\longrightarrow-I(a)
                                                   &&(a>1).
   \end{aligned}}                                                       \tag{3}
~~~

The deterministic contribution in (3) can equivalently use $1/(bH)$, by squeezing at nearby values of $a$. All input limits here have $\ln m=o(jH)$, $jH\to\infty$ and $\theta/H\to1/\kappa$ under the stated width assumption.

## A short prefix and the later cancellations

Use Haar probability $\mathbb P_0$ on characters of the group of labels, writing

~~~math
       C_y=b^{-1}\sum_{i\in y+B}\chi(v_i),\quad
       x_y=|C_y|,\quad W=m^{-1}\sum_y x_y^2,\qquad
       D_j=\mathbb E_0 W^j,\quad
       d\nu=(W^j/D_j)d\mathbb P_0 .
~~~

By [character orthogonality](one-pair-per-window-and-the-distribution-of-covered-positions.md#an-exact-sampling-law-and-two-lower-bounds) $D_j$ is the unconditioned return probability. The marginal law of the starts after conditioning can be obtained by sampling $\chi$ from $\nu$ and then taking independent starts of masses $x_y^2/(mW)$. A pair is cancelled if $L_i=R_i$. Cancellation has probability $1/b$ before conditioning, so $D_j\ge b^{-j}$. We use the character law for the starts alone and deletion in the actual joint law for the cancellations.

### A prefix covers at least the scale of $W$

Fix $0<\eta<1/4$ and take $k=\lfloor\eta j\rfloor$. For each character with $W>0$, the conditional independent starts give, with probability at least $1-e^{-c_\eta j}$,

~~~math
          P_k\ge(1-\eta)\min(W,\delta_\eta),                         \tag{4}
~~~

where $P_k$ is the fraction covered by the first $k$ windows and $\delta_\eta>0$ is a fixed constant. To prove this, while the current union $E$ has fraction less than the target, at most $|E|/(1-\eta/2)$ starts can enlarge the union by less than $\eta b/2$. Indeed $\sum_y|(y+B)\cap E|=b|E|$. Each start has mass at most $1/(mW)$, so the conditional probability of gaining at least $\eta b/2$ is at least $\eta/2$. Count all trials as gains after reaching the target. The total count dominates a binomial of parameters $k,\eta/2$, by successively using uniform random numbers for the gain events. Except with probability $e^{-c_\eta j}$ there are at least $\eta k/4$ gains. Taking $\delta_\eta=\eta^3/32$ proves (4) for large $j$.

### An upper bound for repeated misses

Take $l=\lfloor tj\rfloor$ fresh independent uniform test points. For their realized values let $A$ be the set of starts whose windows avoid all tests, $\Gamma=|A|/m$, and put $W_A=m^{-1}\sum_{y\in A}x_y^2$. Then

~~~math
              \mathbb E\Gamma=(1-b/m)^l\to e^{-t}.
~~~

Changing one test changes $\Gamma$ by at most $b/m$. For fixed $\eta<e^{-t}/2$ the probability of $|\Gamma-e^{-t}|>\eta$ is at most $e^{-c_{t,\eta}j}$ for large inputs by bounded differences. We also take $\eta<(1-e^{-t})/2$.

Require avoidance on the first $k$ windows and on all cancelled windows after these. This weaker event has probability under the returning law, for fixed tests,

~~~math
         D_j^{-1}\mathbb E_0
              \left[W_A^k\left(W-\frac{1-\Gamma}{b}\right)^{j-k}\right].
                                                                         \tag{5}
~~~

Indeed a prefix window contributes the restricted Fourier average. Each later window deletes from the full average just the contribution of a cancellation with forbidden start. The contribution deleted is $(1-\Gamma)/b$ since its two labels cancel exactly.

On the good test event the part with $W<(1-\Gamma)/b$ is exponentially small in $j$ even in absolute value. Use $W_A\le W$, $D_j\ge b^{-j}$ and $1-\Gamma\le1-e^{-t}/2$. On the rest pass to $\nu$ and bound the integrand by

~~~math
          (W_A/W)^k
             \exp\left(-\frac{(j-k)(1-e^{-t}-\eta)}{bW}\right).
~~~

We can now average the nonnegative expression over all tests. Given the character, the mean of $(W_A/W)^k$ equals the expected value of $(1-P_k)^l$ for the independent prefix starts. Apply (4) and put $a_\eta=(t-\eta)(1-\eta)$ and $d_\eta=(1-\eta)(1-e^{-t}-\eta)$, taking $\eta<t$. This gives

~~~math
       c_l\le O(e^{-c_{t,\eta}j})+
        \mathbb E_\nu\exp\left(-j\left[
               a_\eta\min(W,\delta_\eta)+\frac{d_\eta}{bW}\right]\right).
                                                                         \tag{6}
~~~

If $W\ge\delta_\eta$ the first term in brackets alone is bounded below by a constant. Otherwise the arithmetic-geometric mean gives $2\sqrt{a_\eta d_\eta/b}$. Sending $\eta\downarrow0$ after the input limit proves the first bound in (1).

### The universal Abel bound

For any fixed $\epsilon\in(0,1)$,

~~~math
      \Pr(P\le(2-\epsilon)/\sqrt b)\le
               \frac{c_{\lfloor tj\rfloor}}
                      {(1-(2-\epsilon)/\sqrt b)^{\lfloor tj\rfloor}}
                              \le e^{-c_\epsilon j/\sqrt b}           \tag{7}
~~~

by choosing $t>0$ sufficiently small in the first part of (1), since $2\sqrt{t(1-e^{-t})}/t\to2$. On this exceptional event the contribution to $F(z)/\sqrt b$ is at most $(j/\sqrt b)e^{-c_\epsilon j/\sqrt b}=o(1)$. On its complement use $P>(2-\epsilon)/\sqrt b$ in the denominator. Letting $\epsilon\downarrow0$ proves the second part of (1).

## The small unit and the upper comparison for the union

Use the assumptions of (2) throughout this and the next section. Call an event negligible here when its probability has log divided by $jH$ tending to $-\infty$. We show that for each fixed sufficiently small $\epsilon>0$, except for a negligible set of characters under $\nu$, one can divide the starts into two deterministic sets depending on the character such that

* the union over **all** starts of the first set covers fraction at most $\theta+\epsilon H$,
* the conditional probability of choosing the second set on a single draw is at most $(1+\epsilon)H$.

We use the [exponential bound (10)](the-sharp-covering-threshold-for-one-pair-per-window.md#an-exponential-estimate-separating-three-sizes-of-window-mean) and [its tilted form (11)](the-sharp-covering-threshold-for-one-pair-per-window.md#from-the-exponential-bound-to-the-union-of-windows). Fix a small $\delta>0$ depending on $\epsilon,\kappa$. Put $r=H^{1/8}$, $\lambda=H^{-1/16}$ and let $S,T$ be the spatial averages of $x_y^2$ restricted respectively to $x_y\le2r$ and $r\le x_y\le1-\delta/2$, with denominator $m$ in both. Then

~~~math
 \begin{aligned}
         \nu(|W/\theta-1|>\delta)&\le e^{-c_\delta j},
         \\ \ln\mathbb E_\nu e^{\tau m(\lambda S+c'_\delta T)}
                    &\le(1+o(1))j\lambda\tau .
 \end{aligned}                                                         \tag{8}
~~~

Consequently $S\le(1+\delta)j/m$ except with probability at most $\exp(-c_\delta j\lambda\tau)$. Also $T\le\delta H r^3$ except with probability at most $\exp(-c''_{\delta,\kappa} j r^3)$ since $\tau mH\asymp j$ and $\lambda\tau=o(r^3)$. Both exceptions are negligible.

Take the second set to be the starts with $x_y\le2r$. Its mass is $S/W\le(1+\delta)\tau/(1-\delta)$ on the good event. The union of all other windows covers fraction at most

~~~math
                      W/(1-\delta)^2+O(T/r^3).
~~~

Indeed every covered point with $x_y\le1-\delta$ is within distance $b$ of a site with $2r\le x_v\le1-\delta$, by following the covering window and using the bound $2/b$ on consecutive differences. Each such site has $\gg rb$ neighbors with $r\le x_i\le1-\delta/2$ within distance $rb/4$. Counting incidences within $2b$ gives the error term with an absolute constant for small $H$. Since $\theta/H\to1/\kappa$ and $\tau/H\to1$, taking $\delta$ small proves the two claims.

In the conditional sampling of the starts, let $X$ count draws in the second set. On good characters it is stochastically bounded above by $B_\epsilon$ of law $\mathrm{Bin}(j,(1+\epsilon)H)$, and

~~~math
                   P\le\theta+\epsilon H+(b/m)X .                    \tag{9}
~~~

Since $jb/m\to1$, for $0<a<1$ and $2\epsilon<a$ we get

~~~math
 \Pr(P\le\theta+aH)\ge(1-o(1))\Pr(B_\epsilon\le(a-2\epsilon)jH).
~~~

For $a>1$ and $3\epsilon<a-1$ we get

~~~math
 \Pr(P\ge\theta+aH)\le
      \Pr(B_\epsilon\ge(a-2\epsilon)jH)+\Pr(\text{bad character}).
~~~

For $v>0$ on the appropriate side of $1+\epsilon$, the corresponding binomial tail at $v jH$ has log divided by $jH$ tending to

~~~math
            -I_{1+\epsilon}(v),\qquad
            I_u(v)=v\ln(v/u)-v+u .
~~~

Indeed the log moment generating function at fixed $s$, divided by $jH$, tends to $(1+\epsilon)(e^s-1)$. Optimize the exponential Markov bound and use the single nearest mass inside the tail by Stirling for the reverse bound. Letting $\epsilon\downarrow0$ proves the lower bound for the first limit in (3) and the upper bound for the second.

### Repeated misses and the lower tail

Restrict (6) to $|W/\theta-1|\le\delta$ using (8). Since $1/(b\theta)\sim H$, first taking input limits and then letting $\delta,\eta\downarrow0$ gives

~~~math
       \liminf\frac{-\ln c_{\lfloor tj\rfloor}}{jH}
                            \ge t/\kappa+1-e^{-t}.
~~~

In the opposite direction use the lower bound for $\Pr(P\le\theta+aH)$ just proved. The cost of missing this smaller union on all trials gives

~~~math
       \limsup\frac{-\ln c_{\lfloor tj\rfloor}}{jH}
                      \le t/\kappa+ta+I(a).
~~~

Taking $a=e^{-t}$ proves the first equality in (2). As in (7), the upper bound on the probability of $P\le\theta+aH$ now has log divided by $jH$ at most $ta-(1-e^{-t})+o(1)$. Taking $t=-\ln a$ proves the remaining inequality for $0<a<1$ in (3).

## The upper tail from cancelled windows

The reverse estimate for $a>1$ counts extra coverage contributed by pairs that cancel. Take $k=\lfloor\eta j\rfloor$ with fixed small $\eta>0$ and let $Z$ be the number of cancellations in the last $j-k$ windows. Its exact generating function is

~~~math
          \mathbb E e^{tZ}
             =D_j^{-1}\mathbb E_0
                    W^k\left(W+\frac{e^t-1}b\right)^{j-k} .
~~~

This follows by expanding in the indicators of cancellation, each of which deletes its pair and gives a factor $1/b$ before conditioning.

For every fixed real $t$ we have

~~~math
        \frac1{jH}\ln\mathbb E e^{tZ}
                          \longrightarrow (1-\eta)(e^t-1).           \tag{10}
~~~

Indeed the [lower bound (9) on the return probability](the-sharp-covering-threshold-for-one-pair-per-window.md#a-lower-bound-on-the-return-probability) gives $D_j\ge(c\theta)^j$ for an absolute $c>0$. The region $W<c\theta/4$ contributes an absolute amount at most $2^{-j}$ eventually, since $|e^t-1|/b=o(\theta)$. On the rest integrate relative to $\nu$. The factor $(1+(e^t-1)/(bW))^{j-k}$ has logarithm bounded in absolute value by $O_t(jH)$ there. By (8) any fixed deviation of $W/\theta$ from one therefore contributes exponentially little in $j$. On shrinking the fixed tolerance after the limit, the log factor divided by $jH$ tends to $(1-\eta)(e^t-1)$, proving (10) even for negative $t$.

For any fixed $v>0$, take $t=\ln(v/(1-\eta))$ and change the probability measure by the factor $e^{tZ}/\mathbb E e^{tZ}$. Under this law $Z/(jH)\to v$ in probability. Indeed the exponential Markov bounds at $t\pm h$ using (10) give exponential decay in $jH$ for each fixed deviation upon choosing $h>0$ small enough. Reversing the change of law gives, for any $\delta>0$,

~~~math
     \liminf\frac1{jH}
        \ln\Pr\left(\left|Z/(jH)-v\right|<\delta\right)
                      \ge -I_{1-\eta}(v)-|t|\delta .                 \tag{11}
~~~

We use these counts under the original return law. For fixed $0<\epsilon<1/4$, choose $\eta$ sufficiently small in terms of $\epsilon,\kappa$. Then $P_k\ge\theta-\epsilon H$ outside an event of probability $O(e^{-c j})$ by (4) and (8). This uses only the marginal law of the first $k$ starts.

Fix $a>1$ and use (11) with $v=a+4\epsilon$ and $\delta=\epsilon$. Subtracting the exceptional prefix event leaves the same lower bound in (11). Conditional on the exact set of later cancellations, the prefix and all the data of the noncancelled windows, the cancelled starts in the last $j-k$ trials are independent uniform. Indeed the cancellations drop out of the return equation and their indices can be summed over separately. Keep just the prefix and the first $n=\lceil(a+2\epsilon)jH\rceil$ of these cancelled windows, which are available on the chosen event. Their conditional expected coverage is

~~~math
       1-(1-P_k)(1-b/m)^n
             \ge\theta-\epsilon H+(a+2\epsilon)H+o(H).
~~~

The expected excess over $\theta+aH$ is thus at least $\epsilon H/2$ eventually. Changing one of the $n$ uniform starts changes the covered fraction by at most $b/m$. Bounded differences gives probability at most $\exp(-c_{a,\epsilon}jH)$ of missing the target in this conditional experiment. Thus the conditional probability of reaching it tends uniformly to one. Applying (11) and letting $\epsilon,\eta\downarrow0$ gives the reverse inequality for $a>1$ in (3).

In particular $P/H\to1+1/\kappa$ in probability. By the lower tail in (3) with $a=1/2$, the contribution to $F(z)/\sqrt b$ from $P<\theta+H/2$ is at most $(j/\sqrt b)\exp(-c jH)=o(1)$. On the complement the normalized integrand at $z=1-s/\sqrt b$ stays bounded and converges in probability to $1/(s+\sqrt\kappa+1/\sqrt\kappa)$. This proves the second equality in (2).

## Two sharp tests for binary growth

For each $m$ take the labels $1,x,\ldots,x^{m-1}$ modulo an $m$-bit prime $p$ with $`\mathop{\mathrm{ord}}_p x\ge m`$. Uniform growth means that the number of distinct subset sums is at least $e^{cm}$ for some fixed $c>0$ at every sufficiently large such input. For fixed $t>0$ and $s\ge0$, define

~~~math
   \begin{aligned}
      A_b(t)&=\liminf_{m\to\infty}\ \inf_{p,x}
                        \frac{-\sqrt b\ln c_{\lfloor tj\rfloor}}j,
      \\ B_b(s)&=\limsup_{m\to\infty}\ \sup_{p,x}
                         \frac{F(1-s/\sqrt b)}{\sqrt b}.
   \end{aligned}
~~~

Use $b$ large enough for the argument of $F$ to lie in $[0,1]$. We have

~~~math
 \boxed{\displaystyle
      \lim_{b\to\infty}\big(A_b(t),B_b(s)\big)
       =\begin{cases}
             (+\infty,0)&\text{under uniform growth},
             \\ (2\sqrt{t(1-e^{-t})},1/(s+2))&\text{if it fails}.
         \end{cases}}                                                  \tag{12}
~~~

In particular a strict saving from $1/(s+2)$ along any unbounded subsequence of lengths suffices, including the mean waiting time case $s=0$. The first coordinate can be used independently. The order of limits allows a different threshold for the bit length at each fixed $b$.

Under uniform growth the [Gaussian bound used in (5)](one-pair-per-window-and-the-distribution-of-covered-positions.md#an-exact-sampling-law-and-two-lower-bounds) and the linear lower bound there for the factorial crossing give $\mathbb E_0 e^{c m W}\le e^j$ for a fixed $c>0$. Since $D_j\ge b^{-j}$ and $m/b\ge j/2$, for a sufficiently large constant $K$,

~~~math
          \nu(W>K/b)\le e^j\sup_{u\ge K}u^j e^{-cju/2}\le e^{-j}.
~~~

Thus (6) gives $c_{\lfloor tj\rfloor}\le e^{-c_t j}$ at large $j$, uniformly in $b$. As in (7), for some fixed $\delta>0$ this implies $\Pr(P\le\delta)\le e^{-c'_t j}$. In particular $F(1)\le1/\delta+j e^{-c'_t j}$, proving the first case.

Under failure, for each fixed $\kappa>0$ and every sufficiently large $b$, use the [tuning and prime selection argument](the-sharp-covering-threshold-for-one-pair-per-window.md#tuning-the-measure-and-passing-to-primes) with target $\sqrt{\kappa/b}$. It supplies a unit with $H=\sqrt{\kappa/b}+O(1/b)$ and arbitrarily large eligible primes at which $d\ln(3m)\le jH^2$ and all return equations lift. Therefore the complete distribution of $P$ agrees with the unit experiment. By (2) the first coordinate is at most

~~~math
                t/\sqrt\kappa+(1-e^{-t})\sqrt\kappa+o(1).
~~~

Take $\kappa=t/(1-e^{-t})$. Independently take $\kappa=1$ for the second coordinate to obtain a lower bound $1/(s+2)-o(1)$. These bounds pass through the inner limits because the primes can be chosen beyond any prescribed threshold depending on $b$. For the opposite inequalities, (1) applies by diagonal selection, taking $m$ sufficiently large at each $b$ so $j/\sqrt b\to\infty$. This proves (12).

The unconditional estimates attain the constants in the failure alternative under that hypothesis. A strict uniform improvement remains open.

## A Tauberian converse and one majority test

At the scale of $\sqrt b$ trials, near equality for one Abel sum forces near equality for an entire interval of coefficients. More precisely let $b\to\infty$ and $j/\sqrt b\to\infty$, with arbitrary labels as in (1). For any fixed $s\ge0$ and $v>0$ the following three limits are equivalent,

~~~math
 \begin{aligned}
      F(1-s/\sqrt b)/\sqrt b&\to1/(s+2),
      \\ \sqrt b\,P&\to 2\quad\text{in probability},
      \\ c_{\lfloor v\sqrt b\rfloor}&\to e^{-2v}.
 \end{aligned}                                                         \tag{13}
~~~

If any holds, the last convergence is uniform on compact intervals of $v\ge0$. For any labels we have $\limsup c_{\lfloor v\sqrt b\rfloor}\le e^{-2v}$.

Indeed put $`Y=\sqrt b\,P`$. The normalized series and the coefficient are expectations of the respective decreasing functions

~~~math
      g_b(y)=\frac1{s+(1-s/\sqrt b)y},\qquad
      h_b(y)=(1-y/\sqrt b)^{\lfloor v\sqrt b\rfloor}.
~~~

For every fixed $0<\eta<1$ the contribution of $Y<2-\eta$ to either expectation is $o(1)$ by (7), since even $g_b(Y)$ is bounded by $j/\sqrt b$ for large $b$. For either function $f_b$ and fixed $\delta>0$ we therefore have

~~~math
 \Pr(Y\ge2+\delta)\big(f_b(2-\eta)-f_b(2+\delta)\big)
                \le f_b(2-\eta)-\mathbb E f_b(Y)+o(1).
~~~

The limiting functions at positive arguments are strictly decreasing. Taking limits and then letting $\eta$ decrease to zero proves the upper bound and both implications to concentration. Conversely, concentration gives both expectation limits by the same small-tail bound. For the coefficients, monotonicity in $v$ and continuity of $e^{-2v}$ give uniform convergence by a finite mesh including zero.

For the prime inputs in (12) this gives a test with **no generating function in its statement**. For every fixed $v>0$,

~~~math
    \lim_{b\to\infty}\limsup_{m\to\infty}\sup_{p,x}
        c_{\lfloor v\sqrt b\rfloor}
       =\begin{cases}
            0 &\text{under uniform growth},
            \\ e^{-2v}&\text{if it fails}.
        \end{cases}                                                     \tag{14}
~~~

Indeed growth gives $P\ge\delta$ except with probability exponentially small in $j$ as above. Under failure take the same inputs as for (12) with $\kappa=1$ and apply (13). The unconditional upper bound passes to the iterated limit by taking $m$ sufficiently large at each $b$.

In particular use $b=9n^2$ and draw **exactly $n$** independent uniform test points after conditioning. Uniform growth is equivalent to the following assertion.

> For arbitrarily large positive integers $n$, at every sufficiently large bit length depending on $n$, for every eligible prime and multiplier, at least half of the returning tuples with $n$ marked points have at least one marked point in the union of their windows.

Explicitly let $\mathcal R$ be the set of ordered returning tuples, counting the starts and both positions per window and allowing repetitions. For $R\in\mathcal R$ let $U(R)$ be the union of its windows. The remaining inequality is

~~~math
       \boxed{\displaystyle
       2\sum_{R\in\mathcal R}\big(m-|U(R)|\big)^n
                           \le m^n |\mathcal R|.}                     \tag{15}
~~~

Indeed each summand counts the ordered ways to miss all the windows of one tuple. By (14) the worst miss probability tends to zero under growth, whereas under failure it tends to $e^{-2/3}>1/2$. The strict comparison follows also from $\ln 2=\int_1^2 dx/x>2/3$ by strict convexity. Proving the majority assertion remains open.
