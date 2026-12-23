# Abelian limits for the Salem progression count

At a fixed Salem number the fraction of positions still uncovered when a slow set first appears concentrates on a single scale. Its mean has an additional contribution from much earlier occurrences. We calculate this contribution and the Mellin transform around the first moment.

## Setting and assumptions

Fix a Salem number $`1<\beta<\sqrt 2`$ with $H=\ln\beta$, $d=\deg\beta$ and $\nu=d-2$. For any nonempty finite set $I$ of nonnegative integer positions put

~~~math
      S_\beta(I)=\ln\left|\left\{\sum_{i\in I}b_i\beta^i:
                                            b_i\in\{0,1\}\right\}\right|.
~~~

By [the binary count in neutral directions (2)](binary-sums-in-every-neutral-direction.md), we have

~~~math
                S_\beta([0,m))=mH+\nu\ln m+O_\beta(1).
~~~

The restriction $`\beta<\sqrt2`$ ensures each positive gap in the real greedy expansion costs at least $H$. All estimates below are for fixed $\beta$.

Let $\epsilon$ decrease to zero and put

~~~math
        w=H+\epsilon,\qquad A=\ln(1/\epsilon),\qquad
        \tau=\frac{\epsilon}{H+\epsilon}.
~~~

Write $L$ for the smallest span $\max I-\min I$ of a nonempty finite set $I$ of positions whose binary sums at $\beta$ have log count $`S_\beta(I)\le w|I|`$. Use $L=o(n)$ and a prime $`n<q<2n`$. The [estimate of the least span (3)](the-least-slow-span-at-a-salem-number.md#approaching-the-limiting-rate) gives

~~~math
           L=\frac{\nu}{\epsilon}
                   \left(A+\ln A+O_\beta(1)\right).
~~~

For a uniform nonzero step $a$ modulo $q$, let $`J_a`$ be the first length of a progression with this step whose translate contains such a set $I$ from the integer positions $[0,n)$, allowing arbitrary erasures. The uncovered fraction is $`\Delta=1-J_a/q`$. All first lengths are finite for large inputs since $`L<n`$. The estimates also apply to finite reductions preserving the binary partition, as specified at the end of the [fixed-fraction profile](the-least-slow-span-at-a-salem-number.md#the-profile-at-every-fixed-fraction).

## The three regimes

**Theorem.** We have $\Delta/\tau\to1$ in probability. Its moments satisfy

~~~math
 \boxed{\begin{aligned}
       \mathbb E(\Delta/\tau)^z &\longrightarrow 1 &&(0\lt z<1),
       \\ \mathbb E\Delta/\tau &\longrightarrow
                    1+\frac{6H}{\pi^2\nu},
       \\ L\mathbb E\Delta^z &\longrightarrow
                    \frac{2\zeta(z)}{(z+1)\zeta(z+1)} &&(z>1).
 \end{aligned}}                                                     \tag{1}
~~~

In particular the first moments of $\Delta/\tau$ do not converge to the mean of the limiting point mass. There is an explicit transition. For every fixed real $\lambda$,

~~~math
 \boxed{\displaystyle
      \frac{\mathbb E\Delta^{1+\lambda/A}}{\tau}\longrightarrow
        e^{-\lambda}+\frac{6H}{\pi^2\nu}\int_0^1 e^{-\lambda y}\,dy .}   \tag{2}
~~~

In fact (2) holds locally uniformly for complex $\lambda$, using positive real bases for powers and the value zero at $\Delta=0$ whenever the real part of the exponent is positive. Thus, for each fixed integer $j\ge0$,

~~~math
     \frac1{\tau}\mathbb E\left[
           \Delta\left(\frac{\ln(1/\Delta)}{A}\right)^j\right]
             \longrightarrow 1+\frac{6H}{\pi^2\nu(j+1)} .             \tag{2a}
~~~

At zero the product is interpreted by continuity. The integral in (2) describes the contribution of early occurrences across a whole interval of logarithmic scales.

## Between the transition and a fixed proportion

Write $F(\delta)=\Pr(\Delta\ge\delta)$ for $`0<\delta<1`$. Set $F(0)=1$ and $F(1)=0$. On the open interval this is the count of steps at $t=\lfloor(1-\delta)q\rfloor$ divided by $q-1$. We claim

~~~math
        \boxed{\displaystyle F(\delta)\sim\frac{6}{\pi^2\delta L}
         \qquad\text{if }\epsilon=o(\delta),\quad \delta\to0.}         \tag{3}
~~~

This connects the [transition estimate (1)](the-transition-in-the-salem-progression-count.md#the-count) with the [fixed-fraction profile (5)](the-least-slow-span-at-a-salem-number.md#the-profile-at-every-fixed-fraction).

For any counted step take a piece $J$ by the [deletion argument](the-transition-in-the-salem-progression-count.md#a-necessary-inequality-on-one-interval), **without** excluding steps having two nearby holes. Recall that the deletion uses $`G=\lceil C_\beta A\rceil`$ consecutive positions every $P=\lceil A^3/\epsilon\rceil$ sites with a suitable shift. Here $`C_\beta H>2d`$ with $d=\deg\beta$. The norm argument gives a nonempty piece with no gap of $G$ or more missing sites and rate at most $H+\epsilon'$ for $`\epsilon'=\epsilon+O_\beta(\epsilon/A^2)`$. Only the norm estimate separating the sums on different pieces is used here. It holds regardless of the spacing of unavailable positions.

Writing $m$ for the size of this piece and $g$ for its number of gaps, the [bounds (1) and (3)](the-least-slow-span-at-a-salem-number.md) give $m\ge(1-o(1))L$ and $`g+1=O_\beta(\epsilon m)`$. Indeed the size lower bound used there applies to every set of rate at most $H+\epsilon'$, and replacing $\epsilon$ by $\epsilon'$ changes the leading asymptotic by a factor tending to one. In particular one run has length $`\ell\gg_\beta1/\epsilon`$.

Let $b=a^{-1}\bmod q$. Use $B=\lfloor\ell/2\rfloor$ in the circular pigeonhole argument of the fixed-fraction profile. Orient the step by reversal if necessary. This gives

~~~math
             k b=u q+s,\qquad 1\le k\le B,\quad (k,u)=(k,s)=1,
             \qquad 0\lt s/q\le1/(B+1)\ll_\beta\epsilon .
~~~

Hence $`D=q/s\gg_\beta1/\epsilon`$ and $k\le2/\delta$ by the grid bound $\delta\le1/k+2/(B+1)$. Put $\gamma=1-k\delta$. The grid argument with $k$ consecutive positions in the same proof places every run of length at least $k$ in intervals of length at most $\gamma D+2k$ repeating with period $D$. This uses $t\le(1-\delta)q$ and $`s<q-t`$ and does not assume $\gamma$ positive. Use intervals of this length, which is positive because of the long run. Their intervening strips have length $k\delta D-2k\ge k\delta D/2$ since $\delta D\to\infty$.

If $\delta\le\epsilon A^2$, discard the steps in this argument with $`k<G`$. Since $`s\ll_\beta\epsilon q`$ these cost $`O_\beta(G\epsilon q)=o(q/(\delta L))`$, using $`G\epsilon\delta L\ll_\beta\epsilon A^4`$. In both remaining cases,

~~~math
                     (k+G)\epsilon=o(k\delta).                       \tag{4}
~~~

Indeed either $k\ge G$ or $\delta>\epsilon A^2$.

The piece meets just one of the repeated intervals. Otherwise suppose its first and last such intervals are $r\ge1$ periods apart. Its whole span, including the two adjacent outer strips, has length at most $(r+2)D$, so $m\le4rD$. The $r$ complete intervening strips therefore contain at least $c k\delta m$ integer positions, since $k\delta D\to\infty$. But in these strips all selected positions belong to runs of length less than $k$, and all unselected positions to gaps of fewer than $G$ sites. Their total is at most $`k(g+1)+Gg=O_\beta((k+G)\epsilon m)`$, contradicting (4).

It follows that $m\le\gamma D+2k+1+k(g+1)$. Since $k\epsilon=o(1)$, we obtain $\gamma D\ge(1-o(1))L$. Thus the remaining steps are represented by $\pm k/s$ with coprime coordinates satisfying $k\delta+sL/q\le1+o(1)$.

Conversely $k\delta+sL/q\le1-\eta$ suffices for any fixed $\eta>0$ by placement of a minimizing set, just as in the fixed-fraction proof. The slack $\eta q/k$ in the allowed progression times tends to infinity since $k\ll1/\delta$ and $\delta q\to\infty$. Distinct reduced signed fractions remain distinct modulo $q$ since $k s'=O(q/(\delta L))=o(q)$ for any two pairs. The meshes $\delta,L/q$ both tend to zero. The coprime lattice point count of the transition argument applies to each triangle. Let $\eta\downarrow0$. The limiting triangle has area $1/2$, the coprime density is $6/\pi^2$ and there are two signs. This proves (3).

## Integrating over the missing fraction

For any fixed $c>1$, the transition estimate gives $`F(c\tau)=O_\beta(1/A)`$ with the constant also depending on $c$, while $F(c\tau)=1$ eventually for $`0<c<1`$. Rounding $t$ has no effect since $1/q=o(\epsilon)$. This proves convergence in probability. Furthermore,

~~~math
                 F(\delta)\ll_\beta \frac1{\delta L}
                     \qquad(2\tau\le\delta\le1).                     \tag{5}
~~~

Otherwise take a violating sequence with $\delta L F(\delta)\to\infty$ and pass to a subsequence on which $\delta$ and $\delta/\tau$ have limits, allowing infinity for the latter. A positive limit of $\delta$ contradicts the fixed-fraction profile by monotonicity. At zero, a bounded ratio contradicts the transition formula and an unbounded ratio contradicts (3).

For $z>0$ integrate $z\delta^{z-1} F(\delta)$ on $[0,1]$ to obtain $\mathbb E\Delta^z$. When $z>1$ is fixed, $L(2\tau)^z=o(1)$. On $[2\tau,1]$ apply (5) and dominated convergence to the fixed-fraction profile, obtaining

~~~math
 \begin{aligned}
   \lim L\mathbb E\Delta^z
     &=2z\sum_{k\ge1}\frac{\varphi(k)}{k}
          \int_0^{1/k}\delta^{z-1}(1-k\delta)\,d\delta
     \\ &=\frac{2}{z+1}\sum_{k\ge1}\frac{\varphi(k)}{k^{z+1}}
       =\frac{2\zeta(z)}{(z+1)\zeta(z+1)}.
 \end{aligned}
~~~

The last equality follows by summing $`\sum_{k\mid m}\varphi(k)=m`$ against $m^{-z-1}$.

Next put $z=1+\lambda/A$ with $\lambda$ in a fixed compact subset of the complex plane. For large $A$ we have $\Re z>1/2$, so the integral for the moment still holds by integrating each of the finitely many powers. After division by $\tau$, the contribution of $[0,2\tau]$ tends to $e^{-\lambda}$ by the substitution $\delta=r\tau$ and convergence in probability. Indeed $\tau^{z-1}\to e^{-\lambda}$ and $`|r^{z-1}|`$ is dominated by a constant times $1+r^{-1/2}$ on $(0,2]$. On $[2\tau,1]$ put $\delta=e^{-Ay}$ to get the remaining contribution

~~~math
      \frac{zA}{\tau L}
          \int_0^{\ln(1/(2\tau))/A}
                 e^{-\lambda y}\big(\delta L F(\delta)\big)\,dy .
~~~

The upper endpoint tends to one. By (3) the factor in parentheses tends to $6/\pi^2$ at each fixed $`0<y<1`$, and (5) bounds it uniformly. Now $A/(\tau L)\to H/\nu$, proving (2) by dominated convergence. In both integrations the convergence holds uniformly for $\lambda$ on compact sets since the bounds are uniform and the integrands converge uniformly there at almost every fixed integration point. The finite transforms are holomorphic on $\Re\lambda>-A$, so differentiation at zero gives (2a).

Taking $\lambda=0$ gives the first moment in (1). Finally for $`0<z<1`$ uniform boundedness of the first moments and convergence in probability of $\Delta/\tau$ give the remaining assertion of (1) by truncation.

## A centered exponential average

A second normalization retains all the integer moments above one. For every complex $s$, locally uniformly,

~~~math
 \boxed{\displaystyle
      L\,\mathbb E\big(e^{s\Delta}-1-s\Delta\big)
        \longrightarrow
      2\sum_{j=2}^\infty\frac{\zeta(j)}{\zeta(j+1)}
                                    \frac{s^j}{(j+1)!} .}             \tag{6}
~~~

Indeed $L\mathbb E\Delta^2$ stays bounded by (1) and $\Delta^j\le\Delta^2$ for every integer $j\ge2$, so the exponential series permits passage to the limit term by term. For $s>0$, the exponential here is $`e^s(e^{-s/q})^{J_a}`$, giving the ordinary generating function at a radius tending to one with the constant and linear terms removed.

## Recovering counts from the exponential averages

First consider fixed fractions. The analytic convergence in (6) itself recovers every fixed-fraction tail. Indeed the measures $`Lx^2\,d\Pr_\Delta(x)`$ on $[0,1]$ converge weakly to

~~~math
         2x^2\sum_{k<1/x}\varphi(k)\,dx .
~~~

For every integer $j\ge0$, differentiation of (6) at order $j+2$ gives the moment of order $j$ of the asserted measure by direct integration. This includes the total mass, so polynomial approximation suffices. Test against $`x^{-2}\mathbf1_{[\delta,1]}(x)`$ for fixed $`0<\delta<1`$. Its only discontinuity has zero limiting measure. The result is
$`L F(\delta)\to 2\sum_{k<1/\delta}(\varphi(k)/k)(1-k\delta)`$.

## A Tauberian converse on moving scales

Local uniform convergence in (6) does not directly test arbitrarily small fractions. We now use finite differences of the same entire functions to obtain a converse over the whole range of (3). For this statement $\Delta$ may have **any** law on $[0,1]$ varying with the input. Use only $A\to\infty$, $\tau\to0$, $L>0$ and $L\tau=O(A)$. Set

~~~math
    C(s)=L\,\mathbb E(e^{s\Delta}-1-s\Delta),\qquad
    r=\lceil(\ln A)^2\rceil,\qquad
    D(T)=\frac1T\sum_{j=0}^r(-1)^j\binom rj C(-jT\ln r).
~~~

**Theorem.** For any fixed $c\ge0$ the following statements are equivalent.

* $L\delta\Pr(\Delta\ge\delta)\to c$ for every $\delta\to0$ with $\tau=o(\delta)$.
* $D(T)\to c$ for every $T\to\infty$ with $T\tau\to0$.

In particular for the Salem progression count the limit is $6/\pi^2$ by (3). The identity

~~~math
     D(T)=\frac LT\,\mathbb E\,g_r(T\Delta),
          \qquad g_r(y)=(1-r^{-y})^r                                 \tag{7}
~~~

follows by the binomial theorem since the constant and linear terms cancel for $r\ge2$. For the original counts the terms before centering are values of $`\mathbb E z^{q-J_a}`$ at $z=\exp(-jT\ln r/q)$. All these radii tend to one uniformly for $0\le j\le r$, since $`q\tau\gg_\beta A`$ and $r\ln r=o(A)$.

**From counts to averages.** Take any admissible $T$ and write $Y=T\Delta$. For every fixed $`0<\eta<1`$, $`g_r(1+\eta)\to1`$, so the assumed tail limit at $(1+\eta)/T$ gives $\liminf D(T)\ge c/(1+\eta)$. The contribution from $Y\ge1-\eta$ to (7) is at most $c/(1-\eta)+o(1)$.

We bound the remaining contribution without any rate of convergence in the tail assumption. Put $a=\sqrt{T\tau}$, which tends to zero. For $0\le y\le1-\eta$ and $r\ge4$,

~~~math
            g_r(y)\le y^2(\ln r)^2\exp(-r^\eta/2).
~~~

Indeed bound two factors by $y\ln r$ and use $(1-r^{-y})^{r-2}\le\exp(-(r-2)r^{-y})$ for the rest. On $Y\le a$ use this estimate with $\eta=3/4$ eventually. The contribution is at most

~~~math
          (L/T)a^2(\ln r)^2 e^{-r^{3/4}/2}
             = O\left(A(\ln r)^2 e^{-r^{3/4}/2}\right)=o(1).
~~~

On $a\le y\le1$ the tail assumption yields
$(L/T)\Pr(Y\ge y)\le(c+1)/y$ uniformly for all large inputs. Otherwise a sequence of violating $y$ would give an admissible $\delta=y/T$ since $T\tau/y\le a$. Integrating the tail gives

~~~math
    \frac LT\mathbb E[Y^2\mathbf1_{\{a\lt Y<1\}}]
       \le \frac LT\left(a^2\Pr(Y\ge a)+
                     \int_a^1 2y\Pr(Y\ge y)\,dy\right)=O_c(1).
~~~

The preceding bound on $`g_r`$ with the original $\eta$ makes the contribution from $`a<Y<1-\eta`$ tend to zero. Now let $\eta$ decrease to zero.

**From averages to counts.** For any admissible $\delta$ put $T=1/\delta$ and use $Y=T\Delta$. By monotonicity,

~~~math
    \frac LT\Pr(Y\ge1)
       \le \frac{(1+\eta)D((1+\eta)T)}{g_r(1+\eta)} .
~~~

For the reverse bound compare kernels on $0\le y\le1$. We have

~~~math
       g_r((1-\eta)y)\le b_r g_r(y),\qquad
       b_r=\left(\frac{1-r^{-1+\eta}}{1-r^{-1}}\right)^r
                    \longrightarrow0 .
~~~

Indeed the ratio increases in $y>0$ because $u/(e^u-1)$ decreases in $u>0$, as seen by logarithmic differentiation. The inequality at zero is immediate. Therefore

~~~math
       \frac LT\Pr(Y\ge1)
           \ge (1-\eta)D((1-\eta)T)-b_rD(T).
~~~

All three arguments of $D$ are admissible. Letting $\eta$ decrease to zero proves the converse, including the case $c=0$.

These are estimates for a fixed number. They leave a uniform lower bound on $H$ open.
