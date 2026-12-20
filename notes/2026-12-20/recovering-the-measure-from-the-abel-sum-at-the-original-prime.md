# Recovering the measure from the Abel sum at the original prime

## The two directions

For an $m$-bit prime $p$ and $x$ of order $R\ge m$ modulo $p$, take the [cancellation probabilities](an-abel-sum-and-a-tauberian-bound-for-cancellations-in-windows.md#one-series-of-finite-counts) $C_b$. Thus $j=\lceil m/b\rceil$ pairs are drawn in independent uniform windows of length $b$ on the cycle of $m$ positions. Conditional on equality of the sums of powers modulo $p$, $C_b$ is the chance that the first pair uses the same position twice. Put $X_b=1/C_b$. At a single input write

~~~math
    A(t)=t\sum_{b=4}^m(1-t)^{b-4}
                      \left(\sqrt t\,X_b+\frac{C_b}{\sqrt t}\right).
~~~

Take $t\downarrow0$ with $mt\to\infty$. A lift means a monic irreducible integer polynomial with constant term $\pm1$, no root of unity and vanishing at $x$ modulo $p$. Write $H$ for its log Mahler measure and $d$ for its degree.

**Necessary conditions with no degree assumption.** If $A(t)\le K$ for a fixed $K$, then at these same primes there are lifts satisfying

~~~math
       \boxed{\displaystyle H+d/m\ll_K\sqrt t,\qquad
         R\gg_K m/\sqrt t,\qquad
         \ln m\gg_K t^{-1/6}\ln(1/t).}                                \tag{1}
~~~

In fact the finite Gram quantity $a_m$ of the lift in [the ratio theorem](a-logarithm-free-bound-for-consecutive-returns-at-every-prime.md#a-finite-functional-for-the-translations) is $O_K(\sqrt t)$.

**Recovery under a degree bound.** Suppose there is a lift with $H\le1/2$ and

~~~math
                        d\ln(3m)=o(mt).                               \tag{2}
~~~

Then $A(t)$ stays bounded if and only if $H\asymp\sqrt t$. In this case, with $\lambda=H/\sqrt t$,

~~~math
 \boxed{\begin{aligned}
       A(at)&=\frac{\sqrt a}{\lambda}
                         +\frac{\lambda}{\sqrt a}+o(1),
       \\ C_b&=(1+o(1))\max(1/b,H)
                                \qquad(4\le b\le L/t).
 \end{aligned}}                                                       \tag{3}
~~~

The errors are uniform for $a$ in any compact subinterval of $(0,\infty)$ and for all indicated integers $b$ at fixed $L>0$. In particular

~~~math
       A(t)\to2\quad\Longleftrightarrow\quad H/\sqrt t\to1 .
~~~

Thus the Abelian implication computes the series from the arithmetic scale. The converse recovers the scale and **every coefficient** on bounded multiples of $1/t$ from near equality, including lengths too short to control individually by the [mean Tauberian estimate](an-abel-sum-and-a-tauberian-bound-for-cancellations-in-windows.md#a-finite-tauberian-estimate). Even away from the minimum one can recover the scale from two values. For any fixed $a>0$ different from one, in the bounded case,

~~~math
           \frac{H}{\sqrt t}
              =\frac{a A(t)-\sqrt a\,A(at)}{a-1}+o(1).              \tag{4}
~~~

## Finding the lift from one coefficient

The weights $t(1-t)^{b-4}$ on $1/t\le b\le2/t$ have sum tending to $e^{-1}-e^{-2}$. Thus $A(t)\le K$ gives at least one such $b$ with $C_b\ll_K\sqrt t$. In the notation of the [all-prime estimate (8)](a-logarithm-free-bound-for-consecutive-returns-at-every-prime.md#completing-the-estimate-at-every-prime), with $Q=q/m$ from the first factorial crossing and $w_j=D_j/D_{j-1}$,

~~~math
        C_b=\frac1{b w_j}\gg\frac{Q}{\ln(e/Q)} .
~~~

It follows that $Q\ll_K\sqrt t\ln(1/t)$, separating $Q\le\sqrt t$ and $Q>\sqrt t$. Hence $\ln(m/j)\le\ln b\le\exp(c/Q)$ eventually for any fixed $c>0$. The [Gram estimate (7)](a-logarithm-free-bound-for-consecutive-returns-at-every-prime.md#passing-the-ratio-to-the-prime) gives one lift with

~~~math
                      H+d/m\ll a_m\ll C_b\ll_K\sqrt t .
~~~

Its norm inequality $(m-1)\ln2\le d\ln2+RH$ and the [lower bound for its degree](../2026-12-18/power-bounds-for-the-rank-at-the-first-change-of-slope.md#how-many-parameters-a-small-slope-allows) yield (1). In particular, bounded values of this series force $m$ to exceed every fixed power of $1/t$.

## Recovering the scale and controlling the tail

Suppose (2) and $H\le1/2$ hold. For the lift with root $\beta$ every return lifts exactly. Indeed a nonzero difference at $\beta$ of two lists of at most $m$ powers has nonzero integer norm of log absolute value at most $mH+d\ln(2m)<\ln p$ eventually. A modular return would force divisibility by $p$. The [quadratic translation bound](a-quadratic-bound-for-translations-from-a-random-mask.md#the-bound-on-consecutive-returns) therefore gives $C_b\gg H$ at **all** lengths. Thus bounded $A(t)$ forces $H=O(\sqrt t)$.

Suppose now $H=O(\sqrt t)$. Again $m$ exceeds every fixed power of $1/t$ by the degree lower bound. With $B=\lfloor L/t\rfloor$ we have $B(d\ln(3m)+BH)=o(m)$, so the [cancellation law (5)](an-abel-sum-and-a-tauberian-bound-for-cancellations-in-windows.md#the-cancellation-probability-at-every-length) gives the second assertion of (3). If $H/\sqrt t\to0$ on a subsequence then $\sqrt t X_b\to\infty$ uniformly for $1/t\le b\le2/t$, contradicting boundedness. This proves necessity.

Conversely take $H\asymp\sqrt t$. To use only (2) we need a bound on the long tail that is uniform as $L$ increases. For $4\le b\le t^{-2}$ set $v=\min(1,j/(mH))$. The prefix argument in [the lower bound (6)](an-abel-sum-and-a-tauberian-bound-for-cancellations-in-windows.md#the-cancellation-probability-at-every-length) gives

~~~math
         D_j\ge (v/2)^j\exp(-vmH-Cd\ln(3m)).
~~~

Indeed $b=o(vm)$ uniformly by the growth of $m$. The probability all starts fit in the prefix of length $\lfloor vm\rfloor$ is at least $(v/2)^j$. Given such starts, embedding boxes bound the number of possible values of either list by $\exp(vmH+Cd\ln(3m))$, and Cauchy–Schwarz bounds the collision probability below. By log convexity $w_j\ge D_j^{1/j}$, and $vmH\le j$, giving

~~~math
        C_b\le C'(1/b+H)\exp\left(Cb\,d\ln(3m)/m\right).              \tag{5}
~~~

In particular the exponent is $o(bt)$ uniformly. For $a$ in a compact subinterval of $(0,\infty)$, the weights in $A(at)$ are at most $C t e^{-c bt}$. Also $\sqrt{at}X_b=O(1)$ by the translation bound. Thus for $L\ge1$ the contribution of $L/t<b\le t^{-2}$ is $O(e^{-c'L})$ by (5). Beyond $t^{-2}$ use $X_b\le b$ and $C_b\le1$ to obtain $o(1)$.

Below $1/H$ the second line of (3) gives a contribution $O(\sqrt t\ln(1/t))$. On $1/H\le b\le L/t$ the summand after removing its geometric weight equals $\sqrt a/\lambda+\lambda/\sqrt a+o(1)$ uniformly. The total weight there is $1-e^{-aL}+o(1)$. Letting $L$ increase gives (3) and boundedness. Formula (4) follows by subtraction.

## Which part would suffice

It suffices to exclude $A(t)\to2$ even with (2) and $H\le1/2$. Indeed if uniform binary growth fails, the [construction of primes attaining the Abel minimum](an-abel-sum-and-a-tauberian-bound-for-cancellations-in-windows.md#one-input-attaining-the-abel-bound) gives lifts of log measure $\sqrt t+O(t)$ with $m$ arbitrarily large after the lift is fixed. Condition (2) then holds by choice. In this range (3) shows that the desired strict saving requires ruling out the arithmetic scale itself. The inversion does not establish that exclusion.
