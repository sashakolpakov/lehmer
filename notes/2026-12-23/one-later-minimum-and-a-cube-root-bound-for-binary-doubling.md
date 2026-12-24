# One later minimum and a cube root bound for binary doubling

## A finite inequality at the original multiplier

For $n\ge3$, a prime $p>2^{n-1}$ and $x$ of multiplicative order at least $n$ modulo $p$, write

~~~math
 \begin{aligned}
     A_j(z)&=\sum_{i=0}^{j-1}\{0,z^i\},\qquad S_j(z)=\ln|A_j(z)|,
             \qquad A=A_n(x),
     \\ s&=S_n(x)/n,\qquad L=\ln(1/s),\qquad T=2S_n(x)-S_{2n}(x).
 \end{aligned}
~~~

For $v\ge2$ let $r(v)$ be the least $`S_v(z)/v`$ among $v$-bit primes and multipliers of order at least $v$. Put

~~~math
        N=n\,2^{\lceil6\log_2\ln n\rceil},\qquad
        R=\ln(1/r(N)).
~~~

Use $hA$ for the sum of $h$ copies with repetitions. Define two quantities from finite counts,

~~~math
 \begin{aligned}
     B&=\ln(|A+A|/|A|),
     \\ \mathcal D
       &=\sup_{h\ge1,\ k\ge2}
                    \frac{\ln(|khA|/|hA|)}{\ln k}
 \end{aligned}
~~~

with integer indices. The supremum is a finite maximum. The set $A$ contains $0,1$, so $hA$ is the full group for $h\ge p-1$, and for each $h$ it suffices to take $k\le p$.

**Theorem.** There are absolute constants $`s_0,c,C>0`$ such that for $`s\le s_0`$ and every integer $m\ge2$,

~~~math
    \boxed{\displaystyle
       m^3s\left(1+\frac R{\ln m}\right)\le c
           \quad\Longrightarrow\quad
                        \mathcal D\le C\frac{T}{mL}.}                 \tag{1}
~~~

The estimate with $m=1$ on the right always holds at these small rates. In particular, under the hypothesis in (1) every integer stride $t\ge2$ satisfies

~~~math
        S_n(x)-\frac1t S_n(x^t)
                  \ge T/3\gg mL B .                                  \tag{2}
~~~

Indeed $B\le(\ln2)\mathcal D$, and $`S_n(x^t)\le S_{tn}(x)`$. Concatenating disjoint pairs of blocks saves $T$ in the log count per pair.

Here are forms of the estimate that do not involve choosing $m$.

* Write $U=1+R/L$. For fixed $`0<a<1`$ and $U\le s^{-a}$,

~~~math
              \boxed{\displaystyle
                  \mathcal D\ll_a\frac{T}{L}(sU)^{1/3}.}             \tag{3}
~~~

  Take $m$ a sufficiently small multiple of $(sU)^{-1/3}$ rounded down. Since $`\ln m\gg_a L`$ for small $s$, this works in (1). Bounded ranges follow by adjusting the implied constant. The [earlier bound](binary-doubling-in-terms-of-the-ratio-of-two-logarithmic-rates.md#an-estimate-at-the-original-prime) paid $U^2$ instead of $U^{1/3}$.

* More generally let $u=s(L+R)$. As $u\to0$ we have

~~~math
                 \mathcal D\ll\frac{T}{L}
                        \left(\frac u{\ln(1/u)}\right)^{1/3}.         \tag{4}
~~~

  Take $`m=\lfloor c_1(\ln(1/u)/u)^{1/3}\rfloor`$. Here $\ln m\asymp\ln(1/u)$ and $\ln(1/u)\le L$ for small $s$, giving (1) with $`c_1`$ small enough. In particular $\mathcal D=o(T/L)$ whenever $s\ln\ln n\to0$, since $R=O(\ln\ln n)$ by the [lower bound for the later minimum](two-prime-samples-and-one-later-binary-minimum.md#a-test-on-finite-cyclic-groups).

## An exponentially small later rate forced by one violation

Fix $`0<\delta<1/3`$. Suppose either $\mathcal D>T s^\delta/L$ or $`S_n(x)-S_n(x^t)/t< B L/s^\delta`$ for some integer $t\ge2$. For $s$ sufficiently small depending on $\delta$,

~~~math
           \boxed{\displaystyle
                r(N)\le\exp\left(-c_\delta
                         \frac{L}{s^{1-3\delta}}\right).}             \tag{5}
~~~

Indeed use $`m=\lceil C_2 s^{-\delta}\rceil`$ with a sufficiently large absolute $`C_2`$ to rule out both inequalities if the test (1) passes. Failure of the test forces $R\ge(c/(m^3s)-1)\ln m$, giving (5). The exponent of $1/s$ in the [previous conclusion (5)](binary-doubling-in-terms-of-the-ratio-of-two-logarithmic-rates.md#what-failure-at-a-single-input-would-require) was $(1-3\delta)/6$.

Since $R\ll\ln\ln n$, neither violation is possible for large $n$ throughout

~~~math
        \boxed{\displaystyle
           s\le c'_\delta
               \left(\frac{\ln\ln\ln n}{\ln\ln n}\right)^{1/(1-3\delta)}.}
                                                                         \tag{6}
~~~

In fact $`L\gg_\delta\ln\ln\ln n`$ there, and one takes $`c'_\delta`$ small. For example $\delta=1/6$ gives the square of the displayed logarithmic ratio.

## Proof at one finite input

Use the [recurrence and two degree estimates](binary-doubling-in-terms-of-the-ratio-of-two-logarithmic-rates.md#the-recurrence-and-the-two-degree-estimates) up to (3) there. To keep the parameters distinct, call the recurrence width $w$. The marked factor $P$ vanishes at $x$ modulo $p$ and is the minimal polynomial of a nontorsion unit. For $`0<X\le ns`$ with $X\ll T$ and $X\gg Ls^{-1/3}$ one takes $w$ between $`\lceil c_0 X/s\rceil`$ and twice this number, with $`c_0`$ small and fixed. The fitted shifts of a monic integral multiple $G$ of $P$ minimize log covolume plus $\sqrt s$ times codimension among sublattices of the fitting multiples of $P$.

Write $D=\deg G$, $G=FC$ with $C$ its cyclotomic part of degree $a$, and $g=w-D$. For log Mahler measure $`H_G`$ and log volume of the first $g$ shifts less $`gH_G`$ denoted by $`E_G(g)`$, the cited argument gives

~~~math
    g\asymp X/s,\qquad D\ll X/L,\qquad H_G\ll s,
       \qquad E_G(g)\ll X,\qquad E_G(g)\le E_F(g+a).
~~~

The last inequality follows by testing the fitting shifts of $F$, since $P\mid F$ and $`\sqrt{s}\ge H_G`$. The number $b$ of distinct positive heights of roots of $G$ is at most $O(s/r(N))$. Indeed every irreducible nontorsion factor costs at least $r(N)/2$ in log measure by the [realization at the later length](two-prime-samples-and-one-later-binary-minimum.md#the-measure-condition-and-the-marked-factor) since $`D<n`$. Thus $\ln b\le R+O(1)$.

Under the hypothesis of (1), the [degree estimate from disjoint groups of primes](matching-the-heights-in-disjoint-groups-of-primes.md#the-total-degree) now gives

~~~math
                              D\ll X/(m L)
~~~

after decreasing $c$. For bounded $m$ this follows already from the first estimate on $D$. The gain for nontorsion roots comes from counting [the valuations of one resultant at many primes](a-single-resultant-at-many-primes-and-the-entropy-of-the-heights.md#simultaneous-valuations). The groups are needed for controlling the cyclotomic roots as well.

The [covering argument at the original prime](a-logarithmic-factor-between-power-loss-and-doubling.md#returning-to-ordinary-sums) gives $`|khA|/|hA|\le(103(k+1))^D`$. More precisely the integer reading modulo $G$ has the corresponding upper bound for the ratio with $(k+1)h$ in the numerator. Adding a largest fiber over $hA$ to one lift per element of $khA$ gives the asserted ratio at $x$. Since $\ln(103(k+1))\ll\ln k$, (1) follows.

## Relation to the finite-field question

For the [ordinary subset formulation in Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3), the logarithms in the order and length cutoffs are base two. At an odd prime the largest allowed polynomial degree is $`\lfloor\log_2 p\rfloor`$, so the number of binary positions is precisely $`n=\lceil\log_2 p\rceil`$. The other degree tests follow by inclusion. The order cutoff there is

~~~math
               (\log_2 p)(\log_2\log_2\log_2 p),
~~~

which exceeds $n$ for large $p$. That criterion asks, for every $\epsilon>0$, for a fixed $\delta>0$ such that only $`O_\epsilon(X^\epsilon)`$ primes $p\le X$ admit such a multiplier with $`|A|\le p^\delta`$.

The estimates above hold for each sufficiently slow input in this range and even with the smaller order cutoff $n$. They control the growth on enlarging the alphabet relative to $T$. They give no positive constant below which the original rate $s$ is impossible, and do not yet give the requested count of primes.
