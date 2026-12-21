# The degree forced by a small gap at one half

Use $N\ge2$, $n=N^3$, an $n$-bit prime $p$ and a multiplier $`\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2`$. Let $s$ be the natural log of the number of distinct subset sums of $x^i$ on $`0\le i<N`$ and put $t=s/N$. At each order $j\ge J=150$ use **any** polynomial $`Q_j`$ over the field of degree less than $j$. Write $`W_j`$ for the log number of distinct subset sums of $`Q_j(i)x^i`$ on $`0\le i<n`$. Put

~~~math
        R_j=\frac{W_j}{nt},\qquad
        \Delta=302-\sum_{j\ge J} 2^{J-j}R_j,\qquad
        a=(\ln 2)^2.
~~~

The [strict coefficient bound](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#two-sets-in-the-same-prime-cycle) gives $`R_j<j`$. Hence $\Delta>0$. A uniform positive lower bound for $\Delta$ even just for $`Q_j(i)=(2^{\lfloor n/4\rfloor}+i)^{j-1}`$ would prove uniform exponential growth.

## The new lower bound

Uniformly as $N\to\infty$,

~~~math
       \boxed{\displaystyle
        N\Delta\ge
        \exp\left(\left(\frac13\sqrt[3]{\frac{9}{4a}}-o(1)\right)
                     (\ln N)^{1/3}\ln\ln N\right).}                    \tag{1}
~~~

A small gap also forces the algebraic degree into an interval. Write $B=\ln(1/\Delta)$. As $\Delta\to0$, the entire short binary partition lifts to a nontorsion algebraic unit of degree $d$ with positive log Mahler measure $H$, and

~~~math
 \boxed{\begin{aligned}
       & H=(1+O(\Delta))t,\qquad t\le \frac{a}{B-O(1)},
       \\ &\exp\left(\left(\frac13\sqrt[3]{\frac{9}{4a}}-o(1)\right)
                          B^{1/3}\ln B\right)
             \le d\ll \frac{N\Delta}{B^{4/3}\ln B}.
 \end{aligned}}                                                       \tag{2}
~~~

The estimate (1) strengthens the [earlier finite bound (10)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#a-quantitative-gap-at-one-half). Its right side divided by $N$ still tends to zero.

## Retaining the additive cost of the degree

A single coefficient at $l=\max(J,\lceil(\ln2)/t\rceil+1)$ saves at least one because $`W_l\le n\ln2`$. Thus $\Delta\gg e^{-a/t}$. Work along inputs with $\Delta\to0$, so $t\to0$. By the [short lift (6)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#the-strict-inequality-at-every-finite-input) there is an irreducible polynomial $P$ with $P(x)=0$ modulo $p$ and a nontorsion unit root $\alpha$ of degree $d$, with $H=\ln M(P)\le t$. The short words agree at $x$ exactly when they agree at $\alpha$. Write $r=N/d\ge(\ln2)/t$.

By the [additive gain for ordinary support (1)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md),

~~~math
   s-NH\gg d\min\{ r^{1/4}(\ln r)^{3/4}, H^{-1/3}\ln(1/H)\}.
~~~

In particular $rt=s/d\gg t^{-1/3}\ln(1/t)$. Indeed if the first entry is smaller, then $rt\gg r^{1/4}(\ln r)^{3/4}$ implies $r\gg t^{-4/3}\ln r$. In either case $r\gg t^{-4/3}\ln(1/t)$. Substituting again gives

~~~math
                      s-NH\gg d t^{-1/3}\ln(1/t).                    \tag{3}
~~~

This use of the additive estimate is important. A bound for $s$ by itself does not pay for the difference in (3).

The [coordinate packing bound (7)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#the-strict-inequality-at-every-finite-input) gives for all $J\le j\le 2/t$,

~~~math
 \begin{aligned}
       s(1-R_j/j)&\ge s-NH-\frac d{N^2}\ln(8n^j)
                 \\ &\ge (1-o(1))(s-NH).
 \end{aligned}                                                        \tag{4}
~~~

Indeed $1/t\le N/\ln2$ and the subtracted term is $O(d(\ln N)/N)$. In particular

~~~math
        \Delta\ge J-R_J\gg\frac{s-NH}{s}
                    \gg\frac{d\,\ln(1/t)}{Nt^{4/3}}.                 \tag{5}
~~~

The first line of (2) and its upper bound on $d$ follow. For its lower bound, $d\to\infty$ by finiteness at bounded degree and bounded measure. Apply the [Dobrowolski estimate with Louboutin's constant](https://arxiv.org/pdf/1211.3110#page=2),

~~~math
              \frac{a}{B-O(1)}\ge H\ge
                  (9/4-o(1))\left(\frac{\ln\ln d}{\ln d}\right)^3 .
~~~

Thus $\ln d\ge((9/(4a))^{1/3}-o(1)) B^{1/3}\ln\ln d$. Taking logs once shows $\ln\ln d\ge(1/3-o(1))\ln B$, proving (2). To see (1), a violation with any fixed reduction in the proposed constant would have $\ln(N\Delta)=O((\ln N)^{1/3}\ln\ln N)$ by (5) and that violation. Hence $B\sim\ln N$, and (2) contradicts the reduced constant.

## A bound uniform in the length at a fixed shift

For $`Q_j(i)=(A+i)^{j-1}`$ with a positive integer $A$, write $U=N^{-2}\ln(A+n)$. With absolute constants,

~~~math
 \boxed{\displaystyle
    \Delta\gg
          \frac{(\ln(2+U))^{1/3}\ln\ln(3+U)}{1+U}.}                  \tag{6}
~~~

In particular for every **fixed** $`U_0`$ there is a uniform positive gap at one half over all lengths with $`U\le U_0`$. This is a different regime from the [bound as the Abel parameter approaches one](the-shift-size-needed-to-approach-the-abel-bound.md#a-threshold-for-the-weight-in-one-cyclic-group).

Indeed whenever $t$ is sufficiently small the [scalar packing estimate](the-shift-size-needed-to-approach-the-abel-bound.md#packing-the-scalar-value-before-reducing) gives

~~~math
       R_j\le \frac{H}{t}
           +\frac{d}{s}\left(\frac{\ln(8n)}{N^2}+(j-1)U\right).
~~~

For $`R_j\ge j/2`$ this forces $d/s\gg1/(1+U)$ and $j\le2/t$. Equations (3)–(4) give

~~~math
                   1-R_j/j\gg\frac{t^{-1/3}\ln(1/t)}{1+U}.           \tag{7}
~~~

For $j=J$ and $\Delta\to0$ this yields $(1+U)\Delta\gg B^{1/3}\ln B$ by (2). In particular $U\to\infty$. If $\Delta\ge U^{-1/2}$ the desired (6) is immediate for large $U$. Otherwise $B\ge(\ln U)/2$, proving (6).

The same calculation at an individual order, using $t\le 2(\ln2)/j$ when $`R_j\ge j/2`$, shows that for every sufficiently large $j$

~~~math
          \boxed{\displaystyle
          1-R_j/j\gg \min\left(1,\frac{j^{1/3}\ln j}{1+U}\right).}  \tag{8}
~~~

Thus even orders well inside the range where $`R_j`$ could exceed $j/2$ have a forced loss. What remains open is a positive gap in (6) uniform as $U$ grows.
