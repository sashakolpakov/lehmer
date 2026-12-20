# An exponential bound for disjoint lists at every prime

## The range obtained

Let $p$ be an $n$-bit prime and let $x$ have order $r\ge n$. Choose any $m$ of the first $n$ positions. Form two independent uniform lists of $h$ of these positions with replacement, conditioned on equality of their sums of powers of $x$. Let $L$ count the distinct indices occurring in both lists.

Put

~~~math
         g=\max\left\{\frac{n}{r},
                    \left(\frac{\ln\ln n}{\ln n}\right)^3\right\}.
~~~

There are absolute $c,c'>0$ such that for every sufficiently large eligible prime, multiplier and selection of positions,

~~~math
   \boxed{\displaystyle
        \Pr(L\le c h)\le e^{-ch}
        \quad\text{for}\quad
            1\le h\le c'\frac{m g^2}{\ln^{2/3}(e/g)} .}               \tag{1}
~~~

In particular the conclusion holds, after decreasing $c'$, throughout

~~~math
           1\le h\le c' m\frac{(\ln\ln n)^{16/3}}{(\ln n)^6}.
~~~

This proves an unconditional part of the [exponential disjointness test](how-rare-are-disjoint-lists-in-an-equal-sum.md#a-test-on-the-entire-sparse-range). The test needs only $L=0$ and the first $m=\lfloor n/2\rfloor$ positions. It requires the upper cutoff to be an absolute positive multiple of $m$.

## A sharper estimate when ordinary sums grow slowly

Use the [local scale](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle) $\gamma$, the minimum of $1/100$ and the log Mahler measures of nontorsion units of degree at most $n/20$ whose minimal polynomial vanishes at $x$ modulo $p$. If there is no such unit take the cap. The cited bound gives $\gamma\gg g$. Set

~~~math
        R=\ln(e/\gamma),\qquad y=\frac{h}{m\gamma^2},\qquad
        d=\max\{y^{1/3},y R^{2/3}\}.
~~~

Suppose some nonempty subset of the first $n$ positions has log binary support per site at most $(\ln2)/68$. It need not be contained in our selection. Then for every $1\le h\le m$ and $0<\epsilon\le1$,

~~~math
       \boxed{\displaystyle
       \Pr(L\le(1-\epsilon)h)
                    \le \big(C d^\epsilon\big)^h }                   \tag{2}
~~~

with an absolute constant. In particular if $h=o(m\gamma^2/R^{2/3})$, then $L/h\to1$ in probability and for each fixed $\epsilon>0$ the exceptional fraction is smaller than $e^{-Kh}$ for every fixed $K$ eventually.

The main point is a cancellation in the logarithm. For a uniform frequency $\xi$ write $z_i=\exp(2\pi\mathrm i\xi x^i/p)$ and $X=\sum_i\Re z_i$ on the selected sites. By the [quadratic term of the exponential moment](../2026-12-19/gaussian-deviations-on-arbitrary-masks-of-powers.md#the-coefficient-of-the-quadratic-term), for some absolute $a>0$ and $0<t\le a\gamma/R^{1/3}$ we have

~~~math
                \ln\mathbb E e^{2t X}\le mt^2+C_1 mt^3/\gamma .
~~~

For $0\le b\le1$ consider the product

~~~math
     Q_b(t)=\prod_i\left(
          e^{t(z_i+\bar z_i)}
           -(1-b)(e^{tz_i}-1)(e^{t\bar z_i}-1)\right).
~~~

At a site used on both sides its coefficient has the factor $b$. The factors are positive at sufficiently small positive $t$, uniformly over phases, and

~~~math
        \ln Q_b(t)=2tX-(1-b)mt^2+O(mt^3).
~~~

This follows by Taylor expansion since $z_i\bar z_i=1$. The term $-mt^2$ cancels the full quadratic contribution of the unmodified exponential moment. Thus

~~~math
                \mathbb E Q_b(t)\le
                            \exp(bmt^2+C_2 mt^3/\gamma).             \tag{3}
~~~

The power series after averaging has nonnegative coefficients. Averaging enforces equality of sums. Keep only terms with exactly $h$ entries on each side. If $A_h$ counts all returning pairs, those terms contribute $t^{2h}A_h\mathbb E_{\rm return} b^L/(h!)^2$. By [counting multiplicity vectors](two-colours-for-an-equal-sum-and-doubling-the-interval.md#counting-the-colourings), $A_h\ge(mh/(2e))^h$.

Choose

~~~math
             t=a'\min\{\gamma/R^{1/3},(\gamma h/m)^{1/3}\},
              \qquad b=h/(mt^2)=d/(a')^2
~~~

with a small absolute $0<a'\le a$. When $b>1$ the desired bound is trivial for sufficiently large $C$. Otherwise $bmt^2=h$ and $mt^3/\gamma=O(h)$. By (3) and $h!\le h^h$,

~~~math
              \mathbb E_{\rm return} b^L\le (C_3 b)^h.
~~~

Apply Markov at $b^{(1-\epsilon)h}$ to obtain (2). In this case (1) follows with $\epsilon=1/2$ by taking $c'$ small enough, since $\gamma\gg g$.

## When every mask already has large support

If the extra hypothesis of (2) fails, the [decomposition into dissociated subsets](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#when-all-masks-already-have-large-support) gives $\mathbb E e^{tX}\le e^{Cmt^2}$ for all $t$. The same holds for the imaginary part and either sign, since the product on a dissociated set still has constant term one with rotated phases. As in the [overlap calculation](two-colours-for-an-equal-sum-and-doubling-the-interval.md#how-many-distinct-indices-coincide), integration and log convexity give $A_j/A_{j-1}\ll m j$ for $1\le j\le m$, now with an absolute constant.

Apply the [finite lower tail bound (3)](how-rare-are-disjoint-lists-in-an-equal-sum.md#a-finite-lower-tail-bound-for-an-arbitrary-list) with $2h\le m$. Its parameter $h^2m A_{2h-1}/A_{2h}$ is at least an absolute multiple of $h$. For all large $h$ this gives (1) even through a fixed small multiple of $m$. For the bounded lengths use the $(m)_h h!$ pairs with $L=h$ against $A_h\le(Cmh)^h$ as in the proof of the same test. This completes (1).

The proof also establishes (1) with $\gamma$ in place of $g$. The gap between this result and the uniform test persists when $\gamma\to0$.

## Where the exponential bound would break down

Consider the full interval of $m=\lfloor n/2\rfloor$ sites. If uniform growth fails, take the [sequence at the shorter factorial crossing](two-colours-for-an-equal-sum-and-doubling-the-interval.md#a-sequence-with-almost-no-gain-from-doubling). Write $H\to0$ for the log measure of the lifting unit, $d_0\le\sqrt n$ for its degree, $S\sim nH$ for the log number of ordinary sums on the full $n$ sites and

~~~math
       q=\min\{j\ge1:(2j)^{2j} A_j\ge (2j)!\,m^{2j}\}
                            \sim mH/2 .
~~~

On this sequence there are absolute constants $a,A,B>0$ for which

~~~math
   \boxed{\begin{aligned}
   \Pr(L=0)&\le e^{-h}
      &&\left(1\le h\le a\frac{mH^2}{\ln^{2/3}(e/H)}\right),

   \\ \Pr(L=0)&\ge e^{-B mH^2}
      &&\left(A mH^2\le h\le mH\right).
   \end{aligned}}                                                     \tag{4}
~~~

In particular the **first** $h\ge1$ with $\Pr(L=0)\ge e^{-h/2}$ is between constant multiples of $mH^2/\ln^{2/3}(e/H)$ and $mH^2$. The upper location follows by taking $h=\lceil\max(A,3B)mH^2\rceil$. This onset is much earlier than $q$.

For the first line we can use $H$ itself in (2). This does not presume that the lift realizes the minimum defining $\gamma$. Indeed $H\gg1/\ln^3(2n)$ on the chosen sequence, and the norm bound $d_0\ln(2h)+mH=o(n)$ gives equality of the return counts with and without shared indices at the prime and the unit throughout $h\le m$. At the unit the [signed series estimate (1) with multiplicity one](../2026-12-19/a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#the-uniform-bound) gives
$\ln Z_{[0,m)}(t/2)\ll mt^3/H$ for $0<t\le a_1 H/\ln^{1/3}(e/H)$, with a sufficiently small absolute $a_1$. Here $Z$ sums $(t/2)^{|\mathrm{supp}|}$ over the signed zero words. The [quadratic moment argument](../2026-12-19/gaussian-deviations-on-arbitrary-masks-of-powers.md#the-coefficient-of-the-quadratic-term) applies directly to the character torus, since doubling preserves Haar probability there. Specifically, use that signed estimate for the average of $\prod_i(1+t\Re z_i)$ and use Hölder with exponents $1+t$ and $1+1/t$ for the second harmonic exactly as in that argument. Thus (3) holds at the unit with $H$ in place of $\gamma$, and (2) at $\epsilon=1$ gives the first line after decreasing $a$.

### A lower bound from restricting to a shorter interval

Here is the converse estimate. Let $A mH^2\le h\le mH$ and put $\rho=h/(mH)$. Restrict both lists to the first $w=\lfloor h/H\rfloor$ sites. One such list has at most $(10h)^{d_0}e^{wH}$ sums by [packing the conjugate readings](halving-a-cayley-return-by-exchanging-two-prefixes.md#the-first-crossing-at-all-lengths), also after reduction. Therefore

~~~math
      M_h=A_h/m^{2h}\ge (w/m)^{2h} (10h)^{-d_0}e^{-wH}.
~~~

Since $d_0\ln(10h)=o(mH^2)$ uniformly, the real variable $V$ with the free angle in the [coefficient identity (4)](how-rare-are-disjoint-lists-in-an-equal-sum.md#a-finite-lower-tail-bound-for-an-arbitrary-list) satisfies

~~~math
    \mathbb E V^{2h}=\binom{2h}h 4^{-h}M_h\ge(c_1\rho)^{2h},
         \qquad
    \frac{A_h}{(h!)^2}\ge(c_1/H)^{2h}                               \tag{5}
~~~

with an absolute $c_1>0$. In this normalization the disjoint count uses $[t^{2h}]P_1(t)$ from that identity.

Take a large absolute $K$ and a small absolute $v>0$. On $V<v\rho$ the coefficient circle of radius $KH$ and the [log coefficient bound (5)](how-rare-are-disjoint-lists-in-an-equal-sum.md#coefficients-away-from-a-small-mean) give

~~~math
            |[t^{2h}]P_1(t)|
              \le (KH)^{-2h}\exp(2Kvh+C_4 K^2mH^2).
~~~

By (5) this is at most $e^{-2h}A_h/(h!)^2$, taking $K$ large, then $v$ small and finally $A$ sufficiently large. The contribution of this region under the $V^{2h}$ weight is also at most $e^{-2h}$ by taking $v$ small enough.

On $V\ge v\rho$ the two small parameters in the [coefficient expansion (6)](how-rare-are-disjoint-lists-in-an-equal-sum.md#coefficients-away-from-a-small-mean) are at most $H/v$ and $1/(v^2 A)$. Hence the coefficient is positive and its ratio to $(2mV)^{2h}/(2h)!$ is at least

~~~math
            \exp(-C_5 h^2/(m v^2\rho^2))
                     =\exp(-C_5 mH^2/v^2).
~~~

Increasing $A$ further if needed, the subtracted error $e^{-2h}$ is negligible. Averaging proves the second line of (4).

## One shorter length is enough

Fix **any** function $w(t)$ for $t\ge1$ with $w(t)\ge1$, $w(t)\to\infty$ and $w(t)=o(t)$. It may grow arbitrarily slowly. At every sufficiently large eligible input compute $q$ as above. It is at most $m$ since $M_m\ge 1/p$ and $\ln p\le (2m+1)\ln2$, whereas $(2m)!/(2m)^{2m}=\exp(-2m+O(\ln m))$.

Uniform exponential growth is equivalent to the existence of constants $\delta,c>0$ such that for every sufficiently large eligible input, at the **single length**

~~~math
          h=\min\left\{\lfloor\delta m\rfloor,
                   \left\lceil\frac{q^2}{m}w(m/q)\right\rceil\right\},
            \qquad \Pr(L=0)\le e^{-ch}.                              \tag{6}
~~~

Under uniform growth this follows from the [whole sparse range test](how-rare-are-disjoint-lists-in-an-equal-sum.md#a-test-on-the-entire-sparse-range). Conversely on the failure sequence $q\sim mH/2$, so $h/(mH^2)\to\infty$ and $h/(mH)\to0$. The second line of (4) gives $\ln\Pr(L=0)=o(h)$, contradicting (6).

For example one can take $w(t)=\ln\ln(e^e t)$. The remaining estimate is exponential suppression at that length. The first line of (4) reaches a smaller length by a factor of order $\ln^{2/3}(m/q)w(m/q)$ on the sequence that must be excluded.
