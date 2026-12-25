# A power gain for dense blocks and a spacing law for sparse ones

## A bound using every gap at once

Let $p$ be an odd prime of bit length $n$ and let $x$ have multiplicative order at least $n$ modulo $p$. Assume distinct readings on the first $m$ powers for digits $0,\ldots,m^4$, where $m\ge2$. Take any nonempty set $I$ of sites in $[0,n)$. Write

~~~math
        A_I=-\ln\max_y\Pr\left(\sum_{i\in I} B_i x^i=y\right),
              \qquad S_I=\ln\left|\sum_{i\in I}\{0,x^i\}\right|
~~~

for independent fair bits $B_i$. For integer $m\le W\le n$ put

~~~math
        R(W)=m(W/m)^{1/4}\ln^{3/4}(2W/m).
~~~

**Theorem.** For each nonempty $J\subseteq I$ list its sites in increasing order $j_1,\ldots,j_k$. Then

~~~math
     \boxed{\displaystyle
       S_I\ge A_I\gg
       \max_{m\le W\le n}
         \frac{k\,R(W)}{W+\sum_{i\lt k}\min(W,j_{i+1}-j_i)} .}           \tag{1}
~~~

One can take the maximum over $J$ as well. All implied constants are absolute. In particular on every nonempty selection in an interval of $tm$ sites, for integer $t\ge1$ with $tm\le n$,

~~~math
                    \frac{A_I}{|I|}\gg
                         \left(\frac{\ln(2t)}t\right)^{3/4}.          \tag{2}
~~~

On $t$ consecutive whole blocks of length $m$ the log number of sums is thus at least a constant times $m t^{1/4}\ln^{3/4}(2t)$. This grows faster than $m\ln(1+t)$ even with a fixed constant in front of the latter. The [bound for arbitrarily placed blocks](an-exponential-surplus-for-disjoint-intervals-of-powers.md#a-uniform-gain-in-the-block-length) does not require any upper bound on their span.

For the full $n$ sites let $m$ be one less than the first length $l$ admitting a collision for the digits $0,\ldots,l^4$. Then (2) with $t=n/m$ real holds as well, by taking $W=n$ in (1). The factor in (2) still tends to zero, since $(1+m^4)^m\le p$. This estimate leaves open the uniform exponential lower bound.

## Power growth at one width

Write $S(W)$ for the log count at the first $W$ powers and $\sigma=S(W)/W$. We use the [degree estimate (1) for two strides](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients). If $\sigma$ is sufficiently small, its hypotheses hold since $p>2^{W-1}$ and the order is at least $W$. There is a nontorsion algebraic unit $\alpha$ reducing to $x$, with log Mahler measure at most $\sigma$ and degree $d$ satisfying

~~~math
              d\ln(1/\sigma)\ll \sigma^{1/3}(2S(W)-S(2W))
                                   \le W\sigma^{4/3}.                \tag{3}
~~~

There is no requirement that $2W\le n$. For the same $W$ the stronger left-to-right comparison with $\sigma^{1/3}(S(W)-S_W(x^q)/q)$ holds for any integer $q\ge2$ up to an absolute factor, where $S_W(x^q)$ is the log count at the indicated multiplier.

The digit readings at $\alpha$ on the first $m$ positions are distinct since they remain distinct at $x$. At an embedding $z$ of $\alpha$ their moduli are at most $m^5\max(1,|z|)^m$. Partition the real coordinates and the two real coordinates at one embedding per complex pair into intervals of length $1/2$. A box holds at most one reading by the nonzero integer norm of the difference of two distinct algebraic integers. Thus

~~~math
                 (1+m^4)^m\le (C m^5)^d e^{m\sigma},
~~~

and $d\gg m$. Combining with (3) gives $(W/m)\sigma^{4/3}\gg\ln(1/\sigma)$. Put $u=W/m$. For large $u$ either $\sigma\ge u^{-1/2}$ or $\ln(1/\sigma)\ge\tfrac12\ln u$, in both cases giving $S(W)\gg R(W)$. Bounded $u$ follows just by the first $m$ binary digits. If $\sigma$ exceeds the fixed smallness cutoff, $R(W)\ll W$ suffices.

This also shows that if $S(W)\le K R(W)$ with $u\to\infty$ and fixed $K$, then both $2S(W)-S(2W)$ and $S(W)-S_W(x^q)/q$ for **every** $q\ge2$ are $\gg_K S(W)$. Indeed the lower bound $m\sigma^{-1/3}\ln(1/\sigma)$ from (3) is then $\gg_K R(W)$.

## Covering one list of powers by another

For nonzero weights $B$ in $\mathbb F_p$, identified here with a finite set, let $\mathcal H(B)$ be the Shannon entropy of their fair binary sum. It is submodular. The increment from a fresh weight is the information about its bit in the enlarged sum, and adding independent noise from more weights can only decrease that information. In any given order of $B$, the entropy of a subset is therefore at least the sum of the full-list increments on its indices. For every set the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives

~~~math
                \ln|\mathrm{supp}|\le96 A\le96\mathcal H,
                 \qquad \mathcal H\le\ln|\mathrm{supp}|,
~~~

with $A$ the negative log largest atom. Both $A$ and $\mathcal H$ are nondecreasing when further independent bits are added.

For any two nonempty weight sets $B,C$, consider $B\cap z C$ over the distinct ratios $z\in B/C$. Each element of $B$ occurs exactly $|C|$ times. Since scaling preserves entropy, summing the increments gives

~~~math
                       |C|\mathcal H(B)
                                   \le |B/C|\mathcal H(C).           \tag{4}
~~~

Take $B$ to be the first $W$ powers, $C$ the powers on $J$. The ratios are indexed by $[0,W)-J$. As a union of intervals of integer positions this has size $W+\sum_{i<k}\min(W,j_{i+1}-j_i)$. Reduction modulo the order can only improve the estimate. The bound $S(W)\gg R(W)$ and the comparison above prove (1). For (2) the denominator with $J=I$ and $W=tm$ is at most $2W$.

The ratio formulation also allows a test at a **different** multiplier $y$ of order at least $W$. If its first $b\le W$ powers are injective for digits $0,\ldots,b^4$ with $b\ge2$, apply the same proof to $B$ at $y$ with $b$ in place of $m$. Only the number of distinct ratios between the two lists is needed.

## How small counts constrain the gaps

Let $I$ now be the union of $t$ disjoint intervals of length $m$ with starts $a_1<\cdots<a_t$, and assume

~~~math
                           S_I\le K m\ln(1+t)                        \tag{5}
~~~

for fixed $K\ge1$. For any $k$ of the starts, write their successive spacings divided by $m$ as $g_1,\ldots,g_{k-1}$. Apply (1) to their whole blocks with $W=um$. As the denominator is $W+m-1+\sum_{i<k}\min(W+m-1,mg_i)$, for all integers $1\le u\le n/m$,

~~~math
             u+\sum_{i\lt k}\min(u,g_i)
                  \gg_K \frac{k}{\ln(1+t)}u^{1/4}\ln^{3/4}(2u).       \tag{6}
~~~

In particular if these $k$ starts fit in an interval of $um$ positions, using its span including the final block gives

~~~math
              k\ll_K \ln(1+t)
                          \left(\frac{u}{\ln(2u)}\right)^{3/4},
                           \qquad u\ge1 .                           \tag{7}
~~~

Here the actual span is at most $(u+1)m$ and at most $n$, so one can use its integer length directly in (1).

For $k/\ln(1+t)\to\infty$ the span including the final block must consequently be at least

~~~math
              c_K m\left(\frac{k}{\ln(1+t)}\right)^{4/3}
                                      \ln\frac{k}{\ln(1+t)} .        \tag{8}
~~~

Indeed (7) first forces $u\gg_K(k/\ln(1+t))^{4/3}$, then $\ln(2u)\gg_K\ln(k/\ln(1+t))$. Taking $k=t$ gives a span $\gg_K m t^{4/3}/\ln^{1/3}(2t)$. For equally spaced starts with spacing $q$ this means $q/m\gg_K(t/\ln(2t))^{1/3}$.

There is a simultaneous restriction on the largest gaps. Order the $t-1$ normalized gaps in decreasing order $g_{(1)},\ldots,g_{(t-1)}$. Delete the $h-1$ largest, leaving $h$ strings of consecutive blocks. For $1\le h\le t$ and $t/(h\ln(1+t))$ sufficiently large in terms of $K$,

~~~math
     \boxed{\displaystyle
             h+\sum_{j=h}^{t-1}g_{(j)}
                  \gg_K h\left(\frac{t}{h\ln(1+t)}\right)^{4/3}
                                     \ln\frac{t}{h\ln(1+t)} .}       \tag{9}
~~~

The left side is the sum of the string spans in block units. Strings having at least $t/(2h)$ blocks contain at least half the blocks. Apply (8) on these strings with the log bounded below by a constant times $\ln(t/(h\ln(1+t)))$. The sum of their block counts to the power $4/3$ is at least $(t/2)^{4/3}h^{-1/3}$ by convexity. This proves (9). It rules out accounting for the required span solely by a few exceptional spacings.

For $t\ge(\ln\ln(4tm))^9$ the [concentration theorem](concentration-of-starts-when-the-binary-sum-count-is-small.md#an-inverse-statement-at-every-prime) also gives an upper bound on diameters within a partition into $O_K(\ln(1+t))$ classes. The estimates here apply inside each of those classes. Neither restriction excludes every sparse configuration.
