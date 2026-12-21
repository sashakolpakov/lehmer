# The mask series at primes with small ordinary growth

## The finite group statement

Take a prime $p$ of bit length $n=\lceil\log_2p\rceil$ and $x$ of order at least $n$. Write

~~~math
        Y_m=\#\left\{\sum_{i=0}^{m-1}b_i x^i\bmod p:
                         b_i\in\{0,1\}\right\},\qquad
        g=\frac{\ln Y_n}n,\qquad f(n)=\left(\frac{\ln\ln n}{\ln n}\right)^3 .
~~~

Suppose $n\to\infty$ and $g\le B f(n)$ for any fixed constant $B$. Take $m$ between $C_B n$ and $n/\sqrt g$, for a sufficiently large constant $C_B$. In the special case $g/f(n)\to9/4$ one may take **any** fixed positive lower multiplier in place of $C_B$, in particular $m=n$.

Draw $q$ independent uniform subsets of the first $m$ positions. A signed word $v$ with entries $0,1,-1$ survives if $\sum_{i\in S}v_i x^i=0\bmod p$ on each of these subsets $S$. Let $N_k$ count surviving words with $k$ nonzero entries. If $q\ln Y_m/m\to c\in(0,\infty)$ then for every fixed $z>0$,

~~~math
     \boxed{\displaystyle
       \frac1m\ln\mathbb E\sum_{k=0}^m z^k N_k
                         \longrightarrow (\ln(1+2z)-c)_+.}           \tag{1}
~~~

At $k/m\to u\in[1-e^{-c},1]$ the individual rate is

~~~math
       \frac1m\ln\mathbb E N_k\longrightarrow J(u)-c,\qquad
       J(u)=-u\ln u-(1-u)\ln(1-u)+u\ln2,                             \tag{2}
~~~

with continuous endpoint conventions. In the special case $g/f(n)\to9/4$, even for $k/m\to u\in[0,1-e^{-c})$ we get

~~~math
              \frac1m\ln\mathbb E N_k
                     \longrightarrow u\ln\frac{2}{e^c-1}.           \tag{3}
~~~

For $u=0$ the value in (3) is zero. In this special case $\ln Y_m\sim mg$ throughout the stated range. For example at $m=n$ and $qg\to c$, the positive argument where (1) starts to grow is $(e^c-1)/2$. The formula is conditional on the indicated small counts. It does not prove that such a sequence exists, or that $g$ stays bounded below by a positive constant.

## What the original count forces

Use [the exact lift (1)–(4)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word). The normalized lattice cost $b$ there is between $g/2$ and $48g$. There is a nontorsion unit $\alpha$ reducing to $x$, with degree $d<n$, minimal polynomial $P$ and log measure $0<H\le48g$. We have

~~~math
                        H\asymp_B g\asymp_B f(n),
        \qquad H(\ln d/\ln\ln d)^3=O_B(1).                           \tag{4}
~~~

Indeed $d\to\infty$ by bounded-degree finiteness and the [lower degree bound](a-radial-saving-in-the-powered-discriminant-bound.md) is $H\ge(9/4-o(1)) f(d)$, where $f$ is eventually decreasing.

In particular the lift bound $d\ll n b^{5/4}\ln^{-3/4}(1/b)$ gives $d\ln n=o(n)$. Thus the binary partitions, and hence also all zero tests for signed words, agree through width $n/\sqrt g$ by the same lift. Alternatively a nonzero difference at the unit has absolute norm at most $m^d e^{mH}<p$ for every tested $m$. The [degree-uniform fourth root estimate (1)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) at width $n$ now gives

~~~math
                 ng\gg d^{3/4}n^{1/4}\ln^{3/4}(n/d).
~~~

Since $\ln(n/d)\gg\ln(1/g)\gg\ln\ln n$, this implies

~~~math
     d\ll_B n g^{4/3}/\ln\ln n\ll_B ng/\ln n,\qquad
                      X:=d\ln d\ll_B nH .                            \tag{5}
~~~

At the exceptional limiting coefficient we can strengthen (5). Use $v=\sqrt H$. By the [scalar estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) with auxiliary integer $\lfloor1/H\rfloor$, applied at the unit,

~~~math
                      ng\ge (1-o(1)) C_v(n)\ge(1-o(1))nH .
~~~

Indeed the peak is bounded above by the integral of the absolute binary characteristic function, with each factor at most $\exp(-(1-\cos y)/4)$ in radians. For the last inequality orthogonalize each trial lattice in increasing order of leading position and apply Jensen at the leading coefficient. If $g/f(n)\to9/4$, we get $H\sim g$, $\ln d\sim\ln n$ and $H/f(d)\to9/4$ by (4) and the lower degree bound.

Choose a sufficiently small fixed $\delta>0$ so $w=\lceil\delta X/H\rceil\le n$ by (5). The [short interval formula (7)](the-binary-generating-function-at-the-lower-degree-bound.md#paying-the-same-excess-on-short-intervals), with its [extension to all such units](the-binary-generating-function-at-the-lower-degree-bound.md#dropping-the-degree-record-hypothesis), gives $C_v(w)=wH+X/2+o(X)$. Each subsequent position costs at least $H$ by the extreme-coordinate estimate there. Consequently

~~~math
          ng\ge (1-o(1))(nH+X/2+o(X)).
~~~

Since $g\sim H$, we conclude

~~~math
        \boxed{\displaystyle d\ln n=o(nH)
                  \quad\text{when }g/f(n)\to9/4.}                    \tag{6}
~~~

This is what permits the original width in (1) and the exact coefficient recovery in (3).

## The two width regimes

Pass to subsequences on which $mH/X$ has a limit, finite or infinite. The following analysis works along every such subsequence.

If $mH/X\to\infty$, then $d\ln(3m)=o(mH)$. For $d\ge\sqrt m$ this follows directly, and for $d<\sqrt m$ use $H\gg_B f(n)$ and $m\gg_B n$ with a fixed lower multiplier. We have $\ln Y_m\sim mH$ by the scalar lower estimate above at width $m$ and the embedding bound $\ln Y_m\le mH+O(d\ln(3m))$. Now $qH\to c$. The [long interval calculation (3)](../2026-12-20/the-number-of-random-equations-needed-to-separate-the-powers.md#exact-rates-when-the-single-sum-has-small-growth) at the unit gives (2) and (3) for positive $u$, and the generating function estimate there gives (1). Equivalently (1) follows from those coefficients by retaining a maximizing index and using at most $m+1$ terms. For $k=o(m)$ there are at most $\binom mk 2^k=\exp(o(m))$ candidates. In the first $\lfloor\epsilon m\rfloor$ sites for fixed $\epsilon>0$ choose any $k$ sites. Average the one-mask success probability over fair signs there. This is a collision probability of two binary sums and hence at least $1/Y_{\lfloor\epsilon m\rfloor}$. By Jensen the expected number of signings surviving all masks is at least $2^k Y_{\lfloor\epsilon m\rfloor}^{-q}$. Since $\ln Y_{\lfloor\epsilon m\rfloor}\sim \epsilon mH$ in this regime, the lower exponential rate is at least $-\epsilon c$. Let $\epsilon$ decrease to zero. By (6) this regime always applies when $g/f(n)\to9/4$, including $m=n$.

In the remaining case let $mH/X\to a<\infty$. Choose $C_B$ large enough in terms of (4) and (5) that $a$ exceeds the threshold in [the bounded normalized measure theorem](the-mask-threshold-at-bounded-normalized-log-measure.md#removing-both-record-conditions). Work at the algebraic unit. The theorem applies at $m$ with $A=mH/X$ in that proof. To make the rounding precise, all estimates there are uniform when $A$ stays in a compact interval strictly above the threshold. Alternatively, bound the lattice cost and log support at $m$ between their values at $\lceil(a-\epsilon)X/H\rceil$ and $\lceil(a+\epsilon)X/H\rceil$, which differ by at most $2\epsilon X+o(X)$ for the log support and $O_a(\epsilon X)+o(X)$ for the lattice cost, by (1) there. The two fixed-width excesses differ by $o(X)$ by the comparison of widths. Send $\epsilon$ to zero. Thus $C_t(m)=\min(mt,\ln Y_m)+o(X)$ uniformly through $\sqrt H$, and $\ln Y_m\asymp mH$. Applying the same arbitrary-list formula and coefficient bounds as in that theorem proves (1) and (2). This argument does not assert (3) in the finite-ratio case.
