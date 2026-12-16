# The first translated reciprocal hits for a varying algebraic source

Put $n=\lceil\log_2p\rceil$ for an odd prime $p$. Let $S_j(x)$ be the binary subset sums of the first $j$ powers starting at $1$ of an element $x\in\mathbb F_p^\times$ of order at least $n$. Put $Y=|S_n(x)|$, $g=(\ln Y)/n$, $v=\ln(1/g)$, and
~~~math
 I_j=\max_b\#\{z\in S_n(x)\setminus\{0\}:1/z\in b+S_j(x)\}.
~~~
For $0<\eta<1$ write $m_\eta^*=\min\{j:I_j\ge Y^\eta\}$ whenever this minimum exists.

On a single set of primes of relative density one, every sufficiently slow eligible mark has a nontorsion unit source $P(x)=0\pmod p$. Write $\alpha$ for a root of $P$, $d=\deg P$, $H=\ln M(P)$, and $K_j=|S_j(\alpha)|$ for its native binary count. Its limiting growth rate is $s=\inf_{j\ge1}(\ln K_j)/j$. There are absolute $A,B>0$ such that, simultaneously for every $0<\eta<1$ with $1-\eta\ge A g/v$,
~~~math
 m_\eta^*\le
 \left\lceil\frac{\ln p-(1-\eta)\ln Y+B}{s}\right\rceil .             \tag{1}
~~~
In particular this finds $Y^{1-A g/v}$ original reciprocal endpoints in one translate, with an explicit upper bound on the width. The source may change at every prime.

For every fixed $0<\eta<1$, along any such sequence with $g\to0$ and $d\ln n=o(n)$ the first hitting width satisfies
~~~math
                       \frac{H m_\eta^*}{\ln p}\longrightarrow1 .       \tag{2}
~~~
The degree condition follows already from the measured data if $g=o(\ln\ln n/\ln n)$. The proof of (2) also works for variable $\eta$ satisfying (1) and bounded away from zero. Neither estimate gives a constant upper bound for $m_{1/2}^*/n$ as the source measure tends to zero. [Earlier reciprocal-width bounds and the positive-gap criterion](how-many-ordinary-endpoints-can-factor-a-power-after-two-translations.md#allowing-the-long-word-one-arbitrary-translation)

## One sieve for all sources and widths

Work on $X=2^{n-1}<p<2X$. The measured inverse gives $H\ll g$, $d\ll ng/v$, and $\ln K_n\le n(g+Ce^{-c/g})$. For each bin $t/2<g\le t$ in a dyadic partition of the sufficiently small rates, its possible polynomials belong to a list of size $\exp(Cnt^2/\ln(1/t))$. Each polynomial, monic with unit constant coefficient, has degree at most $n$. We may restrict that bin's list to $K_n\le\exp(n(t+Ce^{-c/t}))$. By taking the initial upper cutoff small, the total number of prime divisors of the nonzero norms of all short endpoint differences on these lists is $O(X^{1/2})$ for large $n$. Indeed there are at most $K_n^2$ differences per label, and each norm has logarithm $O(d\ln(2n)+nH)$. Thus $Y=K_n$ for all retained marks. [Measured inverse, list bound (3) and native fiber bound (4)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

Use only bins meeting $g\gg(\ln n)^{-3}$, as follows from the preceding $H\ll g$, $d\le n$ and Voutier's bound on nontorsion units. This also gives $H\gg(\ln n)^{-3}$. There are $O(\ln n)$ bins, and $nt^2/\ln(1/t)\gg\ln n$ uniformly in them. Put
~~~math
               E_t=\exp(C_1nt^2/\ln(1/t))
~~~
with $C_1$ sufficiently large to dominate the list cost and all polynomial factors below. On the chosen bin $\ln E_t\le C_2ng^2/v$. Submultiplicativity gives $K_j\ge e^{sj}$ and the native measure estimates give $H(1-Ce^{-c/H})\le s\le H$ for small $H$. In particular all widths in (1) are at most $n^2$ eventually. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4) · [Native support estimates](../2026-12-15/how-many-distinct-subset-sums-survive-at-the-predicted-covering-width.md#the-unconditional-rate-on-the-passing-set)

At every $j\le n^2$ and for each power of two $L\le\min(K_j,2X)$ choose $L$ distinct native endpoints. For a scalar root modulo $p$, count unordered pairs of their reductions that coincide. The sum of the counts over dyadic primes and scalar roots is $L^2 n^{O(1)}$ at most. Each pair gives a nonzero algebraic norm of logarithm $O(d\ln(2j)+jH)$, each prime counted divides that norm, and there are at most $d$ scalar roots per prime. Discard primes with more than $L$ collisions at some root for one such choice with $L\le X/E_t$. This costs at most $X n^{O(1)}/E_t$ primes per label, including the polynomially many widths and powers of two. On the remaining primes, Cauchy–Schwarz gives $|S_j(x)|\ge L/3$ for every such choice. The bins and labels together cost $o(X/\ln X)$, giving relative density one after summing the dyads.

Given $\eta$ in (1), take $L$ to be the least power of two at least $12pY^{\eta-1}$. For $A$ sufficiently large, $L\le X/E_t$ since $(1-\eta)\ln Y\ge A ng^2/v$. Take $j=\lceil(\ln L)/s\rceil$, so $K_j\ge L$. Averaging the translate gives $I_j\ge(Y-1)|S_j(x)|/p\ge Y^\eta$. Since $L<24pY^{\eta-1}$ this proves (1) with $B=\ln24$.

## Counting pairs with different lifted centers

Write $D_j=|S_j(\alpha)-S_j(\alpha)|$. At each $j\le n^2$ count ordered triples $(z_0,z,u)$ of two nonzero short native endpoints and one native long difference such that the nonzero algebraic integer
~~~math
                        z_0-z-z_0 z u
~~~
vanishes at the reduction root. For fixed $P,j$, the sum of the counts over dyadic primes and scalar roots is at most $Y^2D_j n^{O(1)}$, using $Y=K_n$ on the retained set. Indeed the logarithm of each nonzero norm is $O(d\ln(2nj)+(2n+j)H)$. Discard primes where any root has more than $Y^2D_j E_t/X$ such triples. The same bin and label count keeps relative density one, simultaneously for every $j\le n^2$.

At a maximizing translate choose one native lift $w$ for each matched long word, using one lift for each long value. The nonzero short lifts $z$ are unique. Partition these matched points by their native center $b'=1/z-w$. Each part has at most $U=Y^{O(\ln(v)/v^{1/5})}$ members. In fact for fixed $b'$ all $z$ lie in one coset of the units: at a finite place where $b'$ is integral, $z$ and $w+b'$ are integral and have product one. Where $b'$ is nonintegral, $w$ is integral, so the valuation of $z$ is fixed. Apply the short-set bound for a coset of a rank-at-most-$d-1$ group to the short endpoints, with $d/\ln Y\ll1/v$. [Unit-coset inequality (2)](how-many-ordinary-endpoints-can-factor-a-power-after-two-translations.md#an-additive-bound-for-one-coset-of-units)

Ordered pairs from different parts give distinct triples counted in the sieve, using $u=w-w_0$. Their number is at least $I_j(I_j-U)$. Consequently on the retained prime set
~~~math
              I_j\le U+Y\sqrt{D_j E_t/X},\qquad j\le n^2 .             \tag{3}
~~~
In particular at $j=m_\eta^*$ with $\eta$ bounded below and $g\to0$, (1) and (3) imply $\ln D_j\ge\ln p-2(1-\eta)\ln Y-O(ng^2/v+1)$. A native difference has digits in $[-1,1]$. Its conjugate moduli are bounded by $j\max(1,|\sigma\alpha|)^{j-1}$. Partition the real coordinates and both real coordinates of each complex place into intervals of length $1/2$. Two endpoints in the same cell would have all conjugate differences of modulus less than one, contrary to their nonzero integral norm. Thus $D_j\le(Cj)^d e^{jH}$. Since $j\le n^2$, $d\ln n=o(n)$ and $\ln Y=ng=o(n)$, we obtain $jH\ge(1-o(1))\ln p$. The opposite inequality follows from (1) and $s/H\to1$. This proves (2). Finally, $d\ll ng/v$ implies $d\ln n=o(n)$ whenever $g=o(\ln\ln n/\ln n)$.

The lower half of (2) holds at **every prime** under the same small-degree condition. For $j\ge1$ the absolute value of each conjugate of $z_0-z-z_0zu$ is at most $3n^2j\max(1,|\sigma\alpha|)^{2n+j}$. Therefore if
~~~math
                   (2n+j)H+d\ln(3n^2j)<\ln p,
~~~
any vanishing reduction in the pair test is a native equality. The corresponding short endpoint differences lift as well, since their conjugate bounds are smaller. Every matching pair then belongs to the same native center class, and $I_j\le U$. For any fixed $\epsilon>0$ take $j=\lfloor(1-\epsilon)(\ln p)/H\rfloor$. If $g\to0$ and $d\ln n=o(n)$ this satisfies the displayed strict inequality at every sufficiently large prime, using $H\ll g$ and $H\gg(\ln n)^{-3}$. Hence $\liminf Hm_\eta^*/\ln p\ge1$ for every such sequence, without any prime exclusions.
