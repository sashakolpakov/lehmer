# The first positive dilation in the Eisenstein expansion of the score

For a prime level $\ell$, put $q=e^{2\pi iz}$,
$C_\ell=(\ell-1)/24$ and $E_\ell(z)=(\ell E_2(\ell z)-E_2(z))/24$.
A selector is a sequence $c_m\in\{0,1\}$ supported on positive integers prime to $\ell$, with $c_1=1$. Its score series is
~~~math
 L_c(z)=C_\ell+\sum_{m\ge1}c_m\frac{m q^m}{1-q^m}.
~~~
There is a unique expansion in the nonconstant parts of dilates of this *one* weight-two Eisenstein series, using indices prime to the level:
~~~math
 L_c(z)-C_\ell=\sum_{(n,\ell)=1} n b(n)\big(E_\ell(nz)-C_\ell\big),
 \qquad b(n)=\sum_{k\mid n}\mu(k)c_{n/k}\quad((n,\ell)=1).            \tag{1}
~~~
Set $b(n)=0$ when $\ell\mid n$. Indeed the coefficient multiplying the $m$th Lambert summand is $\sum_{n\mid m}b(n)$ at an eligible $m$. Möbius inversion gives (1), and $|b(n)|\le\tau(n)$ gives normal convergence on compact subsets. The level of each modular dilate divides $\ell n$. At the full selector $b(1)=1$ and all other weights vanish. [Weight-two Eisenstein series and dilations](https://wstein.org/books/modform/modform/eisenstein.html)

Let $W_+$ be the first $n>1$ with $b(n)>0$, with $W_+=\infty$ if there is none. This first positive weight gives information beyond the first change of coefficient, which has negative weight. The following estimates use only the support interval and divisibility.

* For the level-31 parity of the unrestricted score, let $M$ be the first missing eligible index and $a=(17/6)^{1/6}$. At every sufficiently late first drop,
  $3M\le W_+<3aM+12$. The first positive weight is $+1$ at a multiple of six.
* For the odd indices whose score at width $m$ reaches $e^{\lambda m}$, if the height infimum $h$ is unattained and $\lambda\downarrow h$, then $W_+\sim5M$. At all sufficiently close thresholds it occurs at an odd multiple of 15, with weight $+1$.
* For the number of binary subset sums in a prime cyclic group, let $w$ be the first width reaching $p^\delta$, $0<\delta<1$. Use the odd indices strictly below $w$. For $w\ge17$, $W_+$ is **exactly** the least odd multiple of 15 at least $5M$, where $M$ is the least odd integer at least $w$. In particular $5w\le W_+<5w+35$.

## The first positive weight

Here $G_j=\min_P 2^{\deg P}\|P^{[j]}\|_1$ over minimal polynomials of nontorsion units. The roots of $P^{[j]}$ are the powered roots with multiplicity. The level-31 selector is $c_m=(G_{64m^6}/1024)\bmod 2$. At a first drop all its eligible indices below $M$ occur and all $m\ge aM$ are absent. For the ordinary level-two selector $c_m=\mathbf1_{m\ {\rm odd},\ G_m\ge e^{\lambda m}}$, take $h<\lambda\le\ln2$. All eligible $m\ge2M$ are absent. In fact a winning source of degree $d$ and log measure $H$ at $M$ has $M(\lambda-H)>d\ln2$, and $G_j\le4^d e^{jH}$ thereafter. [Parity and transition at level 31](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md) · [Ordinary thresholds](a-fixed-nonreal-mellin-value-for-the-first-drop-at-level-31.md#the-two-arithmetic-applications)

Write $e_m=1-c_m$ at the eligible indices. At $n>1$ prime to $\ell$,
~~~math
                       b(n)=-\sum_{k\mid n}\mu(k)e_{n/k}.               \tag{2}
~~~
Only squarefree $k\le n/M$ contribute. At level 31 and $n<3M$ only $k=1,2$ can contribute. A missing $n/2$ requires $n\ge2M$, where $n$ is already missing, so $b(n)\le0$. For $3M\le n<5M$, the available indices are $1,2,3$, since $\mu(4)=0$. Positivity requires $2\mid n$, $3\mid n$ and both $n/2,n/3$ missing. Indeed at these $n$ the first term of (2) is $-1$. All three indices $n,n/2,n/3$ are missing if $3aM\le n<5M$ and $n$ is an eligible multiple of six. The next such multiple is strictly less than $3aM+12$, since among successive multiples of six at most one is divisible by 31. For large $M$ this is less than $5M$. This proves the first assertion.

At level two the first three squarefree candidate indices are $1,3,5$. For odd $n<5M$ a missing $n/3$ forces $n$ itself to be missing, so $b(n)\le0$. For $5M\le n<7M$, equation (2) gives $b(n)>0$ precisely if $15\mid n$ and $n/3,n/5$ are missing, and then $b(n)=1$. This proves the formula for a strict initial segment since the next odd multiple of 15 lies less than 30 above $5M$. A binary sum count is nondecreasing with width, so its selector is exactly such an initial segment.

For the ordinary score threshold put
~~~math
        T=\min_{P:\,H_P<\lambda}\frac{(\deg P)\ln2}{\lambda-H_P},
        \qquad H_P=\ln M(P).
~~~
If $h$ is unattained and $\lambda\downarrow h$, the odd selector agrees with the full prefix through $T$, has only $o(T)$ surviving indices above $T$, and $M\sim T\to\infty$. Fix $0<\epsilon<1/2$. Among the odd multiples of 15 in $[(5+\epsilon)T,(5+2\epsilon)T]$, at most $o(T)$ have either $n/3$ or $n/5$ surviving, by injectivity of each map. All others have $b(n)=1$. The interval contains $\epsilon T/30+O(1)$ eligible multiples. Taking $\epsilon\downarrow0$ gives $W_+\sim5T$. [Arithmetic estimate on the surviving indices](where-the-odd-index-score-selector-ends-in-a-moving-window.md)

## Signed sums without a congruence filter

In the same ordinary threshold limit, put $B(X)=\sum_{n\le X}b(n)$. There is a universal, continuous, piecewise linear function $K$ such that
~~~math
 \frac{B(vT)-1}{T}\longrightarrow K(v)
       =-\frac12\sum_{\substack{k\le v\\k\ {\rm odd}}}\mu(k)(v/k-1)
       \qquad(v\ge1).                                                   \tag{3}
~~~
Convergence is uniform on compact intervals of $v$. Subtract the full selector, whose dilation weights sum to one for $X\ge1$. For fixed $k\le v$ the number of missing odd indices through $vT/k$ is $\tfrac12(v/k-1)T+O(1)+o(T)$, uniformly where $k\le v$. For $k>v$ no index is missing. Summing (2) proves (3). For a strict odd prefix through $w-1$, one can replace $T$ by $w$ in (3) with error $O(v/w)$, since counting odds in each interval costs $O(1)$.

Although $K(v)=-(v-1)/2$ on $[1,3]$, there are fixed values $v>1$ where $K(v)$ is positive. In fact $K$ is unbounded in both directions. Its Mellin transform for $\Re s>1$ is
~~~math
 \int_1^\infty K(v)v^{-s-1}\,dv
   =\frac{-1}{2s(s-1)(1-2^{-s})\zeta(s)} .
~~~
This follows by absolute summation and integration of each ramp. The continuation is regular along the entire positive real axis, including at $s=1$, and has a nonreal pole of positive real part at any nontrivial zeta zero. Nonvanishing of $\zeta(s)$ for real $0<s<1$ also follows from the alternating zeta series. [Zeros and functional equation of the zeta function](https://dlmf.nist.gov/25.10)

For completeness, if $K$ were bounded above eventually by a constant $A$, the eventually nonnegative function $A-K$ would have a Mellin transform regular along that same positive axis. Its integral would converge throughout $\Re s>0$. Indeed at a positive real abscissa of convergence the Taylor series from a real argument just to its right must be singular at the abscissa. Otherwise one could expand to its left and use monotone convergence for the exponential power series under the integral, after discarding an initial compact interval. This is Landau's argument. Absolute convergence in that half-plane would contradict the nonreal pole, since the transform of $A$ is $A/s$. Replacing $K$ by $-K$ gives the other direction.

Consequently, if the height infimum is zero, the signed sum of the dilation weights exceeds $cT$ at a fixed multiple of $T$ for some absolute $c>0$, and is below $-cT$ at another fixed multiple. The positive excursion persists after cancellation over *all* dilations. It gives a one-sided sufficient estimate for a gap. For example, fix $0<\theta<1$. An upper bound
~~~math
                 B_\lambda(X)\le C\lambda^{-A}X^\theta\quad(X\ge1)
~~~
with fixed finite $A,C>0$ along any sequence $\lambda\downarrow0$ would suffice. Indeed in the gapless case $T$ grows faster than every power of $1/\lambda$, by the degree-height bound for a minimizing source, while (3) gives a positive multiple of $T$ on the left. For a positive gap the full-selector equality gives $B_\lambda(X)=1$ for all sufficiently small $\lambda$ and all $X\ge1$. Establishing an upper bound of this kind from the unrestricted arithmetic scores remains open. [Degree growth at a vanishing threshold](a-fixed-nonreal-mellin-value-for-the-first-drop-at-level-31.md#polynomial-growth-at-thresholds-approaching-one-would-suffice)

## Uniform cancellation past the transition

For every finite odd selector supported through $R$, any $A>0$, and all $X\ge2R$, one has the unconditional bound
~~~math
             |B(X)|/X\ll_A (1+\ln(X/R))^{-A}.
~~~
Indeed $B(X)=\sum_{m\in S} M_o(X/m)$ where $M_o(t)$ sums $\mu(k)$ over odd $k\le t$. The classical zero-free-region bound for the Mertens function $M_0(t)$ gives $|M_0(t)|\ll_D t/(1+\ln t)^D$ for every fixed $D$. The identity $M_o(t)-M_o(t/2)=M_0(t)$ gives the same estimate for $M_o$, by splitting the iterated sum at $2^j=\sqrt t$. Group the $m$ into intervals where $2^j\le X/m<2^{j+1}$. Each has at most $X/2^j$ indices, so its contribution divided by $X$ is $O_D((1+j)^{-D})$. Summing from $j\ge\lfloor\log_2(X/R)\rfloor$ gives the bound. [Mertens function bounds, Lee and Leong](https://arxiv.org/abs/2208.06141)

In particular there is an absolute $\kappa_+>0$ such that, in the unattained-infimum limit above,
~~~math
 \sup_{X\ge1}\frac{B_\lambda(X)-1}{X}
        \longrightarrow \kappa_+=\max_{v\ge1}\frac{K(v)}v.
~~~
For $1\le X\le T$ the numerator is zero. On compact intervals in $v=X/T\ge1$ use (3), and for $v\ge4$ use the uniform cancellation bound with $R=2T$. This also proves $K(v)/v\to0$ at infinity. The nonreal pole argument ensures a strictly positive maximum attained at a finite $v$. In the positive-gap case the supremum is exactly zero at every sufficiently small threshold. Thus the possible loss of cancellation is confined to an interval $T<X<CT$ with an absolute $C$ for any fixed precision, even when the degrees grow without bound. The scale $T$ itself still varies with the arithmetic input.
