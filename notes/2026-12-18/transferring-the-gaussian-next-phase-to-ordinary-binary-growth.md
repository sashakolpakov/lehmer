# Transferring the Gaussian next phase to ordinary binary growth

Take $p$ prime, $n=\lceil\log_2 p\rceil$, $\ell=\lfloor\ln\ln n\rfloor$ and $x\in\mathbb F_p^\times$ of order at least $n$. Assume two distinct binary words on $1,x,\ldots,x^{\ell-1}$ agree. The full set of distinct ordinary binary sums uses all $n$ positions. Write its size as $Y$ and its rate as $g=(\ln Y)/n$.

Use observation width $m=\lfloor\ln n\rfloor$ and scale $s=(\ln n)^2$. Give $\xi\in\mathbb F_p$ probability proportional to $\prod_{i=0}^{m-2}w_s(\xi x^i/p)$ with $w_s(t)=\sum_{k\in\mathbb Z}e^{-\pi s^2(k+t)^2}$. With centered representatives, let $B$ be the lower median of $s|\langle \xi x^{m-1}/p\rangle|$. Set

```math
 U=\tfrac12\ln(1+\pi B^2/a_0^2),\qquad a_0=\mathrm{erf}^{-1}(1/2),
 \qquad I(u)=\tfrac12[(1+v)\ln(1+v)+(1-v)\ln(1-v)],\quad
 v=\sqrt{1-e^{-2u}} .
```

**Theorem.** On one density-one set of primes, uniformly at every such $x$,

```math
                     I(U)-C\ell^2/\ln n\le g\le\min(U,\ln 2)+C\ell^2/\ln n.                \tag{1}
```

In particular, any fixed positive lower bound on this median forces exponential growth of the original ordinary subset sums. At $B\ge a_0\sqrt{(\tau^2-1)/\pi}$ for the degree-ten benchmark $\tau$, (1) gives $g\ge I(\ln\tau)-o(1)=0.1458784\ldots-o(1)$. If $B\to\infty$, $g\to\ln2$. At the opposite end $g\to0$ if and only if $B\to0$ on these primes. Along every such slow sequence there are absolute constants $C,c>0$ with

```math
                            |g-U|\le C g e^{-c/g}.                        \tag{2}
```

The implication from $B\to0$ to (2) holds at every prime. Independently of the median, at every sufficiently large prime and every tested mark,

```math
                         g\gg\left(\frac{\ln\ln\ell}{\ln\ell}\right)^3 . \tag{3}
```

All the estimates concern multipliers with the stated early collision. A uniform positive lower bound on $B$ for these marks remains open.

## A simultaneous sieve on distinct native endpoints

The short collision selects a unique nontorsion irreducible unit polynomial $P$ with $P(x)=0\bmod p$ among the factors of the nonzero signed collision polynomials on the first $\ell$ sites, after removing monomials. Indeed the trimmed polynomial is monic up to sign with unit constant coefficient. By Parseval and Jensen every factor has degree $d<\ell$ and $H=\ln M(P)\le \frac12\ln\ell$. Distinct factors have nonzero resultant of absolute value at most $2^{\ell^2}\ell^\ell<p$, and a cyclotomic factor would force order at most $2\ell^2<n$. Let $V$ be the number of distinct ordinary sums at a complex root $\alpha$ of $P$ through the same full width $n$. [Short relation and its unique factor](the-gaussian-law-of-the-next-prime-field-phase-and-the-first-drop.md#identifying-the-relation-lattice)

Fix a dyad $X<p\le2X$, let $N=\lceil\log_2(2X)\rceil$, and $L=\lfloor\ln\ln N\rfloor$. There are at most two widths $n$ and $O(L3^L)$ polynomials on the resulting lists. For each width and polynomial, select one binary representative for each of its $V$ native endpoints. For each marked root let $J_{p,x}$ be the number of ordered pairs of **distinct** representatives coalescing at $x$, divided by $V^2$. For a fixed pair with difference $F$, its nonzero integral norm $N_{\mathbb Q(\alpha)/\mathbb Q}(F(\alpha))$ has log absolute value at most $d\ln n+(n-1)H$. It has $O(\ln(2L))$ different prime divisors in the dyad. Each prime supports at most $d$ roots. Summing these pair incidences after dividing by $V^2$, then over the lists, gives

```math
                  \sum_{P,n}\ \sum_{p,x}J_{p,x}\ll L^2 3^L\ln(2L)=:O(S).
```

For any $A\ge1$, outside $O(XS/A)$ primes in the dyad every tested root has $J_{p,x}\le A/X$. The pair coincidence probability of the uniform distribution on the selected representatives is $1/V+J_{p,x}$. Cauchy–Schwarz and surjectivity therefore give

```math
            (1/V+A/X)^{-1}\le Y\le V,\qquad
                 0\le\ln V-\ln Y\le\ln(1+VA/X).                        \tag{4}
```

Also, if $Y\le \frac12\sqrt{X/A}$ and $A=o(X)$, then $V\le Y/(1-YA/X)<\sqrt{X/A}$ for large $X$. Any pair coalescing would give $J_{p,x}\ge2/V^2>A/X$. Thus **the entire binary equality partition at width $n$ agrees with the native one** throughout this range.

Take $A=N^2(\ln N)^4$. The exceptional fraction of primes in the dyad is $O(S/[N(\ln N)^4])$ by the prime number theorem. These fractions are summable over $X=2^j$, since $S=(\ln N)^{\ln3+o(1)}$. As $V\le 2^n\le4X$, (4) gives $\ln Y=\ln V+O(\ln n)$ throughout the retained set. For the square-root conclusion by itself one can instead take $A=N(\ln N)^2$, still giving density one. Then any failure of full partition equality implies $Y\gg\sqrt{p/\ln p}/\ln\ln p$. No height bound beyond the one supplied by the short collision enters this count.

## Reading the finite-field rate

At native width $j$ the binary support has log size at least $j I(H)$. For $H\to0$ the sharper lower bound is $j H(1-Ce^{-c/H})$. Both are uniform in $j$ and $P$. For the upper bound the conjugate embedding radii are at most $j\max(1,|\sigma\alpha|)^{j-1}$. Distinct endpoints have nonzero integral norm of their difference. In the box normalized by those radii their sup distance is at least $(j^d e^{(j-1)H})^{-1/d}$. Packing disjoint balls for the sup of the archimedean absolute values, counting both members of each complex pair, gives log size at most $(j-1)H+d\ln(3j)$. [Native lower bound at arbitrary height](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Sharp small-height lower bound](../2026-12-12/the-mahler-exponent-of-the-zero-sector-for-adjacent-swaps.md#a-fair-collision-on-independently-retained-sites)

For the median reading use the interval law with $\delta=D_m/D_{m-1}$, where $D_j$ is the covolume of the coefficient lattice of length-$`j`$ multiples of $P$. At $m=\lfloor\ln n\rfloor$ its proof gives, uniformly for $0\le b\le C_0\sqrt\ell$ for each fixed $C_0$,

```math
  \Pr(s|\langle\xi x^{m-1}/p\rangle|\le b)
     =\mathrm{erf}\!\left(b\sqrt{\pi/(\delta^2-1)}\right)
                +O(e^{-c(\ln n)^2}),\qquad
       0\le\ln\delta-H\ll \ell^2/\ln n.                                 \tag{5}
```

Here the finite prediction error is at most $[(d-1)H+(d/2)\ln m]/(m-d)$. For the interval estimate the norm cutoff now costs $`d\ln(\sqrt m\,sn+e^{(\ln n)^2})+mH=o(\ln p)`$. The Poisson error for the shifted basis is at most $(\sum_{z\in\mathbb Z}e^{-\pi s^2z^2/(4^\ell\ell)})^m-1=O(e^{-(\ln n)^2})$. The tails past radius $sn$ and circular wrapping have the same negligible bounds as before. Finally the log density bound needed for the interval comparison is $O(\ln s + mH+d\ln m)=o((\ln n)^2)$ by the integer Gram bound. These estimates justify the increased width. Since $\delta\le(1+o(1))\sqrt\ell$, evaluating (5) at $(1\pm e^{-c'(\ln n)^2})a_0\sqrt{(\delta^2-1)/\pi}$ brackets the median when $c'>0$ is small enough. The derivative of $\mathrm{erf}$ at $a_0$ is positive. Consequently $|U-H|\ll \ell^2/\ln n$. [Gaussian interval estimate and prediction bound](the-gaussian-law-of-the-next-prime-field-phase-and-the-first-drop.md#an-interval-comparison-at-a-single-prime)

The function $I$ is increasing, is asymptotic to $u$ at zero and tends to $\ln2$ at infinity. Its derivative for $u>0$ equals $`(1-v^2)\mathrm{arctanh}(v)/v\le1`$ by integrating $1/(1-t^2)$ up to $v$. Combining the native bounds at $j=n$, (4), and (5) proves (1). If $g\to0$ on the retained primes, (1) forces $U,H\to0$. Conversely if $U\to0$, then $H\to0$, and at **every** such mark the full binary partition lifts by $d\ln n+(n-1)H<\ln p$. At these marks the two native estimates give $H(1-Ce^{-c/H})\le g\le H+O(d\ln n/n)$. Voutier gives $H>2/(\ln(3d))^3$. Thus $d\ln n/n$ and $\ell^2/\ln n$ are both $o(H e^{-c/H})$ for any fixed $c>0$. This proves (2). [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

For (3), take the integer prefix width
```math
        t=\min\{n,\ 1+\lfloor(\ln p-d\ln n-1)/H\rfloor\}.
```
It is positive for large $n$ and $(t-1)H+d\ln t<\ln p$, so the complete prefix partition lifts by the same norm bound at every prime. Consequently $g\ge(t/n)I(H)\gg\min(1,1/H)\min(1,H)$. For $H\ge1$ this is $\gg1/\ln(2\ell)$, since $H\le\frac12\ln\ell$. For $H\le1$ use Voutier's stronger $H>\frac14(\ln\ln d/\ln d)^3$ and eventual decrease of this expression with $d$. Bounded degrees have an absolute positive minimum. This proves (3). [Voutier's degree estimate](https://arxiv.org/pdf/1211.3110#page=3)
