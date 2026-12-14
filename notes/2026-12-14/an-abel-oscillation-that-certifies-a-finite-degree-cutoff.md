# An Abel oscillation that certifies a finite degree cutoff

There is a quantitative alternative to finding a recurrence in the degree. Each marked degree contributes exactly $1/4$ to a difference of two Abel sums on the positive radius at its own scale. On an arc away from that radius the terms can cancel. Nevertheless, a sufficiently small *integral* on just one arc of fixed length at each dyadic scale gives a computable degree cutoff. The arc may move with the scale. All evaluations take place inside the unit disk.

## The generating function in the degree

At degree $d=2j\ge8$ use the finite list of monic reciprocal irreducible integer polynomials with constant coefficient one, coefficients of magnitude at most $2^{d+1}$, and no root-of-unity quotient of distinct roots. Let $R(P)$ be the ratio of the Gram determinants of the first $d^2$ and $d^2-1$ shifts of $P$ in the coefficient inner product. Define $B_n$ as the least nonnegative integer budget through degrees $8,10,\ldots,2n$. A nonempty list requires a positive budget $m$ with $R(P)\ge1+1/m$ throughout that list. Take $B_n=0$ when all the lists are empty, including $0\le n<4$. The determinant bound and Voutier's inequality give

~~~math
0\le B_n\le U(n)=\left\lceil16(\log(2n))^3\right\rceil
\qquad(n\ge4).
~~~

Every $B_n$ is exactly computable. A bounded budget gives a single positive margin in every degree. [Finite determinant lists and Voutier bound](what-is-finite-in-the-determinant-gap.md) · [Reduction to the full problem](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

Write $L_n=\lfloor\log_2(1+B_n)\rfloor$, let $e_n=1$ if $L_n>L_{n-1}$ and $e_n=0$ otherwise, and form

~~~math
 F(z)=\sum_{j\ge1}e_j z^j,\qquad r_n=2^{-1/n},\qquad
 D_n(\theta)=F(r_n e^{i\theta})-F(r_n^2 e^{i\theta}).
~~~

The number of marked indices $j\le n$ with $e_j=1$ is at most $L_n$, even when one index crosses multiple levels. All logarithms without a base are natural.

## The cutoff theorem

Fix an angular length $0<w\le1$ in radians. There is an explicit $\kappa(w)>0$ given below. Suppose one proves that, for every power of two $m\ge N_0$, with $N_0\ge4$, some arc $I_m$ of length $w$ satisfies

~~~math
                   \int_{I_m}|D_m(\theta)|\,d\theta\le \kappa(w)/2.
~~~

Set $A=2w\log(2)/\kappa(w)$ and $\gamma=\log_2(1+A)$. Choose an integer $D\ge N_0$ such that

~~~math
       \log D>3\gamma,\qquad
       D>N_0^2\big(130(\log D)^3\big)^\gamma .
~~~

Doubling eventually finds such a $D$. There are **no marked indices above $D$**. Computing the determinant lists only through degree $2D$ gives a certified margin for all degrees, namely $1/\max(1,2^{L_D+1}-2)$. The conclusion controls every later budget even if its integer value increases within the last level.

Qualitatively, boundedness of the degree budgets is equivalent to the existence of fixed-width arcs on which these integrals tend to zero along the dyadic scales. Indeed, bounded budgets make $F$ a polynomial, for which $D_n$ tends uniformly to zero. In the other direction, convergence suffices to cross the stated constant threshold. Computing a cutoff by the displayed rule requires a certified starting index. An estimate establishing that threshold for the unrestricted determinant lists remains open.

## A lower bound for the part starting at a marked index

At a marked $n$, the coefficient of $e^{in\theta}$ in $D_n$ is $r_n^n(1-r_n^n)=1/4$. For the dyadic test take the least power of two $m\ge n$. At index $n$ the coefficient of $D_m$ is $t(1-t)$ with $t=2^{-n/m}\in[1/2,1/\sqrt2]$, hence it is at least $(\sqrt2-1)/2>1/5$. Split off all indices before $n$ in $D_m$. The rest is $e^{in\theta}H(e^{i\theta})$, where $H(0)\ge1/5$ and every Taylor coefficient has magnitude at most $1/4$ because $0\le t(1-t)\le1/4$. For this fixed $m$ the series extends beyond the unit circle. Every arc $I$ of length $w$ satisfies

~~~math
  \int_I |H(e^{i\theta})|\,d\theta\ge\kappa(w),\qquad
  b=\frac{\sinh(\pi\log(2)/w)}{\sinh(\pi\log(8)/w)},\qquad
  \kappa(w)=\frac{3\pi}{10}\,b\,(1/16)^{1/b}.
~~~

This is a weak explicit version of a classical bounded-coefficient inequality of Borwein and Erdélyi. The proof here gives a constant that can be used directly in the stopping rule. [Borwein and Erdélyi, Corollary 3.6](https://www.cecm.sfu.ca/~pborwein/PAPERS/P133.pdf#page=5)

Rotate $H$ so the arc is centered at angle zero. Use the sector $1/8<|z|<1$, $|\arg z|<w/2$, the point $z_0=1/4$, and the function

~~~math
    g(z)=(1-e^{iw/2}z)(1-e^{-iw/2}z)H(z).
~~~

On the two straight sides $|g|\le1$, since one factor is $1-|z|$ and $|H(z)|\le1/(4(1-|z|))$. The same upper bound on $|g|$ holds on the inner arc of radius $1/8$. At $z_0$, subtracting the absolute tail of $H$ gives $|g(z_0)|\ge(3/4)^2(1/5-1/12)>1/16$.

Let $\omega$ denote harmonic measure from $z_0$ on the sector boundary, and write $h=\omega(I)$. Then $h\ge b$. Indeed the harmonic function

~~~math
  \frac{\sinh(\pi\log(8|z|)/w)}{\sinh(\pi\log(8)/w)}
                     \cos(\pi\arg(z)/w)
~~~

vanishes on the other three sides and is at most one on $I$. On $I$ the measure $d\omega$ is dominated by harmonic measure in the full unit disk, by the maximum principle applied to nonnegative boundary data. The disk Poisson kernel at $1/4$ gives $`d\omega\le 5\,d\theta/(6\pi)`$. Subharmonicity of $\log|g|$ and Jensen's inequality on the outer arc give

~~~math
   \log(1/16)\le \int_I\log|g|\,d\omega
           \le h\log\left(h^{-1}\int_I |g|\,d\omega\right).
~~~

It follows that $`\int_I |g|\,d\omega\ge h(1/16)^{1/h}\ge b(1/16)^{1/b}`$. On $I$ the two extra factors have product of magnitude at most four. Combining this with the density bound proves the stated $\kappa(w)$.

## Why later degrees become finite

At the chosen dyadic scale $m$, the terms preceding a marked $n$ have total absolute value at most $(\log 2)S_{n-1}/m\le(\log 2)S_{n-1}/n$, where $S_t=\sum_{j\le t}j e_j$. This follows from $t(1-t)\le1-t$ at $t=2^{-j/m}$ and $1-2^{-j/m}\le j\log(2)/m$. The arc hypothesis and the lower bound on $H$ force $n\le A S_{n-1}$. Thus each new mark from $N_0$ onward increases $S$ by at most a factor $1+A$. Starting with $S_{N_0-1}\le N_0^2$, any marked $n\ge N_0$ must satisfy

~~~math
 n\le S_n\le N_0^2(1+A)^{L_n}
      \le N_0^2(1+U(n))^\gamma
      \le N_0^2\big(130(\log n)^3\big)^\gamma .
~~~

The last inequality uses $n\ge4$. The ratio $n/(\log n)^{3\gamma}$ increases for $\log n>3\gamma$, which proves the cutoff. Constancy of $L$ after $D$ gives the asserted integer budget by $1+B_n<2^{L_D+1}$.

## The positive radius and what can already be estimated

For the literal last increase of $B_n$, use the uncompressed series $G(z)=\sum_{j\ge1}(B_j-B_{j-1})z^j$. At every index with $B_n>B_{n-1}$, positivity gives

~~~math
                         G(r_n)-G(r_n^2)\ge1/4 .
~~~

An effective eventual upper bound strictly below $1/4$ therefore cuts off *every* later increase. Along only the dyadic scales, the same conclusion follows from an eventual upper bound strictly below $(\sqrt2-1)/2$, using the least power of two above each increasing index. The arc theorem allows cancellation away from the positive radius and uses the sparser level series $F$.

Each dyadic test itself can be replaced by a finite trigonometric polynomial. Retaining the coefficients through $m^2$ changes $D_m$ by at most $2^{-m}/(2^{1/m}-1)<2m2^{-m}$ uniformly in angle. Thus a bound of $\kappa(w)/4$ for the integral of the finite polynomial implies the stated hypothesis as soon as $2wm2^{-m}\le\kappa(w)/4$. This truncation in the power-series index is unconditional.

There is an unconditional estimate on how frequently a large oscillation can occur. For $n=2^k$, the two radii telescope. Set $N=2^K\ge4$. Positivity, truncation at $N^2$, and a geometric tail bound give

~~~math
 \sum_{k=1}^K\sup_\theta |D_{2^k}(\theta)|
    = F(r_N)-F(1/2)
    \le \log_2(1+U(N^2))+2N2^{-N}=O(\log K).
~~~

Thus, for any fixed positive threshold, only $O(\log K)$ of the first $K$ dyadic scales can exceed it. This leaves room for infinitely many exceptional scales. The following example shows what the degree envelope alone permits. Choose the dyadic indices $n_j=2^{2^{2^j}}$ for $j\ge1$. Give an artificial budget the value $2^j-1$ on $[n_j,n_{j+1})$ and zero before $n_1$. It satisfies $B_n\le U(n)$ and has exactly those marked indices. At $m=n_j$ the earlier terms contribute at most $(\log 2)j n_{j-1}/n_j$, which tends to zero. The later terms contribute at most $2^{-n_{j+1}/n_j}/(1-2^{-n_{j+1}/n_j})$ because the later indices at least double. Consequently $|D_{n_j}(\theta)|$ tends to $1/4$ uniformly in angle. Proving the arc upper bound for the actual determinant budgets requires information beyond their size envelope.
