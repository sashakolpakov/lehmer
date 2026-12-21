# A single arc for the generating function of passing pairs

One can count successful exponents with integer coefficients. The resulting series has a sharp alternative between a rational function and a natural boundary. For the series recording the first appearances it suffices to bound one angular integral along a subsequence. The necessary estimate on that integral remains open.

## The finite coefficients

Fix sufficiently large integers $A,b$. At index $j\ge2$ set

```math
           D=j!,\qquad v=D^{A\lceil\sqrt D\rceil},\qquad
           m=v^2,\qquad \rho=(\ln 2)/b .
```

For each prime $`2^{m-1}\le p<2^m`$, take the set $`W_p`$ of multipliers $x$ of order at least $m$ for which the subset sums on $1,x,\ldots,x^{v-1}$ have at most $2^{v/b}$ distinct values and the differences of binary words with equal sums span a rational space of dimension $v-D$. Form

```math
 \begin{aligned}
 E_j&=\{u\ge2:\ u\in\mathbb Z,\ 2^u\le D,
       \exists p,\ x,y\in W_p\text{ with } y^{2D}=x^{2D\cdot 2^u}\},
 \\ t_j&=|E_j|,\qquad
 s_j=\mathbf 1_{\{E_j\setminus\bigcup_{2\le i\lt j} E_i\ne\varnothing\}},
 \\ T(z)&=\sum_{j\ge2}t_jz^j,\qquad B(z)=\sum_{j\ge2}s_jz^j.
 \end{aligned}                                                        \tag{1}
```

Here $`t_j`$ counts exponents seen at index $j$, and $`s_j`$ is one precisely when some exponent is seen for the first time. A single prime suffices. The two multipliers must be at the same prime.

Write $h$ for the infimum of positive log Mahler measures of nontorsion algebraic units. The [two-multiplier theorem (2)](detecting-the-gap-by-two-passing-multipliers-at-one-prime.md) gives two facts. At all sufficiently large $j$, membership forces $`2^u h<\rho`$ uniformly in $u$. Conversely every fixed $u\ge2$ with $`2^u h<\rho`$ occurs at **every** sufficiently large $j$. In fact the prime average of the number of pairs tends to infinity in this case. Thus we could replace existence in (1) by the mean being at least one half.

There is an unconditional sparsity bound

```math
          t_j\le\left|\bigcup_{2\le i\le j} E_i\right|
                \le 3\log_2 j+O(1),\qquad
          \sum_{i\le j,\ i\ge2}s_i\le 3\log_2 j+O(1).                \tag{2}
```

Indeed each detection at large $i$ gives a degree $i!$ unit $\alpha$ with $`2^uH(\alpha)<\rho`$ by the common norm argument of that theorem. By the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md), or the classical Dobrowolski lower bound,

```math
         H(\alpha)\gg
         \left(\frac{\ln\ln(i!)}{\ln(i!)}\right)^3\gg i^{-3}.
```

Hence all exponents detected through index $j$ lie below $`3\log_2 j+O(1)`$, allowing finitely many initial indices. This bounds the number of first appearances even when several happen together.

## The Abel limit and the natural boundary

There is an extended integer limit

```math
 \boxed{\displaystyle
    \lim_{j\to\infty}t_j
       =\lim_{r\uparrow1}(1-r)T(r)
       =\#\{u\in\mathbb Z:u\ge2,\ 2^u h<\rho\}.}                     \tag{3}
```

When $h>0$ the finite set on the right eventually equals $`E_j`$. When $h=0$ every fixed finite initial segment is eventually included. This proves the first limit and the second follows by the Abelian argument of discarding any fixed initial segment. In particular the arithmetic rules out arbitrarily sparse upward spikes as the only cause of unboundedness.

If $h>0$ then $T$ is a polynomial plus a nonnegative integer multiple of $1/(1-z)$ and $B$ is a polynomial. If $h=0$, then $T$ has radius one by (2) and (3), and

```math
       (1-r)T(r)\longrightarrow\infty,\qquad
       (1-r)^2T(r)\longrightarrow0 .
```

The second limit follows from $`t_j=o(j)`$. Thus $T$ cannot be meromorphic at one. The [Pólya–Carlson theorem](https://eprints.whiterose.ac.uk/id/eprint/104959/1/PolyaCarsonFinal.pdf#page=3) for integer coefficients of radius one now makes the entire unit circle a natural boundary. Analytic continuation across even one point of the circle would suffice for the positive gap.

## An integral on one arc

For any nonempty open arc $I$ of the unit circle, put

```math
         \mathcal I_I(r)=
            \int_{e^{i\theta}\in I}|B(re^{i\theta})|\,
                                     \frac{d\theta}{2\pi}.
```

**Theorem.** At this single fixed threshold,

```math
 \boxed{\begin{aligned}
   h>0\quad &\Longleftrightarrow\quad
       \liminf_{r\uparrow1}\mathcal I_I(r)<\infty
                        \quad\text{for some nonempty open arc } I,
   \\ h=0\quad &\Longrightarrow\quad
       \mathcal I_I(r)\longrightarrow\infty
                        \quad\text{on every such arc}.
 \end{aligned}}                                                       \tag{4}
```

The same equivalence holds with $B(re^{i\theta})$ replaced by the finite sum $`\sum_{2\le j\le N}s_j e^{ij\theta}`$ and $N\to\infty$.

If $h>0$ these bounds follow since $B$ is a polynomial. If $h=0$ infinitely many coefficients $`s_j`$ are one, and by (2) there are arbitrarily long strings of zeros immediately before ones. The [gap theorem of Breuer and Simon, Theorem 1.6](https://web.ma.utexas.edu/mp_arc/c/10/10-29.pdf#page=4) then gives a strong natural boundary. In their terminology this makes $`\sup_{0<r<1}\mathcal I_I(r)`$ infinite for every arc.

Here is the extra step from that supremum to (4). The boundary distribution $U$ with Fourier coefficients $`s_j`$ for $j\ge2$ and zero otherwise is well defined since the coefficients are bounded. Both the radial functions and the finite sums converge to $U$ as distributions, by the rapid decay of the Fourier coefficients of smooth tests. If either family has bounded integrals of its absolute value along a subsequence on $I$, then

```math
               |\langle U,\psi\rangle|\le C\|\psi\|_\infty
                  \qquad(\psi\text{ smooth, supported in } I).
```

Choose a smooth cutoff $\chi$ supported in $I$, equal to one on a neighborhood of a smaller closed arc $J$ with nonempty interior. Then $\chi U$ is a finite measure. Convolution with the probability Poisson kernel $`P_r`$ has uniformly bounded $L^1$ norm on this measure. On $J$ the other summand $`P_r*((1-\chi)U)`$ is uniformly bounded pointwise. Indeed the kernel times $1-\chi$ and each fixed number of its derivatives are uniformly bounded there by separation from the diagonal, and $U$ has finite distribution order. Adding the two terms gives $B(re^{i\theta})$ with a uniformly bounded integral on $J$, contradicting the strong natural boundary. This proves (4) for both families.

## What the available bound gives

By (2) and Parseval, unconditionally,

```math
 \begin{aligned}
   \mathcal I_I(r)
   &\le \left(\frac{|I|}{2\pi}\right)^{1/2}
                \left(\sum_{j\ge2}s_jr^{2j}\right)^{1/2}
   \\ &\ll_I\sqrt{1+\ln(1/(1-r))}.
 \end{aligned}                                                        \tag{5}
```

Here $`|I|`$ is arc length and the last bound follows by summing (2) against geometric weights. The finite sum version is $`O_I(\sqrt{\ln(2N)})`$. In particular every negative Sobolev norm of the boundary series is finite since $`\sum_j s_j j^{-2\epsilon}<\infty`$ for each $\epsilon>0$ by (2). These estimates alone permit infinitely many first appearances. The remaining sufficient bound is $O(1)$ in (4) on just one fixed arc along any unbounded sequence of truncation lengths, or any sequence of radii tending to one. The arc need not contain one.
