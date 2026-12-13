# The number of frequencies that return to two short power windows

Let $P\in\mathbb Z[T]$ be the monic minimal polynomial of an algebraic unit $u$, let $d=\deg P$, and write $H=\log M(P)>0$. Let $p$ be any prime and $x\in\mathbb F_p$ any root of $P$. Given $k\ge0$ and $0<\delta\le1/4$, let $S_k$ consist of the frequencies $h\in\mathbb F_p$ satisfying

```math
 \left\|h x^j/p\right\|\le\delta
 \quad\text{for }j\in[0,d-1]\cup[k,k+d-1].
```

Here the intervals contain integer indices, the numerator uses any lift modulo $p$, and the norm is distance to the nearest integer. The aperture is centered and the same $h$ is used in both windows. Their **start positions** differ by $k$. If $k\ge d$, the $k-d$ intervening sites are unobserved. All counts include zero.

Write $X=\log p$, $B=d\log(1/\delta)$, and $T=kH$. Whenever $B+T\le X$,

```math
 \boxed{\quad
 \log |S_k|=X-B-\min(T,B)+O(d^2+dH).
 \quad}                                                               \tag{1}
```

The constant is absolute. At each successful frequency the first $d$ centered integers determine an integral recurrence. If $T<B-d\log(2^d e^H)$, that same recurrence gives the centered integers in the second window for **every** successful frequency. If $B<T\le X-B$, the fraction of successes for which the same recurrence gives the second window is at most

```math
                   \exp[-(T-B)+O(d^2+dH)].                           \tag{2}
```

For example, take $\delta=p^{-\theta/d}$, $0<\theta<1/2$, and $k=\lfloor tX/H\rfloor$ with $0<t<1-\theta$. At a fixed source as $p$ grows along its reducing primes, the count is $p^{1-\theta-\min(t,\theta)+o(1)}$. Every success uses the same recurrence across the gap when $t<\theta$. When $t>\theta$, the zero-carry fraction is at most $p^{-(t-\theta)+o(1)}$. The proof also covers moving sources with the explicit error in (1). Earlier contiguous-window counts put an aperture test at every site of the intervening word. [Contiguous centered and affine counts](counting-the-dilations-that-put-the-power-orbit-in-a-short-arc.md)

## An integral carry for the two observations

Write $O=\mathbb Z[u]$, $K=\mathbb Q(u)$, and

```math
 \frac{P(Z)}{Z-u}=\sum_{i=0}^{d-1} C_i(u) Z^i
 \quad\text{in }O[Z],\qquad C=2^{d-1}e^H .
```

For each embedding $\sigma$, the polynomial with coefficients $\sigma C_i(u)$ has all the other conjugates as roots. Consequently $\sum_i|\sigma C_i(u)|\le\prod_{\lambda\ne\sigma u}(1+|\lambda|)\le C$. At $b=0,k$ write $g_{b+i}$ for the centered integer congruent to $hx^{b+i}$ modulo $p$. Define

```math
 q_b=\sum_{i=0}^{d-1} C_i(u)g_{b+i}\in O,\qquad
 r=(q_k-u^kq_0)/p.
```

For $0\le i<d$, $`g_{b+i}=\mathop{\mathrm{Tr}}_{K/\mathbb Q}(q_bu^i/P'(u))`$. Indeed evaluating $P(Z)/(Z-\sigma u)$ at each conjugate gives zero at the other conjugates and $P'(\sigma u)$ at its own. This diagonalizes the coefficient interpolation above. Thus $q_0$ recovers $g_0$ and determines $h$. The trace sequence from $q_0$ satisfies the $P$-recurrence for every nonnegative index, and its values are integral by the monic recurrence and its first $d$ values. The condition $r=0$ says exactly that the extension agrees with the $d$ centered integers at $k$.

In $O/pO=\mathbb F_p[U]/(\overline P)$, write $D_x(U)=\overline P(U)/(U-x)$. The divided-difference identity for $P$ gives

```math
 q_b \equiv h x^b D_x(U)\pmod {pO},\qquad (U-x)D_x(U)=0 .
```

It follows that $r\in O$, including when $x$ is a repeated root modulo $p$. Multiplication by $q_0(h)-q_0(h')$ on $O/pO$ has image of dimension at most one, since every multiple of $D_x(U)$ is a scalar multiple of it. For $h\ne h'$ the difference is nonzero in $K$, so its multiplication matrix on the power basis has a nonzero integer determinant. At least $d-1$ of its Smith invariant factors are divisible by $p$. Thus

```math
            |N(q_0(h)-q_0(h'))|\ge p^{d-1}.                          \tag{3}
```

This uses the power order itself and applies at primes dividing either its index or its discriminant. For example, $P(Z)=Z^2-7Z+1$ has discriminant $45$ and $u=(7+3\sqrt5)/2=2+3(1+\sqrt5)/2$ generates the order of index three in $\mathbb Q(\sqrt5)$. At $p=3$ one has $\overline P(U)=(U+1)^2$, and multiplication by $D_{-1}(U)=U+1$ on this two-dimensional algebra has rank one.

The observed bounds imply $|\sigma q_b|\le Cp\delta$. In particular

```math
          |\sigma r|\le 2C\delta\,\max(1,|\sigma u|)^k .              \tag{4}
```

A nonzero carry has absolute norm at least one. Multiplying (4) across all embeddings shows that $r=0$ when $(2C)^d e^{T-B}<1$, as claimed. Exact recurrence agreement at the two windows has a pointwise consequence in the gap. For $0\le j\le k$ one has $|\sigma(u^j q_0)|\le Cp\delta$ by using $q_0$ at contracting embeddings and $u^kq_0=q_k$ at expanding embeddings. Thus for those $j$,

```math
       \|h x^j/p\|\le C\delta\sum_\sigma |P'(\sigma u)|^{-1}.
```

The trace sequence reduces to $hx^j$ modulo $p$ by its initial values and recurrence. The displayed aperture factor depends on the source. The count (1) uses no such enlargement.

## Packing the carries and their fibers

Suppose points of the real and complex embedding space lie in coordinate balls of radii $R_\sigma$, equal on complex conjugates. Assume every nonzero difference has absolute coordinate product at least $D>0$, counting both embeddings of a complex pair. After rescaling each radius to one, two points have sup distance at least $\lambda=(D/\prod_\sigma R_\sigma)^{1/d}$. The balls of radius $\lambda/2$ around them have disjoint interiors and lie in the ball of radius $1+\lambda/2$. Volume in real dimension $d$ bounds the number by $(1+2/\lambda)^d$.

Apply this first to (4) with $D=1$. For a fixed carry subtract a chosen $q_0$ in its fiber. Every resulting point $z$ satisfies

```math
     |\sigma z|\le\frac{2Cp\delta}{\max(1,|\sigma u|)^k}.
```

The original first window gives $|\sigma z|\le 2Cp\delta$, and the common carry gives $|\sigma(u^k z)|\le2Cp\delta$ from the second window. Apply packing again using (3). For every $k,\delta$ the number of carries and the size of **each** carry fiber obey respectively

```math
 \#\{r\}\le(1+4C e^{(T-B)/d})^d,\qquad
 \max_r\#\{h:r(h)=r\}\le(1+4C e^{(X-B-T)/d})^d.                     \tag{5}
```

These are finite bounds even past the range of (1). Within that range, the logarithm of their product is at most $X-B-\min(T,B)+2d\log(1+4C)$.

## Two lower bounds

Partition each coordinate of the $2d$-dimensional phase torus into $\lceil1/\delta\rceil$ equal intervals. Some product cell contains at least $p/\lceil1/\delta\rceil^{2d}$ of the $p$ frequencies evaluated at the specified positions. Subtract one frequency in that cell from all its members. Their distinct differences meet both tests, giving

```math
                    |S_k|\ge p\,(\delta/2)^{2d}.                     \tag{6}
```

For the second bound let $N=k+d$. In the Minkowski embedding $K_{\mathbb R}\simeq\mathbb R^{r_1}\times\mathbb C^{r_2}$, scale the coordinate $\sigma$ by $1/\max(1,|\sigma u|)^{N-1}$. Write $v_j$ for the resulting vector of $u^j$. Each real coordinate, including real and imaginary parts of complex coordinates, has magnitude at most one for $0\le j<N$. The scaled power order has covolume $`2^{-r_2}\sqrt{|\mathop{\mathrm{disc}}P|}\, e^{-(N-1)H}`$ by the power-basis Vandermonde determinant. Its reduction kernel $I$ under $u\mapsto x$ has index $p$.

The Euclidean dual $`I^*`$ has covolume $`1/\mathop{\mathrm{covol}}(I)`$. Averaging translates of a cube of side $\delta/d$ gives a translate containing at least $`(\delta/d)^d\mathop{\mathrm{covol}}(I)`$ dual lattice points. Subtract one from all the others, including itself. For each difference $w$, all pairings $|w\cdot v_j|$ are at most $\delta$. The induced character of the scaled order factors through the additive group of $\mathbb F_p$, hence these pairings equal $h x^j/p$ modulo one for a frequency $h$. Distinct differences give distinct frequencies. If two gave the same frequency, their pairings with each of the first $d$ powers would differ by integers of absolute value at most $2\delta<1$. Those powers span the real space. This proves

```math
            |S_k|\ge p\,(\delta/(2d))^d e^{-(k+d-1)H}.               \tag{7}
```

In fact these frequencies pass the test at all $N$ sites. Taking the larger of (6) and (7) gives the lower side of (1). Dividing the zero-carry fiber bound in (5) by (6) gives (2).

## What the two observations measure at the ordinary binary width

Set $n=\lfloor\log_2 p\rfloor$ and $\delta=p^{-1/(3d)}$. Consider a sequence of marked units with $H\to0$ and $d^2=o(nH)$. Formula (1) at $k=0,n$ gives

```math
            \log\frac{|S_0|}{|S_n|}=nH+O(d^2+dH)=(1+o(1))nH.
```

Here $T=nH=o(X)$, so every frequency contributing to the denominator uses a single integral recurrence across the gap for large $p$. Thus once the marked degree is given, two probes of $d$ consecutive powers measure the native Mahler rate even if the tested positions occupy a vanishing fraction of the interval. The argument provides no absolute lower bound on this rate. A two-window estimate for the original unmarked finite-group problem would still have to rule out arbitrarily small $H$ at eligible multipliers.
