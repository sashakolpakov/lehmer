# The trace field of a unitary connection with Salem zero modes

Let $P$ be the minimal polynomial of a Salem number $\lambda$, of degree $D$. Its roots are $\lambda,\lambda^{-1}$ and $D-2$ roots $\zeta$ on the unit circle. Write $t=\lambda+\lambda^{-1}$ and $E=\mathbb Q(t)$. We determine the smallest field over which a positive graph connection can reproduce all the unit-circle zeros of $(X-1)P$. The field is $E$, of degree $D/2$. The minimum sum of the fiber ranks of the connected components carrying those zeros is $D-1$. A model over $E$ also reproduces the **full symbol** $|(z-1)P(z)|^2$ on the unit circle.

## A field forced by the zero modes

Take a finite graph, allowing multiple edges and loops. In each connected component choose complex vector spaces of one common dimension at its vertices, with positive definite Hermitian inner products. An oriented edge $e$ has positive conductance $c_e$, transport $U_e$ preserving the inner products, and integer winding $k_e$. Reversing the edge inverts $U_e$ and negates $k_e$. The Laplacian $L(z)$ at $|z|=1$ has energy

```math
 \langle L(z)v,v\rangle
 =\sum_e c_e\|v_{\mathrm{head}(e)}-z^{k_e}U_ev_{\mathrm{tail}(e)}\|^2,
```

where each edge is used once. This is the unitary connection Laplacian that enters graph determinant and spanning-forest formulas. [Kenyon, sections 2 and 3](https://arxiv.org/abs/1001.4028)

Suppose $\det L$ is not identically zero and vanishes at all $D-2$ conjugates $\zeta$. Assume that the closed-walk transports have characteristic polynomials in a common field $F\subseteq\mathbb C$ containing $\mathbb Q$. This holds in particular when the transports have matrices over $F$ in vertex bases.

**Claim.** $E\subseteq F$. If $1$ is also a zero, the sum of the fiber ranks of components carrying at least one of these $D-1$ zeros is at least $D-1$.

First, the $D$ powers $\alpha^m$ of the roots $\alpha$ of $P$ are distinct for every $m\ge1$. Each embedding of $\mathbb Q(\lambda^m)$ extends to the same number of embeddings of $\mathbb Q(\lambda)$. The conjugate $\lambda^m$ has only one preimage because only $\lambda$ lies outside the unit disk. Thus the extension degree is one. No compact conjugate is a root of unity, by irreducibility.

At a zero of a component determinant a nonzero parallel vector is specified by its value at any base vertex. For every closed walk of winding $k$ based there its value belongs to the $z^{-k}$ eigenspace of the transport. If all closed walks in a component have winding zero, the windings are differences of vertex potentials and the twist is removed by changing the phase at each vertex. Such a component either contributes no zeros or makes the full determinant identically zero.

In each contributing component $c$ choose a closed walk of positive winding $m_c$, reversing it if necessary, and let $U_c$ be its transport. Take $M$ to be the least common multiple of the chosen windings. The polynomial

```math
 f(X)=\prod_c\det(XI-U_c^{M/m_c})
```

has coefficients in $F$ and all its roots have modulus one. Every neutral conjugate supplies a root $\zeta^{-M}$ of $f$. Their set equals the set of $\zeta^M$ by complex conjugation. The minimal polynomial of $\lambda^M$ still has degree $D$. Its monic gcd with $f$ over $F$ therefore removes exactly those $D-2$ roots. The complementary quadratic shows that $\lambda^M+\lambda^{-M}\in F$. This number belongs to $E$, and $\lambda^M$ has degree at most two over it. Since $[E:\mathbb Q]=D/2$ by reciprocity, it generates $E$. For the rank bound, the chosen walk in a component must have different eigenvalues at any two marked zeros assigned to it, by distinctness of powers and the absence of torsion. There are at most as many distinct eigenvalues as its fiber rank.

In fact rational holonomy characteristic polynomials exclude even one neutral Salem conjugate at a zero of a nonidentically singular family. A chosen walk would have the eigenvalue $\zeta^{-m_c}$ and hence all its rational conjugates, one of which has modulus greater than one.

## A positive model attaining the bounds

Put $A(X)=X^2-tX+1$ and $S=P/A\in E[X]$. Use one vertex with one winding-one loop of conductance one. Its transport is $U=1\oplus C_S$, where $C_S$ is multiplication by $X$ in the power basis of $E[X]/S$. On the second summand take the Gram matrix

```math
 G_{ij}=\sum_{S(\zeta)=0}\zeta^{j-i},\qquad 0\le i,j\lt D-2.
```

The entries belong to $E$ because the roots are closed under inversion and their power sums lie in $E$. Evaluation of polynomials at the distinct $\zeta$ identifies $G$ with a positive Vandermonde Gram matrix. Multiplication by $X$ acts by diagonal phases in these evaluation coordinates and so preserves $G$. Give the first summand norm one. The determinant of the resulting loop Laplacian is $|\det(I-zU)|^2=|(1-z)S(z)|^2$ on $|z|=1$. This uses the Laplacian as an operator for the specified inner product. The construction realizes the zero set over $E$ with rank $D-1$.

To include the remaining factor take two more rank-one components. In each, put a winding-one loop of conductance one and transport $1$, and a winding-zero loop of conductance $(t-2)/4$ and transport $-1$. The scalar Laplacian of each is $|1-z|^2+t-2=t-z-z^{-1}>0$. Their combined determinant is $|A(z)|^2$. Thus the entire graph has

```math
                   \det L(z)=|(z-1)P(z)|^2,\qquad |z|=1.                 \tag{1}
```

All conductances and transports belong to $E$, and the inner products are positive at the real embedding specifying $\lambda>1$. The exponential part of the mean log determinant comes exactly from the two added components. Each contributes $\ln\lambda$ since $t-z-z^{-1}=\lambda|1-\lambda^{-1}z|^2$. A uniform lower bound from these conductances would require bounding $t-2=(\lambda-1)^2/\lambda$ uniformly from below.

For a graph carrying every compact conjugate, a connection field of degree at most $m$ gives the explicit bound $t-2\ge4^{1-m}$. Indeed $t-2$ is a nonzero algebraic integer, and at each of the other $[E:\mathbb Q]-1$ real embeddings it has absolute value at most four. Its norm is a nonzero integer and $[E:\mathbb Q]\le m$. Thus $`\ln\lambda\ge\mathop{\mathrm{arcosh}}(1+4^{1-m}/2)`$ on that class.

## A sharp threshold for abelian holonomy fields

Suppose the graph determinant vanishes at every compact conjugate and is not identically zero. If the characteristic polynomials of closed-walk transports have coefficients in the maximal abelian extension $\mathbb Q^{\rm ab}$, the trace-field theorem makes $t$ a real cyclotomic integer. Its house, the maximum modulus of its conjugates, equals $t$, since the other trace conjugates lie in $(-2,2)$. The classification of Calegari, Morrison and Snyder gives five possibilities for a real cyclotomic house between $2$ and $76/33$. Three of these, $(\sqrt7+\sqrt3)/2$, $\sqrt5$ and $(1+\sqrt5)/\sqrt2$, have their negatives as conjugates. This excludes them as Salem traces. The other two values are $t_0=1+2\cos(2\pi/7)$ and $(1+\sqrt{13})/2$. Thus

```math
     \lambda\ \ge\ \lambda_0=\frac{t_0+\sqrt{t_0^2-4}}2
                         =1.635573129922\ldots .                         \tag{2}
```

This bound is attained. The polynomial of $t_0$ is $q(Y)=Y^3-2Y^2-Y+1$ and its other roots are $1+2\cos(4\pi/7)$ and $1+2\cos(6\pi/7)$, both in $(-2,2)$. The quadratic $X^2-t_0X+1$ is irreducible over the totally real field $\mathbb Q(t_0)$ since its discriminant is negative at these embeddings. Therefore $X^3q(X+X^{-1})=X^6-2X^5+2X^4-3X^3+2X^2-2X+1$ is a Salem polynomial realizing (2). The positive connection constructed above is defined over the real seventh cyclotomic subfield. [Calegari, Morrison and Snyder, Theorems 1.0.1 and 1.0.5](https://arxiv.org/pdf/1004.0665#page=2)

For the binary power sums at width $n$, (2) gives at least $\lambda_0^n$ distinct native sums. For $1<\lambda\le2$, the two maps $x\mapsto(x+b)/\lambda$, $b=0,1$, cover the interval $[0,1/(\lambda-1)]$ by their images. Iterating $n$ times, each distinct sum gives one subinterval of relative length $\lambda^{-n}$. Their union covers the original interval, so there are at least $\lambda^n$. For $\lambda\ge2$ the largest differing digit dominates the earlier digits and yields $2^n$ distinct sums.

The lower bound transfers to any prime evaluation $\lambda\mapsto x\in\mathbb F_p$ whenever

```math
 p>\frac{\lambda^n-1}{\lambda-1}\,
       \frac{1-\lambda^{-n}}{1-\lambda^{-1}}\, n^{D-2}.
```

Indeed the absolute norm of a nonzero difference of two words is at most the displayed right side, using the two finite real geometric sums and the bound $n$ at the compact embeddings. A difference vanishing at the evaluation prime has norm divisible by $p$. In particular the estimate transfers at all sufficiently large such primes for fixed $P$ and $n=O(\ln\ln p)$.

For the same complete set of compact zeros, if $[F\mathbb Q^{\rm ab}:\mathbb Q^{\rm ab}]\le b$, then $\lambda$ has degree at most $2b$ over $\mathbb Q^{\rm ab}$. The relative height theorem gives $\ln\lambda\ge c(b)D$ for an absolute positive constant at each $b$, because $\ln\lambda/D$ is its absolute logarithmic height. In this class every binary word is distinct natively once $D\ge\ln(2)/c(b)$. [Amoroso and Zannier, Theorem 1.1](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0.pdf#page=3)

## Finite circles and the scalar Toeplitz determinant

On an $n$-periodic graph with boundary phase $w$, $|w|=1$, discrete Fourier decomposition uses the $n$ roots of $z^n=w$. Equation (1) therefore identifies the finite **periodic** graph determinant with $|\prod_{R(\alpha)=0}(\alpha^n-w)|^2$, where $R=(X-1)P$. The scalar Toeplitz matrix on an interval uses a different boundary condition. The following comparison quantifies one direction for every $n\ge d=\deg R$.

Let $B$ be the $n$-by-$`(n+d)`$ matrix of successive shifts of the coefficient row of $R$ and set $`H=BB^*`$. Define $J$ of size $(n+d)$-by-$`n`$ by reducing coefficients modulo $X^n-w$, so row $j$ has its single entry $w^{\lfloor j/n\rfloor}$ in column $j\bmod n$, starting at $j=0$. The rows of $BJ$ represent multiplication by $R$ in the basis $1,X,\ldots,X^{n-1}$ modulo $X^n-w$. The columns of $J$ are orthogonal, the first $d$ have squared norm two, and the rest have norm one. Applying Cauchy–Schwarz to the complementary factors in the Cauchy–Binet formula for $\det(BJ)$ gives

```math
 \det H\ \ge\ 2^{-d}\max_{|w|=1}
          \left|\prod_{R(\alpha)=0}(\alpha^n-w)\right|^2.               \tag{3}
```

In particular the right side can be bounded below by $2^{-d}$ times the sum of squared coefficients of the polynomial $\prod_\alpha(X-\alpha^n)$, by integrating over $w$. At widths $n/d\to\infty$ the factor $2^{-d}$ costs $o(1)$ in the logarithm divided by $n$.

## An exact quartic

Take $P=X^4-X^3-X^2-X+1$. Its trace polynomial is $Y^2-Y-3$, with roots $t=(1+\sqrt{13})/2>2$ and $\nu=(1-\sqrt{13})/2\in(-2,2)$. The factor $X^2-tX+1$ is irreducible over $\mathbb Q(t)$ because its discriminant $t^2-4$ is negative at the conjugate real embedding. Thus $P$ is Salem and $E=\mathbb Q(\sqrt{13})$. Here the neutral companion and its metric are

```math
 C_S=\begin{pmatrix}0&-1\\1&\nu\end{pmatrix},
 \qquad G=\begin{pmatrix}2&\nu\\\nu&2\end{pmatrix}.
```

Direct multiplication gives $C_S^{\mathsf T}GC_S=G$, and $|\nu|<2$ makes $G$ positive. The two zero-winding loops have conductance $(\sqrt{13}-3)/8$. This gives a three-dimensional neutral component and the full identity (1) over a quadratic field.
