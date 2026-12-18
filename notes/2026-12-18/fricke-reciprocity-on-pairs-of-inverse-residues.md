# Fricke reciprocity on pairs of inverse residues

For $N=2$ or $31$, put $`S_0=\{m\ge1:N\nmid m\}`$ and

```math
 U_S(z)=q^{1-N}\prod_{m\in S}(1-q^m)^{24},\qquad q=e^{2\pi iz}.
```

Take $\tau=i/\sqrt N$. At each prime $p\nmid N$ let $a$ range over the nonzero residues and choose $b$ with $Nab\equiv-1\pmod p$. Define

```math
 z_a=(a+\tau)/p,\qquad Z_p(a)=\log|U_S(z_a)U_S(z_b)|,\qquad c_N=12\log N.
```

**Theorem.** For $S=S_0$, every pair satisfies $Z_p(a)=c_N$. For a finite nonempty $S\subseteq S_0$, let $K$ be the number of distinct points $x\in\mathbb R/\mathbb Z$ at which $mx=0$ for some $m\in S$. Let $X,Y$ be independent uniform points on this circle and put

```math
 f(x)=24\sum_{m\in S}\log|2\sin(\pi m x)|,\qquad Z=f(X)+f(Y).
```

The law of $Z$ has density bounded by $\pi/96$, independently of $S$. For $a$ uniform on the nonzero residues,

```math
 \sup_t\left|\Pr(Z_p(a)\le t)-\Pr(Z\le t)\right|
 \ll_N \min\{1,(K^2/p)^{1/3}\}.
```

In particular any interval of length $2\delta$ catches at most $\pi\delta/48+O_N((K^2/p)^{1/3})$ of the observed pairs on this branch. If $S$ is empty, $Z_p(a)=4\pi(N-1)/(p\sqrt N)$ for every pair. It tends to zero.

## Which arithmetic selectors this tests

Let $G_j$ be the minimum of $`2^{\deg P}\|P^{[j]}\|_1`$ over minimal polynomials of nontorsion algebraic units. The roots of $P^{[j]}$ are the $`j`$th powers of the conjugates with multiplicities, and the norm sums absolute coefficients. At level 31 use the actual linear sequence $`S=\{m:G_{4096m}/1024\text{ is odd}\}`$. The quotient is integral. Here $S=S_0$ exactly when every nontorsion unit has measure at least that of the degree-ten benchmark $T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. Otherwise $S$ is finite, and its elements are below $17M/6$, where $M=\min(S_0\setminus S)$. [Arithmetic of the linear selector](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md) · [Support bound](the-cusp-profile-of-the-original-first-drop-product.md#the-surviving-indices-past-the-first-omission)

At level two fix $0<s\le\log2$ and retain the odd $m$ with $G_m\ge e^{sm}$. Write $h=\inf_P\log M(P)$. If $s\le h$, all odd indices survive. If $s>h$, the selector is finite, contains one, and its elements are below twice the first omitted odd index $M$. Indeed each degree-$`d`$ candidate with log measure $H$ has score between $2^d e^{mH}$ and $4^d e^{mH}$. A winner at an omission has $M(s-H)>d\log2$, which precludes survivors at or beyond $2M$. [Odd score selector](../2026-12-17/the-first-missing-odd-score-from-the-value-at-one-cm-point.md)

For either finite selector $K\le\sum_{m\in S}m\ll M^2$. Consequently, if a proportion greater than $\pi/48+\epsilon$ of the pairs satisfies $|Z_p(a)-c_N|\le1$, then a possible first omission satisfies $M\gg_{N,\epsilon}p^{1/4}$ at all sufficiently large $p$. A limsup above $\pi/48$ for these proportions would prove the benchmark at level 31, or $h\ge s$ at level two. Whether the actual minima give this lower bound on the proportion remains open.

Every selector in the theorem already satisfies the following distribution identity on the upper half-plane.

~~~math
 \prod_{j=0}^{N-1} U_S\!\left(\frac{z+j}{N}\right)=(-1)^{N-1}U_S(z).
~~~

Indeed each $m\in S$ is prime to $N$, so multiplying its $N$ factors over the $`N`$th roots of unity gives $1-q^m$. The leading monomials supply the sign. The identity therefore survives taking the arithmetic minimum at level 31. It holds for a finite selector as well, which explains why this symmetry alone cannot decide the first drop.

## The modular branch and the limiting density

For full support, $U_{S_0}(z)=\Delta(z)/\Delta(Nz)$. It is invariant under $\Gamma_0(N)$ and satisfies $U_{S_0}(z)U_{S_0}(-1/(Nz))=N^{12}$. Write $A_a$ for the matrix with rows $(1,a),(0,p)$ and $W$ for the matrix with rows $(0,-1),(N,0)$. Then

```math
 W A_a(A_bW)^{-1}=\begin{pmatrix}p&-b\\-Na&(1+Nab)/p\end{pmatrix}\in\Gamma_0(N).
```

Since $W\tau=\tau$, reciprocity pairs precisely the two indicated evaluations. [Eta transformation](https://dlmf.nist.gov/23.18.E5)

For finite nonempty $S$, on each interval $I$ between consecutive singular points the function $f$ tends to minus infinity at both ends. If $I=(u,v)$ in a lift to the line and $L=v-u$, the partial fraction expansion of the squared cosecant gives

```math
 -f''(x)=24\sum_{m\in S}\sum_{j\in\mathbb Z}(x-j/m)^{-2}
 \ge24\big((x-u)^{-2}+(v-x)^{-2}\big)\ge192/L^2.
```

Both endpoint terms occur even when they come from the same factor. Write $b_I=\max_I f$. On either side of its unique maximizer, integrating the curvature bound with respect to the value of $f$ gives $|f'(x)|^2\ge(384/L^2)(b_I-f(x))$. The density contributed by the two inverse branches at $t<b_I$ is thus at most $L/\sqrt{96(b_I-t)}$. The convolution for intervals $I,J$ is bounded by $\pi |I||J|/96$ since the integral of $(v(A-v))^{-1/2}$ from zero to $A>0$ equals $\pi$. Summing over both intervals proves the density bound. [Squared-cosecant partial fractions](https://dlmf.nist.gov/4.22.E4)

## Uniform comparison at a finite prime

Assume $1\le K\le\sqrt p$, since the other range follows from the trivial bound. Then $m\le K<p$ for every $m\in S$. First sample $f(a/p)+f(b/p)$ on the modular hyperbola $Nab=-1$. For each real $t$, its continuous superlevel set $E$ in the two-dimensional torus is a union of at most $K^2$ convex pieces, one in each $I\times J$, by concavity. The sum of their perimeters is $O(K)$ since the boundary length of a convex set in that rectangle is at most $2(|I|+|J|)$. Single points are allowed.

For $0<r<1/4$, expand each piece by distance $r$ or erode it by distance $r$, then take the corresponding unions $E_+,E_-$. Distances for each piece can be taken in a lift and the result projected to the torus. The area difference from $E$ is $O(Kr+K^2r^2)$, and the perimeter of each union is $P=O(K+K^2r)$. Indeed an outer parallel set of a plane convex body adds its perimeter times $r$ and $\pi r^2$ in area, and adds $2\pi r$ in perimeter. The inner strips have area at most $r$ times the original perimeter by integrating inner perimeters. Summing these estimates also bounds the unions.

Convolve the two indicators with a fixed nonnegative smooth bump of integral one scaled to a disk of radius $r$. These functions bracket the indicator of $E$. For either unsmoothed union $B$, translation gives $|B\mathbin\triangle(B+v)|\le P|v|$. By Parseval, averaging this estimate over a disk of radius $1/H$ gives

```math
 \sum_{H\le |k|<2H}|\widehat{\mathbf1_B}(k)|^2\ll P/H.
```

Indeed the mean of $|1-e^{2\pi ik\cdot v}|^2$ there is bounded below on this shell by rescaling and compactness. Cauchy–Schwarz bounds the sum of absolute coefficients on the shell by $O(\sqrt{PH})$. The Fourier transform of the bump is $O_A((1+r|k|)^{-A})$ for every fixed $A$, so summing the smoothed coefficients over nonzero frequencies costs $O(\sqrt{P/r})$.

The mean of each torus character on the inverse pairs is $O(p^{-1/2})$ unless both coordinates of its frequency are multiples of $p$. This is Weil's bound for a complete Kloosterman sum when both coordinates are nonzero modulo $p$. A single nonzero coordinate gives mean $-1/(p-1)$. The nonzero frequencies in $p\mathbb Z^2$ contribute $O_A((pr)^{-A})$ for $pr\ge1$ and $A>2$, by bump decay and the trivial coefficient bound. Thus the discrepancy for $E$ is

```math
 O_A\left(Kr+K^2r^2+p^{-1/2}\sqrt{(K+K^2r)/r}+(pr)^{-A}\right).
```

Choose $r=(Kp)^{-1/3}$, absorbing bounded small primes into the constant. Then $Kr\le1$ and $pr\ge\sqrt p$. This proves error $O((K^2/p)^{1/3})$ uniformly in the level $t$. The same estimate holds for strict superlevels by taking limits. [Weil bound for modular inverses](https://www.impan.pl/shop/publication/transaction/download/product/85579#page=4)

It remains to restore the positive height. Put $D=\sum_{m\in S}m\le K(K+1)/2$. For one factor let $r_m=e^{-2\pi m/(p\sqrt N)}$ and $w=e^{2\pi ima/p}$. Its radial log increment $v=\log(|1-r_m w|/|1-w|)$ satisfies $v\ge(\log r_m)/2$ by expanding the squared moduli. Since $a$ ranges over the nonzero residues and $p\nmid m$, the product of these ratios is $(1-r_m^p)/(p(1-r_m))\le1$. Thus the mean of $v$ is nonpositive and the mean of $|v|$ is at most $-\log r_m$. Summing over the factors, the two points and the leading monomials gives

```math
 \mathbb E_a\,|Z_p(a)-f(a/p)-f(b/p)|\ll_N(D+1)/p.
```

With $\eta=\sqrt{(D+1)/p}$, Markov's inequality excludes $O_N(\eta)$ of the pairs. The limiting density bounds the movement of each distribution threshold by $O(\eta)$. Finally $\eta\ll K/\sqrt p\le(K^2/p)^{1/3}$, giving the claimed uniform estimate.

## A test on one short arithmetic progression

The test also works on a subset whose proportion of all residues tends to zero. Choose any length-$`L`$ arithmetic progression in $\mathbb F_p$ of nonzero step, with $2\le L\le p$. Omit zero if present, and give the remaining residues equal weight. For a finite nonempty selector the proportion on this progression satisfying $|Z_p(a)-c_N|\le1$ is at most

~~~math
 \frac{1}{\sqrt{12}}+
 O_N\!\left(\frac{Kp^{1/4}\log^{3/2}(2p)}{\sqrt L}\right).
~~~

Consequently, at a fixed threshold or benchmark, a limsup above $1/\sqrt{12}$ along even one sequence of progressions with $L/(\sqrt p\log^3(2p))\to\infty$ suffices. The starting point and step may vary with the prime. For instance the progressions may have length $\lceil p^{3/5}\rceil$. Full support still gives exact agreement throughout each progression.

Write $\mu$ for the empirical distribution in the first coordinate $a/p$, $\nu$ for the empirical distribution of the pairs $(a/p,b/p)$, and $\lambda$ for uniform circle measure. On any rectangle of coordinate intervals the discrepancy between $\nu$ and $\mu\otimes\lambda$ is

~~~math
 O\!\left(\frac{\sqrt p\,\log^3(2p)}{L}\right)=O(\delta).
~~~

Indeed the progression is an interval in an affine coordinate of $a$. Expand the three interval indicators on the prime grid in Fourier characters. The terms having zero frequency in the $b$ coordinate give precisely the first marginal times the grid proportion of that interval. At every other frequency the complete sum over $a\ne0$ is bounded by $2\sqrt p$, since the coefficient of $a^{-1}$ is nonzero. The normalized Fourier coefficients of each interval have absolute sum $O(\log(2p))$ by the geometric sum bound. Passing from grid proportion to circle length costs at most $O(1/p)$.

Suppose the error in the progression theorem is smaller than one, so $K<p$ for large $p$. Partition the values of $f(Y)$ for $Y$ uniform into $J$ successive quantile bins of equal probability. To estimate the event $f(x)+f(y)\le t$, substitute the upper or lower endpoint for $f(y)$ within each bin. Under $\mu\otimes\lambda$ the two bounds differ by at most $1/J$, by telescoping the distribution function of $f(x)$ with $x$ drawn from $\mu$. Each bin in $f(y)$ and each resulting half-line in $f(x)$ pulls back to $O(K)$ intervals by concavity on the complementary intervals. Thus the discrepancy for the event is $O(J^{-1}+JK^2\delta)$. Taking $J$ of order $1/(K\sqrt\delta)$ yields $O(K\sqrt\delta)$ whenever this improves the trivial bound.

For any fixed first coordinate, a band of length $w$ for the sum under $\mu\otimes\lambda$ has probability at most $\sqrt{w/24}$. Indeed the one-variable density bound on an interval of length $l$ integrates to at most $2l\sqrt{w/96}$, and the lengths add to one. Finally the radial estimate gives restricted mean absolute error $O_N((1+D)/L)$, by summing first over all nonzero residues. Enlarge the target interval from length two to $2+2\sqrt{(1+D)/L}$. The cost in the one-variable bound and in Markov's inequality is $O_N(\sqrt{(1+D)/L})$, which the displayed error covers.
