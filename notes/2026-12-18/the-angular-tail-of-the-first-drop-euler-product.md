# The angular tail of the first-drop Euler product

Let $G_n$ be the least value of $2^{\deg P}\lVert P^{[n]}\rVert_1$ over minimal polynomials of nontorsion algebraic units. Here $P^{[n]}$ raises each root to its $`n`$th power with multiplicity, and the norm sums the absolute coefficients. Set

```math
 S=\{m\ge1:G_{64m^6}/1024\text{ is an odd integer}\},\qquad
 q=e^{2\pi iz},\qquad V(z)=q^{-30}\prod_{m\in S}(1-q^m)^{24}.
```

A first drop means that a score beats the degree-ten benchmark at some dyadic width starting at 64. The established arithmetic alternative gives $V=\Delta(z)/\Delta(31z)$ if the benchmark persists, and finite $S$ if a first drop occurs. [Parity and the first drop](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)

**Theorem.** For $y\downarrow0$ take any $T=T(y)\to\infty$ with $yT\to0$. Write $Q=(yT)^{-1/2}$ and let $J$ be an interval of the unit circle, possibly depending on $y$, of length $L$ with $LQ/(\ln(2Q))^2\to\infty$. Using ordinary angular length,

```math
 \frac{T}{L}\,\bigl|\{x\in J:\ln|V(x+iy)|>60\pi T\}\bigr|
 \longrightarrow
 \begin{cases}
 3/(32\pi)&\text{if the benchmark persists},
 \\ 0&\text{if a first drop occurs}.
 \end{cases}
```

The convergence is uniform in the location of $J$. For example, $T=y^{-1/3}$ works on the whole circle and on every interval of length $y^{1/4}$. After a drop the set in the formula is eventually empty. Thus any positive upper limit for one such choice of $T,J$ would certify persistence. The angular mean already has a logarithmic asymptotic. Here the threshold itself goes to infinity and the formula counts how much of each interval crosses it. An independent lower estimate for the actual scores remains open. [Angular mean of the score product](../2026-12-17/angular-growth-and-gonality-for-the-first-drop-product.md)

## Counting the intervals above a height

In the finite case $\ln|V(x+iy)|\le60\pi y+24|S|\ln 2$. On the full branch the modular curve $X_0(31)$ has two cusps. The quotient has its only pole at infinity, of order 30 in the width-one coordinate, and has a zero at the other cusp by Fricke inversion. A reduced $a/c$, $c>0$, is equivalent to infinity exactly when $31\mid c$. At $z=x+iy$ the height in its inverse modular coordinate is

```math
 Y_{a/c}(z)=\frac{y}{c^2((x-a/c)^2+y^2)}.
```

At these cusps $\ln|V|=60\pi Y_{a/c}+O(1)$ when $Y_{a/c}>1$, uniformly by invariance and the Fourier expansion at infinity. The positive logarithm stays bounded off their horoballs by compactness and the zero at the other cusp. Thus the large-value set lies between the unions of the arcs $Y_{a/c}>T+C$ and $Y_{a/c}>T-C$ for a fixed $C$. For small $y$ the horoball at infinity contributes nothing. [Cusp expansions and disjoint horoballs](../2026-12-17/angular-growth-and-gonality-for-the-first-drop-product.md#the-angular-growth-of-a-modular-unit)

For $T>1$ the arcs are disjoint modulo translation. A denominator $c<Q$ gives an arc of half-length $r_c$ at each of its reduced numerators, where

```math
 r_c=\frac{\sqrt{y/T}}c\sqrt{1-(c/Q)^2}.
```

In any translate of $J$ the number of centers of this denominator is $L\varphi(c)+O(\tau(c))$ by Möbius inversion, with $\tau(c)$ the divisor count. Integrating that count over translations from $-r_c$ to $r_c$ handles arcs that cross the endpoints. The length of the union inside $J$ is therefore

```math
 2L\sqrt{y/T}\sum_{\substack{c\le Q\\31\mid c}}
   \frac{\varphi(c)}c\sqrt{1-(c/Q)^2}
   +O\!\left(\sqrt{y/T}\,(\ln(2Q))^2\right).
```

The error uses $\sum_{c\le Q}\tau(c)/c\le(1+\ln Q)^2$. For the main term, expanding $\varphi(c)/c=\sum_{k\mid c}\mu(k)/k$ gives

```math
 \sum_{\substack{c\le X\\31\mid c}}\frac{\varphi(c)}c
 =X\sum_{k\ge1}\frac{\mu(k)\gcd(k,31)}{31k^2}+O(\ln(2X))
 =\frac{X}{32\zeta(2)}+O(\ln(2X)).
```

Indeed the number of multiples of both $k$ and 31 is $\lfloor X/\mathrm{lcm}(k,31)\rfloor$. The Euler factor at 31 in the sum is $(1-1/31)/(31(1-1/31^2))=1/32$ relative to $1/\zeta(2)$. Partial summation against the decreasing weight $\sqrt{1-u^2}$, whose integral from zero to one is $\pi/4$, gives the claimed constant. Replacing $T$ by $T\pm C$ changes the main term by a relative $O(1/T)$, and the relative counting error is $O((\ln(2Q))^2/(LQ))$.

## The scale at which only one denominator contributes

For every fixed $a>0$ the same chord formula on the whole circle gives, on the full branch,

```math
 \lim_{y\downarrow0}\frac1y\bigl|\{x:y\ln|V(x+iy)|>60\pi a\}\bigr|
 =2\sum_{\substack{31\mid c\\1\le c\le 1/\sqrt a}}
       \varphi(c)\sqrt{1/(ac^2)-1}.
```

Here $T=a/y$, so only finitely many denominators occur. The limiting expression is continuous in $a$, including where a summand first enters with value zero. This justifies the same $T\pm C$ comparison. At $a=1/(2\cdot31^2)$ only $c=31$ contributes and the limit is exactly **60**. After a drop it is zero. This last test measures the combined widths of the arcs around all thirty primitive $`31`$st roots of unity.

## Locating the first omitted index from the original product

Fix $a=1/(2\cdot31^2)$ and call the last normalized length $F(y)$, before passage to the limit. There is an absolute $y_0>0$ with the following property. Let $j$ be the first nonnegative integer such that $F(y_0 2^{-j})<30$. On the full branch no such $j$ exists. If $M$ is the first omitted index among the positive integers coprime to 31, then $j$ exists and

```math
 y_0 2^{-j}\asymp 1/M,\qquad j=\log_2 M+O(1).
```

This uses the unaveraged parity bits in $V$. The corresponding score width for the first omitted bit is $64M^6$. [Finite transition interval for the bits](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

To see the upper-height bound, put $V_0=\Delta(z)/\Delta(31z)$. The two products agree at every factor of index below $M$. For $0<y\le1$ and $My\ge1$, the logarithmic power series gives, uniformly in $x$,

```math
 y\left|\ln|V(x+iy)|-\ln|V_0(x+iy)|\right|
 \le 24y\sum_{m\ge M}\frac{e^{-2\pi my}}{1-e^{-2\pi my}}
 \ll e^{-2\pi My}.
```

At the higher threshold $a'=5/(8\cdot31^2)$ the normalized length for $V_0$ tends to $60\sqrt{3/5}>30$. Fix $y_0$ small enough that it exceeds 30 for every $0<y\le y_0$. If $My\ge A$ for a large absolute $A$, the scaled logarithmic error above is less than $60\pi(a'-a)$, giving $F(y)>30$ as well. On the other hand the arithmetic transition bound gives $\max S<(17/6)^{1/6}M$. Hence $y\ln|V|\le 60\pi y^2+24(17/6)^{1/6}My\ln2$. After decreasing $y_0$ if necessary, $F(y)=0$ whenever $My\le b$ for a sufficiently small absolute $b>0$. These two implications place the first dyadic crossing within the stated constant factors, including when $j=0$.

## Reading the original dyadic width on a linear scale

The same result holds for the product $V_{\rm lin}$ with exponent $24a_m$ at the $`m`$th factor, where $a_m=(G_{4096m}/1024)\bmod 2$. In particular the first angular crossing on this schedule locates the **original** dyadic first-drop width $D$ within an absolute factor, including drops before width $4096$. On the full branch $V_{\rm lin}=\Delta(z)/\Delta(31z)$. After a drop put

~~~math
 M_{\rm lin}=\min\{m\ge1:31\nmid m,\ a_m=0\}.
~~~

The arithmetic input is that, at these ordinary widths prime to $31$ after dividing by $4096$, a missing bit is exactly a strict loss to the benchmark. A loss at such a width $w$, or at the first dyadic width $D$, forces a loss at every integer width $s\ge17w/6$ or $s\ge17D/6$, respectively. Indeed, for a winner of degree $d\ge56$ and measure $u$, the loss implies $w\ln(\tau/u)>(d-20)\ln2$. Multiplying by $s/w\ge17/6\ge(2d-10)/(d-20)$ gives $2^{2d}u^s<2^{10}\tau^s$, placing the same candidate below the benchmark. [Linear parity comparison](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves) · [Degree bound and propagation from the actual dyadic width](../2026-12-17/the-critical-period-at-the-original-dyadic-first-drop.md#which-widths-the-bits-detect)

Thus all active indices of $V_{\rm lin}$ are below $17M_{\rm lin}/6$. The angular argument above used only equality with the benchmark factors through index $M-1$ and an upper bound $O(M)$ on the number of active indices after a loss. It therefore gives exactly the same limits, with first crossing at $y\asymp1/M_{\rm lin}$. This also covers $M_{\rm lin}=1$ and empty support.

Starting from $4096M_{\rm lin}$, the first dyadic width at or above $17(4096M_{\rm lin})/6$ is less than twice that value. Starting from $D$, at least one of the two integers beginning at $\lceil17D/(6\cdot4096)\rceil$ is prime to $31$. Consequently

~~~math
 D<\frac{17}{3}\,4096M_{\rm lin},\qquad
 M_{\rm lin}\le\left\lceil\frac{17D}{6\cdot4096}\right\rceil+1.
~~~

If the first crossing is at $y_0 2^{-j}$, these inequalities give $2^j\asymp 1+D/4096$. The constants are independent of the winning unit and of the first-drop width. To exclude every drop it suffices, on this linear schedule, to show that the angular statistic has positive upper limit as $y$ decreases to zero.
