# Modular approximation on compact disks and at two cusps of the first-drop selector

The degree-ten benchmark gives an exact modular unit. For the unrestricted generating function, products of rational translates of a single level-six modular unit give arbitrarily accurate approximations on compact subsets, even if a first drop occurs. At two equivalent points approaching cusps, the best logarithmic error has a sharp threshold. This remains true when the approximating unit and its level change at every height.

## The selector and the two-point error

Let $`P`$ range over minimal polynomials of nontorsion algebraic units. At width $`j`$ let $`G_j`$ be the minimum of $`2^{\deg P}\|P^{[j]}\|_1`$, where $`P^{[j]}`$ raises the roots to the $`j`$th power with multiplicity and the norm sums the absolute coefficients. Write $`q=e^{2\pi iz}`$ and set

~~~math
 S=\{m\ge1:G_{64m^6}/1024\text{ is an odd integer}\},\qquad
 V(z)=q^{-30}\prod_{m\in S}(1-q^m)^{24}.
~~~

The arithmetic reduction gives two possibilities. If the degree-ten Lehmer polynomial has minimal measure, $`S=\{m\ge1:31\nmid m\}`$ and $`V=V_0=\Delta(z)/\Delta(31z)`$. A smaller unit gives a first dyadic score drop, and then $`S`$ is a finite subset of the same allowed integers. The level 31 arises because the two irreducible quintic factors of the benchmark modulo two have roots of order 31. [Arithmetic dichotomy at these widths](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval) · [Benchmark factorization and modular unit](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#the-modular-unit-of-one-polynomial)

Put $`\gamma_c z=z/(cz+1)`$. At height $`y\ge1`$ take the infimum $`E(y)`$ of

~~~math
 \max_{w\in\{iy,\,\gamma_c(iy)\}}
           \left|\log|V(w)|-\log|F(w)|\right|
~~~

over positive multiples $`c`$ of 31 and over weight-zero congruence modular units $`F`$ invariant under $`\gamma_c`$. A modular unit is a modular function whose zeros and poles are all at cusps. The level, the unit and $`c`$ are free at each height. The following bounds hold even when every model must have leading Fourier coefficient one at infinity.

* With no drop, $`E(y)=0`$ for every $`y`$.
* After a drop, $`E(y)=30\pi y+O_S(1)`$. Any improvement to $`(30\pi-\epsilon)y`$ for a fixed $`\epsilon>0`$ along an unbounded sequence of heights rules out a first drop.

For the first assertion choose $`F=V_0`$ and $`c=31`$. On both branches the leading monomial gives $`\log|V(iy)|=60\pi y+O(e^{-2\pi y})`$ with an absolute error constant by summing the logarithms over all positive indices. Suppose $`S`$ is finite. Since $`\Im\gamma_c(iy)=y/(1+c^2y^2)`$, the triangle inequality gives, uniformly in $`c`$,

~~~math
 \log|V(\gamma_c(iy))|\le 60\pi/y+24|S|\ln 2 .                         \tag{1}
~~~

A model takes the same value at the two points, so at least one error is at least half the absolute difference of the target logarithms. For the matching upper bound use the normalized model $`F(z)=\Delta(z)/\Delta(16z)`$ and $`c=496`$. It has pole order 15 at infinity. At the other point $`q`$ tends to a primitive 496th root. Since $`31\nmid m`$ on $`S`$, each of the finitely many target factors tends to a nonzero number. The target logarithms are $`60\pi y+O(1)`$ and $`O_S(1)`$, while the model logarithm is $`30\pi y+O(e^{-2\pi y})`$ at both points.

A weaker sufficient estimate dispenses with a model altogether. It suffices that $`|V(\gamma_c(iy))|`$ be unbounded along some sequence $`y\to\infty`$ with $`31\mid c`$. Equation (1) excludes even arbitrarily slow unbounded growth after a drop. On the full branch those values equal $`|V(iy)|`$. Proving unboundedness directly for the actual minima remains open.

One can use a straight radius to a single prescribed root of unity. Put $`\zeta=e^{2\pi i/31}`$ and write $`V(q)`$ for the same periodic function in its disk coordinate. On the full branch, $`z=1/31+iy`$ is equivalent under $`\Gamma_0(31)`$ to $`-1/31+i/(31^2y)`$, by applying $`\gamma_{31}^{-1}`$. Taking $`r=e^{-2\pi y}`$ gives

~~~math
 \lim_{r\uparrow1}(-\ln r)\ln|V(r\zeta)|=\frac{120\pi^2}{31^2}.
~~~

On the finite branch $`V(r\zeta)`$ tends to a finite nonzero number, since $`\zeta^m\ne1`$ for every retained $`m`$. Thus mere unboundedness at this one root would suffice. Averaging the normalized logarithm over its conjugates gives an exact positive sum at each radius,

~~~math
 \frac1{30}\sum_{a=1}^{30}\ln\left|(r\zeta^a)^{30}V(r\zeta^a)\right|
 =\frac{24}{30}\sum_{m\in S}\ln(1+r^m+\cdots+r^{30m}).
~~~

Indeed multiplication by $`m`$ permutes the nonzero classes modulo 31, and the product of $`1-r^m\zeta^{am}`$ over them is $`(1-r^{31m})/(1-r^m)`$. Each retained index contributes monotonically up to $`(24/30)\ln31`$ to this average. A verified finite set of retained indices therefore supplies a finite lower bound on either branch.

## Approximation inside the disk

Let $`U(z)=\Delta(z)\Delta(3z)/\Delta(2z)^2`$. This weight-zero unit on $`\Gamma_0(6)`$ has constant term one. Finite products of integer powers of its rational translates $`U(z+a/b)`$ approximate **every** zero-free holomorphic function $`f(q)`$ on the open unit disk with $`f(0)=1`$, locally uniformly. In particular $`V/V_0`$ has such approximants on both arithmetic branches. Multiplying by $`V_0`$ gives genuine modular approximants with the prescribed leading pole of the selector. [Discriminant product and modular transformation](https://dlmf.nist.gov/27.14.iv)

To prove density, write $`L(q)=\log U(z)`$ with $`L(0)=0`$. For $`n=2^v3^w l`$, $`\gcd(l,6)=1`$, the discriminant product gives

~~~math
 [q^n]L=-24\,\sigma_{-1}(l)\left(\frac{3}{2^v}-\frac{2}{3^w}\right)\ne0,\qquad
 \sigma_{-1}(l)=\sum_{b\mid l}1/b.
~~~

Indeed the divisor sum before simplification is $`\sigma_{-1}(n)-2\sigma_{-1}(n/2)+\sigma_{-1}(n/3)`$, with zero at noninteger indices. The geometric sums at two and three give the displayed coefficient. Its vanishing would require $`3^{w+1}=2^{v+1}`$.

In the compact-open topology take the closure of the additive group generated by $`L(e^{i\phi}q)`$ at rational turns $`\phi/(2\pi)`$. This group contains $`s\,\partial_\phi L(e^{i\phi}q)`$ at every real $`s,\phi`$. Take integer multiples $`k`$ of differences of two translates, with the base angle tending to $`\phi`$ and the angle increment equal to $`s/k+o(1/k)`$, both angles chosen at rational turns. Taylor expansion is uniform on compact disks. Real Riemann sums of these derivatives against $`\sin(n\phi)`$ and $`\cos(n\phi)`$ now give arbitrary real and imaginary multiples of $`q^n`$, by the nonzero coefficient at $`n`$. Thus the closure contains every analytic function vanishing at zero by Taylor approximation. Apply this to $`\log f`$ and exponentiate. Each approximant is modular on a congruence subgroup. If the translate denominators divide $`b`$, conjugation by those translations takes $`\Gamma(6b^2)`$ into $`\Gamma_0(6)`$, and rational transformations preserve meromorphy at cusps.

On any circle $`|q|=r`$, $`0<r<1`$, the closed group of logarithmic moduli of these units is exactly the space of continuous real functions of mean zero in the uniform norm. Their logarithms have zero circle mean. Conversely real parts of analytic polynomials with zero constant term give all real trigonometric polynomials of mean zero on the circle, and these are dense. The best uniform error against any continuous real target is therefore the absolute value of its mean. For the Euler product of an individual powered polynomial this produces an explicit approximation error in terms of its conjugates. [Individual polynomial and fixed-circle formula](the-best-modular-approximation-to-one-powered-unit-on-a-fixed-circle.md)

## The generating function before taking parity

For the unrestricted logarithmic scores themselves put $`g_m=\ln G_m`$, $`h=\inf_P\ln M(P)`$ and $`B(q)=\sum_{m\ge1}g_m q^m/(1+q^m)`$. Set $`E_0(q)=\sum_{m\ge1}m q^m/(1+q^m)`$. Adding $`1/24`$ to $`E_0`$ gives the weight-two Eisenstein series $`(2E_2(2z)-E_2(z))/24`$ on $`\Gamma_0(2)`$. The leading approximation holds unconditionally,

~~~math
 \max_{|q|=e^{-1/X}} |B(q)-hE_0(q)|=o(X^2).
~~~

Indeed the elementary bounds $`2^dM(P)^m\le2^d\|P^{[m]}\|_1\le4^dM(P)^m`$ give $`g_m/m\to h`$ by testing any fixed competitor for the upper bound. For the tail where $`|g_m-mh|\le\epsilon m`$, the circle error is bounded by $`\epsilon\sum_m m/(e^{m/X}-1)=O(\epsilon X^2)`$. The finitely many preceding terms cost $`O_\epsilon(X)`$.

The positive error in the Eisenstein identity at two carries information at the next order. For $`r=e^{-1/X}`$ it is

~~~math
 2B(r^2)-B(r)-B(-r)
     =\sum_{m\ge1}\frac{2g_m-g_{2m}}{\sinh(2m/X)} .
~~~

The right side is positive since testing a winner of degree $`d_m`$ at twice its width gives $`2g_m-g_{2m}\ge d_m\ln2`$. The previous sharp estimate shows that after division by $`X\ln X`$ its limit is less than $`8\ln2`$ if the benchmark persists and at least $`28\ln2`$ after a drop, allowing an infinite limit. Thus an independent upper bound strictly below $`28\ln2`$ along an unbounded sequence suffices. The leading approximation above allows both outcomes. [Sharp whole-circle estimate and degree threshold](the-sharp-error-of-modular-approximation-for-the-ordinary-score-series.md#the-three-values) · [Classical Eisenstein series](https://wstein.org/books/modform/modform/eisenstein.html)
