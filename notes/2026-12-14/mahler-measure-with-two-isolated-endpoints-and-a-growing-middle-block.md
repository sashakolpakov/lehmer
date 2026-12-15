# Mahler measure with two isolated endpoints and a growing middle block

Let $u>w\ge1$ be integers. Let $H(X)=\sum_{|i|\le w}h_iX^i$ be an integral Laurent polynomial with $h_i=h_{-i}$. Write $m=\log M$ for logarithmic Mahler measure and set

~~~math
 G(X)=X^{2u}+X^uH(X)+1,\qquad
 I(H)=m\big(Y+Y^{-1}+H(X)\big),\qquad b=\frac{\log(11/4)}{12}.
~~~

The number of terms of $H$ can increase with $u$. The following two degree-tail bounds hold.

* For $u\ge2^{30}$ and $w\le u^{2/3}/256$, every noncyclotomic $G$ has $m(G)\ge b/2$, with unrestricted coefficient magnitudes. Throughout $w=o(u^{2/3})$, the noncyclotomic sections have $\liminf m(G)\ge b$.
* If $2+\sum_i|h_i|\le u^A$ for fixed $A>0$ and $w=o(u/\log u)$, then $m(G)-I(H)\to0$. Consequently the noncyclotomic members have $\liminf m(G)\ge b$. An effective positive margin also holds for $w\le c_Au/\log u$ with $c_A>0$ sufficiently small.

Here noncyclotomic means that at least one root lies off the unit circle. The conclusions transfer to an irreducible polynomial $P$ when $G=CP$ and $C$ is a product of cyclotomic polynomials, including $C=1$. The determinant inequality $R_k(P)\ge M(P)^2$ then supplies the corresponding uniform Gram margin. They also give positive binary subset-sum growth at the original eligible prime multipliers whose short signed-return partition lifts to such a $P$, using $s(P)\ge(1-M(P)^{-2})/2$. Other factorizations can distribute the measure among several factors. [Determinant inequality](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md) · [Transfer at the original binary width](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

The torus comparison available for arbitrary coefficients and supports gave a positive margin at $w\le\eta\sqrt u$ for a sufficiently small absolute $\eta$. General three-block polynomials can have a positive torus-comparison error at square-root width. Here the outer terms are monomials. The first bound below only needs a small error on inputs whose own Mahler measure is small. [Earlier comparison](../../research/lehmer-mahler-measure/a-mahler-gap-for-growing-blocks-in-arbitrary-reciprocal-signatures.md#sampling-several-coefficient-blocks) · [Three-block examples with large coefficients](../../research/lehmer-mahler-measure/sharpness-of-the-square-root-block-width-for-torus-sampling.md)

## A coefficient-sensitive error bound

Use the parameters

~~~math
 L=2+\sum_i|h_i|,\quad
 \delta=\min(1,2w/u),\quad
 r=\left\lceil\frac{\log(4L)}{\log(u/w)}\right\rceil,\quad J=r+1 .
~~~

There is a two-sided estimate

~~~math
 |m(G)-I(H)|
 \le \delta\left(\log L+J\big(1+\log(2J/\delta)\big)\right).          \tag{1}
~~~

Take $V(t)$ to be the probability that $|2\cos(u\theta)+H(e^{i\theta})|\le t$ for uniform $\theta$, and $U(t)$ the analogous probability when the angle of the first cosine is independent. Conditional on $u\theta$ modulo $2\pi$, the allowed angles of $H$ form a rotated equally spaced grid of size $u$. A nonconstant real trigonometric polynomial of degree $w$ has at most $2w$ monotonicity intervals per circle, by counting the zeros of its derivative. For fixed first cosine, its sublevel within each half-open monotonicity interval is an interval or a point. The discrepancy of the grid on each such set is at most $1/u$. Thus $|V(t)-U(t)|\le\delta$ for all $t$. A constant $H$ gives identical distributions.

We also have $V(t)\le2Jt^{1/J}$ for $0<t\le1$. Write $g(\theta)=2\cos(u\theta)+H(e^{i\theta})$. Divide the circle into $4u$ arcs centered alternately at extrema and zeros of the cosine derivative of order $r$. On each arc, one of the orders $j=r,r+1$ has outer derivative of absolute value at least $`\sqrt2\,u^j`$. The inner derivative is at most $Lw^j\le u^j/4$. Hence $|g^{(j)}|\ge u^j$ throughout the arc.

For a real function with this derivative bound on an interval, its sublevel of height $t$ has length at most $(2j/u)t^{1/j}$. To see this, if its length is $s>0$, choose $j+1$ quantiles in the closure separated successively by at least $s/j$. The divided difference at these points has magnitude at most $t(j/s)^j2^j/j!$ by its interpolation formula. The mean value theorem bounds it below by $u^j/j!$. Summing the resulting length estimate over the arcs and dividing by $2\pi$ proves the claimed bound on $V$. [Sublevel estimates by divided differences](https://arxiv.org/abs/math/0311013)

For $U$, fix the inner angle and factor the monic quadratic $Y^2+H(X)Y+1$. A sublevel point must lie within distance $\sqrt t$ of one of its two roots. The fraction of a circle in a disk of radius $s\le1$ is at most $s$. For $s<1$ the longest such arc has half-angle at most $\arcsin s$, as follows from the tangent lines from the circle center. Thus $U(t)\le2\sqrt t$ and $|U(t)-V(t)|\le2Jt^{1/J}$ for $0<t\le1$. Integrate the minimum of this estimate and $\delta$ against $dt/t$ from zero to $L$, using just $\delta$ above one. Both distributions equal one above $L$. Splitting at $(\delta/(2J))^J$ yields (1).

Put $q=u/w$. If $L\le u^A$ and $q\ge\log u$, then $J\ll_A 1+\log u/\log q$. Here $\log(J+1)\ll_A\log q$ for all large $u$, so (1) is $O_A((w/u)\log u)$. This implies both polynomial-height claims by the positive torus bound below. The displayed constants in (1) give a direct finite comparison at each input.

## Controlling the coefficient height by the two-dimensional integral

For every integral $H$, either $I(H)\ge b$ or $G$ is cyclotomic. The torus bound follows by taking the Mahler measure of the integral Frobenius difference between the eleventh trace Chebyshev polynomial of $H$ and $H(X^{11})$. In the zero-measure case, $H$ takes values in $[-2,2]$, and Parseval leaves only constants in that interval and the signed harmonics $\pm(X^j+X^{-j})$. These produce cyclotomic sections since $w<u$. [Torus gap and equality cases](../../research/lehmer-mahler-measure/a-uniform-gap-for-widening-reciprocal-blocks.md#the-integer-congruence-supplying-the-lower-bound)

We use the size of this same integral to absorb the unknown coefficient height in (1). Put $A_0=I(H)+\log2$. The quadratic fiber formula gives $\log^+|H(e^{is})|\le\log2+\mathop{\rm arcosh}(\max(1,|H(e^{is})|/2))$, whose mean is $A_0$ on the right. Let $Q(X)=X^wH(X)$ and $0<t\le1$. The Poisson kernel at radius $e^{-t}$ is bounded by $(1+e^{-t})/(1-e^{-t})\le 1+2/t$. The subharmonic mean inequality applied to $\log|Q|$ bounds the logarithm of its maximum on that circle by $(1+2/t)A_0$. The maximum on the unit circle is at most $e^{2wt}$ times the maximum at radius $e^{-t}$, by the maximum principle applied to $z^{2w}Q(1/z)$. Each coefficient is bounded by the unit-circle maximum. Taking $t=\min(1,\sqrt{A_0/w})$ gives

~~~math
           \log L\le \log(2w+3)+5A_0+4\sqrt{w A_0}.                    \tag{2}
~~~

One can discard $H=0$ directly. At any remaining input it is enough to consider $h=m(G)\le1$ to prove the asserted lower margin. Then $L\le e 2^{2u}$ by the elementary symmetric functions of the roots of the monic polynomial $G$. Assume $u\ge2^{30}$ and $w\le u^{2/3}$. Hence $\log q\ge(\log u)/3$, $J\le2+3\log(4L)/\log u\le u$, and $\delta=2w/u<1$. The bound $\log(2J/\delta)=\log(Ju/w)\le2\log u$ in (1) implies

~~~math
 |h-I(H)|\le\frac{2w}{u}\left(10\log L+6\log u+9\log4\right).         \tag{3}
~~~

For noncyclotomic $G$, write $I=I(H)\ge b>1/12$. Thus $A_0/I<10$ and $\sqrt{A_0}/I<11$. For the second inequality, the left side decreases with $I$ and $12\sqrt{1/12+\log2}<11$. Since $\log(2w+3)\le\log u+\log5$, (2) and (3) yield

~~~math
 \frac{|h-I|}{I}
 \le \frac{2w}{u}\left(192\log u+900+440\sqrt w\right).               \tag{4}
~~~

In particular the right side tends to zero for $w=o(u^{2/3})$. If $w\le u^{2/3}/256$, its last contribution is at most $880/4096<1/4$. The other contribution is at most $(192\log u+900)/(128u^{1/3})<1/8$ for $u\ge2^{30}$, since it decreases there and $\log(2^{30})<21$. This proves the claimed $b/2$ bound for the high degrees.

## A uniform numerical margin over all degrees in the width range

Every noncyclotomic member with $w\le u^{2/3}/256$ satisfies $m(G)>1/2048$. The high-degree estimate above covers $u\ge2^{30}$. If $u<2^{30}$, choose a noncyclotomic irreducible factor $P$ of $G$ and put $d=\deg P\le 2u$. All such factors are monic units. For $8\le d\le2^{31}$, Voutier gives

~~~math
 m(P)>\frac{1}{4}\left(\frac{\log\log d}{\log d}\right)^3>\frac{1}{2048}.
~~~

Indeed $t\mapsto(\log t)/t$ increases up to $e$ and decreases thereafter. Its values at $t=\log8$ and $t=31\log2$ both exceed $1/8$. For $d<8$, Dimitrov's theorem gives a root of modulus at most $2^{-1/(4d)}$ after normalizing the constant coefficient to one. The root product of a unit has absolute value one, so $m(P)\ge(\log2)/(4d)>1/2048$. In either case $m(G)\ge m(P)$. [Voutier's effective height bound](https://arxiv.org/abs/1211.3110) · [Dimitrov's house bound](https://annals.math.princeton.edu/articles/22975)

In particular, any noncyclotomic irreducible $P$ with a representation $CP=G$ in this width range, with $C$ cyclotomic or a product of cyclotomic polynomials (including the empty product), satisfies $R_{d^2}(P)\ge e^{2m(P)}>1+1/1024$. For $d\ge2^{31}$ the degree condition $u\ge d/2$ already guarantees $m(P)\ge b/2$. This closes the determinant inequality across all degrees in the stated family. The unrestricted determinant and cyclic subset-sum gaps remain open.
