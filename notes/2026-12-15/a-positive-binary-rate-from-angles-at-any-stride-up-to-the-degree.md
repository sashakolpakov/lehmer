# A positive binary rate from angles at any stride up to the degree

Let $x$ be a nontorsion algebraic unit of degree $d$, put $H=\log M(x)$, and write $Y_n(x)$ for the number of distinct binary subset sums of $1,x,\ldots,x^{n-1}$. For each positive integer $j$, let $\nu_j$ put mass $1/d$ at the argument of the $`j`$th power of each conjugate of $x$, counting repetitions. Use Haar probability for angular lengths. Fix an integer $V\ge1$ and $0<\eta\le1$, and set

~~~math
 A=1000V(1+\log(1/\eta))/\eta^2,\qquad
 B=4A\log(4A),\qquad \delta=\frac{1}{32 B(\log B)^3}.
~~~

If some union $U$ of at most $V$ arcs has $|\nu_j(U)-|U||\ge\eta$, define $L$ by the following formula. At every width

~~~math
 L=\max\left(\frac{d\delta}{j},\frac{1}{A(64+8j/d)}\right),\qquad H\ge L,\qquad
 Y_n(x)\ge\exp\left(\frac n6\min\left(\frac18,L\right)\right).  \tag{1}
~~~

In particular one discrepancy at any stride $j\le Cd$ gives a common positive exponent for fixed $V,\eta,C$, regardless of how the field degree changes on powering. This applies even to sources whose original eigenangles have small arc discrepancy. The earlier result bounded the degree of a small-measure powered factor and used independence of its residue classes of positions. The relevant parameter here is the absolute logarithmic Weil height of the power. The varying-power equidistribution implication was already known for Salem conjugates. If the powered degree $D$ satisfies $D\ge2A(2+\log D)$, one can also include $d/(8Aj)$ in the maximum defining $L$. For fixed $\eta$, this gives a positive exponent even with a growing number of arcs when $jV/d$ stays bounded and $V\log D/D$ tends to zero. [Earlier finite degree cutoff](a-finite-degree-cutoff-from-the-angular-discrepancy-of-a-cyclic-word-relation.md) · [Earlier proof for powered Salem angles](../../research/lehmer-mahler-measure/compact-fourier-sampling-and-powered-angular-discrepancy-for-salem-numbers.md)

## A height bound from a union of arcs

Put $z=x^j$, $D=[\mathbb Q(z):\mathbb Q]$ and $h=\log M(z)/D=jH/d$. Every embedding of $\mathbb Q(z)$ has the same number $d/D$ of extensions to embeddings of $\mathbb Q(x)$, so $\nu_j$ is the normalized conjugate measure in degree $D$. We show that the discrepancy forces $h\ge\delta$. The one-arc theorem of Baker and Masser also gives a height bound by summing its discrepancy estimates over the arcs. Here the dependence on $V$ in $1/\delta$ is linear up to logarithms. [Baker and Masser, Theorem 1.10](https://doi.org/10.1093/imrn/rnac197)

Suppose $h\le1/(8A)$, as the other case already gives $h>\delta$. Fold the conjugates to $a_i=r_i e^{i\theta_i}$ in the closed unit disk by sending an exterior root $g$ to $1/\bar g$. For $s_l=\sum_i a_i^l$ the discriminant proof gives

~~~math
 \sum_{l=1}^D |s_l|^2/l\le \exp(1)D J,\qquad
 J=2+\log(D e^{2Dh}/|\mathrm{disc}(z)|^{1/D})\le 2+\log D+2Dh .
~~~

Here the discriminant is that of the minimal polynomial. The energy proof uses the product bound on root distances, integrality of this discriminant and Poisson smoothing at $e^{-1/D}$. Those estimates hold for units of every signature and measure. Also $\sum_i(1-r_i)\le\sum_g |\log|g||=2Dh$. [Folded-power discriminant calculation](separated-conjugates-in-a-prescribed-angular-interval.md#the-discriminant-bounds-a-smoothed-angular-energy)

Take $K=\lceil512V/\eta^2\rceil$ and $\epsilon=\eta/(8V)$. If $D<K$ then $D<B$. Otherwise enlarge the arc union with positive mass excess by $2\epsilon$ at both ends, using the complement for a deficit. Its increase in normalized length is at most $2V\epsilon/\pi$. Smooth each conjugate by its Poisson probability measure and the Fejér kernel of order $K$. For angles $0<|v|\le\pi$ and $0\le r<1$, the Poisson kernel satisfies $P_r(v)\le2\pi^2(1-r)/v^2$. Indeed $(1-r)^2+4r\sin^2(v/2)\ge\sin^2(v/2)$, including $r<1/4$ since $(1-r)^2\ge1-4r$. Boundary points use point masses. The Fejér bound is $\pi^2/(Kv^2)$. The total mass leakage is at most $\pi(4Dh+D/K)/\epsilon$. Since $K\le513V/\eta^2$ and $h\le1/(8A)$, we have $4hK<1/2$. Thus leakage plus enlargement costs less than $\eta D/5$, by $1/(4\pi)+12\pi/512<1/5$.

Write $W$ for the enlarged union. By Cauchy–Schwarz and the energy bound, the squared smoothed excess on $W$ is at most $4\exp(1) D J\sum_{l<K,\ l\ge1} l|\widehat{\mathbf1_W}(l)|^2$. The latter sum is at most $52V(1+\log(1/\eta))$. This follows by translating the interval union by $1/N$ radians for each dyadic $N$, bounding its symmetric difference in Haar length by $\min(1,V/(\pi N))$ and summing the Fourier blocks. The smoothed excess is at least $4\eta D/5$, so $D\le A J$. Since $2Ah\le1/4$, we obtain $D\le(4/3)A(2+\log D)$. For $A\ge1000$, $B=4A\log(4A)>(4/3)A(2+\log B)$, so monotonicity of $D/(2+\log D)$ gives $D<B$. [Angular smoothing and dyadic estimate](a-finite-degree-cutoff-from-the-angular-discrepancy-of-a-cyclic-word-relation.md#a-degree-bound-for-a-union-of-arcs-with-arbitrary-endpoints)

For $8\le D<B$, Voutier gives $Dh>\tfrac14(\log\log D/\log D)^3>1/(32(\log D)^3)$, proving $h>\delta$. For $D<8$, apply Dimitrov's theorem to the reciprocal polynomial of the minimal polynomial, with constant one. Some conjugate of $z$ has modulus at least $2^{1/(4D)}$, giving $h\ge\log2/(4D^2)>\delta$. This proves the first inequality of (1). [Voutier's degree bound](https://arxiv.org/abs/1211.3110) · [Dimitrov's house bound](https://annals.math.princeton.edu/articles/22975)

## Controlling the powered degree by the original measure

In the preceding estimates, assume first that $D\ge K$ and $h\le1/(8A)$. Then $D\le AJ$. The relative norm bound at every power gives

~~~math
 \frac{\log(2D)+1/2}{D}\le32H .
~~~

Indeed $\xi=N_{\mathbb Q(x)/\mathbb Q(z)}(x)$ is a nontorsion algebraic unit with $\xi^j=z^{d/D}$ and $\deg\xi\le D$. Its logarithmic Mahler measure is at most $H$ by the height power law. A degree lower bound for its measure thus controls $1/D$ using the original $H$, independently of $j$. The explicit constant uses Dimitrov in degrees up to 63 and Voutier thereafter. Along $H\to0$ the same left side is $o(H^r)$ uniformly over all $j$ for each fixed $r>0$. [Relative norm, uniform asymptotic and constant 32](../../research/lehmer-mahler-measure/a-coefficient-correlation-bound-for-every-multiple-of-a-small-measure-factor.md)

Since $2+\log D\le2(\log(2D)+1/2)$, it follows that $1\le A J/D\le A(64H+2jH/d)$. If $D<K$ then $32H\ge 1/D>1/K$ with $K\le A$, while $h>1/(8A)$ gives $H>d/(8Aj)$. All three cases give $H\ge1/[A(64+8j/d)]$. If the observed degree satisfies $D\ge2A(2+\log D)$, then $D>K$ and $A(2+\log D)/D\le1/2$. In this case $h\le1/(8A)$ would give $1\le A J/D\le1/2+1/4$, so the stronger bound $H>d/(8Aj)$ holds.

## Binary words and the linear stride range

Let $s=\min(H,1/8)$ and $\Theta(t)=\sum_{k\in\mathbb Z}e^{-tk^2}$. The two-group binary inequality and monotonicity give

~~~math
 \frac{\log Y_n(x)}n\ge\tfrac12\log\frac{\Theta(1/2)}{\Theta(e^{4s}/2)}>s/6 .
~~~

For the strict bound, the terms $k=\pm1$ alone give a difference of at least $4s/\exp(1)$ between the two theta values, since $e^{4s}/2<1$. The first theta value is below $1+\sqrt{2\pi}<4$ by integral comparison. Now use $\log(a/b)\ge(a-b)/a$ for $a\ge b>0$. This proves (1). [Two-group inequality for binary sums](which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md#comparing-exponential-growth-with-an-explicit-remainder)

For the finite group test let $G$ be the polynomial gcd of differences of binary words agreeing at a given width $a$ at the prime multiplier $y$. If a monic irreducible nontorsion unit factor $P$ of $G$ has root $x$ as above, every equality at $y$ through width $a$ holds at $x$. Hence (1) bounds $Y_n(y)$ for every $1\le n\le a$. A collision-free list has $2^n$ distinct sums there. Testing $1\le j\le\lfloor Cd\rfloor$ requires only the finite cyclic ordering of powered algebraic arguments. For rational $\eta$ the discrepancy threshold can be tested exactly by endpoints at these arguments. [Collision partition and endpoint test](a-finite-degree-cutoff-from-the-angular-discrepancy-of-a-cyclic-word-relation.md)

For fixed $V,\eta$ the first such stride, if one exists, satisfies $j\ge d\delta/H$. Therefore if $H\to0$, the angular measures of *all* powers through any fixed multiple of $d$ become uniform on unions of $V$ arcs simultaneously. More generally one may vary $V,\eta$ and retain a uniform positive binary exponent wherever $j B(\log B)^3/d$ stays bounded. When $H\to0$, the largest discrepancy over all unions of $V$ arcs and all $j\le Cd$ tends to zero whenever $VH\to0$. Thus even the histograms on a growing number $V=o(1/H)$ of angular bins approach the vector of bin lengths in total variation, uniformly at these strides. In fact, for every fixed $r>0$, angular discrepancies still vanish under $V\le H^{-r}$ and $VjH/d\to0$. To see this, fix any $\eta>0$, so $A=O_\eta(V)$. The relative norm bound makes $A(2+\log D)/D=o(1)$ uniformly, forcing $D\ge2A(2+\log D)$ eventually. Any discrepancy of size $\eta$ would then require $jH/d>1/(8A)$.

Along low-rate short prime-cycle inputs, the exact collision lift has $H\to0$ by the two-group inequality. The unrestricted rate remains open for lifts with no discrepancy at these scales. [Short prime-cycle lift](../2026-12-14/the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md)

## An explicit rate near equally spaced directions

There is a larger numerical rate when many powered arguments approach one sign. Choose $`\sigma\in\{1,-1\}`$. Suppose a fraction $\gamma>0$ of the $d$ conjugates has mean chord distance at most $\tau$ from $\sigma$ after taking the $`j`$th power of its unit phase. Put $b=2^{-(1-\gamma)/\gamma}$. Then

~~~math
     H\ \ge\ \frac dj\,\frac{\gamma(b-\tau)}{2+b}
                 \qquad(\tau\lt b).                                      \tag{2}
~~~

Indeed the nonzero integer norm of $x^j-\sigma$ is at least one. For a conjugate $g$, the distance $|g^j-\sigma|$ divided by $\max(1,|g|^j)$ equals the distance from $\sigma$ to the folded point of radius $e^{-j|\log|g||}$ on the same ray as $g^j$. Its distance is at most two, and at most its unit-phase chord distance plus $1-e^{-j|\log|g||}$. The sum of the radial errors is at most $2jH$. With $w=jH/d$, arithmetic–geometric mean on the selected conjugates gives $1\le e^w 2^{1-\gamma}(\tau+2w/\gamma)^\gamma$. Thus $\tau+2w/\gamma\ge b e^{-w/\gamma}\ge b(1-w/\gamma)$, proving (2).

For example, suppose at least three quarters of the phases at stride $j\le d$ lie within $1/4$ radian of a common direction. The occupied arc must intersect its reflection by conjugation since both contain more than half of the roots. Its center is therefore within $1/4$ radian of a sign. The selected phases have chord distance at most $1/2$ from that sign. At $\gamma\ge3/4$, $b\ge2^{-1/3}>793/1000$, so (2) gives $H>0.078$. Consequently $Y_n(x)>\exp(0.013n)$ at every width. At $j=d$ the original angles may occupy all the regularly spaced preimages around the entire circle.
