# A half-plane bias for the level-three threshold product

Fix $`1<t\le2`$. For a minimal polynomial $`P`$ of a nontorsion algebraic unit, let $`P^{[m]}`$ have the $`m`$th powers of its roots with multiplicity, and let $`\|P^{[m]}\|_1`$ be the sum of its absolute coefficients. Define

~~~math
 G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1,\qquad
 S=\{m\ge1:3\nmid m,\ G_m\ge t^m\},\qquad
 X_t(q)=q^{-1}\prod_{m\in S}(1-q^m)^{12}.
~~~

Write $`q=r e^{2\pi i x}`$. Let $`B_t(r)`$ be the length of the part of $`0\le x\le1`$ where $`\Re X_t(q)<0`$, and put

~~~math
 L_t(r)=\int_0^1 \frac{\Re X_t(r e^{2\pi i x})}{|X_t(r e^{2\pi i x})|}\,dx .
~~~

**Theorem.** There are absolute constants $`B_*>1/2`$ and $`\kappa>0`$. If all nontorsion units have Mahler measure at least $`t`$, then $`B_t(r)\to B_*`$ and $`L_t(r)\to-\kappa`$ as $`r\uparrow1`$. If some unit has measure below $`t`$, then $`B_t(r)\to1/2`$. In this case $`L_t(r)`$ is a polynomial and, with $`D=6\sum_{m\in S}m`$, satisfies

~~~math
 L_t(r)=-12(1-r)\sum_{\substack{m\in S\\m\mid D-1}}m
                  +O_S((1-r)^2).
~~~

Consequently the mean is strictly negative near the boundary in both cases. To prove the measure bound it suffices to show that $`-L_t(r)/(1-r)`$ is unbounded along any sequence $`r\uparrow1`$. A positive limsup for $`B_t(r)-1/2`$ also suffices. Taking $`t`$ equal to the degree-ten Lehmer measure tests the sharp first drop. Establishing either estimate independently for one $`t>1`$ would give a positive gap. That estimate remains open. [Equivalence with the dyadic first drop](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

## Why the modular product favors the left half-plane

Every candidate of degree $`d`$ satisfies $`2^d M(P)^m\le 2^d\|P^{[m]}\|_1\le4^d M(P)^m`$. Thus if every measure is at least $`t`$, the set $`S`$ consists of every positive index prime to three. One fixed competitor of measure below $`t`$ makes $`S`$ finite. In either case $`1\in S`$, since every candidate has degree at least two and unit leading and constant coefficients. On the full set, the product is exactly

~~~math
 w=X_t(e^{2\pi i z})=\left(\frac{\eta(z)}{\eta(3z)}\right)^{12}.
~~~

This is a coordinate on the genus-zero modular curve $`X_0(3)`$. Its two cusps have coordinates $`0,\infty`$, and its only elliptic point has order three and coordinate $`-27`$. Indeed at $`z_*=(1+i/\sqrt3)/2`$ the Fricke involution sends $`z_*`$ to $`z_*-1`$ and sends $`w`$ to $`729/w`$. The nome there is negative real, so $`w=-27`$. [Level-three coordinate and elliptic fiber](../2026-12-16/the-elliptic-fiber-of-the-level-three-threshold-product.md) · [Maier, genus-zero modular curves and their coordinates](https://arxiv.org/pdf/math/0611041)

Use cylindrical coordinates $`s+i\theta=\log(w/27)`$, with $`\theta`$ taken modulo $`2\pi`$. The curvature $`-1`$ metric is $`\rho(s,\theta)|ds+i\,d\theta|`$. Off the cone point it obeys $`\Delta\log\rho=\rho^2`$. At the cone point $`(0,\pi)`$, a local uniformizing coordinate on the upper half-plane is comparable in magnitude to a cube root of the displacement in the cylinder. The density is therefore comparable to the inverse two-thirds power of that displacement. At both ends $`\rho(s,\theta)=(1+o(1))/|s|`$ uniformly in angle. This follows by writing the width-normalized cusp metric as $`|du|/(|u|\log(1/|u|))`$. The coordinate $`u`$ is a nonzero constant times $`w`$ or $`1/w`$ to first order. [Cusp metric in a local coordinate, Lemma 2.1.1](https://www3.math.kyushu-u.ac.jp/~weng/otw.pdf#page=8)

On the half-cylinder $`-\pi/2<\theta<\pi/2`$ compare the metric with its reflection across the imaginary axis. Put

~~~math
 v(s,\theta)=\log\rho(s,\pi-\theta)-\log\rho(s,\theta).
~~~

The two boundary values are zero, as is the uniform limit at both ends. At the reflected cone point $`(0,0)`$, one has $`v\to+\infty`$. A negative value would give an interior negative minimum. At such a minimum the curvature equation gives $`\Delta v=\rho(s,\pi-\theta)^2-\rho(s,\theta)^2<0`$, a contradiction. The strong maximum principle applied to $`\Delta v-cv=0`$, with $`c>0`$ the divided difference of $`u\mapsto e^{2u}`$, now gives strict positivity off the reflected cone point. In particular the left half-plane has larger hyperbolic area density at each matched pair.

Let $`d\mu`$ be normalized hyperbolic area. Integrating the strict comparison proves $`B_*=\mu(\Re w<0)>1/2`$. Pairing the same points with the weights $`\cos\theta`$ and $`-\cos\theta`$ gives $`\int\cos\theta\,d\mu=-\kappa<0`$. The cone is locally integrable for area and the imaginary axis has area zero. Equidistribution of the closed horocycles $`z=x+iy`$, $`r=e^{-2\pi y}`$, gives precisely these limits for the two bounded observables. The compactly supported version suffices by exhaustion, since the limiting hyperbolic probability has total mass one. [Burrin, Shapira and Yu, Proposition 2.3](https://link.springer.com/article/10.1007/s00208-021-02267-7)

The reflection argument also applies to any diameter with direction $`0<\phi<\pi`$. Use the half-plane missing the cone point, and reflect $`\theta\mapsto2\phi-\theta`$. Choosing $`\phi=(\theta_1+\theta_2)/2`$ proves strict increase of the density for $`0\le\theta_1<\theta_2\le\pi`$ at regular points on each circle of fixed radius. Complex conjugation preserves the metric. After integrating in radius, every proper arc of positive length centered on the negative real direction consequently receives more than its uniform share of the phase measure.

## The angular mean as one series in the score coefficients

Write

~~~math
 A(q)=\prod_{m\in S}(1-q^m)^6=\sum_{j\ge0}a_jq^j,\qquad
 \frac1{A(q)}=\sum_{j\ge0}b_jq^j .
~~~

At every $`0<r<1`$ there is an exact identity

~~~math
                         L_t(r)=\sum_{j\ge1}a_j b_{j-1}\,r^{2j-1}.
~~~

Indeed, for $`\zeta=e^{2\pi ix}`$, the phase of $`X_t(r\zeta)`$ equals $`\zeta^{-1}A(r\zeta)/A(r/\zeta)`$. Integration takes the constant Fourier coefficient. Both Taylor expansions converge absolutely on this circle, and their coefficients are real.

In the finite case $`A`$ is a reciprocal polynomial of degree $`D`$. On the unit circle, away from its finitely many zeros, the phase of $`X_t`$ therefore tends to $`\zeta^{D-1}`$. Since $`D-1\ne0`$, its argument is uniform. Dominated convergence gives the stated limiting half-plane proportion. The mean is a finite polynomial in $`r`$, and reciprocity gives

~~~math
 \begin{aligned}
 L_t(1)&=[q^{D-1}]A(q)/A(q)=0,
 \\ L_t'(1)&=-2[q^{D-1}]\,qA'(q)/A(q)
           =12\sum_{\substack{m\in S\\m\mid D-1}}m .
 \end{aligned}
~~~

For the derivative, replace $`j`$ by $`D-k`$ in $`\sum(2j-1)a_jb_{j-1}`$. The constant part $`2D-1`$ multiplies $`L_t(1)=0`$. Expanding the logarithmic derivative supplies the divisor sum. The summand at $`m=1`$ makes the slope positive. Thus every finite product gives a negative mean just inside the circle, with its precise linear rate.

## A uniform estimate at a single radius

If $`M`$ is the first omitted positive index prime to three, then at *every* radius

~~~math
       |L_t(r)|\le 1-r^{2D}\le 2D(1-r)<24M^2(1-r).
~~~

Indeed form the finite Blaschke product in a new disk variable $`z`$,

~~~math
 H_r(z)=\prod_{m\in S}\left(\frac{z^m-r^m}{1-r^m z^m}\right)^6 .
~~~

Its boundary modulus is one and $`H_r(0)=r^D`$. The boundary phase of $`X_t(r\zeta)`$ is $`\zeta^{D-1}\overline{H_r(\zeta)}`$. Hence $`|L_t(r)|=|[z^{D-1}]H_r(z)|`$. For any analytic disk map $`H`$ the magnitude of every positive coefficient $`[z^k]H`$ is at most $`1-|H(0)|^2`$. Average $`H`$ over the $`k`$th roots of unity acting on its argument. The resulting disk map has the form $`h(z^k)`$, and Schwarz–Pick at zero for $`h`$ gives the bound. Here $`D-1\ge1`$.

A winner at $`M`$ has degree $`d`$ and measure $`\mu`$ with $`2^d\mu^M<t^M`$. For all $`m\ge2M`$, it follows that $`4^d\mu^m<t^m`$. Thus every member of $`S`$ is smaller than $`2M`$, and $`D=6\sum_{m\in S}m<12M^2`$. In particular, if a drop exists, a bias of magnitude $`\delta>0`$ at radius $`r`$ forces its first omitted index to exceed $`\sqrt{\delta/(24(1-r))}`$.
