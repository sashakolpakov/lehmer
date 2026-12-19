# A discriminant bound for nearly coincident powers

An exact substitution in the variable of a minimal polynomial produces a regular polygon over each original root. If the degree stays fixed on powering, a close approximation to this pattern is expensive. We bound that expense at the scale of the [two-translation cubic defect](stability-at-the-negative-end-of-the-cubic-defect.md).

## The bound

Let $\alpha$ be a reciprocal algebraic unit of degree $d$ with no root of unity among quotients of distinct conjugates. Put $H=\ln M(\alpha)>0$ and let $\delta$ be the deficit in the [stability theorem](stability-at-the-negative-end-of-the-cubic-defect.md#statement) for the product with zeros reciprocal to the expanding conjugates. If $H+\delta\to0$, the polygon size $q$ in (1) of that theorem satisfies

~~~math
           \boxed{\displaystyle
              q\ln\frac1{H+\delta}\ll d H .}                         \tag{1}
~~~

In particular $q=o(dH)$. All but $o(H)$ of the expanding log measure comes from $o(dH)$ conjugates. The previous [fourth moment estimate from products](../2026-12-18/the-fourth-moment-from-products-of-conjugates.md) gives positive mass on $O(d(H/\ln(1/H))^{1/3})$ roots at any positive fraction of maximal fourth moment. Here we use proximity to the maximum.

## A bound for a cluster off the circle

Let $z_1,\ldots,z_d$ be the distinct roots of a monic integer polynomial with nonzero constant coefficient and log Mahler measure $h$. Suppose $r$ of them lie within $\epsilon u$ of $\xi e^{-u}$, where $|\xi|=1$, $0<u<1/4$ and $0<\epsilon<1/20$. Then

~~~math
        \boxed{\displaystyle
          r(r-1)\ln\frac1{4\epsilon}\le2(d-1)h+O(d\ln(2d)).}         \tag{2}
~~~

In particular the ratio inside the logarithm uses the radius of the cluster **relative** to its distance from the circle. No assumption on the other roots is needed.

Write $z_i=e^{s_i+\mathrm i\theta_i}$ and $v_i=e^{-|s_i|+\mathrm i\theta_i}$. For $i\ne j$ we have

~~~math
 |z_i-z_j|\le e^{s_i^++s_j^+}|1-v_i\bar v_j| .
~~~

Indeed the squares after dividing by $2e^{s_i+s_j}$ compare $\cosh(s_i-s_j)-\cos(\theta_i-\theta_j)$ with the expression using $|s_i|+|s_j|$ instead of $s_i-s_j$. For two points in the cluster, both lie inside the disk, so $v_i=z_i$ and $v_j=z_j$. The left side is at most $2\epsilon u$ and $|1-v_i\bar v_j|\ge u/2$ by the stated ranges. Thus the right side can be multiplied by $4\epsilon$ on those ordered pairs.

For $b=e^{-1/d}$ the inequality $|1-z|\le b^{-1/2}|1-bz|$ holds at $|z|\le1$ by squaring. The log sum including the diagonal is nonpositive since

~~~math
       \sum_{i,j}\ln|1-bv_i\bar v_j|
                 =-\sum_{l\ge1}\frac{b^l}{l}\left|\sum_i v_i^l\right|^2 .
~~~

Removing the diagonal costs at most $d\ln(1/(1-b))$. Thus $\sum_{i\ne j}\ln |1-v_i\bar v_j|\le O(d\ln(2d))$. The product of the original distances over distinct ordered pairs equals the absolute discriminant, a positive integer. Taking logs proves (2).

## Application after powering

Write $\tau=H+\delta$ and use the matching in [the coefficient and root bound (1)](stability-at-the-negative-end-of-the-cubic-defect.md#statement). At least $(1-O(\tau^{1/32}))q$ vertices are matched at disk distance at most $\tau^{1/32}$. For each such match $(w,v)$,

~~~math
          |v-w|\ll \tau^{1/32} H/q,\qquad
          |v^q-\sigma e^{-H}|\ll \tau^{1/32} H .
~~~

The second bound follows from telescoping and $|w|,|v|\le1$. By reciprocity each $v$ is a conjugate of $\alpha$, and all their powers are still distinct by the assumption on quotients. Thus the minimal polynomial of $\alpha^q$ has degree $d$ and log measure $qH$. If $q\ge2$ we have at least two matched vertices for small $\tau$. Applying (2) with $u=H$ gives

~~~math
        q^2\ln(1/\tau)\ll qdH+d\ln(2d).
~~~

If the first term dominates, this proves (1). Otherwise
$q\ln(1/\tau)\ll\sqrt{d\ln(2d)\ln(1/H)}=o(dH)$, by the [degree lower bound](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#a-comparison-at-every-bit-length) $H\gg(\ln(2d))^{-3}$ and $d\to\infty$. This also handles $q=1$. Since the well matched vertices alone carry $(1-o(1))H$, the assertion on the number of roots follows.

### In terms of the finite count

For the [ordinary lift from the collision gcd](a-sharp-test-from-two-ordinary-translations-without-torsion-quotients.md#recovering-the-lift-from-the-collisions) at $D\to0$ with $pb\le n^{\lceil\log_2 n\rceil}$ and the rank test imposed, $H\sim\pi D^2/4$. The [power saving for the degree](the-low-degree-lift-for-a-long-binomial-comparison.md#reading-the-scale-back-from-the-profile) gives $d H^{-1/3}\ln(1/H)\ll1+\ln(pb)$. Indeed its short block proof uses just $D^2\asymp1/k$, $U=1+\ln(pb)\ll(\ln n)^2$ and $k\ll(\ln n)^3$ with $k$ the nearest integer to $1/H$, as in the [Tauberian lift](a-tauberian-converse-at-one-abel-parameter.md#obtaining-the-lift-without-profile-assumptions). Combining with (1) gives

~~~math
            q\ln\frac1{H+\delta}\ll
                \frac{D^{8/3}(1+\ln(pb))}{\ln(1/D)} .
~~~

The restriction on conjugate quotients enters when taking the discriminant of the powered polynomial. Without it the desired cluster can coalesce to a single point. The estimate leaves open the case of a polygon supported by a sufficiently small subset of a high-degree orbit.
