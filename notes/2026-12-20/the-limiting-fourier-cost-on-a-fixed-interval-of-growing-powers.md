# The limiting Fourier cost on a fixed interval of growing powers

Put $h=\ln\beta$ with $\beta>1$ and take $0\le j\le A/h$ with $A>0$ fixed. The [longer logarithmic interval](fourier-approximation-on-one-logarithmic-interval-of-growing-powers.md) exhibits equidistribution. On the present interval, the asymptotic cost of vanishing mean squared error modulo one for $\theta\beta^j$ is between

~~~math
 \frac{|\theta|(e^A-1)}{2}\quad\text{and}\quad |\theta|e^A,
~~~

and for fixed nonzero real $\theta$ its value as $A\to\infty$ is

~~~math
                   |\theta|e^A\left(1-\frac{\pi^2}{4A}
                                  +O_\theta(A^{-2})\right).
~~~

Here cost means total variation of the complex measure defining the Fourier correction. The order of limits matters. In these assertions $h\to0$ first.

The key step is that the integer shifts in the discrete problem can all be replaced by **one constant integer** in a limiting problem on the real line. This holds for any continuous real target in place of $u\mapsto\theta e^u$. It gives a sharp formulation of the moment construction that would be needed at a fixed scale.

## Exact variational limit

Write $\mathbb T=\mathbb R/\mathbb Z$, $e(t)=\exp(2\pi i t)$ and $`\widehat\nu(j)=\int e(jt)\,d\nu(t)`$ on the circle. Use the same sign for the Fourier transform of a finite complex measure on $\mathbb R$. Denote total variation by $V(\nu)$, and distance to the nearest integer by $\rho$. Fix $K\ge0$, $A>0$ and a continuous real function $F$ on $[0,A]$. Let $N=\lfloor A/h\rfloor$.

**Theorem.** We have

~~~math
 \begin{aligned}
 &\lim_{h\downarrow0}\ \inf_{\substack{\nu\ {\rm on}\ \mathbb T\\ V(\nu)\le K}}
 \frac1{N+1}\sum_{j=0}^N
       \rho\big(F(hj)-\Re\widehat\nu(j)\big)^2
 \\ &\qquad=\min_{\substack{\mu\ {\rm on}\ \mathbb R\\ V(\mu)\le K}}
  \frac1A\int_0^A \rho\big(F(u)-\Re\widehat\mu(u)\big)^2\,du.
 \end{aligned} \tag{1}
~~~

In particular the right minimum is attained. It vanishes exactly when, for some integer $m$ and admissible $\mu$,

~~~math
                     F(u)=m+\Re\widehat\mu(u)
                     \qquad(0\le u\le A).                         \tag{2}
~~~

The upper bound in (1) follows by taking the image of any admissible $\mu$ under $t\mapsto ht\bmod1$ and using Riemann sums. For (2), a continuous integer-valued function on the interval is constant. We prove the lower bound and attainment together.

## Separating the concentrated frequencies

Consider any sequence $h\downarrow0$ and $\nu_h$ with $V(\nu_h)\le K$. Partition $[0,1)$ into $M=\lceil 1/h\rceil$ equal half-open cells. Order them by decreasing variation of $\nu_h$ in each cell, breaking ties arbitrarily. Denote the left endpoint of cell $\ell$ in this order by $\omega_{\ell,h}$. Let $\mu_{\ell,h}$ be the image of the restriction to this cell under $t\mapsto(t-\omega_{\ell,h})/h$. It is supported on $[0,1]$. Set all further measures and endpoints equal to zero. Then

~~~math
       \widehat\nu_h(j)=
       \sum_{\ell\ge1}e(j\omega_{\ell,h})\widehat\mu_{\ell,h}(hj).
~~~

The part of this sum after the first $R$ cells is the Fourier transform of a measure $\tau_h$ of variation at most $K$ whose variation on any one cell is at most $K/(R+1)$. It satisfies

~~~math
           \frac1{N+1}\sum_{j=0}^N|\widehat\tau_h(j)|^2
              \ll_A\frac{K^2}{R+1}.                               \tag{3}
~~~

Indeed set $D=2N+2$. Majorize the sum by twice the two-sided sum weighted by $(1-|j|/D)_+$. After dividing by $N+1$ and expanding, the absolute value of the kernel against the pair of measures is

~~~math
         4\left|\frac1D\sum_{k=0}^{D-1}e(k(t-s))\right|^2
             \ll \frac1{1+D^2\rho(t-s)^2}.
~~~

For fixed $s$, there are at most two cells at circular cell distance $b$ from its own cell. The kernel on each is $O_A((1+b^2)^{-1})$ since $D/M$ is bounded below in terms of $A$. Sum over $b$ and then integrate over $s$ to get (3).

By compactness of bounded sets of measures in the weak star topology on $[0,1]$, pass to a diagonal subsequence so $\mu_{\ell,h}\to\mu_\ell$ for each $\ell$. Their transforms converge uniformly on $[0,A]$ by equicontinuity, and $\sum_\ell V(\mu_\ell)\le K$ by lower semicontinuity on each finite collection.

## Resonances and the limiting law

For each integer vector $r$ of finite support, pass to one common further subsequence so that the centered representative of $r\cdot\omega_h$ modulo one, divided by $h$, has a finite limit $a(r)$ or tends to infinity in absolute value. The vectors of the first kind form a subgroup $\Lambda$. The map $r\mapsto a(r)$ on $\Lambda$ is additive because any two centered representatives tending to zero eventually add without crossing a boundary.

Choose real numbers $a_\ell$ such that $a(r)=\sum_\ell r_\ell a_\ell$ for every $r\in\Lambda$. To see existence, first extend $a$ by rational linearity to the rational span of $\Lambda$, which is well defined by clearing denominators. Extend from a basis of that span to a basis of the space of finitely supported rational vectors, and use the values on coordinate vectors.

For $j$ uniform on $0,\dots,N$, consider

~~~math
              u=hj,\qquad
              \xi_\ell=j(\omega_{\ell,h}-h a_\ell)\pmod1 .
~~~

The joint law of $(u,\xi)$ on the compact space $[0,A]\times\mathbb T^{\mathbb N}$ converges to the product of uniform measure on $[0,A]$ and a probability law $\pi$ on the infinite torus. Indeed for any continuous function $g$ on the interval we have

~~~math
 \frac1{N+1}\sum_{j=0}^N g(hj)e\big(jr\cdot(\omega_h-ha)\big)
     \longrightarrow \mathbf1_{\Lambda}(r)\frac1A\int_0^A g(u)\,du.
~~~

For $r\in\Lambda$ the exponent tends to zero modulo one uniformly in $j$. Otherwise the frequency has distance to the integers divided by $h$ tending to infinity. The geometric sum bound on each subinterval then gives the claim by step approximation. Take $\pi$ to be a subsequential weak limit of the second marginal. These tests determine the joint law by uniform approximation using the Stone–Weierstrass theorem.

Define

~~~math
             P(u,\xi)=\sum_{\ell\ge1}
                   e(\xi_\ell+a_\ell u)\widehat\mu_\ell(u).
~~~

It is continuous by uniform convergence. For each fixed $\xi$ this is the transform of a measure of variation at most $K$ on the real line. Translate each $\mu_\ell$ by $a_\ell$, multiply it by $e(\xi_\ell)$ and sum.

Along this subsequence the discrete objective converges to

~~~math
       \int\left(\frac1A\int_0^A
                \rho\big(F(u)-\Re P(u,\xi)\big)^2\,du\right)d\pi(\xi).
                                                                    \tag{4}
~~~

For the first $R$ terms this follows by uniform convergence of the individual transforms and the convergence of the joint law. Since $\rho^2$ is 1-Lipschitz, Cauchy–Schwarz and (3) bound the discrete cost of omitting the remaining terms by $O_A(K/\sqrt{R+1})$. The infinite series in (4) has a uniformly vanishing tail.

Every inner integral in (4), including the factor $1/A$, is at least the continuum infimum. Starting with a sequence realizing the discrete lower limit up to errors tending to zero proves equality in (1), by the upper bound already established. Then almost every $\xi$ gives a measure attaining the continuum infimum. This proves the theorem.

## The sharp leading cost of an exponential

Let $K_A(\theta)$ be the least cost in (2) for $F(u)=\theta e^u$, with $\theta$ real. Existence at the infimal cost follows from (1). Indeed if admissible costs decrease to $K$, rescale the corresponding measures to variation at most $K$. This changes each transform uniformly by at most the excess cost, so the minimum in (1) at $K$ is zero.

An explicit construction takes $m=0$ and

~~~math
          d\mu(t)=\theta e^A e(-At)\frac{2\,dt}{1+4\pi^2t^2}.
~~~

The density without the prefactor is the Fourier transform of $e^{-|u|}$ by direct integration. Fourier inversion gives $\widehat\mu(u)=\theta e^A e^{-|u-A|}$, which agrees with the target on the interval. Thus $K_A(\theta)\le|\theta|e^A$. Subtracting the values at the endpoints in (2) gives $2K_A(\theta)\ge|\theta|(e^A-1)$.

We can compute the exact threshold, including the effect of the integer shift. Set $B=\theta e^A$. Then

~~~math
 \boxed{\displaystyle
 K_A(\theta)=
   \min_{m\in\mathbb Z}
      \max_{\substack{0\le s\le1\\ |\phi|\le A\sqrt{s(1-s)}}}
              \left|B e^{-As+i\phi}-m\right|.}                     \tag{5}
~~~

Only $|m|\le 2|B|$ need be checked because the choice $m=0$ costs $|B|$ and the inner maximum includes $|B-m|$.

## The two-dimensional calculation behind (5)

Fix $m$, take an integer $M\ge1$ and write $h=A/M$, $x=e^{-h}$. Let $T_M(m)$ be the least variation of a measure on the circle whose coefficients at $j=0,\dots,M$ equal $B x^j-m$. These are the target values on the grid read in reverse order. Reversal preserves the minimum by multiplying the measure by $e(Mt)$ and reflecting it. Prescribing real parts alone has the same cost since averaging a measure with its conjugate reflection takes real parts of its coefficients.

The dual formula is

~~~math
   T_M(m)=\sup\{|B Q(x)-m Q(1)|:
             \deg Q\le M,\ \max_{|z|=1}|Q(z)|\le1\}.              \tag{6}
~~~

Indeed the functional on polynomials here extends with the same norm to continuous functions on the circle by Hahn–Banach, hence has a representing measure with that variation. It suffices to use real coefficients by first multiplying $Q$ by a constant phase to make the tested value real, then averaging with the polynomial having conjugated coefficients.

Complete $Q$ to a two-component real polynomial vector $V=(Q,S)$ of degree at most $M$ and norm one on the circle. For completeness, $1-Q(z)Q(1/z)$ is a real symmetric Laurent polynomial nonnegative on the circle. If nonconstant, its roots away from zero pair by reciprocation and conjugation. All unit-circle roots have even multiplicity by nonnegativity. Choosing the interior roots and half the multiplicities on the circle, then normalizing by a real scale factor, gives $S$ with $S(z)S(1/z)=1-Q(z)Q(1/z)$. The constant case is immediate.

Every such vector has the representation

~~~math
           V(z)=(I-P_M+zP_M)\cdots(I-P_1+zP_1)v,                 \tag{7}
~~~

with $v=V(1)$ a unit vector and each $P_i$ an orthogonal projection of rank one in the real plane. Indeed if the degree is positive, the highest coefficient vector is orthogonal to the constant by constancy of the squared norm on the circle. Project onto that highest coefficient and multiply by $I-P+z^{-1}P$. This reduces degree by at least one with no negative powers and preserves the unit norm. Iterate and pad on the right with factors whose projections kill $v$. Conversely (7) has unit norm on the circle. Any real unit direction may serve as the first coordinate by rotation. Thus (6) equals the supremum of the Euclidean norms of $B V(x)-m v$ over (7).

Identify the plane with the complex numbers. For a nonzero vector in unit direction $y$ and $P$ projecting onto the line at angle $t$ from $y$, the ratio of the output of $I-P+xP$ to its input is

~~~math
         1-(1-x)e^{it}\cos t=\frac{1+x}{2}-\frac{1-x}{2}e^{2it}.
~~~

Here we use ordinary angles in radians. Every point on the circle on the right is available at each step because the line may be chosen relative to the current direction. Write $a=(1+x)/2$, $b=(1-x)/2$, so $a>b>0$.

The closed disk $|z-a|\le b$ has a convex image under the principal logarithm. Indeed writing $z=e^{u+it}$ with $|t|\le\pi/2$, the defining inequality becomes

~~~math
             e^u+(a^2-b^2)e^{-u}\le 2a\cos t .
~~~

Its left side is convex and its right side concave on the indicated strip. Hence any product of $M$ ratios above equals $w^M$ for some $|w-a|\le b$, by averaging their logarithms. Maximizing $|B w^M-m|$ on the disk gives the same maximum on the boundary by the maximum modulus principle. Every boundary choice is attained by taking identical ratios. We have therefore proved the **exact finite formula**

~~~math
    T_M(m)=\max_{|z|=1}
            \left|B\left(\frac{1+x}{2}+\frac{1-x}{2}z\right)^M-m\right|.
                                                                    \tag{8}
~~~

As $M\to\infty$, the power converges uniformly on the unit circle to $\exp(A(z-1)/2)$. By the same maximum modulus principle we may take $|z|\le1$ for this limiting maximum. The values of $A(z-1)/2$ fill precisely the region $-As+i\phi$ in (5).

Every continuum solution in (2) bounds each $T_M(m)$ from above by its cost by restriction to the grid. Conversely fix $m$ and let $K$ be the limit of $T_M(m)$. If a grid correction costs more than $K$, rescale it to cost $K$. This changes each coefficient by at most $|T_M(m)-K|$, which tends to zero. Apply (1) along these grids with budget $K$. The minimum vanishes, yielding a continuum solution at that cost. Taking the minimum over $m$ proves (5).

## Only two shifts are needed

Suppose $\theta\ne0$. By changing signs take $B>0$. Write $t=A/2$ and choose the unique $\alpha\in(0,\pi/2)$ satisfying

~~~math
                        \alpha+t\sin\alpha=\pi/2 .
~~~

Put $R=B e^{t(\cos\alpha-1)}$. The optimum **real** shift in (5) is $c=R\sin\alpha$, and the optimum radius for real shifts is $R\cos\alpha$. Consequently the optimum integer shift is one of $\lfloor c\rfloor,\lceil c\rceil$ by convexity of the maximum in the shift. In particular

~~~math
                    R\cos\alpha\le K_A(\theta)\le R\cos\alpha+1/2 .
                                                                    \tag{9}
~~~

To prove the claim, by symmetry and the boundary maximum principle consider the upper semicircle of parameters $z=e^{iv}$, $0\le v\le\pi$, in $B\exp(t(z-1))$. Put $r=B e^{t(\cos v-1)}$, $\psi=t\sin v$. At $v=\alpha$ the image is $c+i R\cos\alpha$, so every real centre needs at least the claimed radius. With centre $c$, the squared distance $f(v)$ satisfies

~~~math
       f'(v)=2tr\big(c\sin(v+\psi)-r\sin v\big).
~~~

It suffices to consider the interval up to the first $\psi=\pi$ if such a point occurs. At that point the distance is $c+r$ and thereafter $r$ only decreases. On the interval under consideration and for interior $v$,

~~~math
    \frac{d}{dv}\left(\frac{\sin(v+\psi)}{r\sin v}\right)
            =\frac{\psi\cos\psi-\sin\psi}{r\sin^2 v}\le0 ,
~~~

since $0\le\psi\le\pi$. The derivative of $f$ is zero at $\alpha$, so the maximum occurs there. This proves (9).

Finally $\alpha=\pi/A+O(A^{-2})$ as $A\to\infty$ by the defining equation. Hence $R\cos\alpha/B=1-\pi^2/(4A)+O(A^{-2})$. Equation (9) proves the expansion in the introduction.

Consequently, at any fixed $A$ and any budget strictly below (5), the discrete mean squared error stays bounded away from zero for all sufficiently small $h$. The unresolved arithmetic step is to force an approximation at such a budget from the conjugates of a hypothetical sequence of Salem numbers tending to one. The direct trace formula pays for each unit-circle conjugate separately and has no such uniform budget.

## Where the variation must occur

For fixed $\theta>0$ and $A>0$, suppose the discrete mean squared error tends to zero with uniformly bounded total variation. Then

~~~math
  \lim_{L\to\infty}\ \liminf_{h\downarrow0}
      |\nu_h|\big(\{\omega:\rho(\omega)\le Lh\}\big)
                    \ \ge\ R\cos\alpha .                           \tag{10}
~~~

Thus a correction carried entirely by angles much larger than $h$ cannot work even on one fixed interval.

To see this, choose a subsequence with $L$ tending to infinity and the corresponding arc variations tending to the left side of (10). Use the subsequence construction of (4). For almost every $\xi$,

~~~math
             \theta e^u-\Re P(u,\xi)=m(\xi)
~~~

for one integer on the entire interval, since the squared distance integrates to zero and the functions are continuous. Average over $\xi$. The integer becomes a real shift. A term of $P$ survives precisely when the coordinate vector at $\ell$ belongs to $\Lambda$, since $`\int e(\xi_\ell)\,d\pi(\xi)`$ is one or zero according to that test.

Every surviving cell has left endpoint of distance $O_\ell(h)$ from zero. Thus any finite collection of surviving cells eventually lies in the chosen arcs. Lower semicontinuity of total variation, then passage to the sum, show that the average transform has a representing measure of cost at most the left side of (10). The fixed real shift lower bound in (6)–(9) gives (10).
