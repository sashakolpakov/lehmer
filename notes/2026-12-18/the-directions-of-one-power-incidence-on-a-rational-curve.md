# The directions of one power incidence on a plane curve

At a prime $p$ set $n=\lceil\log_2p\rceil$. Let $x$ have multiplicative order at least $n$. For independent fair bits $\epsilon_j$, write $g$ for $-1/n$ times the logarithm of the largest atom of $\sum_{j<n}\epsilon_j x^j$. Its number of distinct values is at least $e^{ng}$.

## One reflected pattern gives an all-prime lower bound

Fix a nonconstant reduced rational function $R=A/B$, where $A,B$ are coprime monic integer polynomials with unit constant coefficients, of the same degree $s$, and are reciprocals up to sign. The same conclusions allow leading coefficients $\pm1$. In particular $R(\infty)=\pm1$. An example comes from a nonsymmetric binary pattern by taking its mask polynomial divided by its reverse and cancelling their gcd. Fix $C>0$. Suppose $1\le a,b\le Cn$ and
```math
             B(x^a)\ne0,\qquad x^b=R(x^a)\pmod p .
```
Then
```math
 g\gg_{C,R}
 \begin{cases}
 a/b,& b\ge a,
 \\ 1/\log(2+a/b),& a\ge b .
 \end{cases}                                                    \tag{1}
```
Thus one hit with comparable exponents proves exponential growth uniformly. The slower decay in the second line uses the value of $R$ at infinity. The earlier two-incidence test allows arbitrary exponent ratios. [Two power pairs on a fixed curve](which-two-power-pairs-on-a-fixed-curve-force-exponential-subset-growth.md)

For small $g$, the all-prime inverse theorem supplies a nontorsion algebraic unit $\alpha$ reducing to $x$, with $H=\log M(\alpha)\ll g$ and degree $d=o(n)$ as $g\to0$. The incidence lifts to the same equation at $\alpha$. Otherwise the nonzero integral norm of its specialized polynomial value has logarithm at most $d\log(\lVert A\rVert_1+\lVert B\rVert_1)+(sa+b)H$, less than $\log p$ for small enough $g$, although the norm is a multiple of $p$. Coprimality excludes a vanishing denominator after lifting. The polynomial is nonzero since $R(\infty)=\pm1$. Applied to this bounded-term specialization, Dobrowolski's sparse-factor bound gives $H\gg_R d/(a+b)$ when $H\le1$. Choose a conjugate $z$ of maximum modulus. Dimitrov's house theorem gives $d\log|z|\ge(\log2)/4$. [All-prime inverse bound](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom) · [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3) · [Dimitrov, Theorem 1](https://arxiv.org/abs/1912.12545)

Put $u=a\log|z|$. If $b\ge a$ then $e^u\le |R(z^a)|$, so $u=O_R(1)$ because $R$ is bounded near infinity. Now $d\gg_R a$, which proves the first estimate. If $a\ge b$ then $u\gg_R 1/H$. For large $u$, the Laurent expansion at infinity gives
```math
 (b/a)u\le |z|^b-1\le |R(z^a)-R(\infty)|\ll_R e^{-u}.
```
Hence $u\ll_R\log(2+a/b)$, proving the second estimate. Bounded $u$, larger $g$ and bounded primes are covered by adjusting the constant.

## The exact two limits and their Newton polygon generalization

For the reflected pattern, along any putative sequence with $g\to0$, the possible limits of $(aH/d,bH/d)$ are
```math
 \left(\frac{\log M(B)}{s},0\right),\qquad
 \big(0,\log M(B)\big).
```
The first occurs as a limit whenever $a/b\to\infty$, and the second whenever $b/a\to\infty$ on such a sequence. This asserts neither sequence exists. The constant is positive since a monic unit polynomial all of whose roots have modulus one is cyclotomic up to products and signs, and would share factors with its reciprocal.

More generally, fix a primitive absolutely irreducible integral Laurent polynomial $F$ whose Newton polygon $\Pi$ has positive area. The normalization can have any genus. Write $m(F)$ for logarithmic Mahler measure in two variables. Take any nonzero integer exponent pair $e=(a,b)$ with $|a|,|b|\le Cn$ and $F(x^a,x^b)=0$. For each primitive outward edge normal $v$ put $D_v=\max_{u\in\Pi}u\cdot v-\min_{u\in\Pi}u\cdot v$. **If $g\to0$, the distance of $(H/d)e$ from the following finite set tends to zero:**
```math
                    \left\{\frac{m(F)}{D_v}v:v\text{ a primitive outward edge normal of }\Pi\right\}.             \tag{2}
```
In particular, directions bounded away from all outward edge normals force a uniform positive growth rate. This implication already follows from the house estimate below.

The same norm bound lifts the incidence, after clearing an initial monomial. The specialization cannot vanish identically since the irreducible curve would then contain the one-dimensional subtorus parametrized by the primitive exponent direction, forcing a binomial equation. No one rational direction can recur on a putative slow sequence. Indeed for $e=t v$ on a fixed direction some nonzero power $\alpha^t$ belongs to a fixed finite list. Its field $K$ has bounded degree, and $N_{\mathbb Q(\alpha)/K}(\alpha)$ is a nontorsion unit since its $`t`$th power is $(\alpha^t)^{[\mathbb Q(\alpha):K]}$. Its logarithmic measure is at most $H$ by the triangle inequality on positive parts of the logarithms, contradicting bounded-degree finiteness as $H\to0$.

Pass to a subsequence on which the normalized directions converge. All distinct support exponents $u\cdot e$ are eventually distinct, since equality puts $e$ on one of finitely many fixed directions. The sparse-factor bound gives $\lVert e\rVert/d\gg_F1/H$. At the largest conjugate the gap between the two top exponents is at most $\log\lVert F\rVert_1/\log|z|=O_F(d)$. Thus the limiting direction is an outward edge normal $v$ up to positive scaling. The two largest exponents eventually come from that edge since its other competitors have gaps of order $\lVert e\rVert$. Complete $v$ to an integral unimodular basis $(v,w)$ and write $e=t v+r w$. The edge's two top exponents differ by a nonzero integer multiple of $r$ since their exponent vectors pair equally with $v$. Consequently $|r|=O_F(d)$, $r\ne0$ eventually, and $t\to+\infty$. The transverse coordinate $Y=\alpha^r$ has ordinary absolute logarithmic Weil height $h(Y)=|r|H/d\to0$.

## Calibrating the longitudinal height

In the monomial coordinates $X=\alpha^t,Y=\alpha^r$, substitute $(X^{v_1}Y^{w_1},X^{v_2}Y^{w_2})$ into $F$ and clear monomials, obtaining $F_v(X,Y)$. It is primitive, irreducible, has degree $D_v$ in $X$, and $m(F_v)=m(F)$ by the measure-preserving automorphism of the unit torus. The two coordinates are rational functions on the normalization. For a sequence of points $P_i$ there with distinct conjugacy classes and $h(Y(P_i))\to0$, we claim
```math
                       h(X(P_i))\longrightarrow m(F_v)/D_v .          \tag{3}
```
Passing to lifts through the normalization is harmless; an infinite subsequence repeating a fixed $Y$-value is impossible for $Y=\alpha^r$, by the relative norm argument above.

Let $C$ be the smooth projective normalization, and let $L,M$ be the pullbacks by $Y,X$, respectively, of the standard adelically metrized hyperplane bundle on the projective line. Both functions are nonconstant and extend to morphisms. In particular $L$ has positive degree and is semipositive. Its essential minimum is zero, since $h_L=h\circ Y$ is nonnegative and vanishes on the fibers above roots of unity. Its arithmetic self-intersection is zero by the projection formula and the zero self-intersection of the standard metrized hyperplane bundle. Ballay and Sombra's differentiability theorem therefore applies to the essential minimum at $L$ in direction $M$. For every generic sequence with $h_L(P_i)\to0$ this gives the same limit for $h_M(P_i)$. Indeed, for fixed small $t>0$ genericity gives $\liminf_i h_{L\pm tM}(P_i)\ge\mu^{\rm ess}(L\pm tM)$. The two signs bound the liminf and limsup of $h_M(P_i)$ by the two difference quotients, which agree in the limit $t\downarrow0$. This argument applies to curves of every genus. [Ballay and Sombra, Corollary 6.12, p. 32](https://www.maia.ub.edu/~sombra/publications/Adelic_divisors/Equidistribution.pdf#page=32)

Compute the limit on all fibers where $Y$ is a primitive $`\ell`$th root of unity, for primes $\ell\to\infty$. Every point in these fibers has pulled-back height zero. The same limit holds uniformly over each fiber, since a choice violating it along unbounded $\ell$ would itself be generic. Discard finitely many $\ell$ to avoid branch values, singular images, and zeros of the leading and constant coefficient in $X$. Thus over each such root $\zeta$ the $D_v$ longitudinal coordinates are exactly the roots of $F_v(X,\zeta)$.

The sum of the absolute logarithmic heights of these roots is the conjugate average of the archimedean log Mahler measure of $F_v(X,\zeta)$ plus the weighted sum of its logarithmic Gauss norms at finite places. This is the product formula applied to its leading coefficient and the local product of its root norms truncated below at one. The finite terms all vanish for large $\ell$. Indeed the coefficient polynomials in $Y$ have no common nonzero root in characteristic zero by irreducibility. A Bézout identity therefore leaves only finitely many residue characteristics where they can have a common nonzero root. At each of those characteristics some coefficient polynomial stays nonzero by primitivity, so the possible common roots have bounded multiplicative orders there. For large $\ell$ the reduction of $\zeta$ has order $\ell$ at every one of these places.

On the complex unit circle the log Mahler measure of $F_v(X,y)$ is continuous in $y$ by continuity in the coefficients of a bounded-degree polynomial, including degree drops, since the specialized polynomial is never identically zero. Averaging at the primitive $`\ell`$th roots and taking the limit gives the circle integral, which is $m(F_v)$ by the iterated Mahler integral. Division by the number of roots proves (3). Consequently $tH/d\to m(F)/D_v$, and $rH/d\to0$, proving (2). For a reflected pattern the polynomial $A(X)-YB(X)$ has rectangle $[0,s]\times[0,1]$ as its polygon. Its log Mahler measure is $\log M(B)$ by first integrating in $Y$ and using $|A|=|B|$ on the unit circle. The two positive coordinate normals give the asserted limits.

## Which edges can occur for algebraic units?

The list in (2) can be shortened. For a face of $\Pi$, its content is the positive gcd of the integer coefficients at all support sites on that face. For an outward normal $v$, retain it only when the maximizing and minimizing faces for $u\cdot v$ **both have content one**, including a minimizing face consisting of a single vertex.

To prove this, use the local test function $\min(1,|\log|X|_q|)$ on the normalization at the finite place $q$, assigning value one at zeros and poles. It is bounded and continuous on the analytification of $C$, being the pullback under $X$ of the corresponding continuous function on the Berkovich projective line. At all conjugates of all the lifted points it vanishes because $X=\alpha^t$ is a unit. Equidistribution for the same pulled-back metric therefore forces its mean to tend to zero also on the reference fibers $Y=\zeta$. [Ballay and Sombra, Corollary 6.12](https://www.maia.ub.edu/~sombra/publications/Adelic_divisors/Equidistribution.pdf#page=32)

Write $F_v(X,Y)=\sum_{j=0}^{D_v} A_j(Y)X^j$. Fix a rational prime $q$. For prime orders $\ell$ sufficiently large, every nonzero $A_j(\zeta)$ has $q$-adic absolute value exactly the coefficient Gauss norm of $A_j$, at every place over $q$. Indeed after its maximal common power of $q$ is removed the nonzero reduction has finitely many roots, and the reduction of $\zeta$ has order $\ell$. Primitivity gives $\max_j |A_j(\zeta)|_q=1$. If $q$ divides the content of the maximizing face, then $|A_{D_v}(\zeta)|_q\le1/q$. Multiplicativity of the Gauss norm gives $\sum_i\log^+|X_i|_q\ge\log q$ over the roots in that fiber. Thus their sum of our bounded test is at least $\min(1,\log q)$. If $q$ divides the other face content, apply the same argument to the inverse roots. The positive contribution after averaging contradicts the required zero limit. In particular an empty list gives an all-prime positive exponent for *every* direction of a single incidence.

For example, at any sufficiently large eligible prime and for any integer pair $(a,b)\ne(0,0)$ with $|a|,|b|\le Cn$, the single relation
```math
   \bigl(6(x^a+x^{-a})+4\bigr)(x^b+x^{-b})=21(x^a+x^{-a})-10
```
implies $g\ge c_C>0$. The defining polynomial is symmetric under inversion of each coordinate separately. Its Newton polygon is a rectangle. On its horizontal edges the coefficient triples are $(6,4,6)$, of content two, and on the vertical edges they are $(6,-21,6)$, of content three. The entire polynomial has content one.

For rationality write $u=X+1/X$ and $Y+1/Y=(21u-10)/(6u+4)$. Where the denominators are nonzero, put $W=(6u+4)(Y-1/Y)X/(X-1)$. Then
```math
              W^2=297X^2-18X+297 .
```
Conversely $Y$ is half the sum of these rational expressions for $Y+1/Y$ and $Y-1/Y$. The quadratic in $X$ has distinct roots, giving geometric irreducibility and a smooth conic. Its rational point $(1,24)$ gives a rational parametrization. The original curve has no additional vertical component since $6u+4$ and $21u-10$ have no common zero. All its edge normals are excluded, proving the stated growth bound.

## An explicit exponent for the conic at every prime

The displayed conic implies more whenever $|a|+|b|\le15n$ and $(a,b)\ne(0,0)$. At **every** eligible prime the number $Y_n$ of distinct ordinary sums then satisfies
```math
                              Y_n>e^{n/55}.
```
Here the explicit bound concerns the support size. Its proof for this example needs only unit congruences and the house theorem.

Suppose $X=\alpha^a$, $Y=\alpha^b$ solve the conic at a nontorsion algebraic unit $\alpha$. The integral equalities reduced modulo two and three, respectively, give $X^2\equiv1\pmod{2}$ and $Y^2+Y+1\equiv0\pmod{3}$ in its ring of integers. Hence $X^4-1$ is divisible by four, $X^8-1$ by eight, and $Y^9-1$ by nine, since $Y^3\equiv1\pmod3$. If $a=0$ or $b=0$, the conic equation would force $X=Y=1$, contrary to the assumptions. Thus all these differences are nonzero.

On the unit circle the maximum of $|(w-1)(w^2-1)|$ is $16/(3\sqrt3)$, by maximizing $8c(1-c^2)$ for $0\le c\le1$. The maximum principle, with polynomial reversal outside the unit disk, bounds its value at $w=X^4$ by this same constant times $\max(1,|X|)^{12}$. Comparing the integral norms with the divisibilities just established gives
```math
 h(X)\ge\log(6\sqrt3)/12,\qquad h(Y)\ge\log(9/2)/9 .
```
For the second estimate use $|Y^9-1|\le2\max(1,|Y|)^9$. At a conjugate of $\alpha$ of maximum modulus $R$, either $R^{|a|}<6$ or $R^{|b|}<9/2$. Indeed failure of both gives $|u|\ge35/6$ and $|Y+1/Y|\ge77/18$ there. Yet the conic gives $|Y+1/Y|\le(21|u|+10)/(6|u|-4)\le265/62<77/18$. Using $d\log R\ge(\log2)/4$ in the appropriate height bound proves
```math
 H\ge\min\left(\frac{\log2\log(6\sqrt3)}{48\log6},\frac{\log2}{36}\right)>\frac{3}{160}.
```
The last comparison follows already from $\log2>0.693$, $\log(6\sqrt3)>2.340$ and $\log6<1.792$.

For $n\ge256$, if $\log Y_n\le n/55$, the fixed-scale inverse bound gives a marked nontorsion unit with $H<3/160$ and $d\log2\le n(1/55+10^{-7})$; the first $d$ powers are linearly independent. The observed conic lifts because its specialized polynomial has coefficient one-norm at most 84 and span at most $2(|a|+|b|)$. After removing a monomial, a nonzero integral norm divisible by $p$ would have logarithm bounded by
```math
 d\log84+2(|a|+|b|)H<0.681n<(n-1)\log2<\log p.
```
This contradicts the native measure bound. For $n\le255$ the elementary $Y_n\ge n+1$ already suffices. [Fixed-scale inverse and bounded widths](../2026-12-15/a-short-relation-test-for-exponential-subset-growth-at-every-prime.md)

The estimates require one observed incidence. They do not yet cover arbitrary eligible multipliers.
