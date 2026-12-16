# Ordinary binary collisions on pentagonal progressions of sites

One collision on nine distinct sites in any nonlinear integer quadratic progression certifies exponential growth at the original multiplier. Let $n=\lceil\log_2p\rceil$, let $\operatorname{ord}_p(x)\ge n$, and write $Y_n(x)$ for the number of distinct subset sums of $1,x,\ldots,x^{n-1}$. Suppose different subsets of the sites

~~~math
       q_j=a+v j+w\binom j2,\qquad 0\le j<b,\qquad w\ne0,
~~~

have equal sums of $x^{q_j}$ modulo $p$. Require the occupied sites to be distinct integers in $[0,n)$, so the difference after canceling common terms is a nonempty signed relation. At every prime there is an absolute $c>0$ such that

~~~math
 \frac{\ln Y_n(x)}n \ \ge\
       c\left(\frac{\ln\ln(3b)}{\ln(3b)}\right)^3
       \quad(b\ge3).
 \qquad
 Y_n(x)>e^{n/55}\quad(3\le b\le9).                                     \tag{1}
~~~

The integers $a,v,w$ are unrestricted apart from the conditions on the sites. This includes both branches of the generalized pentagonal numbers on any arithmetic progression of indices. A second result below counts collisions **between** pentagonal windows even when their starts, strides, and chosen offsets differ.

## A common root on two plane curves

Write $g=(\ln Y_n(x))/n$. A sequence with $g\to0$ supplies a nontorsion algebraic unit $\alpha$ whose reciprocal minimal polynomial reduces to zero at $x$. Its degree $d$ and log Mahler measure $H$ satisfy $H\le (1+o(1))g$ and $d/n\le(1+o(1))g/\ln(1/g)$. For the fixed threshold $g\le1/55$ one has $d\le(\ln p)/12$ and $H<3/160$. Suppose the signed relation lifts to $\alpha$ and set $s=b-1$. Take either square root $Z$ of $\alpha^w$ and put $U=\alpha^vZ^{s-1}$. After removing the common factor $\alpha^a$, the relation becomes

~~~math
        F(U,Z)=\sum_{j\in J}\epsilon_j U^j Z^{j(j-s)}=0,\qquad
        U^j Z^{j(j-s)}=\alpha^{q_j-a},\qquad\epsilon_j\in\{-1,1\}.
~~~

The conjugation $\alpha\mapsto\alpha^{-1}$ makes $F(U^{-1},Z^{-1})=0$ too, because each displayed monomial is an integral power of $\alpha$. The norm bound justifying the lift is given below. [Fixed-scale inverse](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [Variable-rate inverse](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

Take the gcd $G$ of $F(U,Z)$ and $F^*(U,Z)=F(U^{-1},Z^{-1})$ in the rational Laurent polynomial ring. Its Newton polygon, the convex hull of its exponent vectors, is centrally symmetric since $G$ is carried to an associate by simultaneous inversion. The points $(j,j(j-s))$ lie on a strictly convex parabola. For at least three occupied offsets the convex hull has one upper edge joining the two extremes and a lower chain with strictly increasing slopes. Therefore at most one direction has a pair of opposite parallel edges. That direction, when present, is parallel to the upper edge.

The Newton polygon of a product is the Minkowski sum of the two Newton polygons. Indeed the terms on an exposed face multiply to a nonzero Laurent polynomial, so the support functions add. In particular every edge normal of a two-dimensional summand occurs in the full polygon; a segment summand gives both opposite supporting edges parallel to itself. A two-dimensional centrally symmetric polygon requires two distinct pairs of opposite edges. Hence a nonconstant $G$, up to monomial factors, has its support on a segment parallel to the upper edge. On taking the upper exposed face of $F=G(F/G)$, the whole of $G$ divides the two-term upper edge polynomial in the Laurent ring.

Write $i=\min J$, $\ell=\max J$. A zero of this edge polynomial would give

~~~math
      U^{\ell-i} Z^{\ell(\ell-s)-i(i-s)}=\pm1 .
~~~

At our point the left side is $\alpha^{q_\ell-q_i}$, impossible since the occupied sites are distinct and $\alpha$ is nontorsion. For two terms the same argument applies to $F$ itself. One term cannot vanish. Thus $G(U,Z)\ne0$ for either square root at the marked point.

Divide the two polynomials by $G$, and multiply each quotient by a monomial to give coordinatewise minimum exponents zero. The resulting ordinary polynomials are coprime. Their degrees in $U$ are at most $s$ and in $Z$ at most $\lfloor s^2/4\rfloor$, since the width of a Newton polygon in each coordinate is additive under multiplication. Their resultant eliminating $U$ is a nonzero polynomial over $\mathbb Q$, of degree at most $2s\lfloor s^2/4\rfloor$. If both quotients were independent of $U$, coprimality would already rule out a common zero. The resultant vanishes at both square roots of $\alpha^w$, and hence at both square roots of each of its distinct conjugates. This proves

~~~math
              [\mathbb Q(\alpha^w):\mathbb Q]\le s\lfloor s^2/4\rfloor .
~~~

## From the degree bound to the original subset sums

Set $K=\mathbb Q(\alpha^w)$ and $\beta=N_{\mathbb Q(\alpha)/K}\alpha$. This algebraic unit is nontorsion since $\beta^w=(\alpha^w)^{[\mathbb Q(\alpha):K]}$. Moreover $\ln M(\beta)\le H$, by the height inequality for the product of relative conjugates and $\deg\beta\le[K:\mathbb Q]$. The degree estimate and Voutier's theorem therefore imply

~~~math
               H\gg\left(\frac{\ln\ln(3b)}{\ln(3b)}\right)^3 .
~~~

Here bounded degrees are covered by Voutier's uniform lower bound $2/\ln^3(3\deg\beta)$. For $b\le9$ one has $d'=\deg\beta\le128$. If $d'\le21$, then $H>2/\ln^3(63)>3/160$. For $22\le d'\le128$, Voutier gives $H>0.56(\ln\ln d'/\ln d')^3$. The ratio decreases over this range, and $\ln 128<4.86$, $\ln(4.86)>1.57$ give $H>0.56(1.57/4.86)^3>3/160$. [Voutier, main theorem and Corollary 2](https://arxiv.org/pdf/1211.3110#page=3) · [Voutier's strengthened estimate through degree 190](https://arxiv.org/pdf/1211.3110#page=12)

To finish the lift, the original word difference $W$ has degree below $n$ and coefficient one-norm at most $b$. At $g\le1/55$ and $b\le9$ one has $d\ln b+(n-1)H<\ln p$, so $W(x)=0$ implies $W(\alpha)=0$ by the resultant estimate. The preceding nine-site bound contradicts $H<3/160$.

For general $b$, if the first inequality in (1) failed for every absolute $c>0$, take a sequence on which $g=o((\ln\ln(3b)/\ln(3b))^3)$. Then $g\to0$ and $g\ln b=o(1)$, including for bounded $b$. The variable-rate inverse gives $d\ln b+nH=o(n)<\ln p$. This again lifts the relation, and the lower bound on $H$ contradicts $H\le(1+o(1))g$. This proves (1) for all primes.

## Collisions between two pentagonal windows

Let $Q(t)=t(3t-1)/2$ for $t\in\mathbb Z$. For any integer $b\ge3$, consider the following family $\mathcal A_b(n)$ of masks. Choose any integer $k$ and positive integer $h$ for which all the $b$ sites

~~~math
               Q(k),\,Q(k+h),\,\ldots,\,Q(k+(b-1)h)
~~~

belong to $[0,n)$. Take any subset of these sites, including the empty set. Count a mask once, independently of its presentations. Its value is the ordinary binary sum $\sum_{t\in A}x^t$ in the original prime field.

**At every prime, if $Y_n(x)\le e^{n/55}$ and $3\le b\le32768$, at most $C_b$ distinct masks in the entire family have the same value as another distinct mask.** The constant depends only on $b$. Both the start and the stride may change in each observed equality. In particular, observing more than $C_b$ participating masks certifies $Y_n(x)>e^{n/55}$. For every fixed $b\ge3$ the same conclusion holds with a positive exponent depending on $b$. This gives an absolute bound on the number of actual colliding masks across all the windows.

For fixed $b$, the family has $\asymp_b n$ distinct masks. The admissible $k,h$ are $O_b(\sqrt n)$ in absolute value, giving the upper bound. For the lower bound choose positive $k,h$ with $k+(b-1)h\le\sqrt n/2$ and retain the first three sites. The increasing sequence of positive pentagonal indices recovers $k,h$ from the mask. Thus the proportion of colliding masks at a slow multiplier is $O_b(1/n)$. With arbitrary arithmetic progressions in the exponent itself, an earlier estimate allows $O(n)$ exceptional masks because common translations preserve a collision. [Collisions of ordinary progression masks](how-many-arithmetic-progression-masks-can-share-an-ordinary-subset-sum.md)

## Lifting the window equalities

Under the stated slow-growth hypothesis there is a reciprocal irreducible unit polynomial $P$ with $P(x)=0\bmod p$. Its root $\alpha$ is nontorsion and

~~~math
             d=\deg P\le(\ln p)/12,\qquad H=\ln M(P)<3/160 .
~~~

Any difference $W$ of two masks has $\deg W<n$ and $\|W\|_1\le2b$. If $W(x)=0$ and $W(\alpha)\ne0$, its nonzero integer resultant with $P$ is divisible by $p$, whereas $\ln|\operatorname{Res}(P,W)|\le d\ln(2b)+(n-1)H<\ln p$. The strict bound holds for $b\le32768$ since $16\ln 2/12+3/(160\ln2)<1$. Thus all the observed equalities hold at the same $\alpha$. For an arbitrary fixed $b$, the variable-rate inverse gives $H=o(1)$ and $d=o(n)$ whenever $(\ln Y_n)/n\to0$, so the same transfer holds below some positive rate depending only on $b$. [All-prime inverse and its small-width cases](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [Variable-rate inverse](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

At a nontorsion reciprocal $\alpha$, sums of at most two powers of $\alpha$ determine their exponent multisets, including the empty sum. One or two powers cannot sum to zero. If $u+v=w$ for powers of $\alpha$, the conjugation $\alpha\mapsto\alpha^{-1}$ gives $uv=w^2$. Hence $u/w$ solves $T^2-T+1=0$, impossible in the nontorsion cyclic group. If $u+v=w+z$, then $u^{-1}+v^{-1}=w^{-1}+z^{-1}$ gives $uv=wz$ since the sum is nonzero. The two pairs agree as multisets. Equality of two single powers implies equality of exponents.

## Why the exponent differences fix both window parameters

Fix the two subsets of offsets in $\{0,\ldots,b-1\}$ used to present an ordered colliding pair of distinct masks. Keep each term labeled, even where the two masks overlap. Partition the native signed equality into minimal vanishing blocks. Within each block divide by the negative of a fixed pivot term to obtain a nondegenerate unit equation. Its variables are powers of $\alpha$, and at most $m-1$ occur, where $m=2b$. The group of tuples has rank at most $m-1$. The unit-equation theorem gives at most $U_m=\exp((m+1)(6m)^{3m})$ ratio tuples for each block, uniformly in $\alpha$. Since $\alpha$ is nontorsion, each tuple fixes the integer exponent differences from its pivot. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://arxiv.org/pdf/math/0409604#page=2)

For one window write its exponent at offset $j$ as

~~~math
 Q(k+jh)=A+Bj+Cj^2,\qquad B=(3k-\tfrac12)h,\quad C=\tfrac32 h^2 .
~~~

Use three independent coefficients for each of the two windows. The prescribed within-block exponent differences give linear equations on these six coefficients. Any vector in their homogeneous kernel gives perturbation polynomials $L(j)$ and $L'(j)$ of degree at most two. All labels of any one block have the same perturbation value. Hence the terms at **each** perturbation value form a union of whole blocks and satisfy their own signed equality at $\alpha$.

If both perturbation polynomials are nonconstant, each value occurs at most twice on either side. By the two-power result, the two multisets of actual exponents agree at every value. This would make the original masks identical. If one perturbation is constant, every level outside its value contains terms from the other side alone. A nonconstant quadratic on that side puts at most two terms on such a level, whose sum cannot vanish. Therefore a side with at least three occupied offsets must have constant perturbation also in this case. We conclude that every homogeneous vector fixes $B,C$ on each side of size at least three.

There must be at least one such side because different masks of size at most two cannot collide. On every larger side, all solutions of the prescribed linear equations have the same $B,C$, so $h=\sqrt{2C/3}>0$ and $k=(B/h+1/2)/3$ are uniquely fixed. A side of size at most two is uniquely determined as a mask by the sum on the other side. This proves that each prescription gives at most one ordered pair of distinct masks. There are at most $4^b$ pairs of offset sets, at most $m^m$ block partitions, and at most $U_m^m$ lists of ratio tuples. Thus $C_b=2\cdot4^b m^m U_m^m$ suffices for the number of participating masks.

In particular only boundedly many individual windows can have an internal binary collision. At least one participating mask in such a window has three or more sites, and three occupied offsets and their exponents determine its quadratic interpolation. Each such mask therefore belongs to only $O_b(1)$ windows. The argument leaves open whether an eligible multiplier must exhibit enough collisions in these families to force exponential growth.
