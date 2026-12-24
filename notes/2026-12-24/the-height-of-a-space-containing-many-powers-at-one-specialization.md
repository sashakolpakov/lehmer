# The height of a space containing many powers at one specialization

## A bound independent of the degree in the parameter

Let $\alpha$ be a nontorsion algebraic unit, $q\ge2$ an integer, $\beta=\alpha^q$ and $`0<B\le\ln M(\beta)`$. Write $K=\mathbb Q(T)$. Take $t$ distinct labels $A\subset[0,q)\cap\mathbb Z$. Suppose a column space $W\subset K^A$ of dimension $d$ satisfies

~~~math
                     (\alpha^i)_{i\in A}\in W(\beta).
~~~

Here we take the complex span at specialization. For height use the circle mean $`h(W)=\int\ln\|P_W(T)\|_2`$ with normalized measure, where $`P_W`$ is the tuple of maximal minors made primitive over $\mathbb Z[T^{\pm1}]$. Set $h(0)=0$. Specialize this tuple, which keeps its rank since the entries have no common nonconstant polynomial factor. Equivalently one can use a basis over the local ring at the minimal polynomial of $\beta$ with a unit pivot minor.

**Theorem.** There is an absolute $C$ such that for $`0<\delta<1`$ and $t\ge1$,

~~~math
 \boxed{\displaystyle
 h(W)\le(1-\delta)B
 \quad\Longrightarrow\quad
 \ln q\le \exp(Cd^2/\delta^4)\,
              \ln(2q/t)\,\ln(2+B).}                                    \tag{1}
~~~

For instance, for any fixed $\epsilon>0$, if $B$ is at most a fixed power of $\ln q$, $\ln(2q/t)\le(\ln q)^{1-\epsilon}$ and $d=o(\sqrt{\ln\ln q})$, the height is at least $(1-o(1))B$. The [application to binary sums](nearly-full-binary-counts-from-arbitrary-sets-of-residue-classes.md) uses this with $B$ of order $\ln q$ and larger.

The proof compares a space with its translates on their common coordinates. Either a new space has smaller height after a rank correction or every frequent translation acts by a matrix. The second alternative gives many additive relations between algebraic functions of small height. We only need to diagonalize **pairs** up to triangular form. A field norm deals with the unbounded degree of the joint splitting field.

## Descent on intersections of translates

Height is nonnegative by Jensen applied to any nonzero minor. Coordinate projection cannot increase height. Indeed, if the projection has rank $r$, complete $r$ independent coordinate rows in the projection to a basis of rows by fixed rows outside it. The corresponding subtuple of maximal minors, varying the $r$ rows, gives the projection minors up to a common factor. After primitive normalization this factor is integral Laurent by Gauss's lemma, so has nonnegative log measure. When $`h(W)<B`$, every nonzero primitive minor stays nonzero at $\beta$, since otherwise its log measure is at least $\ln M(\beta)$. Thus the projection also has the expected rank at specialization and contains the projected column.

For spaces $`V_1,V_2`$ containing the same column at specialization, write $`I=V_1\cap V_2`$ and $`S=V_1+V_2`$. Then $S$ still contains the column at specialization, and

~~~math
       h(I)+h(S)+B\,{\bf1}_{\{\text{column absent from }I(\beta)\}}
                       \le h(V_1)+h(V_2).                              \tag{2}
~~~

This follows from the [primitive wedge inequality and its specialization test](expressing-one-more-residue-class-by-several-translated-relations.md#height-and-specialization). Indeed the wedge after removing the common space has a scalar integral factor. If this factor is nonzero at $\beta$, the specialized sum has the generic dimension and hence the specialized intersection is exactly the intersection of the specializations. Otherwise the scalar costs at least $\ln M(\beta)$.

Write $`d_0`$ for the starting dimension and use

~~~math
  \kappa=\frac{\delta}{4\sqrt{d_0}},\qquad
  D=\kappa^{-2},\qquad
  F(V)=h(V)/B+\kappa\sqrt{\dim V}.
~~~

Initially $F\le1-3\delta/4$. We maintain this bound, so dimensions are at most $D$. At each stage write $A,W,d$ for the current labels, space and dimension, and put $`\rho=|A|/(2q)`$. We allow projection to any set of at least $\rho^8 q$ of the current labels. If one such projection drops rank, use it, decreasing $F$ by at least $\kappa/(2\sqrt D)$.

Otherwise consider any integer $g$. Write $`[i]_q`$ for reduction to $[0,q)$. On the overlap

~~~math
       A_g=\{i\in A:[i+g]_q\in A\},\qquad |A_g|\ge\rho^8 q,
~~~

compare the projection $`V_1`$ of $W$ with the space $`V_2`$ of columns

~~~math
              \left(T^{\lfloor(i+g)/q\rfloor}w_{[i+g]_q}\right)_{i\in A_g},
                         \qquad w\in W.
~~~

Both have dimension $d$ and height at most $h(W)$, since permutations and multiplication of coordinates by powers of $T$ preserve height. Both contain the required column after specialization, using the scalar $\alpha^{-g}$ on the second.

If they differ, write $\dim I=d-a$, $\dim S=d+a$, with $a\ge1$. If $I$ still qualifies, choose whichever of $I,S$ has smaller $F$. By (2) the saving is at least

~~~math
   \kappa\left(\sqrt d-\frac{\sqrt{d-a}+\sqrt{d+a}}2\right)
                      \ge\frac{\kappa}{8(2D)^{3/2}},
~~~

using the second derivative on $(0,2D]$. If $I$ fails, use $S$. By (2) this saves at least

~~~math
      1-h(W)/B-(\sqrt2-1)\kappa\sqrt d\ge3\delta/4 .
~~~

Thus at most $O(D^2)$ changes are possible. At each change $`\rho_{\rm new}\ge\rho^8/2\ge\rho^9`$. At termination

~~~math
               \ln(1/\rho)\le\exp(O(D^2))\ln(2q/t),                    \tag{3}
~~~

all allowed projections retain rank, and the two spaces on every allowed overlap agree.

## Matrices for translations

Represent the final $W$ by a matrix $U$ with $d$ columns, normalizing a set of pivot rows to the identity and multiplying by the corresponding primitive minor. Thus every entry is zero or a signed primitive minor. Denote its rows by $`u_i`$ and choose $y$ with $`u_i(\beta)y=\alpha^i`$.

For each allowed overlap there is a unique invertible matrix $`M_g`$ over $K$ with

~~~math
       u_i M_g=T^{\lfloor(i+g)/q\rfloor}u_{[i+g]_q}\qquad(i\in A_g).
~~~

It is regular and invertible at $\beta$, since both full-rank matrices of rows retain their rank there. In particular

~~~math
            M_g(\beta)y=\alpha^g y,\qquad M_{g+q}=T M_g .
~~~

If at least $\rho^8q$ values of $i$ have all four labels $i,i+g,i+h,i+g+h$ in $A$ modulo $q$, then

~~~math
                 M_g M_h=M_h M_g=M_{g+h}.                             \tag{4}
~~~

Indeed all three overlaps qualify, and applying the identities on these rows, which have full rank, adds the wrap exponents exactly. Call such ordered pairs $(g,h)$ rich. Among $`0\le g,h<q`$ there are at least $\rho^4 q^2$ rich pairs. The total count of triples $(i,g,h)$ is $`\sum_g|A_g|^2\ge |A|^4/q`$ by Cauchy–Schwarz (here count even the small overlaps). The pairs below threshold contribute at most $\rho^8 q^3$.

Every eigenvalue $z$ of any of the matrices has primitive minimal polynomial $`P_z(T,Z)`$ with

~~~math
                m(P_z)\le R=d\big(B+\ln(2\sqrt d)\big),               \tag{5}
~~~

where $m$ denotes log measure over both circles. For a set of $d$ independent rows on the overlap take the determinant with rows $`Zu_i-T^{\lfloor(i+g)/q\rfloor}u_{[i+g]_q}`$. It is a nonzero integral Laurent polynomial divisible by $`P_z`$ by Gauss's lemma. On the two circles each row has norm at most $`2\sqrt d\,\|P_W(T)\|_2`$. Apply Hadamard and integrate, using nonnegativity of the log measure of the cofactor.

## A set with many equal products

Work in the multiplicative group of nonzero algebraic functions over $K$ modulo

~~~math
         \mathcal N=\{z:z^a=T^b\text{ for some }a\ge1,\ b\in\mathbb Z\}.
~~~

Write classes additively. The quotient is torsion free. The [normalized height](products-of-conjugate-algebraic-functions-and-the-rank-of-a-list-of-powers.md#the-normalized-height)

~~~math
                     G(z)=m(P_z)/[K(z):K]
~~~

is subadditive under multiplication and satisfies $`G(z^a)=|a|G(z)`$, so it descends to this group. By the [bound in one variable (1)](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md), every nonzero class represented in degree at most $l$ has

~~~math
                        G(z)\ge\frac{\ln 2}{18l^2}.                   \tag{6}
~~~

Use a finite field extension of $K$ containing the eigenvalues of all the matrices indexed by allowed $`0\le g<q`$. Embed it in $\mathbb C$ along a sequence of transcendental values of $T$ tending to $\beta$. After taking a subsequence all eigenvalues have limits, since the characteristic polynomials are monic and regular at $\beta$. Use the **same sequence** for all of them. Form the set $E$ of classes of the eigenvalues of $`M_g`$ with limit $\alpha^g$, over all these $g$. Each class has height at most $R$, and $`|E|\le qd`$.

For every rich pair there are classes in $E$ from $g,h$ whose sum is the class of an eigenvalue from $`[g+h]_q`$ in $E$. To see this, triangularize the commuting pair simultaneously over a splitting field. For indeterminates $X,Y$,

~~~math
         \det(XI-M_g-YM_h)=\prod_{a=1}^d(X-z_a-Yw_a).
~~~

The limit on the left is divisible by $X-\alpha^g-Y\alpha^h$ by the common vector $y$. Some one factor therefore has both required limits. By (4), $`z_aw_a`$ is the matching eigenvalue of $`M_{g+h}`$, and removal of the wrap power of $T$ gives the required limit and class.

A class can come from at most $d^4$ distinct labels. Indeed if $z,w$ have limits $\alpha^g,\alpha^h$ and $(z/w)^a=T^b$, then $a(g-h)=qb$ by specialization and nontorsion. The norm from $K(z,w)$ to $K$ followed by order at $T=0$ shows $a\mid [K(z,w):K] b$. Thus $q\mid l(g-h)$ for some $1\le l\le d^2$. Fixing $g$ gives at most $`\sum_{l\le d^2}l\le d^4`$ choices.

There are consequently at least $\rho^4 q^2/d^8$ distinct pairs of classes in $E^2$ with sum in $E$. Writing $\mathcal E(E)$ for the number of ordered quadruples in $E$ with equal pair sums, Cauchy–Schwarz gives

~~~math
        |E|\ge \rho^2 q/d^4,\qquad
        K_0:=|E|^3/\mathcal E(E)\le d^{20}\rho^{-8}.                 \tag{7}
~~~

## Taking a large prime multiple in the group of classes

The subgroup $\Gamma$ generated by $E$ is a finite-rank free abelian group. Although a representative of an arbitrary member might have very large degree, we claim that for any prime

~~~math
             L>\max\left(d,\frac{36Rd^4}{\ln 2}\right)
~~~

reduction modulo $L\Gamma$ is injective on $E$.

Suppose the class of $z/w$ for two of our eigenvalues is $L$ times the class of $v$, choosing $v$ to be a product of integral powers of our eigenvalues. Put $F=K(z,w)$ and $N=[F(v):F]$. Every prime factor of $N$ is at most $d$. Indeed we can build the field of all the eigenvalues starting at $F$ by adjoining one at a time in degrees at most $d$, and $N$ divides its degree over $F$.

All conjugates of $v$ over $F$ have the same class as $v$. To check this, raise $v^L/(z/w)$ to a power making it an integral power of $T$ and apply each embedding. The ratios of the conjugates to $v$ are roots of unity. Hence $`\mathrm{Norm}_{F(v)/F}(v)`$ represents $N$ times the class of $v$. Since $\gcd(N,L)=1$, multiplying suitable integer powers of this norm and $z/w$ represents the class of $v$ in $F$, of degree at most $d^2$. By (6) its height if nonzero is at least $\ln 2/(18d^4)$. But $LG(v)=G(z/w)\le2R$. This proves injectivity.

Choose such a prime with $\ln L\ll\ln(2d)+\ln(2+B)$ by Bertrand's postulate. By the [additive energy to dimension argument](../2026-12-18/the-products-of-conjugates-and-a-square-root-rank-bound-for-every-mask.md#additive-energy-of-a-transitive-integral-orbit), $E$ contains a subset of size $`|E|(2K_0)^{-O(1)}`$ in affine dimension $`O(\ln(2K_0))`$. Only the first part of that argument is used, before the orbit hypothesis enters. It applies [Reiher and Schoen, Theorem 1.2](https://arxiv.org/pdf/2308.10245#page=2), the difference to sum estimate there and [Gowers, Green, Manners and Tao, Theorem 1.3](https://arxiv.org/pdf/2311.05762#page=2) to the lattice $\Gamma$.

Differences within the subset generate a subgroup of rank $`O(\ln(2K_0))`$, whose image modulo $L\Gamma$ has at most $`L^{O(\ln(2K_0))}`$ elements. Injectivity and (7) give

~~~math
        \ln q\ll \ln(2d/\rho)\big(\ln(2d)+\ln(2+B)\big).
~~~

Combine with (3), $d\le D$ and $`D=16d_0/\delta^2`$ to obtain (1).
