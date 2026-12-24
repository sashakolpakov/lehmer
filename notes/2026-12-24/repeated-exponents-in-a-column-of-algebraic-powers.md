# Repeated exponents in a column of algebraic powers

## The bound with a fractional power of the parameter

Let $K=\mathbb Q(T)$ and $B^f=T$ for an arbitrary positive integer $f$. Use the [height of a subspace](products-of-conjugate-algebraic-functions-and-the-rank-of-a-list-of-powers.md#a-criterion-for-spanning-all-coordinates) given by the circle mean of the log Euclidean norm of its primitive integral Laurent tuple of maximal minors. Put $h(0)=0$.

Suppose $W\subseteq K^t$ is a column space of dimension $d$, and over the algebraic closure it contains

~~~math
                       (B^{j_i}w^{m_i})_{i=1}^t ,
~~~

where $w$ is nonzero with **no positive power equal to an integral power of $B$**. The exponents $`j_i,m_i`$ are integers. We allow repeated $`m_i`$, requiring just that the $`j_i`$ in each group of equal $`m_i`$ be distinct modulo $f$. Let $P(B,Z)$ be the primitive integral minimal polynomial of $w$ over $\mathbb Q(B)$ and $m(P)$ its log Mahler measure over both circles.

**Theorem.** One has

~~~math
             \boxed{\displaystyle
                h(W)\ge\left(t-\binom{d+1}2\right)m(P).}             \tag{1}
~~~

If $m(P)\le u\to0$ and $t,h(W)$ are at most a fixed power of $1/u$, then eventually the coordinatewise products of pairs of columns of $W$ span $K^t$. In particular $t\le\binom{d+1}2$.

The estimates are uniform in $f$. They apply when the [lift from integer strides](arbitrary-rows-at-every-large-integer-stride.md#lifting-the-labels-without-a-primality-assumption) gives a rank-one group with a cyclic torsion subgroup after removing integral powers of $T$.

## Removing a whole group of leading coordinates

Write $U$ for the bilinear annihilator, so $h(U)=h(W)$ by complementary minors. Let $I$ be the group at the largest exponent $`m_i`$, write $`D=|I|`$ and put $`U_0=\{v\in U:v_I=0\}`$ on the remaining coordinates. For every polynomial row $v$ of $U$ we have

~~~math
          P(B,Z)\ \bigg|\ \sum_i v_i(B^f) B^{j_i} Z^{m_i}            \tag{2}
~~~

over $\mathbb Q(B)$, shifting all $Z$ exponents to be nonnegative. The powers $`B^{j_i}`$ on $I$ are independent over $K$, so no nonzero row is supported on $I$. Thus $D\le d$ by projection of $W$ onto these coordinates.

The height cannot increase in passing to $`U_0`$, by successive coordinate kernels as in the [last-coordinate proof](the-last-coordinate-of-a-relation-between-row-labels.md#a-bound-for-one-coordinate). If the projection of $U$ onto $I$ has rank $`l<D`$, the codimension on the remaining coordinates becomes $`d-D+l<d`$. If instead $l=D$, we claim

~~~math
                      h(U)-h(U_0)\ge D\,m(P).                        \tag{3}
~~~

The new annihilator always contains the restricted column. Thus one can repeat, charging at most $d+(d-1)+\cdots+1$ labels in all steps with a rank loss. This proves (1) once (3) is established.

## The leading coefficient in the full rank case

Let $A(B)$ be the leading coefficient of $P$ in $Z$. Among the primitive maximal minors of $U$ take those containing all indices of $I$. Up to signs they equal the primitive minors of $`U_0`$ times one common integral Laurent polynomial $C(T)$, by expansion using $D$ lifts of the coordinate vectors and a basis of $`U_0`$. We prove

~~~math
        N(T)^D\mid C(T)^f,\qquad
        N(T)=\prod_{b:\ b^f=T} A(b),\qquad m(C)\ge Dm(A).            \tag{4}
~~~

Here divisibility is in $\mathbb Z[T^{\pm1}]$ and $m(N)=f m(A)$ by integration.

At each irreducible of this ring use its order as valuation. There is a basis of $U$ integral over the valuation ring with a unit maximal minor, by normalizing on a primitive minor of valuation zero. Its maximal minors agree with the primitive ones up to a valuation unit. It suffices to bound every $D$-row minor of the projection of this basis onto $I$, by expansion and primitivity of the minors of $`U_0`$.

For a nonconstant irreducible extend the valuation to the splitting field of $X^f-T$, keeping its normalization on $K$. Every branch $b$ is a unit and all nonzero algebraic constants are units. The coefficients of $P(b,Z)$ have minimum valuation zero by primitivity over $\mathbb Q[B^{\pm1}]$. For any basis row $v$, (2) holds at $B=b$ by conjugation. The quotient has integral coefficients by the multiplicativity of the Gauss norm. Thus

~~~math
                      \mathop{\mathrm{ord}}\sum_{i\in I}v_i b^{j_i}
                               \ge\mathop{\mathrm{ord}} A(b).           \tag{5}
~~~

The column vectors $`(b^{j_i})_{i\in I}`$ span dimension $D$ by the Fourier matrix. Choose a basis of them. Its determinant is a unit since it is a power of one branch times a nonzero algebraic constant. All its cyclic translates by the $f$-th roots of unity have the same property. Each branch occurs $D$ times over these $f$ translates, so one basis has sum of orders of $A(b)$ at least $`D\mathop{\mathrm{ord}}(N)/f`$. Multiply any projected square minor matrix by that basis. Inequality (5) in each column proves the required valuation bound.

For an ordinary prime $p$, take the Gauss valuation on $\mathbb Q(B)$ over $p$. This restricts to the Gauss valuation on $K$, and $P$ is primitive there. In (5) with $b=B$ the order on the left is precisely $`\min_{i\in I}\mathop{\mathrm{ord}}v_i`$ since the powers of the indeterminate $B$ in distinct classes modulo $f$ cannot cancel after reduction. This remains true for rational functions by clearing a common denominator in $T$. Also $`\mathop{\mathrm{ord}}N=f\mathop{\mathrm{ord}} A(B)`$ by the Gauss norm over the cyclotomic coefficient field. Hence each projected determinant has order at least $`D\mathop{\mathrm{ord}}(N)/f`$, even when $p\mid f$. This proves (4).

## The circle contribution in the full rank case

At almost every $`|T|=1`$ take the unique $D$ lifts of the standard basis on $I$ in the specialized row space that are orthogonal to $`U_0`$. Let $V$ be their row matrix. The specialized primitive minors containing $I$ have norm $`|C|`$ times the primitive norm for $`U_0`$. Passing to all minors multiplies this by the volume of $V$, by orthogonality and the identity on $I$. Thus

~~~math
              h(U)-h(U_0)=m(C)+\int_{\mathbb T}\ln\mathop{\mathrm{vol}}(V).
~~~

Form the $D$-by-$`f`$ matrix with columns indexed by $b^f=T$,

~~~math
           F_{a,b}(Z)=\frac1{\sqrt f}
                     \sum_i V_{a,i} b^{j_i} Z^{m_i-\min_j m_j}.
~~~

Its leading matrix $L$ is the normalized Fourier submatrix on $I$, so $`LL^*=1_D`$. Integrating $`FF^*`$ on the $Z$ circle gives $`VV^*`$, because distinct $`m_i`$ separate there and ties separate on summing over the $f$ branches. Concavity of log determinant gives

~~~math
                  \ln\mathop{\mathrm{vol}}(V)
                     \ge\int_{\mathbb T}\ln\mathop{\mathrm{vol}}(F(Z)).
~~~

For $D$-subsets $J$ of the branches take weights $`p_J=|\det L_J|^2`$. They sum to one by Cauchy–Binet and $`\sum_{J\ni b}p_J=D/f`$, the squared norm of column $b$ of $L$. The latter follows also by differentiating $`\det(L\mathop{\mathrm{diag}}(x_b)L^*)`$ at all $`x_b=1`$. Another application of Cauchy–Binet and weighted arithmetic-geometric mean yields

~~~math
        \ln\mathop{\mathrm{vol}}(F(Z))\ge
            \sum_{p_J>0}p_J \ln\frac{|\det F_J(Z)|}{|\det L_J|}.
~~~

Each column at $b$ is divisible by $P(b,Z)$ by specializing (2) on a basis, then taking complex linear combinations. Therefore the determinant contains the product of the selected polynomials, with multiplicities. Its leading coefficient is $`\det L_J`$ when the weight is positive. Integrate in $Z$ and use Jensen, obtaining

~~~math
             \ln\mathop{\mathrm{vol}}(V)
                    \ge\frac Df\sum_{b^f=T}\sum_{P(b,z)=0}\ln^+|z|.
~~~

Integration in $T$ now gives $D(m(P)-m(A))$. Together with (4) this proves (3).

## Keeping the labels distinct in the square

Use the [normalized height and conjugate product argument](products-of-conjugate-algebraic-functions-and-the-rank-of-a-list-of-powers.md#the-normalized-height), with base variable $B$. We give the details for rotating just one factor. For algebraic $y\ne0$ write $`g_B(y)=m(P_y)/[\mathbb Q(B,y):\mathbb Q(B)]`$. Then

~~~math
                         g_B(y)=g_T(y).
~~~

Indeed multiply $`P_y(b,Z)`$ over the $f$ branches $b^f=T$. The result is primitive over $\mathbb Z[T^{\pm1}]$. At a nonconstant irreducible each factor is primitive locally as above, and the same holds at each integer prime by the Gauss norm. All roots are conjugate over $K$, so this is a power of the primitive polynomial over $K$ up to a unit. Both degree and log measure have been multiplied by $f$ before normalization. In particular $`g=g_B`$ is unchanged by any automorphism fixing $T$.

Let $\mathcal A$ be the orbit of $w$ over $\mathbb Q(B)$ and $\sigma$ any automorphism of the algebraic closure fixing $T$. We claim for an absolute $c>0$ and all sufficiently small $u$ that

~~~math
              \sum_{z\in\mathcal A\,\sigma(\mathcal A)}g(z)
                         \ge \exp(cu^{-1/6}),                         \tag{6}
~~~

over distinct products. In fact $`N_w=\prod_{a\in\mathcal A}a`$ is rational over $\mathbb Q(B)$ and $`g(N_w)\le m(P)\le u`$. The [degree-one bound](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) forces $`g(N_w)=0`$. In the group modulo torsion let $E$ be the $r$ classes of $\mathcal A$, each represented $l$ times. Thus $`g(\sum_{a\in E}a)=0`$ and each class has height $v=m(P)/(lr)$. For each $b\in\sigma E$,

~~~math
         \sum_{a\in E} g(a+b)\ge r v,\qquad g(a+b)\le2v .
~~~

At least $r^2/3$ pairs have height at least $v/2$. The number of equalities $a+b=a'+b'$ is at most the additive energy $\mathcal E(E)$ by Cauchy–Schwarz on the two difference multiplicities, since the automorphism preserves the energy. Thus the sum in (6) is at least $m(P)r^3/(18\mathcal E(E))$ by Cauchy–Schwarz and varying the first representative. The [transitive orbit estimate and class product calculation](products-of-conjugate-algebraic-functions-and-the-rank-of-a-list-of-powers.md#how-much-measure-the-distinct-products-carry) give $\ln r\ll\ln^2(2r^3/\mathcal E(E))$ and $m(P)\gg 1/\ln^3(2r)$. These imply (6).

If the square fails to span, its annihilator has positive dimension and height at most $`2d\,h(W)`$ by [the tensor volume bound](products-of-conjugate-algebraic-functions-and-the-rank-of-a-list-of-powers.md#applying-the-estimate-to-the-square-of-a-space). Choose a nonzero integral Laurent row $v$ in this annihilator with $`\int\ln\|v\|_2\le2d\,h(W)`$, using signed primitive maximal minors with all but one column fixed. For each $\zeta^f=1$ form

~~~math
            G_\zeta(B,Z)=\sum_i v_i(B^f)\,B^{2j_i}\zeta^{j_i}Z^{m_i}.
~~~

For at least one $\zeta$ this is nonzero, by Fourier independence within every group. Fix such a $\zeta$. For each embedding of its constant field, write $\xi$ for its image and take $\sigma$ with $\sigma B=\xi B$. All the products in (6) are roots of $`G_\xi`$, since the two corresponding columns belong to the extended space $W$.

Multiply $`G_\xi`$ over the $a=[\mathbb Q(\zeta):\mathbb Q]$ embeddings, shifting away negative $Z$ powers. The result is nonzero and integral. Its log measure is at least $a\exp(cu^{-1/6})$, since the sum of $`g_B`$ over all its nonzero roots with multiplicity gives the measure after primitive normalization. Overlaps from different embeddings contribute with multiplicity. On the other hand the circle bound on each factor gives log measure at most $`a(2d\,h(W)+\tfrac12\ln t)`$ for the product. This is impossible under the polynomial bounds in the theorem. Hence the square spans, as claimed.
