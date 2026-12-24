# Low-dimensional sections and a logarithmic rank bound

## The estimate for an arbitrary integer stride

Let $`\alpha`$ be a nontorsion algebraic unit conjugate to its inverse. For integers $`s\ge 1`$ put $`b_s=\ln M(\alpha^s)`$, using the minimal polynomial over $`\mathbb Q`$. Fix $`B\ge 1`$. For a sufficiently large integer $q$ assume

~~~math
               L=\ln q,\qquad Z=\frac{L}{\ln L},\qquad
               b_q/q\ge L^{-B}.
~~~

Let $A$ consist of $t$ distinct labels from $`[0,q)\cap\mathbb Z`$. Work over $`K=\mathbb Q(T)`$. Let $`W\subseteq K^A`$ have dimension $d$, and suppose its specialization at $`\beta=\alpha^q`$ contains the column $`(\alpha^i)_{i\in A}`$ after extension of scalars. Equivalently every polynomial row in the bilinear annihilator $U$ gives a relation at $`\beta`$. Take $h(W)$ to be the circle mean of the log Euclidean norm of its primitive integral Laurent tuple of maximal minors, equal to $h(U)$ by complementary minors.

**Theorem.** There are positive constants $`c_B,C_B`$ depending only on $B$ such that

~~~math
 \boxed{\displaystyle
       d\le c_B L,\quad h(W)\le L^{3/2}
       \quad\Longrightarrow\quad
       t\le Z^2\exp(C_B d/Z).}                                         \tag{1}
~~~

In particular if $`t\ge 2Z^2`$ and $`h(W)\le L^{3/2}`$ then $`d\gg_B Z\ln(2+t/Z^2)`$. This reaches order $`\ln q`$ when $`t\ge L^{2+\epsilon}`$ for any fixed $`\epsilon>0`$, with the constant then also depending on $`\epsilon`$.

The proof will give two alternatives on each set of labels. A variety of small dimension controls the number of possible sums of labels, leading to a single compressed list of exponents. A variety of large dimension lets us split the labels into two sets with a substantial rank decrease **on both sets**.

We may assume $A$ nonempty. Put $`H=b_1`$. For any $`Q\mid q`$,

~~~math
         b_Q/Q\ge b_q/q,\qquad
         H(t-d)\le h(W),\qquad t\le L^{B+2}.                          \tag{2}
~~~

The first inequality follows by multiplying the normalized absolute logarithmic height by the field degree, since the fields decrease under powering. The second is the [height lower bound for admissible rows](expressing-one-more-residue-class-by-several-translated-relations.md#height-and-specialization). Its proof by saturation and Jensen uses only vanishing at $`\alpha`$. The third follows from the first two and the hypotheses of (1) with $`c_B\le 1`$. For the stated consequence when $`d>c_B L`$, the same inequalities give $`t\le d+L^{B+3/2}`$, so $`Z\ln(2+t/Z^2)\ll_B d`$.

All the hypotheses for (1) persist after projecting $W$ onto any nonempty subset of the labels. In particular the height does not increase, by the [coordinate projection bound](products-of-conjugate-algebraic-functions-and-the-rank-of-a-list-of-powers.md#applying-the-estimate-to-the-square-of-a-space). Admissibility follows by padding the restricted relations with zeros.

## A marked projective variety

Choose a pivot set of $d$ labels with primitive minor $D$ nonzero at $`\beta`$. As in the [pivot construction](lifting-a-small-system-of-row-relations-to-powers-of-one-function.md#compress-the-pivots-and-one-extra-label), write the coordinates of a general column as
$`P_i(T,Y)/D(T)`$ where $Y$ is a block of $d$ variables. The linear forms $`P_i`$ have coefficients zero or signed primitive minors, including $D$ times the pivot variables for the pivot labels. If $`\rho(T)`$ is the norm of the primitive tuple then $`\|P_i(T,\cdot)\|_1\le d\rho(T)`$ on the circle. Here and below a polynomial one-norm is the sum of absolute coefficient values in the indicated variables. Write a star for replacing $T$ by $T^{-1}$.

In $`\mathbb P^{2d-1}`$ with coordinates $(Y,Y')$ impose the quadrics requiring all
$`P_i(T,Y)P_i^*(T,Y')`$ to be equal. At $`T=\beta`$ take the point $x$ given by the pivot powers and their inverses. Reciprocity makes it a solution and every displayed product there is nonzero.

Use the [marked hypersurface cuts](how-many-powers-can-be-expressed-from-prescribed-inputs-at-one-stride.md#keeping-a-point-during-a-hypersurface-cut). They give an irreducible projective variety $X$ over $K$, marked at $x$, on which all the quadrics vanish identically. Marking ensures that every homogeneous polynomial identity on $X$ over the integral Laurent ring holds at $`(\beta,x)`$. With $`r=\dim X`$, $`e=\deg X`$ and $C$ its primitive Chow form, we have

~~~math
        e\le 4^d,\qquad
        m(C)\le 4^d\,O\big(d(1+\ln(2d)+h(W))\big).                  \tag{3}
~~~

Here $m$ denotes logarithmic Mahler measure in all variables. Indeed the starting determinant has log measure at most $`2d\ln(2d)`$. The mean log coefficient one-norm of a quadric is at most $`\ln 2+2\ln d+2h(W)`$. Each proper cut at most doubles the degree and increases the height to at most twice its previous value plus the previous degree times this last bound. There are at most $2d$ proposed cuts including a possible last test at dimension zero. Taking $`c_B`$ small enough makes all proposed bounds strictly less than $`b_q`$, as required for the marked cuts.

No direct or inverse coordinate vanishes identically on a geometric component of $X$. Otherwise conjugacy of the components over $K$ and marking would give vanishing at $x$.

## Two rank decreases from the boundary

Suppose $`r\ge 4`$. Over an algebraic closure take one component of $X$ and map its open set of nonvanishing coordinates to

~~~math
    \mathbb P(W)\times\mathbb P(W^*),\qquad
    (Y,Y')\longmapsto
       \big([(P_i(T,Y))_i],[(P_i^*(T,Y'))_i]\big).
~~~

Here $`W^*`$ uses the same substitution $`T\mapsto T^{-1}`$, with scalar extension understood. Denote the closure by $X'$ and its dimension by $R$. The two linear maps on the separate blocks are injective, so fibers of the displayed map have dimension at most one, giving $`R\ge r-1`$. On $X'$ all products of corresponding coordinates are equal. Its boundary, where this common product is zero, consists of pairs with disjoint supports.

Fix a point $p$ off the boundary. Set $`a=\lfloor(R-1)/2\rfloor`$ and $b=R-1-a$. Some irreducible boundary component has projections of dimensions at least $a$ and $b$ respectively. Indeed intersect $X'$ with $a$ general hyperplanes in the first factor through the first projection of $p$ and $b$ general hyperplanes in the second factor through the second projection of $p$. The intersection has a component through $p$ of dimension at least one. It must meet the boundary since the complement is contained in the affine torus of pairs with all coordinates nonzero, which contains no positive-dimensional complete subvariety. On the other hand both projections of each boundary component avoid the corresponding projection of $p$, by disjoint supports. The two systems of hyperplanes through the prescribed points are therefore base-point-free on these projections. If a component had first projection of dimension less than $a$, or second projection of dimension less than $b$, it would be missed by the chosen general hyperplanes. This proves the assertion since there are finitely many components.

On that component let $I$ be the set of identically vanishing direct coordinates, and $J$ the set of identically vanishing inverse coordinates. Irreducibility gives $`I\cup J=A`$. The space of columns of $W$ vanishing on $I$ has dimension at least $a+1$, by the dimension of the first projection. The inverse space has at least $b+1$ dimensions vanishing on $J$, and substitution preserves the projected ranks. Thus we can partition $A$ into two subsets, each of projected rank at most

~~~math
                 d-\min(a+1,b+1)\le d-(r-1)/2.                      \tag{4}
~~~

Overlapping labels can be assigned to either subset. The rank bounds descend to $K$ since matrix ranks do not change under field extension.

## Counting sums using the Chow form

For a positive integer $k$ let $`S=kA\bmod q`$ consist of sums of exactly $k$ labels, allowing repetitions. We prove

~~~math
           |S|\le \exp(O(d))\, L^{O_B(1)}
                         (k+1)^r                                    \tag{5}
~~~

when $`k=\lceil L^{8B+24}\rceil`$. The constants implicit in the exponential are absolute. The important feature is the exponent $r$ on the final factor.

For each $`s\in S`$ choose one representation $`i_1+\cdots+i_k=s+\nu q`$ and form

~~~math
                     F_s(T,Y)=T^{-\nu}\prod_{j=1}^k P_{i_j}(T,Y).
~~~

Let $N$ be the dimension over $K$ of the span of these forms restricted to $X$. We have $`1\le N\le e(k+1)^r`$. For the upper bound the full degree-$`k`$ restriction space has this bound. Work over an algebraic closure and sum over components. In dimension zero the bound is the degree. In positive dimension restrict to $k+1$ general hyperplane sections. This is injective since on any component of degree $`e_0`$, a form not vanishing identically can cut out only degree $`k e_0`$ by Bézout. The $k+1$ sections have pairwise distinct top-dimensional components of total degree $`(k+1)e_0`$, since general sections are generically reduced in characteristic zero. Indeed a general hyperplane contains no component of the singular locus and is transverse at smooth points. For the transversality assertion the incident pairs of a smooth point and a hyperplane containing its tangent space have dimension at most one less than the space of hyperplanes. Induction on dimension proves the bound.

We need to bound the height of the relations among these restrictions without any degree bound in $T$. Write the Chow form as $`C(T;U_0,\ldots,U_r)`$ in hyperplane blocks of size $2d$. In the next display the variables of $`F_s`$ act by differentiation in the corresponding first $d$ coordinates of $`U_0`$. Use the coefficient vectors in all the hyperplane blocks of the polynomials

~~~math
                      B_s=C^k F_s(T,\partial_{U_0})\log C .          \tag{6}
~~~

Only positive-order logarithmic derivatives occur. These expressions are integral Laurent in $T$ and polynomial in the blocks, by the product rule. Their linear dependencies over $K$ are exactly those of $`F_s|_X`$. In fact for generic remaining blocks factor $C$ in $`U_0`$ as a scalar times the product of the $e$ distinct linear forms $`U_0\cdot p_j`$ from the section. For a linear combination $F$ the expression before multiplication by $C^k$ becomes

~~~math
       (-1)^{k-1}(k-1)!\sum_{j=1}^e
                           \frac{F(T,p_j)}{(U_0\cdot p_j)^k}.
~~~

The poles are distinct, so vanishing requires every numerator to be zero. A generic section meets each component and avoids any prescribed proper closed subset of smaller dimension. This gives the claimed equivalence.

At a generic circle value of $T$ the coefficient one-norm of each $`B_s`$ is at most

~~~math
                   (d\rho(T)\, k^2 e\, \|C(T)\|_1)^k .
~~~

Indeed a mixed derivative of order $k$ of $`\log C`$, multiplied by $C^k$, is a sum over partitions of the $k$ differentiations. For a partition into $l$ blocks the term is $C^{k-l}$ times one derivative of $C$ per block, with coefficient of magnitude $(l-1)!$. There are at most $k^k$ partitions and the differentiations cost at most $e^k$ in the first block. Finally

~~~math
          \int\ln\|C(T)\|_1\le m(C)+2d(r+1)e\ln 2
~~~

by the univariate coefficient bound from Jensen applied in each hyperplane variable, of individual degree at most $e$.

In the matrix with columns the coefficients of the $`B_s`$, keep $N$ independent rows and take the kernel $`V\subseteq K^S`$. By Hadamard on the rows, complementary minors and nonnegativity of log measure for removed integral factors,

~~~math
 h(V)\le N\left(\tfrac12\ln q+
      k\big(\ln(dk^2e)+h(W)+m(C)+2d(r+1)e\ln2\big)\right).
~~~

Every polynomial row in $V$ is an identity among the $`F_s`$ on $X$. It passes to the marked point, where $`F_s(\beta,x)=D(\beta)^k\alpha^s`$. Thus $V$ is admissible and $`H(|S|-N)\le h(V)`$ by (2). Inserting (3) and the bound for $N$ proves (5).

## Small dimension gives a single compressed list

Fix $`\delta_B>0`$ small enough that $`(8B+25)\delta_B<1/8`$. Reduce $`c_B`$ if necessary. If $`r\le\delta_B Z`$ then (5) gives $`|kA\bmod q|\le q^{1/2}`$ for all sufficiently large $q$. We show in this case that

~~~math
                     t\le \binom{d+1}2+L^{7/4}.                     \tag{7}
~~~

Use the uniform probability measure $`\mu`$ on $A$ in $`\mathbb Z/q`$. Parseval for its $k$-fold convolution and Cauchy–Schwarz on the support give

~~~math
        \sum_{\xi\bmod q}|\widehat\mu(\xi)|^{2k}
                            \ge q/|kA\bmod q|\ge\sqrt q,
        \qquad
        \widehat\mu(\xi)=\frac1t\sum_{i\in A}\exp(2\pi\mathrm{i}\xi i/q).
~~~

The number of frequencies of additive order below $L^{2B+7}$ is $O(L^{4B+14})$, by summing the orders as an upper bound. Thus there is a frequency $`\xi`$ of order $`Q\ge L^{2B+7}`$ with $`|\widehat\mu(\xi)|^{2k}\ge 1/(2\sqrt q)`$. In particular $`1-|\widehat\mu(\xi)|\ll L/k`$. The sum of squared distances of the individual phases to the unit direction of their mean is $`2t(1-|\widehat\mu(\xi)|)`$. Writing $`g=\gcd(\xi,q)`$ and $Q=q/g$, we have for any anchor $`i_0\in A`$

~~~math
       \max_{i\in A}
       \left\|\frac{(\xi/g)(i-i_0)}{Q}\right\|_{\mathbb R/\mathbb Z}
          \ll \sqrt{tL/k}\le\frac1s,\qquad s=\lceil L^{2B+5}\rceil .
~~~

Here (2) and the choice of $k$ absorb the absolute constant. Moreover $`b_Q/Q\ge L^{-B}`$, so

~~~math
                    b_Q>8Q(1+h(W)+\ln(d+1))/\sqrt s .
~~~

Suppose (7) fails. We have $`t>d`$, and every pivot and every additional label obeys the same compression estimate. The [lift for an integer stride](arbitrary-rows-at-every-large-integer-stride.md#lifting-the-labels-without-a-primality-assumption) supplies a column in $W$ over the algebraic closure of the form $`(\theta^{j_i}w^{m_i})_{i\in A}`$ with $`\theta^f=T`$ for a positive integer $f$. No positive power of $w$ is an integral power of $`\theta`$, and within each group of equal $`m_i`$ the $`j_i`$ are distinct modulo $f$. The [estimate allowing repeated exponents](repeated-exponents-in-a-column-of-algebraic-powers.md#the-bound-with-a-fractional-power-of-the-parameter) gives, for the primitive minimal polynomial $P$ of $w$ over $`\mathbb Q(\theta)`$,

~~~math
           m(P)\le \frac{h(W)}{t-\binom{d+1}2}\lt L^{-1/4}.
~~~

Both $t$ and $h(W)$ are bounded by a fixed power of $L^{1/4}$ by (2). The second part of that same estimate now gives $`t\le\binom{d+1}2`$, a contradiction. This proves (7) with no primality requirement on $q$.

## Iterating the two alternatives

Starting with $A$, construct the marked variety for the current projected space. Stop a branch if $`r\le\delta_B Z`$. In that case (7) bounds the number of labels there by $d^2+L^{7/4}$, using the original rank $d$. Otherwise (4) partitions the current labels into two sets and decreases the rank on **each** by at least $`\delta_B Z/3`$ for large $q$. Repeat on each nonempty set. Every branch has at most $`3d/(\delta_B Z)`$ splits. Consequently

~~~math
                 t\le 2^{3d/(\delta_B Z)}(d^2+L^{7/4}).
~~~

Since $`L^{7/4}\le Z^2`$ eventually and $`1+(d/Z)^2\le\exp(2d/Z)`$, this is (1). The improvement over a fixed multiple of $Z$ comes from the depth of this partition. The argument still requires a rank cutoff of order $`\ln q`$ in the marked construction.
