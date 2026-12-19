# The degree detected by expansion at one stride

We make the constants in the [fixed stride dichotomy](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#the-dichotomy) uniform in the degree. The key is to estimate the volume in all embedding coordinates at once, including an arbitrary number on the unit circle.

## Two finite sets

Use the [same conditions](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#a-question-in-a-prime-field), in particular $q\ge2$, $w\ge\max(68,q)$, $p>2^{w^3}$, $y=x^q$ of order greater than $2w^2$, and

~~~math
 A=\left\{\sum_{j=0}^{w-1} b_j y^j:b_j\in\{0,1\}\right\},
 \quad B=|A|\le 2^{w/68},\qquad K=\frac{|A+xA|}{B}.
~~~

Suppose $K<B$. Let $d$ be the degree of the unit $\beta$ obtained from any collision in $A$ by [the norm argument](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#lifting-at-a-single-input), with the factor chosen to vanish at $y$. Then

~~~math
             \boxed{\displaystyle
                        \frac{33\ln2}{67}d\le\ln K\le C d\ln(2d)}     \tag{1}
~~~

for an absolute $C$. The first inequality is [the block deletion bound (7)](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#a-lower-bound-that-grows-with-the-stride).

## Counting at a varying algebraic unit

Let $\beta$ be any nontorsion unit of degree $d$, with $H=\ln M(\beta)\le(\ln2)/68$. Let $s$ count its conjugates of modulus one, including both members of every complex pair. Denote by $A_w$ the ordinary length-$`w`$ binary set at $\beta$. If $\alpha\in\mathbb Q(\beta)$ satisfies $\alpha^q=\beta$, then for every $w\ge d$,

~~~math
    e^{-Cd\ln(2d)}w^s e^{wH}
        \le |A_w|\le |A_w+\alpha A_w|
        \le e^{Cd\ln(2d)}w^s e^{wH}.                                \tag{2}
~~~

The first inequality requires no $\alpha$. This extends the [volume estimate at fixed units](../2026-12-18/full-volume-for-ordinary-sums-with-exact-cardinality-and-position-moments.md) for unrestricted digits to a degree-independent measure range with controlled constants.

### Radial distances

Write $\lambda$ for the conjugates of $\beta$. We use

~~~math
                 \prod_{|\lambda|\ne1}\frac1{\big||\lambda|-1\big|}
                              \le e^{Cd\ln(2d)} .                      \tag{3}
~~~

Take the union of the conjugates and their inverses. These are the distinct roots of a monic integer polynomial of degree $D\le2d$ and log measure at most $2H$. In the Vandermonde matrix on powers $0,\ldots,D-1$, subtract from each expanding row the row at $1/\bar\lambda$. Each modified row has norm at most

~~~math
                   D^{3/2} |\lambda|^D
                             \big(|\lambda|-|\lambda|^{-1}\big)
~~~

by telescoping powers. The other rows have norm at most $\sqrt D$. Apply Hadamard, using that the absolute determinant is at least one by the nonzero integral discriminant. Since $\prod_{|\lambda|>1}|\lambda|^D\le e^{2DH}$ over this union, we obtain the required bound on the outside using $r-1/r\le2(r-1)$ for $r>1$. Pairing with the inside rows gives (3), since every gap is smaller than one and $1-1/r=(r-1)/r$.

In any embedding the readings of $A_w+\alpha A_w$ have modulus at most $3w$ on the unit circle and at most $3\max(1,|\lambda|^w)/\big||\lambda|-1\big|$ otherwise, since $|\sigma\alpha|\le e^H$. Distinct readings are separated by at least one in maximum coordinate modulus by the norm of their integral difference. Counting boxes of side $1/3$ in real and imaginary parts and using (3) proves the upper estimate in (2).

### A bound on the rounding error

Use the full real embedding space with conjugate coordinates paired. Denote the embedding vector of $\beta^i$ by $v_i$. For $Z_w=\sum_{i=0}^{w-1}[-v_i,v_i]$ we claim

~~~math
                       |A_w|\ge e^{-Cd\ln(2d)}
                                        \mathop{\mathrm{vol}} Z_w . \tag{4}
~~~

Use the [reversed rounding construction](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#rounding-in-the-expanding-and-unit-circle-coordinates), with filter

~~~math
          f(z)=\prod_{|\lambda|>1}\frac{1-\lambda z}{1-z/\bar\lambda}
                \prod_{|\lambda|=1}\frac{1-\lambda z}{1-r\lambda z},
                        \qquad r=e^{-10^{-5}/d} .
~~~

Since $e^{2H}r^{-s}\le 2^{1/34}e^{10^{-5}}<49/48$, this choice satisfies the column condition there.

For any rational function $g$ with numerator and denominator degrees at most $d$ and no poles in the closed disk, the Taylor coefficients satisfy

~~~math
                 \sum_{j\ge0}|g_j|
                       \le 2(d+1)\max_{|z|=1}|g(z)|.                 \tag{5}
~~~

Indeed the finite Hankel matrices $`(g_{i+j})_{0\le i,j<N}`$ have rank at most $d+1$ by the coefficient recurrence from the denominator, valid beyond index $d$. Their operator norms are at most the circle supremum by integrating the product of the symbol and two trigonometric polynomials and using Cauchy–Schwarz. Their trace norms are at most the rank times that supremum. The sum of absolute values on the diagonal is bounded by the trace norm by testing against a diagonal phase matrix, and the same holds on the first off-diagonal by a shift with phases. Pass to the limit for the even and odd coefficients.

For $|\lambda|\ge1$ the discrepancy at $\lambda$ in the reversed rounding is at most $50\sum_j |g_j|$ for $g(z)=f(z)/(1-\lambda z)$, since the inner partial sum multiplied by $\lambda^j$ in that proof is exactly $g_j$. The numerator factor cancels. On the circle the maximum of $|g|$ is at most $C/(|\lambda|-1)$ for expanding roots and $C/(1-r)$ for unit circle roots. Thus the error is at most $Cd/(|\lambda|-1)$ and $Cd^2$ respectively. For $|\lambda|<1$ the error is already at most $2/(1-|\lambda|)$ by summing the geometric series.

The product of these bounds is at most $e^{Cd\ln(2d)}$ by (3). Thus boxes of volume at most $e^{Cd\ln(2d)}$ centered at the sign readings cover $Z_w/32$. There are $|A_w|$ sign readings, proving (4).

### The volume of all the segments

Use all conjugates as complex coordinates. Passing from real coordinates for complex pairs to these rows multiplies every absolute maximal minor by $2$ per pair. Write $V$ for the matrix with columns $v_0,\ldots,v_{w-1}$ in these coordinates. By the [zonotope volume formula](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) and Cauchy–Binet,

~~~math
   \mathop{\mathrm{vol}} Z_w
          \ge \sum_{|I|=d}|\det V_I|
          \ge \frac{\det(V V^*)}{\max_I |\det V_I|} .
~~~

Here $I$ selects columns. The factor $2^d$ for symmetric segments pays for the change of coordinates. The maximum is at most $d^{d/2}e^{wH}$ by Hadamard on rows.

Set $k=\lfloor w/d\rfloor$. Keeping the first $kd$ columns only lowers the Gram matrix in positive semidefinite order. Its restricted matrix is the entrywise product of the Gram matrix on the first $d$ columns and the Gram matrix on the row vectors $(1,\lambda^d,\ldots,\lambda^{(k-1)d})$. For arbitrary lists of vectors $a_i,b_i$, the determinant of the Gram matrix of $a_i\otimes b_i$ is at least the Gram determinant of the $a_i$ times $`\prod_i\|b_i\|^2`$. Indeed when orthogonalizing the tensors in order, projecting the first factor off all earlier $a_j$ gives a lower bound on the residual length. The first Gram determinant here is the absolute discriminant, at least one. Hence

~~~math
       \det(V V^*)\ge\prod_\lambda\sum_{j=0}^{k-1}|\lambda|^{2dj}
               \ge k^s e^{2d(k-1)H}\ge w^s e^{2wH-Cd\ln(2d)} .
~~~

We used $k\ge w/(2d)$ and $d(k-1)>w-2d$. This proves the lower estimate in (2) by (4).

## Returning to the finite test

For a mixed collision, the [quotient of the two signed differences](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#one-mixed-collision) supplies $\alpha\in\mathbb Q(\beta)$ reducing to $x$, with $\alpha^q=\beta$. Indeed the denominator is nonzero at $y$, so the reduction extends to the ring obtained by inverting it. The individual cardinality is preserved and the two-set cardinality can only decrease. Thus (2) proves (1).

Let $D_q$ be the smallest degree of any nontorsion unit with log measure strictly below $(\ln2)/(68q)$, using infinity if none exists. Let $L(q)$ be the infimum of $K$ over the finite inputs with $K<B$, again using infinity for the empty class. When finite,

~~~math
        \boxed{\displaystyle cD_q\le\ln L(q)\le C D_q\ln(2D_q).}      \tag{6}
~~~

Indeed every such input provides a unit of degree $d\ge D_q$ by (4) of the fixed stride proof. Conversely use a least-degree unit there and reduce at all sufficiently large widths. The degree of its $`q`$th power is still $D_q$, and (2) bounds the expansion independently of width, while $B\to\infty$.

In any bounded-expansion sequence at a fixed stride with widths tending to infinity, a subsequence therefore uses one fixed algebraic pair. Eventually $K<B$ because $B\ge w$, and (1) bounds $d$. Coefficient finiteness and the finite choice of a $`q`$th root give the assertion. The estimate leaves open whether $L(q)$ is infinite for any fixed $q$.
