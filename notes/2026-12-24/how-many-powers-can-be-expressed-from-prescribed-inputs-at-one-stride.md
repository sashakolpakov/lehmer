# How many powers can be expressed from prescribed inputs at one stride?

## A bound independent of the input values

Let $\alpha$ be a nontorsion algebraic unit conjugate to its inverse. For an integer $q\ge2$ set $\beta=\alpha^q$ and $b=\ln M(\beta)>1$, with $M$ the Mahler measure of the minimal polynomial. Fix $d\ge1$ numbers $`y_1,\ldots,y_d`$ in $\mathbb Q(\alpha)$ and a real $V\ge0$.

Let $E$ consist of the labels $`0\le i<q`$ for which

~~~math
       \alpha^i=\frac{P_i(\beta)\cdot y}{Q_i(\beta)},\qquad
       \int_{\mathbb T}\ln\big(\|P_i(T)\|_1+|Q_i(T)|\big)\le V .       \tag{1}
~~~

Here $`P_i`$ is a vector of $d$ integral Laurent polynomials, $`Q_i`$ is one such polynomial with $`Q_i(\beta)\ne0`$, and circle integration uses probability measure. Degrees in $T$ are unrestricted.

**Theorem.** With an absolute constant,

~~~math
 \boxed{\displaystyle
         \ln(1+|E|)\ll
          \big(d+\ln(2+V)\big)\left(1+\frac{\ln q}{\ln b}\right).}   \tag{2}
~~~

Thus if $b\ge q^\eta$ for fixed $\eta>0$, a fixed number of inputs and bounded cost give only a bounded number of outputs. The inputs may depend on the unit and on the stride. No independence or height bound on them is assumed. We give the [consequence for arbitrary binary masks](a-squared-logarithm-for-every-choice-of-residue-classes.md) separately.

The proof uses the same product of direct and inverse coordinates as in the [rank test for finite lists](../2026-12-16/how-many-powers-fit-in-a-low-rank-system-of-binary-collisions.md#the-projective-intersection-for-a-reciprocal-unit). Here the coefficients are functions of $T$. We keep the specified solution at $T=\beta$ while cutting by quadrics. On a geometric component there can be few nonproportional forms. Within one proportionality class we [encode words of labels](../2026-12-22/eliminating-one-random-residue-from-a-polynomial-relation.md#encoding-several-independent-digits) using the fact that all scalar ratios live on that same component.

## Keeping a point during a hypersurface cut

Use $K=\mathbb Q(T)$. Write $m$ for logarithmic Mahler measure over all indicated polynomial variables. For a form $F$ in projective coordinates, with coefficients in $\mathbb Z[T^{\pm1}]$, write $v(F)$ for the integral over $T$ of the log of its coefficient one-norm. We allow extra independent variables in the coefficients, integrated on their circles as well.

For an irreducible projective variety $X$ over $K$ of dimension $t$ and degree $e$, let

~~~math
             C(T;U_0,\ldots,U_t)
~~~

be its Chow form with hyperplane blocks $`U_i`$, made primitive over $\mathbb Z[T^{\pm1}]$. We use $h=m(C)$. Call a point $x$ at $T=\beta$ marked on $X$ if the specialized $C$ vanishes whenever all $t+1$ hyperplanes contain $x$. The specialized form is nonzero by primitivity.

We detail the estimates including specialization, since an ordinary degree estimate in $T$ would be insufficient. We use the [incidence and product descriptions of Chow forms](https://www.maia.ub.edu/~sombra/publications/arith-nss/maino.pdf#page=13) and the [generalized form for one hypersurface](https://www.maia.ub.edu/~sombra/publications/arith-nss/maino.pdf#page=17). For generic last $t$ blocks factor the first block over the algebraic closure of the coefficient field as

~~~math
       C=\prod_{j=1}^e(U_0\cdot p_j).
~~~

The points $`p_j`$ are the hyperplane section, scaled to absorb the overall constant. For $F$ homogeneous of degree $l\ge1$ put

~~~math
                C_F=\prod_{j=1}^e F(p_j).
~~~

This product is independent of the scaling choices. It is a Laurent polynomial in $T$ and a polynomial in the remaining blocks and any extra polynomial variables. In fact it is rational by symmetry. At any prime divisor in the integral coefficient ring including the remaining variables, extend its valuation to the splitting field. The sum of the minimum coordinate valuations of the $`p_j`$ is the minimum coefficient valuation of $C$ in $`U_0`$ by Gauss's lemma. This is nonnegative, so $`C_F`$ has nonnegative valuation there. If $`C_F\ne0`$ we have

~~~math
                       m(C_F)\le l h+e\,v(F).                         \tag{3}
~~~

Indeed at generic circle values $`|F(p_j)|\le\|F\|_1\|p_j\|_\infty^l`$ and the mean log modulus of a linear form in $`U_0`$ is at least the log modulus of its largest coefficient by Jensen. Sum and integrate. This definition also works when $t=0$ and when there are no remaining blocks.

The product rule specializes continuously. To see this, take limits from generic complex values, normalizing each linear factor to maximum coefficient modulus one and keeping the scalar outside the product. Products of $e$ such normalized forms have coefficient norm bounded above and bounded away from zero by compactness. Along convergent subsequences of the normalized factors the scalar thus tends to zero if the first-block polynomial tends to zero. Otherwise the limiting factors give its factorization, and the scalar enters $`C_F`$ to power $l$.

For a marked point there exist last $t$ hyperplanes through $x$ leaving a nonzero first-block polynomial. Otherwise the specialized Chow form vanishes whenever any $t$ hyperplanes contain $x$. This would imply the same with $t-1$, and so on. Indeed with one unrestricted hyperplane avoiding $x$, one can add a multiple of it to another to make the latter pass through $x$. Such a row addition preserves the Chow form, by incidence and multihomogeneity, or by the determinant-one block action before specialization. Use density to allow any unrestricted hyperplane. This contradicts primitivity. With the chosen last blocks, $`U_0\cdot x`$ is a factor by marking. Approaching those blocks by generic sections and using the limiting factors proves that **every homogeneous polynomial identity on $X$ with Laurent polynomial coefficients holds at the marked point**.

Suppose $F$ has no extra variables, $F(\beta;x)=0$ and $F$ does not vanish identically on $X$. Then $`C_F\ne0`$. If

~~~math
                            lh+e\,v(F)\lt b,                             \tag{4}
~~~

it stays nonzero as a polynomial of the remaining blocks after $T=\beta$. Otherwise the minimal polynomial of $\beta$ divides it and $`m(C_F)\ge b`$, by additivity and nonnegativity for integral polynomials. For every tuple of $t$ hyperplanes through $x$ the specialized $`C_F`$ vanishes by the product rule, also when the whole first-block polynomial is zero. This is impossible at $t=0$. At $t>0$ the incidence description gives, over $K$, the Chow factors of the components of $`X\cap\{F=0\}`$, up to scalar and multiplicity. Indeed the zero set in the remaining blocks describes exactly the tuples meeting that intersection. If the first-block form vanishes identically for fixed remaining blocks, the corresponding section has positive dimension since every hyperplane meets it. Such a projective section meets every hypersurface of positive degree. Take primitive factors over the integral Laurent ring. The scalar is integral there by Gauss's lemma and does not vanish at $\beta$. The space of tuples through $x$ is irreducible, so some factor marks $x$. Its variety has dimension $t-1$, degree at most $le$ by Bézout and height at most $`lh+e\,v(F)`$ by (3).

## Using the inverse at the same time

Assume $E$ nonempty and choose one expression per label. Use $N=2d$ projective coordinates $(Y,Z)$, with each block of length $d$. Write $`P_i^*(T)=P_i(T^{-1})`$ and likewise for $`Q_i`$. Let $\sigma$ be the field automorphism taking $\alpha$ to its inverse. At $T=\beta$ and $x=[y:\sigma y]$ the expressions

~~~math
                \frac{P_i\cdot Y}{Q_i}
                \frac{P_i^*\cdot Z}{Q_i^*}                             \tag{5}
~~~

are all one. Equate each with the first, clearing denominators. Each resulting nonzero quadric has $v(F)\le4V+\ln2$ by the triangle inequality applied pointwise to the two products, using the joint norms in (1).

Put

~~~math
 D=2^N,\qquad B=D\big(N\ln(2N)+N(4V+2)\big),\qquad
 L=2+\left\lceil100D^2(B+2V+2)\right\rceil .
~~~

We may assume $b\ge L$. Otherwise (2) follows from $`|E|\le q`$ and $\ln L\ll d+\ln(2+V)$. Start with the full projective space, marked at $x$, with Chow form a determinant and height at most $N\ln N$. Apply the cut above whenever one of the cleared quadrics is nonzero on the current variety. After $j$ cuts the degree is at most $2^j$ and the height at most

~~~math
                  2^j\big(N\ln(2N)+j(4V+2)\big).
~~~

These bounds also bound the proposed next degree and height at $j+1$ by the same formulas with index $j+1$. For $j+1\le N$ the proposed height is at most $`B<b`$, so (4) applies. Dimension cannot drop below zero. This gives a marked irreducible $X$ with $e\le D$, $h\le B$ satisfying all equations.

Fix a geometric irreducible component $`X_0`$ over $\overline K$. None of the linear forms in (5) vanishes identically on it. Otherwise by conjugacy it vanishes on $X$ and hence at the marked point, which is impossible. Group labels according to proportionality of the direct linear forms restricted to $`X_0`$.

**There are at most $\binom{2d-2}{d-1}$ groups.** Indeed let $U,W$ be the spans of the two lists of restricted linear forms over $\overline K$. Multiplication on $\mathbb P(U)\times\mathbb P(W)$ is the Segre map followed by a linear projection. Its center misses the Segre variety since the coordinate ring of $`X_0`$ is a domain. Each fiber is finite. A positive dimensional projective subset in a fiber would meet the center, which is a hyperplane in the projective linear space over a point of the projection (and with empty center the assertion is immediate). The fiber size is at most the degree of the Segre variety by successive linear sections. This degree is
$\binom{\dim U+\dim W-2}{\dim U-1}$, also obtained from the leading term of the product of the two Hilbert polynomials. The pairs in (5) lie in one fiber, proving the bound.

## The cost of a product within one group

For $i,j$ in the same group let $`c_{ij}`$ be the constant in $\overline K^\times$ given on $`X_0`$ by

~~~math
                    \frac{Q_j(P_i\cdot Y)}{Q_i(P_j\cdot Y)} .
~~~

For any product $c$ of $l\ge1$ such ratios with repetitions write $`A/B_0`$ for the corresponding quotient of products of forms. On every geometric component this ratio is a conjugate of $c$. Let $`P_c(T,S)`$ denote its primitive integral minimal polynomial over $K$ and write

~~~math
                   g(c)=m(P_c)/\deg_S P_c .
~~~

We have

~~~math
  \deg_S P_c\le e,\qquad
  m(P_c)\le l\big(B+e(2V+\ln2)\big),\qquad
  g(c)\le l(B+2V+\ln2).                                               \tag{6}
~~~

In fact apply the construction (3) to $`F=A-SB_0`$. This has degree $l$ and $v(F)\le 2lV+\ln2$ by the same joint norms. The polynomial $`C_F`$ is nonzero of $S$-degree $e$, and over the function field of the remaining blocks its roots are the conjugates of $c$ with equal multiplicities. This follows by slicing each geometric component in its degree many points and using transitivity on components. Consequently $`P_c^{e/\deg_S P_c}`$ divides $`C_F`$ in the integral Laurent ring by Gauss's lemma. This gives all of (6). Also, if the sum of the corresponding differences $i-j$ is $a$, we have

~~~math
                          P_c(\beta,\alpha^a)=0.                     \tag{7}
~~~

Indeed the homogeneous identity obtained by clearing the denominator in $`P_c(T,A/B_0)`$ holds on all components and passes to the marked point. The denominator there is nonzero.

## Counting the possible constants

By the [one-variable Mahler bound (1)](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md#powers-and-products) and the statement just above it, for any pair in a group either

~~~math
           g(c_{ij})\ge\frac{\ln2}{18D^2}
         \qquad\text{or}\qquad
           c_{ij}^{\,M}=T^a,\quad 1\le M\le2D^2,\quad a\in\mathbb Z .
~~~

In the second case $`P_{c_{ij}}`$ divides $S^M-T^a$, so (7) implies $M(i-j)=qa$ by nontorsion. For each fixed $i$ this allows at most $`\sum_{M\le2D^2} M\le 3D^4`$ choices of $j$ including $i$, since each congruence has at most $M$ solutions modulo $q$. Greedily retain at least a fraction $1/(3D^4)$ of the group, forming a set $J$ with the lower bound on $g$ for distinct members. The exceptional relation is symmetric by inversion.

Put $k=\lfloor\ln b/\ln L\rfloor\ge1$. We claim that the map

~~~math
         J^k\longrightarrow\mathbb Z/q,\qquad
                  (i_a)_{a=0}^{k-1}\longmapsto\sum_{a=0}^{k-1} L^a i_a
                                                                         \tag{8}
~~~

is injective. In a collision write $`\sum L^a(i_a-j_a)=qz`$. Take the product $`c=\prod c_{i_a j_a}^{L^a}`$, omitting matching positions. For different words this uses $`1\le l<L^k/(L-1)`$ factors. Equation (7) gives $`P_c(\beta,\beta^z)=0`$. If $`P_c(T,T^z)`$ is not identically zero, then

~~~math
             b\le m(P_c(T,T^z))\le m(P_c)+D\ln2
               \le l(B+D(2V+\ln2))+D\ln2 < L^k\le b.
~~~

The evaluation bound follows by bounding each linear factor at a point of modulus one by twice its contribution to the exponential of the circle mean. Thus $c=T^z$.

For the last differing index $a$, this would give

~~~math
   L^a\frac{\ln2}{18D^2}
       \le L^a g(c_{i_a j_a})
       \le (B+2V+\ln2)\sum_{j\lt a}L^j ,
~~~

contrary to the choice of $L$. Here $g$ is invariant under inversion and multiplication by a power of $T$, and $g(u^r)=r g(u)$ for $r\ge1$, by the [primitive power formula](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md#powers-and-products) with degrees included. Apply (6) to the lower positions, with $g(1)=0$ for the empty product.

Combining (8) and the fiber bound proves

~~~math
               |E|\le \binom{2d-2}{d-1} 3D^4 q^{1/k}.
~~~

Since $1/k\le2\ln L/\ln b$, this proves (2). The proof uses the actual value $b$, so it also covers strides at which the degree drops.
