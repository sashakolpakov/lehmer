# Sparse differences of the cyclic parity product at every prime

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ have order at least $n$. Let $Y$ count the ordinary subset sums of the first $n$ powers of $x$ and put $g=(\ln Y)/n$. In the binary group algebra of the additive group of $\mathbb F_p$ write
~~~math
                  R=\prod_{i=0}^{n-1}(1+X^{x^i}).
~~~
An exponent belongs to the support of $R$ precisely when an odd number of binary words has that endpoint.

Fix $h\ge1$. For every sufficiently large prime, whenever $g>0$ is sufficiently small, every nonzero $G$ with at most $h$ terms and $F=GR\ne0$ satisfies
~~~math
       |\operatorname{supp} F|\ \ge         \min\!\left(c_h n/g,\ \exp\big(c_h\ln(1/g)/g\big)\right) .    \tag{1}
~~~
All choices may be made after observing $p,x$. The statement includes $G=1$ and every additive difference $G=1+X^a$, $a\ne0$. In particular, if the odd-representation set is the symmetric difference of at most $J$ cyclic arithmetic progressions of arbitrary lengths and arbitrary nonzero strides, then $Y\ge\exp(c_J n)$ at the original prime. This also holds for their disjoint union. For a single stride, $|\operatorname{supp}((1+X^a)R)|$ is twice the number of runs of occupied sites around that stride cycle.

The last implication follows by taking $G=\prod_{j=1}^J(1+X^{a_j})$ for the chosen strides. Multiplication of the indicator of one progression by its own binomial leaves at most its two boundary terms, so $F$ has at most $J2^J$ terms and $G$ has at most $2^J$. Progressions here are sets of consecutive sites along a stride cycle, through at most one turn. At a primitive $p$th root of unity in characteristic two all the factors in $G$ and $R$ evaluate nonzero, ensuring $F\ne0$. The augmentation of $R$ is zero, so its support is neither empty nor the entire odd cycle.

This test occurs at every odd prime for $x=2$. The native integer sums are exactly $0,\ldots,2^n-1$, each represented once. The odd residues form the single interval $[2^n-p,p-1]$, even when its cardinality is comparable to $p$. They certify the test and in this case $Y=p$. Reversal of the powers supplies the same example at $x=2^{-1}$ up to an overall dilation.

There is a robust version. If the odd support differs at $t$ sites from a symmetric difference of at most $J$ progressions, use the same $G$ as above. Then $b=|\operatorname{supp}(GR)|\le 2^J(J+t)$, since multiplication of the error word by $G$ has at most $2^J t$ terms. More generally for any tested $G$ inequality (1) gives
~~~math
            g\gg_h\min\left(1,\frac n b,
                    \frac{\ln\ln(4b)}{\ln(2b)}\right).
~~~
Indeed $g\ln b\ge c_h\ln(1/g)$ implies $g\gg_h\ln\ln(4b)/\ln(2b)$, as is seen by substitution at a small constant multiple of this ratio for large $b$. Thus a bounded number of progressions and errors gives a uniform positive exponent independently of the prime.

## Lattice points of a polytope

Let $P_0\subset\mathbb R^r$ be a full-dimensional simple lattice polytope with at most $V$ vertices. At each vertex form the absolute determinant of its $r$ primitive inward edge generators, and let $U$ be the largest of these determinants. Map lattice points to $\mathbb F_p$ by an affine map $v\mapsto a+\ell(v)$, with $\ell$ additive. Suppose each primitive edge generator has nonzero image under $\ell$. This holds in particular when the map is injective on the lattice points of $P_0$, since the vertex and its first lattice step along the edge are both in the polytope.

At each residue take the parity of the number of lattice points mapping there. If this word differs from $R$ in at most $t$ positions, then
~~~math
           g\gg_{r,V}\min\left(1,\frac n{U+t},
                  \frac{\ln\ln(4(U+t))}{\ln(2(U+t))}\right).
~~~
This gives a positive exponent for fixed $r,V,U,t$ with no upper bound on the volume, edge lengths or number of lattice points. Proper generalized arithmetic progressions of any fixed rank are included by taking boxes and injective affine maps.

Indeed the Brion formula writes the lattice-point generating polynomial as a sum of rational functions over its vertices. The denominator for a vertex with primitive edge generators $w_1,\ldots,w_r$ is $\prod_{j=1}^r(1-Z^{w_j})$. Up to a monomial the numerator counts the lattice points in their half-open fundamental parallelepiped, hence has at most $U$ terms. Multiply by the product of all the vertex denominators *before* reducing the coefficients modulo two and specializing $Z^w$ to $X^{\ell(w)}$. Include the overall shift $X^a$. The common denominator $G$ now has at most $2^{rV}$ terms and is nonzero at a primitive $p$th root, as is $R$. The resulting numerator has at most $VU2^{rV}$ terms. With the $t$ errors this gives $|\operatorname{supp}(GR)|\le 2^{rV}(VU+t)$ and proves the claim. [Beck and Robins, Brion's formula for a simple polytope, equation (10.4)](https://www.math.kth.se/math/GRU/2012.2013/SF2742/texter/BeckRobinsBook.pdf#page=185)

## A sparse identity in the exponent group

Write $A^{[x]}$ for dilation of the exponents of a group-algebra element $A$ by $x$. The end factors give $(1+X)R^{[x]}=(1+X^{x^n})R$. Consequently
~~~math
          (1+X)F^{[x]}G=(1+X^{x^n})F G^{[x]} .                        \tag{2}
~~~
The proof uses just (2) and nonempty supports. Translate the exponents of $F,G$ by the same amount to make one chosen exponent of $G$ zero. This preserves (2). Denote the numerator exponents by $y_1,\ldots,y_b$ and the other denominator exponents by $z_1,\ldots,z_t$ where $t<h$. Each residue occurs an even number of times among all expanded terms on the two sides of (2) together. Pair the occurrences within each residue, including occurrences on the same side if necessary.

This is a graph on the $b$ numerator labels. Each paired occurrence at $i$ and $j$ gives, in either direction, an equation
~~~math
        y_j=x^e y_i+u(x)+\sum_{l=1}^t v_l(x)z_l,
                          \qquad e\in\{-1,0,1\}.                      \tag{3}
~~~
Indeed an expanded exponent is $x y_i+z_l+\epsilon$ or $y_i+x z_l+\epsilon x^n$, $\epsilon=0,1$, with the option $z_l=0$. Upon division by the receiving coefficient $1$ or $x$, the integral Laurent polynomial $u$ has exponents within one of $0$ or $n$, and the $v_l$ have exponents within one of zero. The total coefficient one-norm of these polynomials is at most four. Loops and repeated edges are permitted.

Choose a rooted spanning tree in each component, and let $D$ be the largest distance to the root in its tree. Isolated vertices and one-vertex trees have distance zero. Let $A$ be the largest absolute cumulative sum of the $e$ along a root path, including the roots themselves. Thus $A\le D<b$ when $b\ge1$ except that $D=0$ is allowed.

There is a more precise assertion behind (1). For each fixed $h$ there is $c_h>0$ such that if
~~~math
          A+1\le c_h n/g,\qquad
          \ln(2+D)\le c_h\ln(1/g)/g,                                  \tag{4}
~~~
then for this numerator there exists a characteristic-zero parity polynomial whose Newton polytope has at least as many vertices as the native parity product and whose support has exactly $b$ points. In particular $b\gg_K n^K$ for every fixed integer $K\ge1$ provided $g$ is sufficiently small in terms of $K,h$ and $n$ sufficiently large. One may use any choice of matching and trees satisfying (4). For example, for a fixed bound on the tree radii, a numerator with at most $n^K$ terms already forces $Y\ge\exp(c n)$ with $c>0$ depending only on that bound, $K,h$. Use the assertion with $K+1$ in this example.

## Lifting the graph

For small $g$ the all-prime inverse supplies a marked nontorsion algebraic unit $\alpha$ with minimal polynomial $P$, $P(x)=0\bmod p$, and
~~~math
       d=\deg P\ll ng/\ln(1/g),\qquad H=\ln M(P)\le 2g .              \tag{5}
~~~
Its order in the residue field satisfies $\operatorname{ord}_p x\gg n/g$: if $r=\operatorname{ord}_p x$, the nonzero norm of $\alpha^r-1$ is divisible by $p$ and has log absolute value at most $d\ln2+rH$. [All-prime degree and measure bounds](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

Transport (3) along a tree from its root variable $y_*$. One gets $y_i=T^{k_i}y_*+U_i+\sum_l V_{il}z_l$ as a Laurent expression, evaluated initially at $T=x$. Here $|k_i|\le A$. Each transported edge contribution has been shifted by a difference of cumulative path gains, of size at most $2A$. Thus $U_i$ is supported within $2A+1$ of $0$ or $n$ and the $V_{il}$ within $2A+1$ of zero. Their total coefficient one-norm is $O(D+1)$.

Substitute these expressions in the remaining edge equations and divide by a monomial. Each resulting condition on the root has the form
~~~math
      (1-T^j)y_*=U+\sum_l V_l z_l,\qquad |j|\le2A+1 .
~~~
The same support and one-norm bounds hold with absolute constant factors. If there is a condition with $j\ne0$, choose it to determine $y_*$. Its binomial is nonzero both at $\alpha$ and at $x$, by (4), (5) and a sufficiently small $c_h$. Cross multiply it with each remaining condition in this component to eliminate $y_*$. If all $j=0$, retain the conditions with zero left side and leave $y_*$ free. The system from all components now uses only the $t$ shared unknowns $z_l$. All matrix entries have one-norm $O(D+1)$ and exponent range within $O(A+1)$ of zero, except for the right-hand side column which can also have exponents within $O(A+1)$ of $n$. Binomial cross multiplication does not change these bounds beyond absolute constant factors.

Every square minor, including the augmented minors, after a monomial shift has nonnegative exponents, degree at most $n+O(h(A+1))$ and one-norm at most $h![C(D+1)]^h$. The right-hand side appears in at most one column. If such a minor $W$ vanishes at $x$ but not at $\alpha$, its nonzero integral norm is divisible by $p$ and
~~~math
     \ln|N(W(\alpha))|
         \le d\ln\big(h![C(D+1)]^h\big)+(n+O(h(A+1)))H<\ln p .
~~~
The last inequality follows by (4), (5) and small $g,c_h$. The reverse transfer of zeros holds by reduction. This includes the case $t=0$, where the augmented one-column system simply asserts that its entries vanish.

Lift the actual $z_l$ by using a full-rank pivot in the coefficient matrix. Give free coordinates integer lifts of their specified residues and solve the pivot rows at $\alpha$. The other rows hold by equality of the augmented and coefficient ranks. Recover pinned root variables by their chosen binomials, and give free root variables integer lifts of their residues. Then recover the $y_i$ along their trees. All denominators remain nonzero at $x$, so the lifted exponents in $\mathbb Q(\alpha)$ reduce to their given residues under the corresponding localized evaluation. Numerator exponents remain mutually distinct and the same holds for denominator exponents. Each matched pair in (2) now has exactly equal exponents over the additive group of $\mathbb Q(\alpha)$, giving the native identity with exactly $b$ numerator and $t+1$ denominator terms.

## The only invariant fraction

Take the additive lattice $\Lambda$ generated over $\mathbb Z[\alpha,\alpha^{-1}]$ by $1$ and the finitely many lifted exponents. It is a free abelian group of finite rank because $\alpha$ is an algebraic unit and the exponents belong to its number field. Multiplication by $\alpha$ gives an automorphism of $\Lambda$. Over $\mathbb F_2$ its group ring is a Laurent polynomial ring, hence a unique factorization domain. Write $\widehat F,\widehat G$ for the two lifted elements and
~~~math
                    R_\alpha=\prod_{0\le i<n}(1+X^{\alpha^i}) .
~~~
In the fraction field (2) and the native product identity say that $\widehat F/(\widehat G R_\alpha)$ is fixed by the exponent automorphism.

Every such invariant nonzero fraction is one. Indeed reduce it to a pair of coprime Laurent polynomials. Their images under the automorphism are still coprime, so the new numerator is associated to the original numerator, and likewise for the denominator. Each finite set of differences among its support is therefore permuted by multiplication by $\alpha$. A nonzero difference cannot be periodic, since $\alpha$ is nontorsion. The numerator and denominator are monomials. Their quotient is also a monomial, whose exponent is fixed only at zero. There is just one nonzero scalar in $\mathbb F_2$.

It follows that $\widehat F=\widehat G R_\alpha$. The Newton polytope of a product is the Minkowski sum of the two Newton polytopes, also in characteristic two: a generic exposing linear functional selects a unique term from each supporting vertex, whose coefficient cannot cancel. Its number of vertices is at least that of either summand, because its normal fan refines both. The native product has the power zonotope as its Newton polytope. By (5) and the small-measure vertex theorem this has $\gg_K n^K$ vertices as soon as $g$ is small enough for the specified $K$. This proves the assertion after (4). [Power zonotope vertex bound](polynomially-many-errors-in-a-modular-approximation-to-the-original-cyclic-product.md#many-vertices-with-unique-binary-representations)

Finally, to prove (1) suppose $b$ is smaller than both terms on its right. Then (4) holds on decreasing the constant since $A,D<b$. Apply the vertex bound with $K=2$. It contradicts $b<c_h n/g$ for sufficiently large $n$, since $Y\ge n$ from the $n$ distinct powers, so $n/g\le n^2/\ln n$. This completes the all-prime estimate.
