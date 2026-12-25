# Counting labels by heights of generic sections

## The label count

Let $\alpha$ be a nontorsion algebraic unit, $q\ge 3$ an integer, $\beta=\alpha^q$, $L=\ln q$ and $`b_j=\ln M(\alpha^j)`$, using Mahler measure on the minimal polynomial. Let $`s_1,\ldots,s_k`$ be integers. Take an irreducible projective variety $X\subseteq\mathbb P^k$ over $K=\mathbb Q(T)$ of dimension $r$ and degree $e$, with the point

~~~math
                       x=[1:\alpha^{s_1}:\cdots:\alpha^{s_k}]
~~~

marked at $T=\beta$. We use the [Chow form convention](how-many-powers-can-be-expressed-from-prescribed-inputs-at-one-stride.md#keeping-a-point-during-a-hypersurface-cut). Thus the Chow form $`C(T;U_0,\ldots,U_r)`$ is primitive integral Laurent in $T$, polynomial and homogeneous of degree $e$ in each hyperplane block. Its specialization vanishes on every tuple of hyperplanes through $x$. Let $h=m(C)$ denote the integral of its log modulus over all the variable circles, using Haar probability measures.

For any integer $M\ge1$ put

~~~math
     A=\left\{\sum_{i=1}^k a_i s_i\bmod q:
                  a_i\in\mathbb Z_{\ge0},\quad\sum_i a_i\le M\right\},
                   \qquad t=|A| .
~~~

**Theorem.** One has

~~~math
       \boxed{\displaystyle
          t\le(M+1)^r
              \left(e+\frac{M h+(e/2)\ln t}{b_1}\right).}             \tag{1}
~~~

Consequently if $`b_q/q\ge L^{-B}`$ with $B\ge 0$, then

~~~math
                   t\le 2(M+1)^{r+1}L^{B+1}(e+h).                    \tag{2}
~~~

Indeed $`b_1\ge b_q/q`$ by scaling of absolute logarithmic height and comparison of field degrees, and $\ln t\le L$. The bounds are uniform in $k$. They apply in particular for $k\le L^{1/10}$ and $(M+1)^k\lt q$.

The key point is that each generic section contributes at most $M h+(e/2)\ln t$ to the subspace height. The sum of the point heights in one section is charged just once.

## Heights over a field with extra indeterminates

We give the height details. Let $`F=\mathbb Q(z_1,\ldots,z_n)`$, including $T$ as one of the variables, and let $`R=\mathbb Z[z_1^{\pm1},\ldots,z_n^{\pm1}]`$. For each irreducible $\pi$ of $R$ up to associates, including ordinary primes, use the order $`v_\pi`$ with $`v_\pi(\pi)=1`$ and weight $`m(\pi)=\int\ln|\pi|`$. These weights are nonnegative. In fact for an integral Laurent polynomial, Jensen in one variable bounds its log measure below by that of its leading coefficient. Iterate to reach a nonzero integer. The integrals exist for every nonzero Laurent polynomial. After removing monomials the positive part is bounded on the torus, and the same induction bounds the negative part by integrating in one variable first.

Take a finite Galois extension $E/F$ containing all coordinates in use, of group $G$. For each $\pi$ fix one extension of $`v_\pi`$ to $E$ with its original normalization on $F$. At circle points outside a set of measure zero take all complex branches over those values of the variables. More precisely, for a primitive element exclude poles of its defining coefficients, the discriminant zero set, and zeros of denominators in the finitely many expressions needed. Use one local choice of a root and average the conjugates over $G$. This is independent of the choice. We write $`\mathop{\rm av}_\sigma`$ for the average over $\sigma\in G$ both here and at a valuation. For $y\in E^\times$,

~~~math
       \int\mathop{\rm av}_\sigma\ln|\sigma y|
               =\sum_\pi m(\pi)\mathop{\rm av}_\sigma v_\pi(\sigma y).
                                                                         \tag{3}
~~~

Indeed both sides equal the log measure of the rational function $`\mathop{\mathrm{Norm}}_{E/F}(y)`$ divided by $`|G|`$, by factorization in $R$. There are only finitely many nonzero local terms, since $y$ and its inverse are integral over a localization inverting finitely many elements of $R$. For integrability of the individual branch logarithms, the roots of a monic polynomial are bounded by one plus the sum of the absolute values of the remaining coefficients. For rational function coefficients this bound has integrable log by the preceding polynomial argument. Apply it also to the inverse.

For any nonzero vector $p$ over $E$ define

~~~math
    H_*(p)=
       \int\mathop{\rm av}_\sigma\ln\|\sigma p\|_*
         -\sum_\pi m(\pi)\mathop{\rm av}_\sigma
                       \min_i v_\pi(\sigma p_i),\qquad *=\infty,2 .
~~~

Use order $+\infty$ for zero. Both heights are invariant under nonzero scalar multiplication by (3), and both are nonnegative, as is seen after scaling one nonzero coordinate to one. For a linear subspace take $`H_2`$ of any nonzero exterior vector of a basis, with height zero for the zero space. The height is unchanged under bilinear annihilation by complementary minors. For a subspace over $K$ this agrees with its usual height $h(W)$, the circle integral of the log Euclidean norm of a primitive integral Laurent tuple of maximal minors. Indeed those coordinates have minimum order zero at every $\pi$, since adjoining independent variables preserves primitivity, and only the integration in $T$ matters.

For any spanning list of nonzero vectors $`v_i`$ the height of its span is at most $`\sum_i H_2(v_i)`$. Choose an independent sublist spanning the space. Pointwise its exterior product has norm at most the product of the norms by Hadamard. At each valuation the minimum order of its minors is at least the sum of the minimum coordinate orders, by expansion. These give the bound for the sublist, and each omitted term has nonnegative height.

## A section pays its Chow height once

Take $r$ independent generic hyperplane blocks $`U_1,\ldots,U_r`$ among the extra indeterminates of $F$. The section of $X$ has $e$ distinct geometric points. We recall the general position argument below. By the product description of the Chow form we can take coordinate vectors $`p_1,\ldots,p_e`$ for them, over a sufficiently large finite Galois extension, scaled to give

~~~math
                   C(T;U_0,U_1,\ldots,U_r)
                            =\prod_{i=1}^e(U_0\cdot p_i).             \tag{4}
~~~

The variables in $`U_0`$ are left as polynomial variables outside $F$. For $r=0$ this uses the points of $X$ itself. We claim

~~~math
                         \sum_{i=1}^e H_\infty(p_i)\le h.             \tag{5}
~~~

At each $\pi$ and for each $\sigma$, the sum of the minimum coordinate orders of the $`\sigma p_i`$ equals the minimum coefficient order of $C$ viewed in $`U_0`$. Indeed normalize each linear factor to minimum order zero by dividing by one coefficient. Their reductions then have nonzero product over the residue field. Restoring the scalars gives equality. In particular this sum is nonnegative by integrality of the coefficients of $C$ in $R$.

At almost every choice of the variable circles for $F$, integrate the log of (4) in the $`U_0`$ circles. The integral for each linear form is at least the log modulus of any one of its coefficients, by integrating first in the corresponding variable and using the one-variable Jensen formula. Thus the sum of the log maximum norms of the $`\sigma p_i`$ is at most that integral for $C$, for each branch. Average and integrate the remaining variables. Together with the local inequality this proves (5).

Consider a list of $t$ degree-$`M`$ monomials in projective coordinates, each multiplied by an arbitrary integral power of $T$, and let $v(p)$ be the vector of their values at $p$. When nonzero it satisfies

~~~math
               H_2(v(p))\le M H_\infty(p)+\tfrac12\ln t .             \tag{6}
~~~

At the circles the norm is at most $`\sqrt t\,\|p\|_\infty^M`$. At each $\pi$ the minimum coordinate order is at least $M$ times that for $p$, since $T$ is a Laurent unit. It follows from (5), (6) and the spanning list bound that the evaluation vectors of a section span a space of height at most $M h+(e/2)\ln t$. Zero vectors can just be omitted.

## Enough sections to test all the monomials

Use $(M+1)^r$ sections organized as follows. At each stage of positive dimension take $M+1$ independent generic hyperplanes and continue on each of the resulting hyperplane sections. Use new indeterminates for every hyperplane, all algebraically independent over $K$. There are $r$ cuts on each path. At the end take the points of all final sections, and work over a single finite Galois extension of the field of all these variables containing their coordinates.

Here are the geometric details. Work over an algebraic closure. Characteristic zero gives geometric reducedness, and the geometric components of $X$ have the same dimension. On a reduced equidimensional variety of dimension $b>0$ a general hyperplane cuts each component properly and with multiplicity one at the generic points of the section. Indeed the singular locus and intersections of distinct components have dimension at most $b-1$, and a general hyperplane cuts these in dimension at most $b-2$. On the smooth locus of a component the incident pairs of a point and a hyperplane containing its projective tangent space have dimension at most $b+(k-b-1)=k-1$, below the dimension of the hyperplane space. For the full projective space no hyperplane contains its tangent space. Thus the cuts are generically transverse. By the projective hyperplane degree formula the reduced section has total degree equal to that of the original variety, and we may continue with its reduced components. In particular each final section consists of $e$ distinct points.

The restrictions of degree-$`M`$ forms to $X$ are determined by evaluations at the final points, including for coefficients over the enlarged field. Prove this by induction on dimension. At dimension zero it holds by reducedness. In positive dimension, a form vanishing at every final point must vanish on each of the $M+1$ first sections by induction. On a geometric component of degree $`e_0`$ these sections share no components of codimension one, by the independent choices of hyperplanes. They have combined degree $`(M+1)e_0`$. A form nonzero on the component cuts out degree only $`M e_0`$ by Bézout. Hence it vanishes identically there, proving the assertion. The general position properties used in this argument persist after the field enlargement.

Represent $A$ by integers $0\le s\lt q$. For each $s$ choose a tuple $a$ from its definition, write $`\sum_i a_i s_i=s+qz_s`$, and take the monomial

~~~math
              F_s(T,Y)=T^{-z_s}Y_0^{M-\sum_i a_i}
                                           \prod_{i=1}^k Y_i^{a_i} .
~~~

Let $U\subset K^A$ consist of the linear relations among the restrictions $`F_s|_X`$, and put $d=t-\dim U$. Relations commute with field extension, by tensoring the linear map to the degree-$`M`$ coordinate ring with the enlarged field. Thus the span of the evaluation vectors at the final points is the scalar extension of the bilinear annihilator of $U$. Choose an independent sublist among all these vectors. Applying the bounds for sections, or summing (6) over this sublist with (5) on each path, gives

~~~math
            d\le (M+1)^r e,\qquad
            h(U)\le(M+1)^r\left(Mh+\tfrac e2\ln t\right).             \tag{7}
~~~

## Specialization and the lower height bound

Every integral Laurent polynomial row $`(f_s)_s`$ of $U$ satisfies

~~~math
                        \sum_s f_s(\beta)\alpha^s=0 .                 \tag{8}
~~~

Indeed the homogeneous form $`\sum_s f_s(T) F_s(T,Y)`$ vanishes identically on $X$. We detail why it vanishes at the mark as well. The specialized Chow form is nonzero since otherwise every coefficient in the hyperplane variables would be divisible by the minimal polynomial of $\beta$, contrary to primitivity. Choose $r$ hyperplanes through $x$ leaving a nonzero first-block polynomial. Such a choice exists. Otherwise the specialized form vanishes whenever $r$ specified hyperplanes contain $x$. If it vanishes whenever $b$ specified hyperplanes contain $x$ with $1\le b\le r$, take $b-1$ of them through $x$ and an unrestricted hyperplane avoiding $x$. Adding a multiple of that unrestricted block to the last specified block brings the latter through $x$. This row addition preserves the Chow form, by its determinant-one block action, and hence also preserves the specialized form. The action follows directly from incidence, since row addition preserves the common intersection of the hyperplanes and the form is unique up to a scalar. The scalar is one since it is polynomial in the multiplier and its product with the scalar at the negative multiplier is one. By density the vanishing now holds with only $b-1$ specified hyperplanes through $x$. Iterating contradicts nonvanishing.

For these last $r$ hyperplanes the specialized first-block polynomial has $`U_0\cdot x`$ as a factor by marking. Approach the chosen values of $T$ and these blocks by generic complex values in (4). Normalize each linear factor to maximum coefficient modulus one, keeping an overall scalar. Products of $e$ such normalized factors have coefficient norm bounded away from zero and infinity by compactness, since no product is zero. Passing to a subsequence therefore gives limiting factors and a nonzero limiting scalar. One factor represents $x$. The homogeneous identity holds at the corresponding generic section points, hence in the limit at $(\beta,x)$. This proves (8), since $`F_s(\beta,x)=\alpha^s`$ on the displayed representative of $x$.

For completeness we prove the [admissible height bound](expressing-one-more-residue-class-by-several-translated-relations.md#height-and-specialization)

~~~math
                              h(U)\ge(t-d)b_1 .                       \tag{9}
~~~

Put $b=t-d$ and assume $b>0$. The polynomial rows of $U$ form a direct summand of $\mathbb Q[T]^t$, since the quotient is torsion free over a principal ideal domain. Use a module basis, clearing rational constant denominators to obtain an integral matrix $Z$ of $b$ rows. Its rows are independent at every complex input by the direct summand property. Thus the maximal minors have no common nonconstant factor. Let $g$ be their joint positive integer content. By the formula for Euclidean row volume from maximal minors,

~~~math
                   h(U)=\int\ln\mathop{\mathrm{vol}} Z(T)-\ln g.
~~~

For a positive integer $N$ take the lattice $`\Lambda_N`$ of coefficient rows generated by $T^j Z$ for $0\le j\lt N$, and let $`\widehat\Lambda_N`$ be its saturation in the integer coefficient lattice. We verify

~~~math
                  \ln\det\widehat\Lambda_N\le N h(U)+o(N)              \tag{10}
~~~

for fixed $Z$, with determinants meaning covolumes. Take $c$ at least the largest entry degree and first use all $N+c$ shifts cyclically modulo $T^{N+c}-1$. Unitary discrete Fourier transformation in the shift and coefficient positions makes the map block diagonal with blocks $Z(\zeta)$ over the $(N+c)$-th roots of unity. Its log row volume is

~~~math
           \sum_{\zeta^{N+c}=1}\ln\mathop{\mathrm{vol}} Z(\zeta)
                      =N\int\ln\mathop{\mathrm{vol}} Z(T)+o(N)
~~~

by continuity. Its least row singular value is uniformly bounded below by the minimum on the circle, a positive number. Deleting the last $c$ shifts of each row increases log volume by at most $`O_Z(1)`$, since on adjoining them again each successive orthogonal length has that lower bound. The remaining rows have no wrap and generate $`\Lambda_N`$.

We show that saturation subtracts at least $`N\ln g-O_Z(1)`$ from this log volume. For each prime $p\mid g$, take Smith form over the Gauss valuation ring at $p$ in $\mathbb Q(T)$, using minimum coefficient valuation on polynomials. The invariant valuations $`a_i`$ sum to $`v_p(g)`$ by the maximal minors. For each $j\ge1$ let $`b_j'=\#\{i:a_i\ge j\}`$. There are $`b_j'`$ integral polynomial rows $f$ of length $b$, independent over $`\mathbb F_p(T)`$ after reduction, with all coefficients of $fZ$ divisible by $p^j$. Indeed use those rows of the invertible left change of basis in Smith form and clear denominators of valuation zero, which preserves independence. Their shifts of degree below $N$ give at least $`N b_j'-O_{Z,p,j}(1)`$ independent reductions over $`\mathbb F_p`$, each with a lift having image divisible by $p^j$ under the coefficient map $f\mapsto fZ$. Independence follows by grouping an alleged dependence into polynomial multiples of the original rows. By integer Smith form on this coefficient map, the dimension of the space of such reductions is the number of its invariant factors divisible by $p^j$. Sum over $j$ up to $`\max_i a_i`$ and over $p\mid g$, weighting by $\ln p$. This proves the index bound for saturation and gives (10).

Read a coefficient row as the polynomial $`\sum_s X^s f_s(X^q)`$ in one variable. This preserves norms and inner products since the labels are distinct modulo $q$. All rows of the saturated lattice vanish at $\alpha$ by (8) and rational linearity. Use an integral lattice basis in increasing leading degrees and orthogonalize in that order. Each residual is still a real polynomial multiple of the minimal polynomial of $\alpha$, and retains a nonzero integer leading coefficient. Parseval and Jensen bound its log coefficient norm below by $`b_1`$. The lattice rank is $Nb$, so its log covolume is at least $`Nb b_1`$. Divide (10) by $N$ and let $N$ tend to infinity, proving (9).

Combining (7) and (9) proves (1).

## Hypersurfaces in a subtorus over the rationals

We give an absolute version, with no parameter or marked point. Let $\Lambda\subseteq\mathbb Z^k$ be a saturated lattice. The subtorus defined by $x^v=1$ for $v\in\Lambda$ has character lattice $\mathbb Z^k/\Lambda$. Choose a basis of this free quotient and write $Y$ for the resulting torus coordinates. This description follows by extending a basis of $\Lambda$ to a basis of $\mathbb Z^k$. Inside the subtorus take the nonempty hypersurface of a primitive integral Laurent polynomial $P(Y)$ irreducible over $\mathbb Q$. Changing the quotient basis preserves $m(P)$ by invariance of Haar probability under an integral torus automorphism.

Let $X$ be its projective closure under $`x\mapsto[1:x_1:\cdots:x_k]`$. Write $r=\dim X$, $e=\deg X$ and $h=m(C)$ for its primitive integral Chow form $C$. Take any $N\ge1$ vectors in $`\mathbb Z_{\ge0}^k`$, distinct modulo $\Lambda$, each of coordinate sum at most an integer $M\ge1$. Then

~~~math
         \boxed{\displaystyle
             m(P)\big(N-(M+1)^r e\big)
                   \le (M+1)^r\left(Mh+\tfrac e2\ln N\right).}         \tag{11}
~~~

Indeed homogenize their monomials to degree $M$ with the first projective coordinate. Let $U\subseteq\mathbb Q^N$ be the rational space of relations among their restrictions to $X$. The section proof of (7) gives

~~~math
            N-\dim U\le(M+1)^r e,\qquad
            h(U)\le(M+1)^r\left(Mh+\tfrac e2\ln N\right).
~~~

In this version $h(U)$ is the log Euclidean norm of a primitive integer exterior vector. The field $F$ in the proof of (3) can use just the generic hyperplane variables, or one extra unused variable for a zero-dimensional variety. A primitive integer exterior vector has minimum order zero at every irreducible of $R$, and the norm on all circles is constant. The other steps (4)–(7) use only the section points and monomial evaluations.

The lattice $U\cap\mathbb Z^N$ has log covolume $h(U)$, since it is saturated and a basis extends to a basis of $\mathbb Z^N$, making the exterior vector primitive. Map each lattice row to its linear combination of the corresponding Laurent monomials in $Y$. These are distinct by the quotient hypothesis, so this map preserves Euclidean coefficient norms and inner products. Every image is divisible by $P$ in the integral Laurent ring. In fact the equation holds in the coordinate ring of the hypersurface on the torus, whose prime ideal is generated by $P$, and Gauss's lemma clears rational denominators.

Use an integral lattice basis with strictly increasing leading Laurent monomials in lexicographic order, by integer echelon reduction. On orthogonalizing against earlier rows, every residual is a real Laurent multiple $P Q$ with its original leading coefficient. This coefficient was an integer multiple of the leading coefficient of $P$, so $Q$ has a nonzero integer leading coefficient by multiplicativity. Successive applications of Jensen in lexicographic priority order give $m(Q)\ge0$. By Parseval and concavity of log, the log Euclidean norm of the residual is at least $m(P Q)\ge m(P)$. Summing gives $h(U)\ge(\dim U)m(P)$, proving (11).

## Cutting a projective variety over the rationals

For use with (11), take **any** irreducible $X\subseteq\mathbb P^k$ over $\mathbb Q$ of dimension $r\ge1$, degree $e$ and primitive Chow height $h=m(C)$. Suppose a homogeneous integral form $F$ of degree $D\ge1$ is nonzero on $X$, meaning that it does not vanish identically. Each irreducible component $Z$ over $\mathbb Q$ of the projective intersection $`X\cap\{F=0\}`$ has

~~~math
         \boxed{\displaystyle
          \dim Z=r-1,\qquad \deg Z\le De,\qquad
                      h(Z)\le D h+e\ln\|F\|_1 ,}                     \tag{12}
~~~

where $`\|F\|_1`$ is the sum of the absolute values of its coefficients. This is the absolute version of the [hypersurface cut](how-many-powers-can-be-expressed-from-prescribed-inputs-at-one-stride.md#keeping-a-point-during-a-hypersurface-cut). In particular one may keep the projective closure of a component meeting the torus after clearing a Laurent equation and homogenizing it.

The dimension and degree follow from proper hypersurface intersection and Bézout. Since $F$ is rational, it does not vanish identically on any geometric component of $X$, by conjugacy. With the generic factorization (4) form

~~~math
                      C_F(U_1,\ldots,U_r)=\prod_{i=1}^e F(p_i).
~~~

It is independent of the scalings giving (4), since their product is fixed and $F$ is homogeneous. It is rational in the hyperplane coefficients by Galois invariance, and nonzero since a generic section misses the intersection of dimension $r-1$. It is an integral polynomial. Indeed take any irreducible of the integer polynomial ring in the last $r$ blocks, including a coordinate variable or an ordinary prime. Extend its order to the field of definition of the section points. The sum over $i$ of minimum coordinate orders of $`p_i`$ is nonnegative by (4) and the reduction argument of (5). The order of the product defining $`C_F`$ is at least $D$ times this sum. This proves integrality by unique factorization.

On the circles use $`|F(p_i)|\le\|F\|_1\|p_i\|_\infty^D`$. The sum of the log maximum norms is bounded above by the integral in the first hyperplane block of $`\ln|C|`$, as in (5). Thus $`m(C_F)\le D h+e\ln\|F\|_1`$.

It remains to check that the primitive Chow form of $Z$ divides $`C_F`$. For any last $r$ hyperplanes meeting $Z$ at a point $p$, if the specialized first-block polynomial of $C$ is nonzero it has $`U_0\cdot p`$ as a factor. The product defining $`C_F`$ then vanishes since $F(p)=0$. This specialization follows by the normalized factor limit used for (8). If the first-block polynomial is zero, the outside scalar for the normalized factors tends to zero and enters $`C_F`$ to power $D$, so the product again vanishes. Thus $`C_F`$ vanishes throughout the Chow hypersurface of $Z$. Its defining Chow form is irreducible over $\mathbb Q$ and squarefree in characteristic zero, so it divides $`C_F`$ over $\mathbb Q$ and hence over $\mathbb Z$ by primitivity. The integral quotient has nonnegative log measure, giving (12).
