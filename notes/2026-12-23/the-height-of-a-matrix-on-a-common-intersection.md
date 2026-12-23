# The height of a matrix on a common intersection

## A bound for all linear readings

At an $n^3$-bit prime take $x$ of multiplicative order at least $n^3$. Minimize the number of distinct binary sums on $n$ positions over all such pairs. Work first at a [winning lift](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) $\alpha$ with minimal polynomial $P$ and $K=\mathbb Q(\alpha)$. Put

~~~math
 A_v=\sum_{j=0}^{v-1}\{0,\alpha^j\},\quad A=A_n,\quad S=\ln|A|,
    \qquad s=S/n,\quad Z=2S-\ln|A_{2n}|.
~~~

These counts are unchanged on reduction. Assume $n$ sufficiently large and $s$ sufficiently small. There is an absolute $\eta>0$ for which we use the error scale $e=s^\eta Z$.

For any tuple $`\beta=(1,\beta_2,\ldots,\beta_q)`$ over $K$ with $q\ge1$, take the common intersection

~~~math
 C_\beta=\{u\in K:\beta_i u\in A-A\ \text{for every }i\},\qquad
 b_\beta=\ln|C_\beta|.
~~~

For $q>1$ assume $P$ has multiplicity one in the gcd $G$ of the greatest-rank ordinary optimizer at price $\ln\sqrt2$ in the width-$`n`$ kernel at $\alpha$. This holds for all winners along the [long intervals (4)](stable-degrees-on-long-intervals-of-the-ordinary-minimum.md#one-simple-nontorsion-factor-at-every-winner) required under failure of uniform growth. For $q=1$ no simplicity hypothesis is needed.

Let $L$ be any matrix over $K$ with $r\ge1$ columns and rank $t$. Denote by $`H_K(L)`$ the projective height of its row space. Use the list $`p_J`$ of all $t$-column minors on any fixed row basis and put

~~~math
             H_K(L)=\sum_v d_v\ln\max_J|p_J|_v .
~~~

Here $v$ ranges over places of $K$, with local degrees $`d_v`$ and absolute values extending those on $\mathbb Q$. The product formula removes the choice of basis, and the height is zero in rank zero. For a nonzero tuple use the same definition on a single row.

**Theorem.** Uniformly in all the preceding choices,

~~~math
 \boxed{\displaystyle
       \ln |L C_\beta^r|\ge t b_\beta+\min(b_\beta,H_K(L))
                                      -O((rq)^2 e).}                   \tag{1}
~~~

For $q=1$ we can use $A,S$ in place of $`C_\beta,b_\beta`$ in (1). In particular the loss from taking $t+1$ full copies of $A$ is bounded by the **joint** height deficit when the rank is $t$. The theorem also has a [prime cycle version](#return-to-the-prime-cycle).

For any finite tuple $`\gamma=(1,\gamma_2,\ldots,\gamma_r)`$ one consequence is

~~~math
 \boxed{\displaystyle
       \ln|\{u:\gamma_j u\in C_\beta\ \text{for every }j\}|
            \le (b_\beta-H_K(\gamma))_+ +O((rq)^2 e).}                \tag{2}
~~~

This measures the cost of a further intersection against the **actual** log size of the first one. For example, take $\beta=(1,\alpha^{n+a})$ where $0\le a\le n$. This gives the log size of the [set of zero paths](a-sharp-cutoff-for-zero-paths-and-greedy-codes.md#the-two-counts-separately) at delay $a$ as the baseline. No error depending on the difference between that size and $S-(n+a)\ln M(P)$ is needed. The case $\gamma=(1,\alpha^h)$ subtracts $h\ln M(P)$ up to the cutoff. The estimate allows any number of further directions and includes all finite places.

## Encoding the common intersection by a linear map

Use the [rank and alphabet bounds (5)](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition) with the ordinary optimizer of codimension $k$ described there. Decrease $\eta$ as needed. With $X=S-n\ln M(G)$ they give

~~~math
     1\le k,\qquad k+s^{1/48}X\ll e,\qquad
                   \ln|jA|\le S+O(e\ln(2j))\quad(j\ge1).             \tag{3}
~~~

Here $jA$ is a sum of $j$ copies. For the excess use $`0<X\ll Z`$ from the [native estimates preceding (4)](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial).

For $v\in K^q$ write $`Bv=(v_i-\beta_i v_1)_{2\le i\le q}`$. The empty output is allowed. Let $`T=\ln|B A^q|`$. Then

~~~math
             qS-T\le b_\beta\le\ln|j C_\beta|
                         \le qS-T+O(qe\ln(2j))\qquad(j\ge1).          \tag{4}
~~~

For the lower bound subtract one point in a largest fiber from every point there, leaving multiples of $\beta$ with distinct first entries. For the upper bound to a representative of every output add $\beta u$ for each $`u\in j C_\beta`$. The resulting tuples recover the output and then $u$. They belong to $(A+j(A-A))^q$. Use central symmetry and (3).

On $r$ independent inputs $`v_j\in A^q`$ use the combined map

~~~math
           \mathcal R v=\left((Bv_j)_{1\le j\le r},
                                  L((v_j)_1)_{1\le j\le r}\right),
                  \qquad Y=\mathcal R A^{qr}.
~~~

For fixed first outputs subtract a fixed choice of inputs from all others. The first coordinates of the differences belong independently to $`C_\beta`$ in the sense of containment in its Cartesian power. Thus

~~~math
                       \ln|Y|\le r T+\ln|L C_\beta^r|.                \tag{5}
~~~

The row space of $\mathcal R$ over $K$ consists of all $r$ by $q$ arrays whose vector of pairings with $\beta$ in the $r$ blocks lies in the row space of $L$. All pairings here are bilinear, with no conjugation.

## A rational space for the combined map

Put $a=qr$. Use the [weighted optimizer argument](dividing-a-list-of-dilates-at-several-powers-of-the-multiplier.md#a-direction-estimate-at-every-intervening-width) with $a$ scalar channels and the fixed linear map $\mathcal R$ at each width. For clarity we detail its properties and their dependence on $a$. There is a width $n\le m\le n+ak$ and a rational, shift-invariant subspace $`W\subseteq V_G^a`$ such that

~~~math
              D=\dim W\le ak,\qquad
              \mathcal H(W)\le \ln |Y|+O(a^2 e).                      \tag{6}
~~~

Here $`V_G`$ is the space of sequences of length $m$ satisfying recurrence $G$ on their bi-infinite extensions. The log height $\mathcal H$ is the log sum of absolute maximal minors of a basis for the lattice of integer points. At width $m$, $W$ contains the rows induced by the output map followed by any rational linear functional on the field coordinates.

Indeed, at width $n$ the ordinary optimizer in the kernel for $a$ uncoupled words is the direct sum of $a$ scalar optimizers. Interleaving gives polynomial $P(T^a)$, codimension $ak$ and excess $aX$ by the direct sum argument in the [pair comparison](the-weighted-cost-of-two-modular-readings.md#applying-the-formula-for-all-images). The greatest-rank weighted optimizer in the combined kernel at price $\ln\sqrt2$ contains this direct sum by [submodularity and monotonicity of the correction](a-submodular-formula-for-all-alphabets.md#exact-submodularity-and-shift-inclusion). By the [common metric estimate (1)](one-metric-for-all-alphabets-and-all-images.md#a-minimum-of-affine-functions) the binary log count differs from the minimum log absolute minor sum on that restricted family by $O(ae)$. The weighted cost on the same family differs from that log sum by $O(ak)$ by the [weighted comparison (4)](a-submodular-formula-for-all-alphabets.md#a-weighted-determinant).

At each further step both translates of the optimizer embed in the next one. The constraints respect simultaneous shifts by multiplication by $\alpha$. The scalar optimizer uses both endpoints, separately in each channel, so codimension is nonincreasing and there is a consecutive equality within the stated interval. Padding to the earlier width $m$ costs $O(a^2 k)$ in the objective. The optimizer is saturated since the kernel is saturated, and complementary minors give the same absolute minor sum for its orthogonal complement $W$. This proves (6). The [restriction argument for shift invariance](the-two-projections-of-a-pair-recurrence.md#the-invariant-spaces) applies to all $a$ channels. Indeed both length-$`m`$ restrictions are isomorphisms at the consecutive equality by the endpoint ranks. Sliding the window annihilates all translates of all scalar optimizer rows, hence gives the recurrence $G$ in each channel. The actual field readings vanish on the optimizer, proving the assertion about rational linear functionals.

Over the complex numbers the forward shift on $`V_P`$ has one eigenline for each embedding $\sigma:K\to\mathbb C$, generated by $(1,\sigma\alpha,\ldots,(\sigma\alpha)^{m-1})$. Rational linear functionals after complexification include the embeddings. Consequently the coefficient arrays of the eigenvectors of $W$ at this eigenvalue contain the row space of $\sigma\mathcal R$. They are exactly the arrays whose pairings with $\sigma\beta$ belong to some subspace $\sigma U\subseteq\mathbb C^r$ where $U\subseteq K^r$ contains the row space of $L$. Indeed the arrays with pairings zero already occur. The other conditions are linear equations over $\sigma K$ by substituting the eigenline into the rational equations for $W$. Solving over $K$ before applying each embedding gives a common $U$. Put $`u=\dim_K U\ge t`$.

## A determinant with entire blocks kept together

We prove the lower bound

~~~math
        \mathcal H(W)\ge uq S+(r-u)T+H_K(U)-O(a^2 e).                \tag{7}
~~~

The notation $`H_K(U)`$ uses a matrix with row space $U$. When $u=0$ the theorem already follows since $t=0$. Use an $r$ by $r$ matrix $`Z_0=(z_{ij})`$ of independent variables acting on the $r$ blocks, identically on the $q$ channels and all times within a block. Let $`W_*`$ be the primary part of $W$ for the irreducible factor $P$, and take the other primary components as a rational complement. In particular their projections lie in disjoint primary subspaces. Use the **first $u$ blocks** of the transformed space as the top projection.

On $`W_*`$ this projection has generic rank $u q [K:\mathbb Q]$ if $q>1$. In fact the simplicity hypothesis puts the whole primary component inside $`V_P^{rq}`$. At each embedding the top projection is onto the full $u q$ coefficients since the first $u$ rows of $`Z_0`$ are generically onto on $\sigma U$ and the pairings-zero arrays are present. For $q=1$ the projection is generically injective on $`W_*`$ even if $P$ is repeated. Its kernel is shift invariant, so if nonzero would contain an eigenvector over the algebraic closure. On each eigenspace it is injective by the same $u$-row test. These assertions also cover $u=r$.

Choose an integer lattice basis of $W$ as columns, and for every selection $I$ of $D$ coordinates let $`Q_I`$ be the resulting maximal minor after applying $`Z_0`$. These are integral polynomials and

~~~math
              \sum_I\|Q_I\|_1\le r^D\exp\mathcal H(W) .               \tag{8}
~~~

Indeed the sum of absolute coefficients in every column of the transforming matrix is $r$ over all rows, so Cauchy–Binet and determinant expansion give the bound. Let $`m_*`$ be the generic rank of the top projection on all of $W$. At most $`m_*`$ coordinates in the top blocks can occur in a nonzero minor, and some minor attains that many by completing an independent set.

Write $C$ for an $r$ by $u$ matrix of basis columns of $U$ and $`Z_1`$ for the first $u$ rows of $`Z_0`$. Every $`Q_I`$ with $`m_*`$ top coordinates is divisible over the rationals by

~~~math
                 J=\prod_{\sigma:K\to\mathbb C}
                              \det(Z_1\,\sigma C).                     \tag{9}
~~~

To see this change the input basis by a constant complex invertible matrix to separate $`W_*`$ and the other primary components. The generic top ranks add. Expand by the $`m_*`$ top rows. A contributing selection of columns there must use the full generic rank on each of the two parts. For $q=1$ it must therefore use **all** columns of $`W_*`$. On each eigenline in the shift variable, use the $u$ eigenvectors with coefficient columns $\sigma C$ as part of the basis, completing by generalized vectors if necessary. The top restrictions of those $u$ columns factor on the right by $`Z_1\,\sigma C`$.

For $q>1$ at each embedding use the $u$ columns with first channel $\sigma C$ and other channels zero, and a basis of the pairings-zero arrays. The latter project into a space of dimension at most $u(q-1)$ at that embedding. Since the top rank $u q$ is required there, all $u$ of the first columns must be used. Their top restrictions again factor on the right by $`Z_1\,\sigma C`$. Taking these factors in the top determinant proves divisibility, including repeated factors from different embeddings. The product is rational by field norm, so the quotients are rational polynomials.

## Retaining the remaining rows in the limit

Order monomials first by total degree in variables of the top rows of $`Z_0`$, then lexicographically in all variables. For $`Q_I`$ with $`m_*`$ top coordinates write $`Q_I=J R_I`$. Take $`R_I=0`$ elsewhere. Let $`c_I`$ be the coefficient in $`R_I`$ at the greatest monomial occurring in any $`R_I`$. Thus the coefficients at the greatest monomial across the original minors are the vector $`(c_I)`$ times the leading coefficient of $J$.

To interpret this vector substitute $`z_{ij}=v^{N_{ij}}`$ for large positive integer exponents realizing the monomial order on the finite supports, then let $v\to+\infty$. For instance use positional weights in base larger than the degrees, with the leading place recording the top degree. The determinant of $`Z_0`$ and the factors in (9) can be included in the finite list. Dividing all minors by one fixed minor with nonzero leading coefficient gives finite limits. Expressing the transformed spaces as graphs using this minor, the entries are signed ratios of minors. Thus the limit $`W_0`$ is a rational space of dimension $D$ whose maximal minors are proportional to $`(c_I)`$.

For all sufficiently large $v$, on every marked eigenspace the transformed space contains all arrays with pairings zero. It also contains the first-channel arrays from $`Z_0\,\sigma C`$. After multiplying these basis columns on the right by $`(Z_1\,\sigma C)^{-1}`$ they have top block equal to the identity. The other entries tend to zero by Cramer's rule, since a minor using a bottom row has smaller top degree. Consequently $`W_0`$ contains the full marked modes in the first $u$ blocks and the pairings-zero modes in every remaining block. This conclusion uses only eigenvectors, even if generalized vectors were present.

We record why taking the limit retains the arithmetic factor. For nonzero $`Q_I=JR_I`$ let $`m_v`$ denote the torus mean log modulus at infinity and the log maximum coefficient norm at a finite place of $\mathbb Q$. These measures add on products. As in the [projection determinant bound (5)](coloring-directions-by-the-size-of-three-binary-sums.md#a-determinant-bound-for-several-projections), $`\sum_v m_v(J)\ge H_K(U)`$. Indeed at each embedding the determinant in (9) has degree at most one in each separate variable. Its coefficients include up to sign every maximal minor of $\sigma C$, and no other nonzero coefficients occur. Iterated Jensen bounds its torus log mean below by the log modulus of any such coefficient. At finite places Gauss's lemma gives the log coefficient maximum. The embeddings count the local degrees at each place.

Scale $J$ by a rational constant to be primitive integral, scaling all $`R_I`$ inversely. The product formula leaves the sum for $J$ unchanged, and now this sum equals $`m_\infty(J)`$. All $`R_I`$ are integral by Gauss's lemma. For $`c_I\ne0`$ we have $`m_\infty(R_I)\ge\ln |c_I|`$ with the new scaling. Indeed multiply each torus variable by $`v^{N_{ij}}`$ with $v$ on the unit circle, and average also over $v$. Jensen in $v$ bounds the mean below by the log modulus of the leading coefficient, which has modulus $`|c_I|`$. Thus

~~~math
        \sum_I\|Q_I\|_1\ge e^{H_K(U)}\sum_I|c_I|
                      \ge \exp(H_K(U)+\mathcal H(W_0)).
~~~

For the last step the nonzero integral vector $`(c_I)`$ is a multiple of the primitive Plücker vector of $`W_0`$, since a basis of the integer points of $`W_0`$ extends to an ambient integer basis.

Evaluate the binary cube on the first $n$ sites of each channel against the rows of $`W_0`$. The marked modes retained in the limit distinguish $u$ full blocks and the $B$ readings on every other block. Therefore

~~~math
              \mathcal H(W_0)\ge uqS+(r-u)T-D\ln2 .
~~~

Indeed the [unit cell bound](every-dilate-of-the-two-block-overlap.md#four-words-and-their-common-cost) gives at most $`2^D\exp\mathcal H(W_0)`$ distinct evaluations on the full cube. Together with (8) and $D\le ak$ this proves (7).

## Consequences for the image and the intersections

By (4)–(7),

~~~math
               \ln |L C_\beta^r|
                      \ge u b_\beta+H_K(U)-O(a^2e).
~~~

If $u=t$ then $U$ is the given row space. Otherwise $u\ge t+1$ and the height is nonnegative. This proves (1). When $q=1$, $Y=L A^r$ directly, so (6) and (7) give the assertion for $A$.

For (2) use the matrix $L$ with outputs $`v_j-\gamma_j v_1`$ for $2\le j\le r$. Its projective height is $`H_K(\gamma)`$ by taking the maximal minors. Add $`(\gamma_j u)_j`$ to a representative of each output on $`C_\beta^r`$ for each of the $u$ counted in (2). This injects the product into $`(2C_\beta)^r`$. Use (4) and (1) to get (2). The same bound holds for the log largest fiber on $`C_\beta^r`$, since translating that fiber by the representatives gives the same injection.

Here is one application to an interval of cuts. Use

~~~math
   D=(A-A)\cap\alpha^{-n}(A-A),\quad
   E_l=\bigcap_{j=0}^l\alpha^{-j}D,\qquad b=\ln |D|,\quad \ell=\ln(1/s).
~~~

Assume $r(8n)>(1-c)s$ as in the [shift estimate (10)](the-shift-of-an-overlap-at-every-short-scale.md#several-overlap-layers), with $r(v)$ denoting the minimizing rate at width $v$, and retain the simple factor hypothesis. Put $\lambda=(S-b)/n$ and $`b_l=(b-l\lambda)_+`$. For all $0\le l\le n$ and $y\in K$,

~~~math
 \boxed{\displaystyle
       \ln|E_l+yE_l|\ge b_l+\min(b_l,H_K(1,y))
                           -O(s^\eta b+lb/(n\ell)).}                  \tag{10}
~~~

Indeed $`E_l`$ is contained in the common intersection for $\beta=(1,\alpha^n,\alpha^l,\alpha^{n+l})$. The log sizes of this intersection and $`E_l`$ both equal $`b_l`$ to the indicated error by the shift estimate, since both sets of delays have the same endpoints. Apply the largest fiber bound just proved to the larger set with $\gamma=(1,-y)$, then average over pairs from $`E_l`$, interchanging the input variables if needed. We used $Z\asymp b$ and may decrease $\eta$ to match the shift estimate. In particular there is no factor $l$ in the error involving $s^\eta b$. The cost $lb/(n\ell)$ here only comes from replacing the actual log sizes by the predicted ones.

## Return to the prime cycle

All the common intersections and matrix counts can also be taken at the minimizing prime. The following precise interpretation deals with coefficients that are not given as lifts. Write $A$ for the prime set in this paragraph. For any $\beta$ in the prime field normalized to have first coordinate one, if $`C_\beta=\{0\}`$ the image bound is trivial. Otherwise each $`\beta_i`$ is a ratio of two readings in $A-A$, the denominator nonzero. Use their corresponding algebraic ratios. These lifts are unique among such ratios, and the common intersection lifts bijectively to the same intersection in the field by clearing denominators.

For a rank $t$ matrix over the prime field take independent output rows and a pivot normalization $L=[I\mid F]$ after a permutation of inputs. Assume $r\le n$. If an entry $f$ of $F$ is not a ratio of elements of $2(A-A)$ with nonzero denominator, then $`C_\beta+f C_\beta`$ has full log size $`2b_\beta`$. Indeed a collision forces such a ratio. Varying the corresponding free input and all $t$ pivot inputs now gives at least $`(t+1)b_\beta`$ in log size, by first recovering the two variables from one output and then all other pivots. This gives the strongest alternative in (1) without needing any lift of $L$.

Otherwise lift each entry to the corresponding ratio at $\alpha$ and take $`H_K(L)`$ in (1) on this normalized lift. The partition on $`C_\beta^r`$ by outputs is exactly that of the normalized lift. To verify all these assertions, equality of two ratios or of a product $`\beta_i u`$ with a signed word uses a bounded number of signed words after clearing denominators. Equality in a single output of the normalized matrix uses at most $r$ denominators. The resulting polynomial has degree at most $(r+3)n$ and coefficient one-norm at most $(4n)^{r+4}$. If nonzero at $\alpha$ its log absolute norm is at most

~~~math
             (r+3)n\ln M(P)+[K:\mathbb Q](r+4)\ln(4n)<\ln p
~~~

for large $n$, since the degree of $P$ is at most $n$ and $\ln M(P)\le s$. Thus it cannot vanish on reduction. In particular a point satisfying the common intersection conditions at the prime satisfies all of them at the lift and conversely. The same argument covers the binary-set version at $q=1$. For $r>n$ the pivot lower bound $`t b_\beta`$ alone absorbs the possible extra $`b_\beta\le \ln|A-A|=O(n)`$ in the error.

In (2) any nontrivial intersection supplies ratios for $\gamma$ directly. In (10) the powers through $2n$ use the ordinary powers of $\alpha$, by the same norm estimate when comparison to a ratio is required. A slope without a ratio lift as above gives an injective reading on pairs. These conclusions constrain paths in the overlap and their images under simultaneous linear maps. They leave open whether the minimizing rates can tend to zero.

## Independent coefficients from the same set

Here is a consequence with no heights in the statement. Write $`C=C_\beta`$ and $`b_0=\ln|C|`$, retaining the hypotheses of (1). One can also take $C=A$, $`b_0=S`$, $q=1$. Work either in $K$ or at the minimizing prime. Let $r,t\ge1$. Take a random $t$ by $r$ matrix $L$ whose rows are

~~~math
                 z_i+w_i Y_i,\qquad 1\le i\le t ,
~~~

where $`z_i`$ are arbitrary fixed row vectors, $`w_i`$ arbitrary fixed nonzero scalars, and the $`Y_i`$ independent and uniform on $C^r$. This construction uses independent entries, with one common scale within each row. Put

~~~math
      M_L=\max_a\#\{v\in C^r:Lv=a\},\qquad
      E_*=t(rq)^2 e+\mathbf 1_{\{r=t+1\}}\ln(2+b_0).
~~~

Then

~~~math
 \boxed{\displaystyle
       \mathbb E\frac{|C|^{\min(r,2t)}}{|L C^r|}
             \le\frac{\mathbb E M_L}{|C|^{(r-2t)_+}}
             \le\exp(O(E_*)).}                                        \tag{11}
~~~

There is no conditioning on rank. In particular, for $r=2t$ and $t\ge2$ the expected maximum fiber has log at most $O(t(rq)^2 e)$. If $C=D$ the extra logarithm can always be absorbed by decreasing $\eta$, since $`b_0\asymp Z`$ by (4), $1\ll s^\eta Z$ and $\ln(2+Z)\ll\sqrt Z$. For example, with $C=D$ and fixed $r=2t$, all but a fraction $\exp(-c Z)$ of matrices have every fiber smaller than $\exp(2c Z)$ for each fixed $c>0$ at sufficiently small $s$.

It suffices to take $r\le n$. For $r>n$ the trivial bound $`\ln M_L\le r b_0`$ suffices since $`b_0=O(n)`$ and $1\ll e$. For other cases subtract one fixed point in a largest fiber. Then

~~~math
             M_L\le 1+\sum_{d\in(C-C)^r\setminus\{0\}}
                                  \mathbf 1_{\{Ld=0\}}.               \tag{12}
~~~

If working at the prime, lift each entry of $d$ using its signed readings at $\alpha$ of alphabet at most two in modulus. These lifts are unique by the norm test, and all homogeneous equations $`d\cdot Y_i=0`$ and equalities of two such readings lift exactly. Indeed they use polynomials of degree below $2n$ and coefficient one-norm at most $8r n^2$. Also the lifted entries lie in the difference of the corresponding sets over $K$ by the intersection lifting proved above. No condition on $`z_i,w_i`$ is necessary since they only prescribe a fiber of the varying linear form on the row. The output partition of that linear form is what lifts.

Write $`H=H_K(d)`$ for the height of the lifted direction in either case. Using (1) on this row and the largest fiber injection into $(C+C)^r$ with (3)–(4), we get

~~~math
           \Pr(Ld=0)\le
             \exp\big(-t(b_0+\min(H,b_0))+O(t(rq)^2e)\big).           \tag{13}
~~~

The log number of all possible $d$ is at most $`r b_0+O(rq e)`$ by (3)–(4). So the contribution from $`H\ge b_0`$ is at most $`\exp((r-2t)b_0+O(t(rq)^2e))`$.

The [joint packing bound (15)](dividing-a-list-of-dilates-at-several-powers-of-the-multiplier.md#packing-one-more-coordinate) gives at most $\exp(rv+O(r e))$ projective directions of height at most $v$, normalizing any nonzero coordinate to one. This includes $r=1$ directly. Along one direction of height $H$ the number of possible differences is at most

~~~math
                    \exp\big((b_0-H)_+ +O((rq)^2 e)\big).             \tag{14}
~~~

In fact take any rank $r-1$ matrix with this direction as kernel and hence height $H$. Add every such difference to a representative in $C^r$ for each output on $C^r$. The sums lie in $(C+C-C)^r$ and the output determines the representative. Apply (1) and (3)–(4), using $C-C=2C$ for the symmetric intersection set and central symmetry for $A$. The argument also works on the full lifted difference set before any reduction.

For $`0\le H<b_0`$ sum in bins $`j\le H<j+1`$. The log contribution of each bin to (12) is at most

~~~math
                (1-t)b_0+(r-1-t)j+O(t(rq)^2 e)
~~~

by (13)–(14). Its main term is at most $`(r-2t)_+ b_0`$ at both endpoints of $`[0,b_0]`$. The series is geometric with ratio at most $\exp(-1)$ from its larger end unless $r=t+1$, when the number of bins costs at most $`O(\ln(2+b_0))`$ in logarithms. This gives the upper estimate in (11). The first inequality there follows by the average fiber.

The upper bound controls how rarely samples from the intersection can have large joint fibers. It does not prove that such samples must occur frequently enough to rule out a vanishing minimum rate.
