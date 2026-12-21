# The volume of several rows and their order indices

## A contribution from every invariant factor

Let $T$ be invertible on a rational vector space $V$. Suppose $`u_1,\ldots,u_q`$ generate $V$ over $\mathbb Q[X]$ with $X$ acting by $T$. Denote the monic invariant factors, padded with ones, by

~~~math
          f_q\mid f_{q-1}\mid\cdots\mid f_1,
       \qquad V\simeq\bigoplus_{i=1}^q\mathbb Q[X]/(f_i).
~~~

Assume all $`f_i`$ have integer coefficients. Take $`w\ge\max(1,\deg f_1)`$. Use the coefficient metric on each row and the orthogonal sum on the $q$ rows. Let $`V_w(F)`$ be the log covolume of the lattice of integral multiples of $F$ of degree below $w$. Let $`\mathcal D_w`$ be the log covolume of

~~~math
       \left\{(a_1,\ldots,a_q)\in\mathbb Z[X]_{\lt w}^q:
                      \sum_{j=1}^q a_j(T)u_j=0\right\}.
~~~

Covolumes are in the span, with value one in dimension zero.

For every monic irreducible $`P\mid f_1`$, put $`K_P=\mathbb Q[X]/(P)`$, $`O_P=\mathbb Z[X]/(P)`$, $`d_P=\deg P`$. For $`1\le l\le\mathop{\mathrm{ord}}_P f_1`$ form the layer

~~~math
     P(T)^{l-1}V/P(T)^lV,\qquad
     t=t_{P,l}=\#\{i:P^l\mid f_i\}.
~~~

It has dimension $t$ over $`K_P`$. In any basis let $`A=A_{P,l}`$ be the $t\times q$ matrix with columns the images of $`P(T)^{l-1}u_j`$ there. It has full row rank. For any nonsingular submatrix $B$ of $t$ columns put

~~~math
 \begin{aligned}
    H_O(A)&=\ln[A O_P^q:B O_P^t]+H_\infty(A;B),

    \\ H_\infty(A;B)
        &=\frac12\sum_{\sigma:K_P\hookrightarrow\mathbb C}
          \ln\frac{\sum_{|I|=t}|\sigma\det A_I|^2}
                     {|\sigma\det B|^2}.
 \end{aligned}                                                       \tag{1}
~~~

Here $`A_I`$ uses columns in $I$, and conjugate embeddings are counted separately. The index means the size of the larger lattice modulo the smaller. Both terms are nonnegative. The total is independent of $B$ and of the basis of the layer.

**Theorem.** With these conventions,

~~~math
    \boxed{\displaystyle
       \mathcal D_w-\sum_{i=1}^q V_w(f_i)
                 \ \ge\ \sum_{P,l} H_O(A_{P,l}).}                    \tag{2}
~~~

Each term dominates $`d_P`$ times the absolute logarithmic projective height of the maximal minors, with the Euclidean norm at infinity and the maximum norm at finite places. The order index in (1) keeps the full integral lattice, even at primes where the order is not maximal.

For the [two-row determinant](the-determinant-of-a-pair-of-cyclic-modules.md), write $`f=f_1`$, $`g=f_2`$. The layers of dimension two contribute zero. Each occurrence of $P$ in $f/g$ with a defined ratio $`\gamma_P`$ contributes

~~~math
      \ln[O_P+\gamma_P O_P:O_P]
         +\tfrac12\sum_\sigma\ln(1+|\sigma\gamma_P|^2)
                \ \ge\ d_P h(\gamma_P).                              \tag{3}
~~~

In the [common-field theorem](one-field-for-all-the-multipliers-that-lower-the-cost-of-two-rows.md#the-height-of-a-multiplier), the entire left side of (3) at $`\gamma_P=\ell(a)`$ can therefore replace $d h(\ell(a))$ in the upper bounds (2) and (7) there. For example if $\beta=\alpha^Q$ generates the same field as a unit $\alpha$, and $\ell(a)=\alpha^s$, this charges the [individual index of the pair of rows](the-average-cost-of-two-rows-in-a-powered-order.md#how-much-index-is-visible-in-a-pair).

## The index and the finite places

Take covolumes over $\mathbb Q$ in the power basis of $`K_P`$ on each coordinate, after extending scalars to $\mathbb R$. Thus $`O_P^t`$ has covolume one. Then

~~~math
       H_O(A)=-\ln\mathop{\mathrm{covol}}(A O_P^q)
                      +\frac12\sum_\sigma\ln\det((\sigma A)(\sigma A)^*),
                                                                         \tag{4}
~~~

since multiplication by $B$ changes volume by $`|N_{K_P/\mathbb Q}\det B|`$ and the Gram determinant expands by Cauchy–Binet. This also proves the claimed independence.

To compare with the ordinary height, replace $A$ by $B^{-1}A$ so that the selected columns are the identity. Write $`I_0=[A O_P^q:O_P^t]`$ in this normalization. For a $q\times t$ matrix of indeterminates $Y$, the polynomial

~~~math
                 I_0\, N_{K_P/\mathbb Q}(\det(AY))
~~~

has integer coefficients. Indeed it is, up to sign, the determinant of $AY$ in lattice bases from $`O_P^t`$ to $`A O_P^q`$, with each coefficient map preserving these lattices in the indicated direction.

For a rational prime $r$, use the absolute value with $`|r|_r=1/r`$ on an algebraic closure of $`\mathbb Q_r`$. The maximum absolute coefficient of a product equals the product of the maxima. Divide each factor by a coefficient of maximal absolute value and use that the product of nonzero polynomials over the residue field is nonzero. In $\det((\sigma A)Y)$ the maximum is $`\max_I |\sigma\det A_I|_r`$, since the different row minors of $Y$ have disjoint monomials. Factoring the norm over the embeddings into $`\overline{\mathbb Q}_r`$ now gives

~~~math
       \mathop{\mathrm{ord}}_r(I_0)\ln r
           \ge\sum_{\sigma:K_P\hookrightarrow\overline{\mathbb Q}_r}
                       \ln\max_I|\sigma\det A_I|_r .
~~~

Summing and using (1) proves the height comparison, including the local inequality prime by prime.

## A common filtration on the input and output

Choose a list of irreducibles $`P_1,\ldots,P_b`$ with repetitions such that $`G_0=1`$, $`G_j=P_1\cdots P_j`$ and every $`f_i`$ is a prefix $`G_{b_i}`$. This is possible by divisibility, starting with the shortest invariant factor and continuing through each successive quotient. Take $`G_b=f_1`$. The zero space case is immediate. In the step $j$ put $`P=P_j`$, $`l=\mathop{\mathrm{ord}}_P G_j`$ and $`t=t_{P,l}`$. The active summands are precisely those with $`b_i\ge j`$, since a shorter prefix contains fewer than $l$ occurrences of $P$.

On one input row take the nested subspaces $`U_j`$ of real multiples of $`G_j`$ fitting in width $w$. On the output use $`W_j=G_j(T)V`$, extending to real spaces for volume calculations. The map $M$ sending the $q$ rows to their joint reading takes $`U_j^q`$ into $`W_j`$. It is onto $V$ at $j=0$, since reduction modulo $`f_1`$ suffices. On the output the successive quotients are identified with the layers above by multiplication by $`(G_{j-1}/P^{l-1})(T)`$ from the $P$-layer to $`W_{j-1}/W_j`$. This is an isomorphism since the multiplier is prime to $P$ and the other primary components vanish in the quotient. In particular the columns of the layer matrix are represented by $`G_{j-1}(T)u_i`$.

Choose rational coordinates on the output by lifting the power bases of the successive quotients, giving the concatenated basis Euclidean metric. The diagonal map from one input layer to the power basis of $`K_P`$ is

~~~math
       E_j: U_{j-1}\ominus U_j\longrightarrow K_P\otimes\mathbb R,
             \qquad G_{j-1}a\longmapsto a\bmod P .
~~~

It is square and invertible. The lattice of fitting integral multiples of $`G_{j-1}`$ maps onto $`O_P`$ by this rule before restriction to the orthogonal complement. Its kernel is the lattice of fitting multiples of $`G_j`$. Lifting a basis of $`O_P`$ and projecting off that kernel gives

~~~math
                      \ln|\det E_j|=V_w(G_j)-V_w(G_{j-1}).             \tag{5}
~~~

Set $`\Lambda=M(\mathbb Z[X]_{<w}^q)`$ in the rational output coordinates. The image of $`\Lambda\cap W_{j-1}`$ in $`W_{j-1}/W_j`$ contains $`A_{P,l}O_P^q`$ by using multiples of $`G_{j-1}`$ on the input. Product of the quotient covolumes gives

~~~math
                  \mathop{\mathrm{covol}}\Lambda
                         \le\prod_{P,l}\mathop{\mathrm{covol}}(A_{P,l}O_P^q).
                                                                         \tag{6}
~~~

Indeed a basis adapted to the intersections gives a block triangular matrix. All the intersections are full lattices in the indicated spaces by rationality.

## The real volume on each layer

Write $`J(N)=\sqrt{\det(NN^*)}`$ for a surjective matrix in orthonormal coordinates. In bases adapted to the filtration, using orthogonal differences on the input, the matrix of $M$ is block triangular. Its diagonal blocks $`M_j`$ have $`td_P`$ rows and $`qd_P`$ columns. The last input space $`U_b^q`$ maps to zero. Selecting $`td_P`$ columns in each corresponding block makes a square matrix with determinant the product of its diagonal determinants. Keeping just these terms in Cauchy–Binet gives

~~~math
                            J(M)\ge\prod_j J(M_j).
~~~

For $`A=A_{P,l}`$ each entry $a$ of $A$ corresponds to a block $`m_a E_j`$ of $`M_j`$, with $`m_a`$ multiplication by $a$ in the power basis. Factor $`E_j`$ out of each of the $t$ block rows on the left. The remaining blocks $`E_j^{-1}m_a E_j`$ can be made upper triangular by a common unitary change of complex basis. Indeed they are polynomials in the same conjugated multiplication by $X$, which has one eigenvalue for each embedding of $`K_P`$. Grouping by diagonal position gives another block triangular matrix, with diagonal blocks $\sigma A$. The same minors argument yields

~~~math
                J(M_j)\ge |\det E_j|^t
                          \prod_\sigma\sqrt{\det((\sigma A)(\sigma A)^*)}.
                                                                         \tag{7}
~~~

By (5) the log contribution of the $`E_j`$ factors is exactly $`\sum_i V_w(f_i)`$, summing over each prefix. Also $`\mathcal D_w=\ln J(M)-\ln\mathop{\mathrm{covol}}\Lambda`$ by the kernel volume identity in the [two-row proof](the-determinant-of-a-pair-of-cyclic-modules.md#the-exact-determinant-quotient). Equations (4), (6) and (7) prove (2).

There is a stronger version retaining one global index. For each layer choose the columns of $B$ as in (1). Let $\Xi\subseteq\Lambda$ be generated, for all steps $j$, by

~~~math
        G_{j-1}(T) T^r u_i,\qquad
          i\text{ selected at step }j,\quad 0\le r<\deg P_j .
~~~

They are available within width $w$, and in the adapted output coordinates their determinant is block triangular with absolute value $`\prod_{P,l}|N_{K_P/\mathbb Q}\det B|`$. In particular they form a rational basis. Keeping the exact output covolume in (7) gives (2) with the sum of the log indices replaced by $\ln[\Lambda:\Xi]$. In fact the product of the layer indices divides this global index. On each successive quotient the image of $`\Xi\cap W_{j-1}`$ is exactly $`B O_P^t`$, by independence in the preceding blocks. The image of $`\Lambda\cap W_{j-1}`$ contains $`A O_P^q`$. Multiply the quotient indices along the filtration.

## Power strides with arbitrary multiplicities

Let $G$ be monic integral of positive degree $D$ with unit constant term. For stride $q\ge1$ let $`G_i`$ give each $y\ne0$ the $`i`$th largest multiplicity among the $q$ roots of $x^q=y$ in $G$, including zeros. Put $`d_i=\deg G_i`$, $`d_{q+1}=0`$. Define the positive integer

~~~math
      L_q(G)=\left|\det[\,X^{i-1+qr}\bmod G:
                   1\le i\le q,\ 0\le r\lt d_i\,]\right|
~~~

in the power basis. We verify independence below. For $`w\ge d_1`$,

~~~math
    \boxed{\displaystyle
       V_{qw}(G)\ge \ln L_q(G)+\sum_{i=1}^q V_w(G_i)
                   +\frac12\sum_{i=1}^q i(d_i-d_{i+1})\ln(q/i).}     \tag{8}
~~~

This sharpens the [stride bound (4)](the-cost-of-every-powered-order-in-the-ordinary-product-test.md#the-determinant-of-the-successive-residue-classes) and needs no additional positions. Indeed for $q>1$, $i\ln(q/i)$ lies above the chord through its values at $1,q$, while $\ln(q/i)$ lies below that same chord. Average the first inequality with weights $`(d_i-d_{i+1})/d_1`$, whose mean index is $`D/d_1`$, and use the second at that mean. This gives at least $`d_1\ln(qd_1/D)`$ before the factor $1/2$.

Use $V=\mathbb Q[X]/(G)$, $T$ multiplication by $X^q$, and $`u_i=X^{i-1}`$. The $q$ rows interleave into one word of width $qw$, with image lattice the entire integral power basis since $`D\le qd_1`$. The invariant factors are $`G_i`$, monic integral by conjugacy and integrality of the powered roots. Indeed on the local factor at a root $x$ of $G$, $X^q-x^q$ is $X-x$ times an invertible element. Thus the Jordan block at $x$ retains its size. On each layer over an embedding with powered root $y$, the matrix, up to invertible row operations, is

~~~math
                  (x_a^{i-1})_{1\le a\le t,\ 1\le i\le q},
~~~

where $`x_1,\ldots,x_t`$ are the distinct preimages with multiplicity at least $l$. This follows by reducing the coefficient on each local factor after removing the common power of $P(T)$ on that layer. The first $t$ columns form an invertible Vandermonde matrix.

In (1) take $B$ to be the first $t$ columns on each layer. In this case one can use $`\ln L_q(G)`$ in place of the sum of the order indices. In fact, in the determinant defining $`L_q(G)`$ replace the consecutive powers $`1,T,\ldots,T^{d_i-1}`$ on $`u_i`$ by

~~~math
           G_{j-1}^{\rm pref}(T)T^r,\qquad
             1\le j\le b_i,\quad 0\le r<\deg P_j,
~~~

where $`G_{j-1}^{\rm pref}=P_1\cdots P_{j-1}`$ denotes the prefix from the filtration, to distinguish it from the powered layers $`G_i`$. This is a monic triangular basis change and gives exactly the basis of $\Xi$ above, since $`j\le b_i`$ selects the first $t$ columns. Hence $`L_q(G)=[\Lambda:\Xi]`$, giving

~~~math
          V_{qw}(G)\ge \sum_i V_w(G_i)+\ln L_q(G)
                                 +\sum_{P,l} H_\infty(A_{P,l};B).
                                                                         \tag{9}
~~~

For each embedding write $`x_a=x_1\zeta_a`$ for distinct $`q`$th roots of unity $`\zeta_a`$. Index columns now by $0,\ldots,q-1$. For a $t$-subset $I$ put $`k_I=\sum_{i\in I} i-t(t-1)/2`$. Its squared minor ratio in (1) is

~~~math
         c_I |x_1|^{2k_I}, \qquad
         c_I=\frac{|\det(\zeta_a^i)_{a,\,i\in I}|^2}
                         {|\det(\zeta_a^i)_{a,\,0\le i\lt t}|^2}.
~~~

Reversing the column indices preserves $`c_I`$ by conjugation and replaces $`k_I`$ by $`t(q-t)-k_I`$. Also $`\sum_I c_I\ge(q/t)^t`$ by orthogonality of the complete Fourier rows, Cauchy–Binet and Hadamard on the first $t$ columns. Pairing by reversal and taking arithmetic–geometric means shows

~~~math
                  \sum_I c_I |x_1|^{2k_I}
                         \ge (q/t)^t |x_1|^{t(q-t)} .
~~~

The sum over embeddings of $`\ln|x_1|=q^{-1}\ln|y|`$ vanishes because $y$ is a unit. Thus each layer contributes at least $`d_P t\ln(q/t)/2`$. The sum of the $`d_P`$ over layers with $t=i$ is $`d_i-d_{i+1}`$. This proves (8).

For $G$ the minimal polynomial of a unit $\alpha$, put $\beta=\alpha^q$, $d=[\mathbb Q(\beta):\mathbb Q]$, $e=D/d$, and let $P$ be the minimal polynomial of $\beta$. Only one layer occurs, giving

~~~math
       V_{qw}(G)\ge e V_w(P)
          +\ln\left[\mathbb Z[\alpha]:
                 \sum_{i=0}^{e-1}\alpha^i\mathbb Z[\beta]\right]
          +\frac D2\ln(q/e) .
~~~

This includes partial degree drops. It is a bound on volumes of fitting relations. Passing to the lattice minimum for a word requires controlling the other factors of its minimizing polynomial.

## Simultaneous lists of multipliers at a prime

Use the notation of the [common-field theorem](one-field-for-all-the-multipliers-that-lower-the-cost-of-two-rows.md#a-finite-statistic-at-the-full-width). Thus $p$ has bit length $m$, $y$ has order at least $m$, $A=(1,y,\ldots,y^{m-1})$, $v\ge u=\ln\sqrt2$, and $`C_v`$ minimizes log covolume plus $v$ times codimension over integral relation lattices. Put

~~~math
       K=C_v(A),\qquad
       R=\{a\in\mathbb F_p^\times:C_v(A,aA)<2K\}.
~~~

Let $`K\le c_0m`$ with a sufficiently small absolute $`c_0`$. One can choose the **same** field $F=\mathbb Q(\beta)$, prime of reduction, and map $\ell$ as in that theorem, satisfying its conclusions and the following bound simultaneously. For every finite list

~~~math
      a_1=1,\quad a_2,\ldots,a_q\in R,\qquad
                  C=C_v(a_1 A,\ldots,a_q A)\le 2c_0m,
~~~

put $`\gamma_i=\ell(a_i)`$, $`\gamma_1=1`$, $O=\mathbb Z[\beta]$ and $d=[F:\mathbb Q]$. Repetitions are allowed. Then

~~~math
 \boxed{\displaystyle
   \frac d2\ln q\le
   \ln\left[\sum_{i=1}^q\gamma_i O:O\right]
    +\frac12\sum_{\sigma:F\hookrightarrow\mathbb C}
                       \ln\sum_{i=1}^q |\sigma\gamma_i|^2
       \le C-K+\frac{2C(K+C)}{vm}.}                                 \tag{10}
~~~

The first inequality follows from (1) and the height comparison. Apply the arithmetic–geometric mean inequality at the infinite places and the maximum bound for the geometric mean at finite places. Each $`\gamma_i`$ is nonzero, so the terms from the geometric means cancel by the product formula.

For the second inequality use the [consecutive-width argument](one-field-for-all-the-multipliers-that-lower-the-cost-of-two-rows.md#choosing-a-width-for-each-multiplier) on the single row and the entire joint list. Up through width $2m$ the costs are at most $2K$ and $2C$ by covering with two intervals. The minimizers of largest rank are saturated since the costs are below $\ln p$. Each single-row minimizing span is nonzero and uses the last coordinate. Its copies are in the joint minimizing span by nesting, so padding and shifting to the next width add at least $q$ dimensions there. Both codimensions are nonincreasing. The total number of strict drops is at most $`2(K+C)/v<m`$, so one can choose $`m\le w<2m`$ with $w-m\le2(K+C)/v$ and both codimensions unchanged from $w$ to $w+1$.

The single minimizers at these widths consist of the fitting multiples of a common monic polynomial $G$ with unit constant term. As for two rows, the joint spans modulo these copies of $G$ have a common image invariant under multiplication by $X$. Their quotient module $V$ is generated by the images of the $q$ coordinate vectors. Its invariant factors $`f_i`$ divide $G$, and the joint minimizing lattice at $w$ is exactly the integral kernel used in (2). Indeed $`\dim V\le 2C/v<w`$ and the joint minimizer is saturated. In particular $`f_1(y)=0`$ by the relation in the first row alone. By (2) and monotonicity under adding shifts,

~~~math
                V_m(f_1)\le V_w(f_1)\le\mathcal D_w\le 2C.
~~~

Include these $`f_1`$ from **all** the lists, including the original pairs, before choosing $P$. For the pairs use the same widths as in the common-field proof. Each largest factor divides the corresponding $G$, so has degree at most $2K/v$. For any two such factors the degree of their least common multiple is below $m$ and the product of the two fitting determinants at $m$ is at most $`e^{8c_0m}<p`$. The [gcd and index argument](one-field-for-all-the-multipliers-that-lower-the-cost-of-two-rows.md#a-common-factor-for-all-the-widths) therefore orders their multiplicity vectors on the irreducibles vanishing at $y$. Even with no bound specified on $q$, these vectors have a least member, since in a total coordinatewise order one can minimize their total multiplicity. Every member has a positive coordinate. Choose $P$ from a positive coordinate of the least member, so $P$ divides every $`f_1`$ and $P(y)=0$. The two-row proof still applies with this choice and gives $\beta$, the prime and $\ell$ with all the stated two-row properties. In particular $\ell(1)=1$ by its short product identities.

On $V/P(T)V$ the first generator and each $`i`$th generator satisfy a mixed relation with both coefficients nonzero in $F$. Indeed the joint minimizer contains the padded pair minimizer from width $m$, and the latter has a relation $(b,c)$ with $b(y)c(y)\ne0$. Both coefficients survive modulo $P$, and $`-b(\beta)/c(\beta)=\ell(a_i)`$ by the pair construction. Hence the generators on this nonzero layer span one line with coordinate row $`(1,\gamma_2,\ldots,\gamma_q)`$. When $q=1$ the same assertion is immediate.

Apply (2) to this layer, keeping also $`V_w(f_1)`$ and discarding the remaining nonnegative terms. The middle expression of (10) is at most $`\mathcal D_w-V_w(f_1)`$, hence at most the joint cost at width $w$ minus the single cost there. Indeed the joint codimension is at least $`\deg f_1`$ and the single row admits the fitting multiples of $`f_1`$. The joint cost has decreasing increments by submodularity on translated intervals of columns, and the single cost does not decrease. The difference is thus at most $C-K+C(w-m)/m$, proving (10).

## Ordinary sums with an arbitrary number of rows

Let $B$ be the binary sums of $A$, $`S=\ln|B|`$, $s=S/m$, $L=\ln(1/s)$ and $\eta=(\ln L)/L$. Use $v=u+L/2$. For sufficiently small absolute $\rho>0$ and $S\le\rho m$, the preceding choice works simultaneously for every finite list of nonzero multipliers starting at $`a_1=1`$ with

~~~math
       \ln|B+a_iB|\le 3S/2\quad (i\ge2),\qquad
       J=\ln|a_1 B+\cdots+a_q B|\le\rho m.
~~~

In this regime the middle expression in (10) is at most

~~~math
                             J-S+O(\eta J) .                          \tag{11}
~~~

The constant is independent of $q$. The [ordinary support comparison (1)–(2)](ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#the-threshold-for-counting-the-whole-support) gives $K=S+O(\eta S)$ and $`a_i\in R`$. For the whole list only the lower support estimate is needed. Here are the uniformity details, since its length $qm$ need not be comparable to $m$.

Write $`K'_a`$ for the joint cost at threshold $a$. The [binary comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $`K'_u\le48J<\ln p`$, hence saturation at $u$. At $`a_0=1000s`$ the [activation argument (3)](ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#the-low-threshold-activates-every-coordinate) uses a short single-row minimizer in each row. It gives squared projected coordinate lengths at most $2000s$ at all larger thresholds. The minor argument there bounds the codimension at $`a_0`$ by $O(J/L)$, using $`K'_{a_0}\le48J`$. Thus $`K'_{\sqrt s}=K'_u+O(J/L)`$ and $`C=K'_v=O(J)`$.

Now use the [projected count (4)–(7)](ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#many-projected-values-near-any-admissible-mean) with binary digits. For clarity, if the projection at $u$ has rank $k$, the arbitrary-list scalar estimate gives the biased atom bound $`\exp(-K'_u+O(\eta J))`$. The Gaussian section argument needs only the maximum squared projected coordinate length and their sum $k$. It therefore gives $`\exp(K'_u+vk-O(\eta J))`$ projected values in the ball of radius $2e^v\sqrt k$, since $k\ln L=O(\eta J)$. The number of identifications per residue there is at most $`\exp(K'_u+(v-u)k-C+O(k))`$ by the same projected theta bound. Consequently $C\le J+O(\eta J)$ with no dependence on the ambient length. Choosing $\rho$ sufficiently small makes (10) applicable, and $C(K+C)/(vm)=O(J/L)$ proves (11).

This controls the order index for all the rows together using one log support increase. When $J-S$ is comparable to or smaller than $\eta J$, (11) by itself gives no relative error bound for that increase.
