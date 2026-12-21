# A lower bound for the loss at every stride in a prime cycle

## All strides with one common dimension

Use the [prime stride experiment](a-summable-loss-for-prime-strides-inside-one-word.md) with a prime $p$ of bit length $2N$ and $x$ of order greater than $\sqrt p$. Write $`S_v(x)`$ for the natural log of the number of distinct binary sums of the first $v$ powers of $x$, starting at one. Put

~~~math
      S=S_N(x),\qquad s=S/N,\qquad
      L_q=1-\frac{S_{\lceil N/q\rceil}(x^q)}{S}
                                     \qquad(q\ge2).
~~~

The strides here may be composite. All estimates are at the given prime. We use $s\to0$ and hence $N\to\infty$.

**Theorem.** There is a single integer $D$ with $D\to\infty$ and $D\ll S/\ln(1/s)$ such that, uniformly in **all** $q\ge2$,

~~~math
       \boxed{\displaystyle
         L_q\ge(1-o(1))\min\left(1,\frac{D\ln q}{S}\right).}           \tag{1}
~~~

If $`S_{2N}(x)/S\to 3/2`$, then $D\ln N\ge (1-o(1))S$. In particular

~~~math
       \boxed{\displaystyle
           L_q\ge(1-o(1))\min\left(1,\frac{\ln q}{\ln N}\right).}      \tag{2}
~~~

More generally if $`S_{2N}(x)/S\le2-\delta`$ with fixed $\delta>0$, the numerator $\ln q$ in (2) can be replaced by $2\delta\ln q$. No primes have been excluded. The estimate (2) is useful before the number of selected sites alone forces a loss.

The dimension $D$ will be the degree of an integral relation $G$ at the same prime. The $o(1)$ in (1) can be removed in favor of the following inequality for $q\le N/D$,

~~~math
      S L_q\ge D\ln q-\ln2-O\!\left(D\min(1,qs)+
                                     \frac{D}{\ln(1/s)}\right).       \tag{3}
~~~

We give an additional gain for mergers of roots at the end. A main point is that the $D\ln q$ term uses the **entire** degree of $G$ even when powering by $q$ identifies many roots. Each of the $q$ selected rows lends some of its bits to the other rows. This gives $q$ disjoint full-dimensional cubes, one for each addition, without requiring any single row to span the space.

## A lift allowing very few different readings per residue

Write $Z=\ln(1/s)$. We construct a monic polynomial $G$ with unit constant term, degree $D\ll S/Z$, and $G(x)=0\bmod p$. In the word of length $N$, the number of distinct remainders modulo $G$ inside **each** residue is at most

~~~math
                              \exp(O(D/Z)).                           \tag{4}
~~~

The error is measured against the actual degree of the lift. This matters when that degree is much smaller than $S/Z$.

At width $v$ let $`\Lambda_v`$ be the integer kernel of evaluation at $x$ in $`\mathbb F_p`$. Use the minimum

~~~math
       C_v(\lambda)=\min_{M\subseteq\Lambda_v}
             \{\ln\det M+\lambda(v-\mathop{\mathrm{rank}} M)\} ,
~~~

over sublattices with Euclidean covolume in their spans. Write $`M_v(\lambda)`$ for the greatest-rank minimizer, and $`k_v(\lambda)`$ for its codimension. We recall the [nesting and equal codimension argument](the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension). Padding on either side places the minimizer in the next one, and increasing $\lambda$ also enlarges the minimizing lattice. Indeed every orthogonal quotient of rank $a$ of a minimizer has determinant at most $e^{a\lambda}$ by testing the kernel. Every positive-rank sublattice of the kernel projected off the minimizing span has determinant greater than $e^{a\lambda}$ at rank $a$, by lifting. Projecting a smaller minimizer contracts volumes on the quotient by the kernel of the projection, which forces the inclusion. The lattice is saturated in its kernel by minimality. The costs increase weakly in $v$ by intersecting with a coordinate hyperplane. After the first nonzero rank the codimensions decrease weakly in $v$, since a shift adds at least one rank.

Whenever $`C_{3N}(\lambda)<\ln p`$ these minimizers through $3N$ are saturated in the ambient integer lattice. The saturation index divides $p$ and is bounded by the covolume. At any consecutive widths with the same codimension and nonzero minimizing lattice the upper minimizer then consists of all fitting shifts of a primitive polynomial of that degree, with nonzero end coefficients. The cited argument applies since shifting does not affect the kernel, by invertibility of $x$.

Take $u=\ln\sqrt 2$. The [binary atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) yields $`C_{3N}(u)\le48 S_{3N}(x)\le144S=o(N)`$. Thus the codimensions from $N$ through $3N$ are $O(S)=o(N)$. There is a pair of consecutive widths in $[N,2N]$ with equal codimension $k$. At the upper width $v$ the polynomial just obtained has log measure at most $144S/(v-k)=o(1)$ by successive orthogonalization, Jensen and Parseval. Hence both extreme coefficients are units. We have

~~~math
       \tfrac k2\ln\lfloor v/k\rfloor
                     \le\ln\det M_v(u)\le144S .
~~~

Indeed the remainder matrix in the power basis has the identity in its first $k$ columns, and each subsequent block of $k$ columns is unimodular. Apply concavity of log determinant to the sum of the row Gram matrices on the complete blocks. The log row volume equals the shift log volume by [complementary minors](the-radial-contribution-and-the-largest-folded-minor.md#retaining-the-radial-factors). Here $k\ge1$ since a full-rank lattice inside the kernel has determinant at least $p$. This proves $`k_{2N}(u)\le k\ll S/Z`$.

In particular $`C_{3N}(Z)=O(S)`$ by testing $`M_{3N}(u)`$. Increase $\lambda$ from $Z$ until

~~~math
                    k_{3N}(\lambda)\ge NZ^2 e^{-2\lambda}.           \tag{5}
~~~

Such a threshold exists with $`C_{3N}(\lambda)=O(S)`$. In detail, $`C_{3N}`$ is the lower envelope of finitely many lines, one for each possible rank, and the right derivative is $`k_{3N}`$. Before (5) holds the cost increase is at most

~~~math
        \int_Z^\infty NZ^2 e^{-2t}\,dt=NZ^2s^2/2=o(S).
~~~

If (5) never holds, the codimension eventually vanishes, forcing cost at least $\ln p$, a contradiction. The same integral estimate applies up to its first occurrence, since there are finitely many breakpoints and the derivative only jumps downwards.

At this threshold take a pair of consecutive widths in $[2N,3N]$ with equal codimension $D$. Such a pair exists since the codimensions are nonincreasing and at most $`k_{2N}(u)\ll S/Z`$. At its upper width $w$ the polynomial $G$ fitting the minimizer has unit ends, as before, and log measure $O(s)$. Let $\Pi$ be orthogonal projection off the minimizing span. The lattice $`\Gamma=e^{-\lambda}\Pi\Lambda_w`$ is weakly stable, meaning every sublattice has determinant at least one. For any two binary words of length $N$ in the same residue, pad by zeros and apply $e^{-\lambda}\Pi$ to their difference. The resulting vector in $\Gamma$ has squared norm at most

~~~math
                    N e^{-2\lambda}\le D/Z^2
~~~

by (5) and monotonicity in width. For a fixed reference word in the residue the vectors distinguish different remainders modulo $G$ by saturation and the description of $`M_w(\lambda)`$. The [stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) bounds their number by

~~~math
             e^{D/(2Z)}
                  \sum_{a\in\Gamma}e^{-Z\|a\|^2/2}
                   \le e^{D/(2Z)}(1-e^{-cZ})^{-D}.
~~~

This proves (4). In particular if $`S_G(I)`$ denotes the log number of remainders of binary words supported on any $I\subseteq[0,N)$, and $`S_x(I)`$ the corresponding modular log count, then simultaneously

~~~math
                     S_x(I)\le S_G(I)\le S_x(I)+O(D/Z).              \tag{6}
~~~

A noncyclotomic irreducible factor of $G$ vanishes at $x$ since the order exceeds $\sqrt p$ and a cyclotomic factor of degree at most $3N$ has order at most $18N^2$. This uses $\varphi(r)^2\ge r/2$. The bound $\ln M(G)=O(s)$ therefore implies $D\to\infty$ by finiteness in bounded degree.

## A cube for the addition of two arbitrary sets

Let $B$ be the binary cube on $D$ linearly independent elements of a free abelian group of rank $D$. For all finite nonempty sets $X,Y$ in that group,

~~~math
                 |X+Y+B|^{1/D}\ge |X|^{1/D}+|Y|^{1/D}.               \tag{7}
~~~

The generating vectors of $B$ need not be an integral basis of the whole group. In particular neither set needs to lie in the lattice they generate.

Let $\Lambda$ be that lattice. For $X,Y$ each in one coset of $\Lambda$, translate the cosets to zero, add the half-open fundamental cell $C$ of this basis to each set and apply Brunn–Minkowski with $C+C=B+C$. This proves (7) in the single-coset case. To pass to arbitrary sets, sort the coset counts of $X,Y,X+Y+B$ separately in nonincreasing order as $`x_i,y_i,z_i`$, starting at one and including zeros. Using the largest coset of $X$ and the first $i$ cosets of $Y$ gives distinct output cosets. Interchanging the sets as well gives

~~~math
  z_i^{1/D}\ge
       \max(x_1^{1/D}+y_i^{1/D},x_i^{1/D}+y_1^{1/D})
       \quad (x_i y_i>0).
~~~

More generally the first term is valid whenever $`y_i>0`$, and the second whenever $`x_i>0`$. Thus in all cases

~~~math
          z_i\ge (x_1^{1/D}+y_1^{1/D})^D
                                \max(x_i/x_1,y_i/y_1).
~~~

Sum and take a $`D`$th root. The sum of the maxima is at least each of $`|X|/x_1`$ and $`|Y|/y_1`$, proving (7).

## Reserving a full basis for each row

Suppose $2\le q\le N/D$ and put $m=\lfloor N/q\rfloor$. Work in the free abelian group of the order $\mathcal O=\mathbb Z[T]/(G)$ with $z$ the class of $T$. There are $q$ rows, row $i$ consisting of the $m$ powers $z^{i+qr}$, $`0\le r<m`$. All have the same log count $a$ by invertibility. By (6),

~~~math
             S_{\lceil N/q\rceil}(x^q)-\ln2\le a\le S+O(D/Z).
~~~

The $D$ consecutive columns of the array that we reserve will be the same in every row. We can choose them so that the log count outside these columns in each row is at least

~~~math
                  a-\min\{D\ln2,\ a/\lfloor m/D\rfloor\}.             \tag{8}
~~~

The first cost is trivial. For the second, take a uniform random first representative for the values of row zero in lexicographic order. After deletion of any positions the restricted word is a first representative for its remaining positions, by replacement. The entropy of such a projection is at least the sum on those positions of the original digit entropies conditioned on preceding digits, by the chain rule. Deleting each of $\lfloor m/D\rfloor$ disjoint consecutive blocks of $D$ sites in turn, some deletion therefore costs at most the displayed fraction of $a$. This is the [deletion argument for a powered order](the-index-of-a-powered-order-in-ordinary-binary-sums.md#reserving-disjoint-positions-in-the-original-word). All other rows use the same choice.

Write $`b_1,\ldots,b_q`$ for the successive dimensions added on adjoining the rational spans of rows $0,\ldots,q-1$. They sum to $D$ since the full list contains the first $D$ powers. More precisely, in the quotient by the preceding rows, any $`b_j`$ consecutive columns of row $j-1$ are a basis of its image. Indeed each span is invariant under multiplication by $z^q$ and its inverse, since $m\ge D$ and the operator is invertible. In the quotient the orbit of the row generator is cyclic on its span, so its first $`b_j`$ powers form a basis, and any common shift preserves this fact. The same dimensions and assertion apply when starting at an arbitrary row $i$ in cyclic order. Multiplying by $z^i$ takes the original spans to that order, and wrapping an index through $q$ changes the column index by one.

Partition the reserved columns consecutively into pieces of lengths $`b_1,\ldots,b_q`$. For each $i$, assign to it the $j$-th piece **from row $i+j-1$ modulo $q$**, for all $1\le j\le q$. These assignments are disjoint and give a full rational basis for each $i$. In particular all the basis cubes $`B_i`$ are available in the binary word independently of the $q$ sets $`X_i`$ of values outside the reserved columns in the respective rows.

Starting at $`\{0\}`$, add $`X_i+B_i`$ for each $i$. By (7) each step increases the $`D`$th root of the cardinality by at least $`|X_i|^{1/D}`$. The final sum is contained in the full word modulo $G$. Taking logs and using (8) gives

~~~math
          S_G([0,N))\ge D\ln q+a-\min\{D\ln2,\ a/\lfloor m/D\rfloor\}.
~~~

The last term is $O(D\min(1,qs))$ by the bound on $a$ and $m\ge D$. This proves (3) by (6).

For bounded $q$ the errors in (3) are $o(D)$, and for $q\to\infty$ they are $o(D\ln q)$. For $q>N/D$, the number of selected positions is at most $D$, so $`L_q\ge1-D\ln2/S=1-o(1)`$. These estimates give (1).

## Using the count at twice the length

Suppose $`S_{2N}(x)\le(2-\delta)S`$. To prove $D\ln N\ge (2\delta-o(1))S$, we need only treat $D\le 3S/\ln N$. Choose an irreducible factor $P$ of $G$ vanishing at $x$, write $d=\deg P$, let $\alpha$ be a root, and set $H=\ln M(P)=O(s)$. Then **every** binary equality at length $2N$ lifts to $\alpha$. Indeed, a nonzero algebraic value of a ternary difference has log absolute norm at most

~~~math
                     d\ln(2N)+2NH=O(S)=o(N).
~~~

Such a norm cannot be divisible by $p$. Thus we may work with the counts at $\alpha$ at both lengths. The [preservation inequality (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) gives $NH\le (1-\delta)S+O(d)$.

The [volume upper bound and Vandermonde estimate (8)](the-radial-contribution-and-the-largest-folded-minor.md#retaining-the-radial-factors), with Cauchy–Schwarz on the minors, give

~~~math
             S\le NH+\tfrac d2\ln N
                       +O(d\ln(2N/d)).
~~~

In detail, adding a unit cell at each distinct lattice reading costs at most $d\ln2$ beyond the log volume of the zonotope. The sum of the absolute maximal minors exceeds their Euclidean norm by at most a factor $\binom Nd^{1/2}$, and the absolute discriminant is at least one. Also $\ln(1/s)=O(\ln\ln N)$ by the [degree and measure bound (3)](the-second-term-in-the-fourth-root-bound.md), since $H=O(s)$, $d\le N$ and $\alpha$ is nontorsion. Hence $d\ln(2N/d)=o(S)$ by $d\le 3S/\ln N$ and monotonicity of the error expression in this range. Combining the inequalities proves the claimed lower bound on $D\ln N$ and thus (2) by (1). The same argument applies when $\delta$ varies and tends to $1/2$.

## An additional loss from mergers of roots

Keep $q\le N/D$, $m=\lfloor N/q\rfloor$ and the dimensions $`b_i`$ above. The first dimension $`b_1`$ is the degree of the polynomial with each powered root given its **maximum** original multiplicity among all preimages. Indeed a polynomial $f$ annihilates $z^q$ exactly when $f(T^q)$ is divisible by $G$. Thus $`D-b_1`$ counts the multiplicities lost by identifying powered roots.

For every positive integer $k$ with $(k+1)D\le m$ we have

~~~math
  S L_q\ge D\ln q+(D-b_1)\ln k
                   -\ln2-O\!\left(D/Z+(k+1)Dqs\right).               \tag{9}
~~~

To see this reserve $(k+1)D$ consecutive columns, at cost $O((k+1)Dqs)$ per row as in (8), with the same choice in every row. Use the first $D$ of them to build the basis cubes as before. Split the remaining $kD$ into pieces of lengths $`k b_j`$. Assign pieces from different rows by the same cyclic rule, adjoining the pieces with $j\ge2$ to $`X_i`$ before using (7).

In the quotient by preceding row spans, the $`k b_j`$ assigned positions consist of $k$ bases of a space of dimension $`b_j`$. Their binary sums have at least $`k^{b_j}`$ distinct images. Indeed for $`b_j>0`$ the group generated by the finite list is free abelian of rank $`b_j`$ since the columns are rational. Iterating (7) with $`X=\{0\}`$ and one basis cube at a time gives this bound, and zero dimension requires no estimate. The quotient counts multiply with the preceding count by addition, since translations of the preceding set into different quotient fibers are disjoint. This increases $`\ln|X_i|`$ by at least $`(D-b_1)\ln k`$, uniformly in $i$. The same $D$-dimensional additions now prove (9).

For $qs\to0$ choose $k=\lfloor(1/(qs))/\ln(1/(qs))\rfloor$. The width condition holds since $D/S\to0$. In particular,

~~~math
      S L_q\ge D\ln q+(1-o(1))(D-b_1)\ln(1/(qs))-o(D).               \tag{10}
~~~

The bound for a fixed prime stride in (2) decays with the word length. It does not force a positive fraction at that stride, or divergence of the reciprocal-weighted sum over a fixed list as the length tends to infinity.
