# Heights under iteration of a linear relation

## The expansion and the middle space

For a rational subspace $U\subseteq\mathbb R^a$ of dimension $r$, let $h(U)$ denote the log of the sum of absolute $r$-rowed minors of any basis matrix of $U\cap\mathbb Z^a$. Use basis rows, and $h(0)=0$. This is independent of the lattice basis, nonnegative and additive on direct sums in disjoint coordinates. Equivalently it is the log [normalized projection volume](volume-growth-in-a-pair-of-projections.md#the-normalized-projection). Indeed evaluating a centered unit cube on the basis rows gives the sum of absolute minors by the zonotope formula. The evaluation factors through the orthogonal projection and multiplies volumes there by the covolume of $U\cap\mathbb Z^a$.

For a monic rational polynomial $D$ with nonzero constant and degree at most $m$, let $`V_D`$ be the length-$`m`$ recurrence space as in the [pair recurrence lemma](the-two-projections-of-a-pair-recurrence.md#the-graph-on-a-quotient). Its vectors extend uniquely to bi-infinite sequences satisfying $D$. The forward shift $T$ on these sequences has characteristic and minimal polynomial $D$ on $`V_D`$. The spaces for divisors use the same shift. Write $`V_1=0`$.

Let $P$ be the minimal polynomial of a nonzero algebraic number $\alpha$, $K=\mathbb Q(\alpha)$, and $\beta\in K^\times$. On $`V_P`$ write $`M_\beta=g(T)`$ for any rational polynomial representative $\beta=g(\alpha)$. This is independent of the representative. Use the field height

~~~math
       H_K(\beta)=\ln a+\sum_{\sigma:K\hookrightarrow\mathbb C}
                                    \ln\max(1,|\sigma\beta|),
       \qquad f(X)=a\prod_\sigma(X-\sigma\beta),
~~~

where $a$ is the positive integer making $f$ primitive integral. Thus $`H_K`$ is the absolute logarithmic height multiplied by $[K:\mathbb Q]$. Conjugates in the product have their full multiplicities.

Let $`A_1,A_2`$ be monic rational polynomials with nonzero constant terms. Assume $P$ divides each of them and write $`D=\mathop{\mathrm{lcm}}(A_1,A_2)`$. Suppose $`\deg A_i\le k`$ and $\deg D\le m$. Let $`W\subseteq V_{A_1}\oplus V_{A_2}`$ be a rational subspace invariant under $(T,T)$, with projections equal to both indicated spaces. Assume

* $`(v,M_\beta v)\in W`$ for every $`v\in V_P`$,
* neither single-coordinate subspace of $W$ contains $`V_P`$ in that coordinate.

**Theorem.** We have

~~~math
             \boxed{h(W)\ge h(V_D)+H_K(\beta)-4k\ln2.}                 \tag{1}
~~~

The projections need not be equal. The term $`h(V_D)`$ comes from imposing agreement at each intermediate step of an iteration. In particular if the recurrence has a unit constant term and integral coefficients, $`h(V_D)`$ is the log of the ordinary remainder zonotope volume. The first $\deg D$ entries can then be chosen freely as an integer basis of initial values.

## Heights of images and kernels

For an integral linear map $L:\mathbb R^a\to\mathbb R^b$ and a rational subspace $U$ of dimension $r$, take the kernel inside $U$. We will use

~~~math
 \begin{aligned}
       h(U\cap\ker L)+h(LU)&\le h(U)
                                      &&\text{for a coordinate projection},
       \\ h(U\cap\ker L)+h(LU)&\le h(U)+r\ln(1+c)
                   &&\text{if each column of } L
                             \text{ has }\ell^1\text{ norm at most }c.
 \end{aligned}                                                        \tag{2}
~~~

For a coordinate projection take a basis of the integer points of $U$ starting with a basis for the kernel lattice there, possible by saturation. The images of the remaining basis vectors are a basis of a finite-index sublattice of the integer points of $LU$. Sum the absolute minors with exactly $\dim LU$ columns from the projected coordinates. The corresponding determinants factor by block triangularity, so this sum is at least the product of the two absolute minor sums on the left of (2).

For the second bound use the graph map $x\mapsto(x,Lx)$. It takes the lattice basis onto a lattice basis of the graph over $U$. Each column of the map has $\ell^1$ norm at most $1+c$. For any $r$ columns the sum of the absolute $r$-rowed minors on them is at most $(1+c)^r$ by determinant expansion. Thus Cauchy–Binet bounds the height of the graph by $h(U)+r\ln(1+c)$. Projecting onto the last $b$ coordinates proves (2). This costs at most $r\ln3$ for column norms at most two. In particular, subtraction of two blocks, zero on any remaining coordinates, costs at most $r\ln2$.

## Composition and the two projections

If $R,S$ are rational relations in $\mathbb R^m\oplus\mathbb R^m$, write
$`S\circ R=\{(x,z):\exists y,\ (x,y)\in R,\ (y,z)\in S\}`$. Use $`\pi_1,\pi_2`$ for the two projections. Apply (2) on $R\oplus S$ with $(x,y,y',z)\mapsto y-y'$, then project the kernel to the two outer blocks. The second kernel has nonnegative height. This gives

~~~math
 h(S\circ R)+h(\pi_2R+\pi_1 S)
       \le h(R)+h(S)+(\dim R+\dim S)\ln2 .                            \tag{3}
~~~

Let $W^{(j)}$ be the $j$-fold composition of $W$ for $j\ge1$. It is rational and shift invariant, and both end projections remain in the corresponding initial spaces. We claim

~~~math
                   \pi_2 W^{(j)}+\pi_1 W=V_D .                        \tag{4}
~~~

Decompose by the irreducible rational factors $Q$ of $D$. This is a direct sum since the projections to the primary parts are polynomials in the shift by the Chinese remainder theorem. Thus $W$ decomposes as well, and each relation on a primary part projects onto both of its prescribed parts. Write $`a_1,a_2`$ for the exponents of $Q$ in $`A_1,A_2`$. If $`a_1\ge a_2`$, the first projection of $W$ already supplies $`V_{Q^{a_1}}`$. If $`a_2>a_1`$, every point of $`V_{Q^{a_2}}`$ has a predecessor in $`V_{Q^{a_1}}`$ along the relation on this part. Since $`V_{Q^{a_1}}\subseteq V_{Q^{a_2}}`$, this can be repeated arbitrarily often. Thus $`\pi_2 W^{(j)}`$ supplies $`V_{Q^{a_2}}`$. This proves (4).

In each use of (3) the dimensions are at most $2k$ apiece. We conclude

~~~math
       h(W^{(j)})\le j h(W)-(j-1)h(V_D)+4(j-1)k\ln2.                  \tag{5}
~~~

## The graph of a power on the marked recurrence

In the $P$-primary relation, both single-coordinate spaces are zero. Indeed a nonzero rational shift-invariant subspace of $`V_{P^a}`$ contains $`V_P`$. Apply powers of $P(T)$ to a nonzero vector until the last nonzero step, then use irreducibility on the kernel of $P(T)$, which is $`V_P`$. The hypotheses thus imply that this primary relation is the graph of an isomorphism. Its action on $`V_P`$ is $`M_\beta`$. Projecting an entire chain onto this primary part, and using the given graph for the reverse inclusion, gives

~~~math
  W^{(j)}\cap (V_P\oplus V_P)
               =G_j:=\{(v,M_{\beta^j}v):v\in V_P\}.
~~~

For two rational spaces $U,U'$ in the same coordinates apply (2) to subtraction on $U\oplus U'$ and project the kernel onto one copy. We obtain
$h(U\cap U')\le h(U)+h(U')+(\dim U+\dim U')\ln2$. Thus

~~~math
              h(G_j)\le h(W^{(j)})+2h(V_P)+4k\ln2.                   \tag{6}
~~~

We verify the arithmetic lower bound

~~~math
                           h(G_j)\ge j H_K(\beta).                     \tag{7}
~~~

Put $d=\deg P$. In initial-value coordinates of length $d$, the matrix $B$ of $`M_\beta`$ has eigenvalues $\sigma\beta$ by the companion description. Project a basis of the integral graph lattice onto the first $d$ entries of each channel. As columns these images have the form

~~~math
                           \binom{X}{B^j X},
~~~

where both blocks are integral and $\det X\ne0$. In particular $\det X\det(YI-B^j)$ is an integral polynomial, by taking $\det(YX-B^jX)$.

The primitive normalization of $\det(YI-B^j)$ has leading coefficient $a^j$. Indeed the determinant of multiplication by $f(X)$ on $\mathbb Z[Y][X]/(X^j-Y)$, in the basis $1,\ldots,X^{j-1}$, is up to sign

~~~math
                          a^j\prod_\sigma (Y-(\sigma\beta)^j),
~~~

as is seen by evaluating at all $j$ roots of $X^j=Y$ in characteristic zero. This determinant is primitive. Over $`\mathbb F_p(Y)`$ at every prime $p$ the polynomial $X^j-Y$ is irreducible by Eisenstein at $Y$. The image of $X$ in the resulting field is transcendental over $`\mathbb F_p`$ since its $`j`$th power is $Y$. Primitivity of $f$ then gives a nonzero multiplication determinant in this field. This proves the normalization, so $a^j$ divides $\det X$.

Finally the absolute minor sum dominates the square root of the sum of squares on the indicated coordinates. By Cauchy–Binet this gives

~~~math
       e^{h(G_j)}\ge |\det X|\sqrt{\det(I+(B^j)^*B^j)}
          \ge a^j \prod_\sigma\max(1,|\sigma\beta|)^j .
~~~

For the last inequality, the square root dominates the product of the largest $t$ singular values for each $t$. This product is the operator norm of the $`t`$th exterior power and hence dominates its spectral radius. Choose $t$ equal to the number of expanding eigenvalues. This proves (7), including the possible denominator of $\beta$.

Combine (5)–(7), divide by $j$ and send $j$ to infinity with the original recurrence and relation fixed. The term involving $`h(V_P)`$ vanishes, giving (1).
