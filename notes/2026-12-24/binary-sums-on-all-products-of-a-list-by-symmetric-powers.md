# Binary sums on all products of a list by symmetric powers

## A finite inequality in a prime field

For a nonempty list $`z=(z_1,\ldots,z_m)`$ of nonzero residues in a prime field, write

~~~math
        S(z)=\ln\left|\sum_{i=1}^m\{0,z_i\}\right|,\qquad
        \Lambda_z=\left\{v\in\mathbb Z^m:\sum_i v_i z_i=0
                                                 \pmod p\right\}.
~~~

Repetitions have separate bits. Write $z^{(k)}$ for the list of all products of $k\ge1$ entries with repetition in **unordered** index multisets. There are $`N_m=\binom{m+k-1}k`$ positions. Put $c=\ln\sqrt2$ and

~~~math
          C=\min_{M\subseteq\Lambda_z}
                  \left\{\ln\det M+c(m-\mathop{\mathrm{rank}} M)\right\}.
~~~

Use covolumes in the real span. Then $S(z)/2\le C\le48 S(z)$ by the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group). The upper bound for $C$ holds even with $S(z)$ replaced by minus the log largest atom.

**Theorem.** If $`C<\ln p`$, let $r$ be the codimension of any minimizing lattice and $h=C-cr$. Then $r\ge1$ and

~~~math
 \boxed{\displaystyle
       S(z^{(k)})\le N_r\left(\ln 2+\frac{2kh}{r}
                 +\ln(k!)\right).}
                                                                     \tag{1}
~~~

The estimate applies to any sublist and to an arbitrary permutation of the positions. If we only keep products with no repeated index, $\ln(k!)$ may be replaced by $`\min\{\ln(k!),k(k-1)/(r+1)\}`$. In particular it controls the ordinary binary count at exponents in $kA$ using one count at $A$, by taking $`z=(x^a)_{a\in A}`$. One may keep multiplicities up to the number of unordered representations.

There is a useful version with just counts. For any $z$ and $k\ge2$, if $`C<\ln p`$, then

~~~math
          S(z^{(k)})\le (4k^2)\binom{\lfloor C/c\rfloor+k-1}{k}.
                                                                     \tag{2}
~~~

Indeed $`N_r/r`$ is nondecreasing and $h\le C$. For example if $`S(z^{(k)})\ge \delta N_m`$ for fixed $\delta>0$, $k\to\infty$ and $k=o(m)$, then $C\ge (1-o(1))cm$ or $C\ge\ln p$. The ratio of binomial coefficients with $\lfloor C/c\rfloor\le(1-\epsilon)m$ is at most $(1-\epsilon/2)^k$ eventually. Hence $S(z)\gg\min(m,\ln p)$ in this situation. Applying a test to the list of consecutive powers requires care. Their products have many repeated entries, so such a lower bound on the product list cannot be presumed.

## Exterior volumes of symmetric powers

Let $B$ be an $m$ by $r$ matrix of full column rank. For an increasing multiset of row indices with multiplicities $`a=(a_i)`$ of total $k$, form the row of coefficients of

~~~math
                 \prod_i\left(\sum_{j=1}^r B_{ij}Y_j\right)^{a_i}
~~~

in the ordinary monomials $Y^\delta$ of degree $k$. Denote the resulting $`N_m`$ by $`N_r`$ matrix by $D$. Write $\mathrm{vol}(B)$ for the Euclidean norm of the vector of maximal minors. For complex entries the Hermitian norm is meant. We claim

~~~math
 \ln\mathrm{vol}(D)\le
       \frac{k N_r}{r}\ln\mathrm{vol}(B)
          +\frac{N_r}2\ln(k!).
                                                                     \tag{3}
~~~

Set $`w_a=k!/\prod_i a_i!`$. In the orthonormal monomial coordinates, the symmetric tensor matrix is $`\mathop{\mathrm{diag}}(\sqrt{w_a})D\mathop{\mathrm{diag}}(1/\sqrt{w_\delta})`$, by collecting equal terms in the ordered tensor power. Its singular values are the unordered products of singular values of $B$, by singular value decomposition. Their product is $`\mathrm{vol}(B)^{kN_r/r}`$ by symmetry. Returning to $D$ multiplies each maximal minor by $`\prod_\delta\sqrt{w_\delta}/\prod_{a\ {\rm selected}}\sqrt{w_a}`$.

This multiplier is at most $`(k!)^{N_r/2}`$, proving (3).

A second matrix gives the sharper result for products with no repeated index. For every row $a$ set $`d_a=\prod_i a_i!`$, and define $`D'=\mathop{\mathrm{diag}}(1/d_a)D\mathop{\mathrm{diag}}(d_\delta)`$. Its entries are integral when $B$ is integral. Indeed for a nonnegative array $`(n_{ij})`$ with row and column sums $a,\delta$, the corresponding coefficient is $`\prod_j\delta_j!/\prod_{ij} n_{ij}!`$. In terms of the orthonormal matrix, each minor of $D'$ has multiplier $`\prod_\delta\sqrt{d_\delta}/\prod_{a\ {\rm selected}}\sqrt{d_a}`$. Thus in (3) for $D'$ we can replace $\ln(k!)$ by

~~~math
       \frac1{N_r}\sum_{|\delta|=k}\ln d_\delta
            \le\frac1{N_r}\sum_{|\delta|=k}\sum_j\binom{\delta_j}2
            =\frac{k(k-1)}{r+1}.                                      \tag{4}
~~~

The identity follows by taking the coefficient of $t^k$ in $rt^2/(1-t)^{r+2}$. On the rows with distinct indices $D$ and $D'$ have the same rational column space.

### No factorial loss at order two

For $k=2$, the final $\ln(k!)$ in (1) and (3) can be removed even with the squares included. By factoring $B=QR$ with $Q$ isometric and $R$ square invertible, it suffices to show $\mathrm{vol}(D(Q))\le1$. Indeed on square matrices the determinant modulus of the ordinary monomial substitution is the same as for the orthonormal one, and substitution respects composition.

Let $\Phi$ be the orthonormal symmetric square of $Q$, an isometry. Let $P$ select its rows indexed by repeated pairs. The row weights are one on repeated pairs and two elsewhere, with the same rule on the columns. Thus

~~~math
       \mathrm{vol}(D(Q))^2
          =2^{-r}\det(I+\Phi^*P^*P\Phi)
          =2^{-r}\det(I+P\Phi\Phi^*P^*).
~~~

The diagonal entries inside the last determinant are $`1+p_i^2`$, where $`p_i=\sum_j|Q_{ij}|^2`$ by the squared norm of the corresponding pure tensor. We have $`0\le p_i\le1`$ and $`\sum_i p_i=r`$. The function $\ln(1+t^2)$ is convex on $[0,1]$, so $`\ln(1+p_i^2)\le p_i\ln2`$. Hadamard's inequality gives the result.

## Applying the volume inequality at the prime

Any minimizing lattice $M$ is saturated in $`\Lambda_z`$. Its saturation in $\mathbb Z^m$ has index in the sense $`[M_{\rm sat}:M]`$ equal to one or $p$, by mapping into the prime cycle. The latter is impossible since $`\det M\le e^C<p`$. This also rules out $r=0$. Let $B$ be a column basis of the integral orthogonal complement of $M$. Its volume equals $\det M=e^h$ by complementary primitive minors. Reduction modulo $p$ of this basis spans the nullspace of $M$ because both lattices are primitive and the ranks are complementary. In particular $z=Bv\bmod p$ for some $v$.

Now $z^{(k)}$ is a linear combination modulo $p$ of the columns of $D$, using the monomials in $v$. All integral vectors orthogonal to those columns give relations. This lattice has codimension $`N_r`$ and determinant at most $\mathrm{vol}(D)$, by saturating the column lattice before taking its orthogonal complement. Applying the binary comparison proves (1).

For distinct-index products project the column spaces onto the indicated coordinates. The cost of a rational subspace measured by log covolume of its primitive lattice cannot increase under coordinate projection. Indeed take an integral basis matrix of the source and complete any independent row basis of its projection to a basis of rows of the source by fixed extra rows. The maximal minors of the projection in basis coordinates are proportional to the source minors using those fixed rows. The integral list of such minors divided by its gcd gives the primitive coordinates of the projected space, so its norm cannot increase. Apply this to $D'$ using (4). Every integral relation orthogonal to that projection is also orthogonal to the corresponding rows of $D$ over the integers. Thus it annihilates the desired product list modulo $p$ even when $p\le k$. This proves the refinement.

## From labels to an ordinary word

Take exponents $A\subseteq\mathbb Z$ of size $m$, and suppose $[0,n)$ is covered by $`B_0`$ translates of the sumset $kA$. Let $`S_A`$ be the log count of binary sums at the powers indexed by $A$ and $`S_n`$ the count in logs for $[0,n)$. Then

~~~math
      \boxed{\displaystyle
       S_A\ge\frac1{48}\min\left\{\ln p,
        \ c\left(\left(\frac{k!\,S_n}{4k^2 B_0}\right)^{1/k}-k+1\right)
                                   \right\}.}                          \tag{5}
~~~

Indeed split the interval among the translates, use one representation of each assigned exponent, and multiply their count bounds. This gives $`S_n\le B_0 S(z^{(k)})`$ since translation only rescales a sumset. Apply (2) and $\binom{r+k-1}k\le(r+k-1)^k/k!$ when $`C<\ln p`$. For $k=1$ the same coarse estimate follows directly. There is no assumption on the order of $x$ in (5).

## An application to the residue classes of powers

Let $\alpha$ be a nontorsion algebraic unit of log measure $H$, let $q\ge2$ and put $\beta=\alpha^q$. Take a set $A$ of $m\ge1$ residues modulo $q$ and a finite **set** of nonnegative positions in those rows. At price $u>0$ minimize log covolume plus $u$ times codimension over sublattices of the integer relations among these powers of $\alpha$. Group each vector of the minimizer by residue as a row of polynomials in $T$, a shift by $q$. Let $m-r$ be their rank over $\mathbb Q(T)$.

When $`(m-r)u<\ln M(\beta)`$ we have $r\ge1$ and

~~~math
 \boxed{\displaystyle
           H\left(|2A\bmod q|-\binom{r+1}2\right)
                            \le(r+1)(m-r)u .}                          \tag{6}
~~~

This is a direct bound in terms of the size of the sumset. It does not charge for a family of translates covering missing labels. It also allows an index drop at $\beta$.

Indeed the [formal module estimate (5)](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#the-cost-of-a-common-system-of-polynomial-relations) gives a relation space whose primitive height is at most $(m-r)u$ and whose specialization at $\beta$ still consists of relations. As in the [polynomial completion proof](the-cost-of-completing-a-polynomial-kernel-by-shifted-relations.md#the-volume-of-a-saturated-polynomial-space), that estimate works at any positive price. There is no rank drop of the displayed module basis at $\beta$ since a common factor vanishing there costs at least $\ln M(\beta)$. Use the height convention of the [specialization estimate](expressing-one-more-residue-class-by-several-translated-relations.md#height-and-specialization), the circle mean of the log norm of primitive polynomial exterior coordinates.

The bilinear orthogonal complement $W$ has rank $r$ and the same height by complementary minors. Its specialization contains $`(\alpha^a)_{a\in A}`$ after scalar extension, so $r>0$. Take an integral polynomial column matrix spanning $W$, of full column rank at every complex input, by using a basis of the saturated polynomial module and clearing constant denominators. Its symmetric square has height at most $(r+1)h(W)$ by the quadratic inequality above. Indeed the content of its maximal minors is divisible by the $(r+1)$-st power of the original content by the [Gauss valuation argument](symmetric-powers-of-the-relations-between-residue-classes.md#completing-the-matrix-before-estimating-its-volume). At each prime take Smith form over the valuation ring. Products in unordered pairs of the invariant factors include each original factor $r+1$ times in total.

Keep one product coordinate per residue $b$ of $2A$. For the chosen representatives with sum $b+\nu q$ multiply that coordinate by $T^{-\nu}$. This preserves height, and coordinate projection cannot increase it, by the same fixed extra rows argument used above applied to primitive polynomial minors. Removing a common integral polynomial costs nonnegative log measure. The projection has rank at most $\binom{r+1}2$ and its specialization contains $`(\alpha^b)_b`$. Even if the projected generators lose rank there, they still specialize into the space defined by the primitive minors. To see this write them in basis coordinates at a primitive minor nonzero at $\beta$, in which the basis normalized to the identity on the chosen coordinates is regular there. Its orthogonal complement consequently specializes to relations, so its height is at least $H$ times its dimension by the [height lower bound (3)](expressing-one-more-residue-class-by-several-translated-relations.md#height-and-specialization). This proves (6).
