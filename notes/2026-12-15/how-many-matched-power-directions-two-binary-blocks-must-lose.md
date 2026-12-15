# Subset sums of two blocks of powers with matching reductions modulo two

Let $`\alpha`$ be an algebraic unit of degree $`d`$ that is not a root of unity. Write $`T`$ for multiplication by $`\alpha`$ in the basis $`1,\alpha,\ldots,\alpha^{d-1}`$. For an integer $`m\ge d`$ take the $`2d`$ positions with exponents $`0,\ldots,d-1`$ and $`m,\ldots,m+d-1`$. If $`T^m`$ reduces to a permutation matrix modulo two, the number $`Y`$ of distinct binary subset sums satisfies

~~~math
Y\ \ge\ 3^d\left(\frac{4\,2^{5/4}}9\right)^{d/24}.
~~~

The parenthetical factor exceeds one since $`4^4 2^5>9^4`$. The two blocks are consecutive at $`m=d`$, where a sufficient condition is that the minimal polynomial reduce to $`X^d+1`$ modulo two. Every unit admits arbitrarily large strides satisfying the permutation condition since $`T`$ reduces to an invertible matrix over the two-element field. For strides comparable to $`d`$ this gives a bound on the exponential growth per position in the full interval. Arbitrarily sparse admissible strides alone yield no uniform rate on the full interval.

The earlier unconditional bound for two blocks is $`3^d(3/2)^{d/216}`$. The sign average here strengthens the factor on the indicated class. The rank argument below permits arbitrary zero matches. [Unconditional two-block bound and full-matching rank estimate](../../research/lehmer-mahler-measure/why-two-adjacent-power-bases-exceed-three-to-the-degree.md)

## Rank after matching the columns

For every rational $`d`$-by-$`d`$ matrix $`A`$ with at most one nonzero entry per row and per column,

~~~math
r=\mathop{\mathrm{rank}}_{\mathbb Q}(T^m-A)>\frac d8.
~~~

Extend the matching to a permutation $`\pi`$ of $`0,\ldots,d-1`$, writing $`Ae_i=a_i e_{\pi(i)}`$ with possibly zero rational scalars. In the number field the error columns are $`w_i=\alpha^{m+i}-a_i\alpha^{\pi(i)}`$. They are all nonzero. Otherwise a strictly positive power of $`\alpha`$ would be a rational unit, hence $`1`$ or $`-1`$. Write $`U`$ for their rational span.

Give sites with $`a_i=0`$ one common label. At the other sites take the label $`(a_i,\pi(i)-i)`$. Within a label every $`w_i`$ is $`\alpha^i`$ times the same nonzero field element. The sites of one label give linearly independent errors, so each label occurs at most $`r`$ times.

For $`1\le h<d`$, look at $`0\le i<d-h`$ with $`\pi(i)+h<d`$. There are at least $`d-2h`$ such indices. Each difference

~~~math
w_{i+h}-\alpha^h w_i=a_i\alpha^{\pi(i)+h}-a_{i+h}\alpha^{\pi(i+h)}
~~~

lies in $`U+\alpha^h U`$, a space of dimension at most $`2r`$. In the power basis, each row of the difference matrix occurs in at most two columns, since each displayed exponent list is injective on these indices. Take a basis of its row space from the rows of this matrix. Every nonzero column meets a basis row, so at most $`4r`$ columns are nonzero. A zero column gives equal labels at $`i`$ and $`i+h`$ by independence of the basis. There are at least $`d-2h-4r`$ equal-label pairs at distance $`h`$.

There are at most $`d(r-1)/2`$ equal-label pairs in total. If $`d>2r`$, sum the lower bounds over $`1\le h\le2r`$. This gives

~~~math
2rd-12r^2-2r\ \le\ \frac{d(r-1)}2,\qquad
d\ \le\ \frac{24r^2+4r}{3r+1}<8r.
~~~

When $`d\le2r`$ the strict bound $`d<8r`$ already holds. Thus an upper bound on the matching error rank cuts off the degree explicitly, without any reduction modulo two.

For reciprocal minimal polynomials a simple matching has rank exactly $`d/2`$. The reversal $`J e_i=e_{d-1-i}`$ acts in the field as $`v\mapsto\alpha^{d-1}\iota(v)`$ for the involution $`\iota(\alpha)=\alpha^{-1}`$. Writing $`\delta=\alpha^{m-d+1}`$, the kernel of $`T^m-J`$ consists of the solutions of $`\iota(v)=\delta v`$. The nonzero solution $`1+\delta^{-1}`$ generates this kernel over the fixed field, which has degree $`d/2`$.

## A minor on disjoint row and column sets

Permute the columns of $`T^m`$ so that the resulting integer matrix $`C`$ reduces to the identity modulo two. For now only the rank bound is needed. Every rational diagonal $`D`$ gives $`\mathop{\mathrm{rank}}(C-D)>d/8`$, by undoing the column permutation.

Let $`k`$ be the largest size of an invertible minor $`C_{R,J}`$ with $`R\cap J`$ empty. Write $`B=C_{*,J}(C_{R,J})^{-1}C_{R,*}`$, using $`B=0`$ when $`k=0`$. Then $`C-B`$ vanishes on the rows $`R`$ and the columns $`J`$. For distinct $`i,j`$ outside $`R\cup J`$, append row $`i`$ and column $`j`$ to the chosen minor. The enlarged minor is singular by maximality. Its Schur complement says $`(C-B)_{ij}=0`$. Subtract a diagonal $`D`$ agreeing with $`C-B`$ on the diagonal outside $`R\cup J`$ and zero elsewhere. The matrix $`C-B-D`$ is supported on rows $`J`$ and columns $`R`$, so has rank at most $`2k`$. Since $`B`$ has rank at most $`k`$, the earlier lower bound gives $`k>d/24`$.

## Averaging the binary classes

In power-basis coordinates the endpoints are $`y=u+Cv`$ with $`u,v\in\{0,1\}^d`$. Partition the pairs by $`u+v`$ modulo two. Each class contributes a translate of $`(C-D)\{0,1\}^d`$, for a diagonal sign matrix $`D`$. A coordinate of odd parity gives $`u_i=1-v_i`$ and sign $`+1`$, while even parity gives $`u_i=v_i`$ and sign $`-1`$. Endpoints from different classes have different reductions modulo two. Taking binary sums on independent columns gives

~~~math
Y\ \ge\ \sum_{D}2^{\mathop{\mathrm{rank}}(C-D)}.
~~~

Choose the diagonal signs independently and uniformly. On the principal square $`R\cup J`$, pivot on $`L=C_{R,J}`$. The resulting rank is $`k+\mathop{\mathrm{rank}} F`$, where

~~~math
F=C_{J,R}-(C_{J,J}-D_J)L^{-1}(C_{R,R}-D_R).
~~~

Flip simultaneously all signs in $`D_J`$, all in $`D_R`$, or both. The alternating sum of these four matrices $`F`$ equals $`-4D_J L^{-1}D_R`$, of rank $`k`$. Rank subadditivity and sign symmetry imply $`\mathbb E\mathop{\mathrm{rank}}F\ge k/4`$. Convexity then bounds the expected value of two to the rank of the principal square below by $`2^{5k/4}`$.

Now adjoin each remaining diagonal site, one row and its matching column. Conditional on the previous square having rank $`s`$, choose a nonsingular minor of order $`s`$. Appending the new site to this minor gives a determinant affine in the fresh sign with nonzero linear coefficient. At least one sign raises the rank, and both preserve the old minor. The conditional expectation of two to the new rank is at least $`3\cdot2^s/2`$. Iteration gives

~~~math
\sum_D 2^{\mathop{\mathrm{rank}}(C-D)}
\ \ge\ 2^d(3/2)^{d-2k}2^{5k/4}
=3^d\left(\frac{4\,2^{5/4}}9\right)^k .
~~~

The same proof quantifies the effect of parity defects. For any column permutation, let $`t`$ be the rank of $`C-I`$ over the two-element field. An endpoint can occur in at most $`2^t`$ of the classes since $`y\equiv u+v+(C-I)v`$ modulo two. The last bound divided by $`2^t`$ therefore still holds. A general bound strong enough for the remaining degree tail would have to account for larger parity defects or for many successive blocks.

## A uniform measure gap for a small rank defect modulo two

Fix $`C_0\ge1`$ and $`0\le\rho<1/8`$. Suppose that for some $`d\le m\le C_0d`$ and some permutation matrix $`\Pi`$,

~~~math
t=\mathop{\mathrm{rank}}_{\mathbb F_2}(T^m-\Pi)\le\rho d,\qquad
b=\tfrac12(1-8\rho)(1-2\rho)>0.
~~~

For every integer $`j\ge0`$ with $`(j+1)b>1`$ the minimal polynomial satisfies

~~~math
\log M(P)\ \ge\ \frac{((j+1)b-1)\log2}{2^j(C_0+1)} .
~~~

For example $`t\le d/16`$ gives $`b=7/32`$ and $`j=5`$ gives $`5\log 2/[512(C_0+1)]`$. These bounds hold at every degree. Consequently a sequence with measures tending to one must, at all strides in this range, stay at rank distance at least $`(1/8-o(1))d`$ from every permutation modulo two.

This gives a degree-independent certificate for the original determinant test. Let $\Delta_j$ be the Gram determinant of the coefficient vectors of $P,XP,\ldots,X^{j-1}P$, with $\Delta_0=1$. At every $j\ge1$, $\Delta_j/\Delta_{j-1}\ge M(P)^2$. Indeed the ratio is the least squared coefficient norm of $PQ$ over monic real polynomials $Q$ of degree $j-1$, by orthogonal projection of the last row. The coefficient norm dominates Mahler measure by Jensen's inequality and Parseval, and $M(Q)\ge1$. Hence in the case $t\le d/16$ the ratio at $j=d^2$ is at least $2^{5/[256(C_0+1)]}$ for every degree. No upper bound on the ranks for arbitrary near-minimizing polynomials has been established. [Gram determinant formulation](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

Work in the algebra $`\mathbb F_2[X]/\overline P`$, with its ordered power basis. Write $`\pi`$ for the permutation and give site $`i`$ the displacement $`s_i=\pi(i)-i`$ as its label. The errors $`w_i=X^{m+i}-X^{\pi(i)}`$ have span of dimension $`t`$. The earlier difference-matrix and row-basis argument, which only used distinct basis exponents, still gives at least $`(d-2h-4t)_+`$ equal-label pairs at distance $`h`$, where $`z_+=\max(z,0)`$. Write $`D=d-4t>0`$, an integer. If $`c`$ is the largest label size, their total count satisfies

~~~math
\frac{d(c-1)}2\ \ge\ \sum_{h\ge1}(D-2h)_+\ \ge\ \frac{D(D-2)}4.
~~~

In particular $`c\ge D^2/(2d)+1-D/d\ge D^2/(2d)`$. On a label of size $`c`$ and displacement $`s`$, the errors equal $`X^{i+s}(X^{m-s}-1)`$. The $`c`$ powers $`X^{i+s}=X^{\pi(i)}`$ are independent. Their images under multiplication by the binomial span a space of dimension at most $`t`$. The dimension of its full multiplication kernel is $`e=\deg\gcd(\overline P,X^{m-s}-1)`$, including multiplicities. Indeed, after cancellation of the gcd, membership in the kernel is divisibility by the remaining cofactor of $`\overline P`$. Thus

~~~math
e\ \ge\ c-t\ \ge\ \tfrac d2(1-8t/d)(1-2t/d)\ \ge\ bd .
~~~

Put $`h=m-s`$, so $`1\le h<m+d`$. Over the integers factor $`T^{2^j h}-I`$ into $`T^h-I`$ and the $`j`$ commuting factors $`T^{2^i h}+I`$, for $`0\le i<j`$. Each factor, reduced modulo two, kills the $`e`$-dimensional kernel of $`T^h-I`$. Its nonzero integer determinant is divisible by $`2^e`$, by Smith normal form. Multiplication gives

~~~math
2^{(j+1)e}\ \le\ |\det(T^{2^j h}-I)|
\ \le\ 2^d M(P)^{2^j h}.
~~~

The last bound follows by multiplying the conjugate inequalities $`|z^v-1|\le2\max(1,|z|)^v`$. Taking logarithms and using $`h<(C_0+1)d`$ proves the gap. The input detected here is the minimum rank distance to a permutation, which one can compute from the single matrix over the two-element field. [Earlier measure bounds from a binomial gcd](../2026-12-14/shortening-odd-prime-power-periods-in-signed-relations.md)

For exact equality $`T^m=\Pi`$ modulo two, the column corresponding to $`1`$ already gives $`X^{m-\pi(0)}=1`$ throughout the residue algebra. Here $`e=d`$ at $`h=m-\pi(0)\le m`$. Taking $`j=1`$ gives the sharper bound $`M(P)\ge2^{d/(2m)}`$.

The same conclusion holds at any fixed auxiliary prime $`q`$, allowing an arbitrary nonzero scalar at every matched entry. With $`t`$ the rank defect over $`\mathbb F_q`$, use labels $`(a_i,\pi(i)-i)`$. The count gives a label $`(a,s)`$ for which multiplication by $`X^{m-s}-a`$ has nullity at least $`bd`$. Put $`u=(q-1)(m-s)`$, so that $`X^{m-s}-a`$ divides $`X^u-1`$ over $`\mathbb F_q`$. The factorization of $`T^{q^j u}-I`$ has first factor $`T^u-I`$ and $`j`$ geometric sums of $`q`$ powers. On $`\ker(T^u-I)\bmod q`$ each geometric sum acts by the scalar $`q=0`$. The same determinant argument gives

~~~math
\log M(P)\ \ge\ \frac{(j+1)b\log q-\log 2}{q^j(q-1)(C_0+1)}
~~~

whenever the numerator is positive. In particular at any finite list of fixed auxiliary primes, a small-measure sequence must be simultaneously far from all monomial matrices at every indicated stride.

For small $`b`$ a normalized Vandermonde determinant gives a stronger dependence on the defect. For each $`J\ge2`$, one also has

~~~math
\log M(P)\ \ge\ \frac{3}{(q-1)(C_0+1)(J+1)}
\left(b\log q-\frac{\log J}{J-1}\right)
~~~

when the expression is positive. To see this, set $`V_J(z)=\prod_{h=1}^{J-1}(z^h-1)^{J-h}`$. Its degree is $`E=J(J-1)(J+1)/6`$. On the unit circle its modulus equals that of the Vandermonde determinant on $`1,z,\ldots,z^{J-1}`$ and hence is at most $`J^{J/2}`$ by Hadamard's inequality. By the maximum modulus principle applied to this polynomial and its reciprocal, $`|V_J(z)|\le J^{J/2}\max(1,|z|)^E`$. Each factor $`T^{uh}-I`$ has determinant divisible by $`q^e`$ since $`T^u-I`$ has nullity at least $`e`$ modulo $`q`$. Consequently

~~~math
q^{eJ(J-1)/2}\ \le\ |\det V_J(T^u)|\ \le\ J^{dJ/2}M(P)^{uE}.
~~~

This proves the estimate. At any fixed $`q`$, taking $`J`$ of order $`\log(2/b)/b`$ with a sufficiently large implied constant gives a bound of order $`b^2/[(C_0+1)\log(2/b)]`$ as $`b`$ decreases to zero. [Binomial gcd and Vandermonde estimate at two](../2026-12-14/two-cyclic-resultants-bound-the-real-salem-pair.md)

At a prime $`p`$, let $`N=\lfloor\log_2\lceil\log_2 p\rceil\rfloor`$ and assume $`x`$ has multiplicative order at least $`\lceil\log_2 p\rceil`$. When some two binary words on the first $`N`$ powers of $`x`$ have equal sums, take a monic irreducible factor $`P`$ of their signed difference, after trimming an initial monomial, which vanishes at $`x`$ modulo $`p`$. For sufficiently large $`p`$ it defines a nontorsion unit with the same binary equality partition. If $`P`$ passes any of the positive gap tests above and $`H_0`$ is its stated lower bound on $`\log M(P)`$, at least

~~~math
\frac{0.67N}{\lceil(\log 23)/(2H_0)\rceil}
~~~

original sites have all of their binary sums distinct. This is linear in $`N`$ with fixed $`q,C_0,\rho`$. If the whole original prefix is collision free all $`N`$ sites work. The result follows by the signed-return selection inequality. [Short-width transfer and selection inequality](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)
