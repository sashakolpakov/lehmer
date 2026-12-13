# Bounded binary doubling recovers the minimal polynomial

Let $`\alpha\ne0`$ be algebraic with primitive integral minimal polynomial $`P`$ of degree $`d`$ and coefficient height $`h=\max_j|P_j|`$. On the powers $`1,\alpha,\ldots,\alpha^{n-1}`$ form the binary subset sums $`A_n`$ and their doubling ratio $`D_n=|A_n+A_n|/|A_n|`$. Let $`G_n`$ be the greatest common divisor over $`\mathbb Q`$ of the polynomials

```math
       F=\sum_{j=0}^{n-1} f_j X^j,\qquad
       f_j\in\{-2,-1,0,1,2\},\qquad F(\alpha)=0 .
```

Use $`G_n=0`$ when zero is the only relation, and normalize every nonzero gcd to be primitive with positive leading coefficient, as for $`P`$. Then

```math
       1+\left\lfloor\frac{n}{d+1}\right\rfloor
              > D_n^{\,h+1}
       \quad\Longrightarrow\quad G_n=P.                      \tag{1}
```

Consequently, bounded doubling on any unbounded sequence of lengths recovers $`P`$ at a finite length $`n_0`$. For **every** $`n\ge2n_0`$ the coefficient vectors of the displayed relations span all rational multiples of $`P`$ of degree less than $`n`$, a space of dimension $`n-d`$.

## Counting the kernel of evaluation

Work in $`V=\mathbb Q[X]/(G_n)`$, including $`V=\mathbb Q[X]`$ when $`G_n=0`$. Evaluation at $`\alpha`$ is well defined. Let $`B`$ be the binary sums of the first $`n`$ powers of $`X`$ in $`V`$. Evaluation maps $`B`$ and $`2B=B+B`$ bijectively onto $`A_n`$ and $`2A_n`$. Indeed, the difference of two representatives of elements in $`2B`$ has coefficients of absolute value at most two. If its evaluation is zero, it is one of the defining relations of $`G_n`$. In particular $`|2B|=D_n|B|`$.

Suppose $`G_n\ne P`$. If $`G_n\ne0`$, it is a proper multiple of $`P`$ and has nonzero constant term. To see the latter, strip all initial zero coefficients from any nonzero relation. The resulting polynomial is another relation of length at most $`n`$ because $`\alpha\ne0`$. Thus $`X^aP`$ is nonzero in $`V`$ for every $`a\ge0`$. This holds also when $`G_n=0`$.

Put $`m=\lfloor n/(d+1)\rfloor`$ and take the $`m`$ polynomials $`X^{i(d+1)}P`$ for $`0\le i<m`$. Their coefficient intervals are disjoint. Their subset sums in $`V`$ form a set $`U`$ with at least $`m+1`$ elements: adjoining a nonzero vector to a subset-sum list increases its support by at least one, since a finite nonempty subset of a rational vector space cannot be invariant under translation by that vector. Every element of $`U`$ evaluates to zero. Distinct elements of $`B`$ have different evaluations, so $`|B+U|=|B|\,|U|`$.

On each coefficient site in a block, the contribution from $`U`$ is either zero or the fixed coefficient $`P_j`$. Translate that coordinate by $`\max(0,-P_j)`$, and leave unused sites alone. Every resulting word from $`B+U`$ has digits between zero and $`h+1`$, so it is a sum of $`h+1`$ binary words, by distributing its digits coordinatewise. Plünnecke's inequality $`|kB|\le D_n^k|B|`$ now gives (1). [Petridis, *Plünnecke's inequality*](https://arxiv.org/abs/1101.2532).

## Recovering the whole relation space on finite windows

Suppose $`G_{n_0}=P`$. Write the nonzero relations in that window as $`P Q_i`$, with $`\gcd_i Q_i=1`$, and put $`e=\max_i\deg Q_i`$. If $`e=0`$, shifts of one such relation already span every multiple of $`P`$ that fits. Otherwise take one $`u=Q_i`$ of degree $`e`$. Choose a rational linear combination $`v`$ of the $`Q_i`$ coprime to $`u`$. For each irreducible factor of $`u`$, divisibility by that factor excludes a proper linear subspace of the coefficients of the combination.

Fix $`n\ge d+2e`$ and $`\deg(PY)<n`$. Solve $`b v\equiv Y\pmod u`$ with $`\deg b<e`$, and put $`a=(Y-bv)/u`$. In $`P Y=a(Pu)+b(Pv)`$ the first product, when nonzero, has degree at most $`\max(\deg(PY),d+2e-1)<n`$. In the second, **each** product $`b(PQ_i)`$ has degree at most $`d+2e-1`$. Expanding $`a,b`$ into monomials thus writes $`PY`$ as a rational linear combination of shifts of boxed relations, all inside the prescribed window. Every such shift is itself a boxed relation. Since $`e\le n_0-1-d`$, the claimed $`2n_0`$ bound follows.

In particular, real Freiman homomorphisms on the native binary support, modulo constants, have dimension exactly $`d`$ for those lengths. The cube parallelograms make each such function linear in the bits, and the order-two relations on the bits are exactly the boxed rows above. For the small Salem numbers with $`\beta^3<2`$, the binary support lower bound and the embedding-box upper bound for digits $`0,1,2`$ give bounded doubling with constants depending on $`\beta`$. Hence every such $`\beta`$ has this finite-window conclusion regardless of the coefficient height of its minimal polynomial. [The binary support estimates](how-many-binary-subset-sums-does-a-small-salem-number-have.md). [The sharp prime-field cutoff and its marked mode](the-half-eigenspace-of-the-binary-subset-sum-link.md).

The finite-window argument can be checked on a cubic of coefficient height three. The polynomial $`P=X^3+3X^2+2X+1`$ is irreducible by the rational root test. At length five the only nonzero boxed relations are $`\pm(1-X)P`$. Indeed the coefficients of $`(a+bX)P`$ are $`a,2a+b,3a+2b,a+3b,b`$, which fit only for $`(a,b)=\pm(1,-1)`$ or zero. At length six both $`(1-X)P`$ and $`(1-X+X^2)P`$ fit. Their cofactors and $`X(1-X)`$ span the polynomials of degree at most two, so shifts of these relations span every native relation for all lengths at least six.

## The degree cost of doubling

For a finite list of real vectors the number of distinct subset sums is at least the number of linearly independent subsets of labelled indices, including the empty set. Delete one nonzero vector $`v`$. Adding it back gains at least one point in every nonempty fiber over the quotient by $`\mathbb Rv`$. By induction the number of quotient subset sums bounds its independent subsets, precisely those extending to independent subsets containing the deleted index. Zero vectors can be discarded.

Suppose the list contains disjoint independent blocks of sizes $`b_i`$, with each entry of block $`i`$ available in $`q_i`$ labelled copies. Then the number of sums is at least

```math
         \prod_{j=1}^{\max b_i}
              \left(1+\sum_{i:\,b_i\ge j}q_i\right).                \tag{2}
```

Take a smallest block of size $`b`$ and multiplicity $`q`$. Selecting $`j`$ distinct entries there, each in one copy, has $`\binom bj q^j`$ possibilities. Quotienting by their span leaves an independent subblock of size at least $`b_i-j`$ in every other block. Induct on the number of blocks. This removes the first $`j`$ factors of the product for the other blocks, whose first $`b`$ factors have the same value $`a=1+\sum_{i:\,\text{other}}q_i`$. Summing over $`j`$ replaces $`a^b`$ by $`(a+q)^b`$. The one-block case is the binomial theorem. Equality holds when block $`i`$ consists of the first $`b_i`$ members of one common basis.

Write $`n=kd+t`$, $`0\le t<d`$. The consecutive blocks of $`d`$ powers are bases and the final $`t`$ powers are independent. Thus for any positive integer $`q`$,

```math
       |qA_n|\ \ge\ (1+qk)^{d-t}(1+q(k+1))^t .                    \tag{3}
```

For $`d`$ a power of two and $`P=X^d+1`$, consecutive blocks differ only by a sign and (3) is exact. More generally (3) holds for the formal powers modulo any degree-$`d`$ rational polynomial with nonzero constant term. If every width-$`n`$ modular quinary return is divisible by that polynomial, distinct ternary words modulo the polynomial remain distinct in the prime field. Hence the right side of (3) with $`q=2`$ is at most $`p`$. In particular a marked lift whose minimal recurrence has degree $`d`$ gives this bound on the first $`n-d+1`$ sites via consecutive shifts, and gives $`3^d\le p`$ if $`n-d+1\ge d`$. [The marked recurrence argument](the-half-eigenspace-of-the-binary-subset-sum-link.md).

For a ratio bound, let $`A`$ be a binary subset-sum support generated by $`a_1,\ldots,a_N`$ in an arbitrary abelian group $`J`$. Let $`V`$ be the rational vector space on the labelled sites modulo the rational span of all true quinary return rows, and $`r=\dim V`$. Lift each bit column to $`(a_j,[e_j])\in J\times V`$. The resulting binary support $`B`$ and $`2B`$ project bijectively to $`A`$ and $`2A`$: every equality downstairs gives a return row, and the original coordinate separates distinct native values even in the presence of torsion.

Choose $`r>0`$ bit columns with independent rational projections. Their subset-sum cube $`C`$ lies in a free subgroup $`\Gamma`$ with those columns as basis. Write $`B=C+T`$ using the other sites. For any finite nonempty $`U,V'`$ in the product group,

```math
       |U+V'+C|^{1/r}\ge |U|^{1/r}+|V'|^{1/r}.                     \tag{4}
```

For a single pair of $`\Gamma`$-cosets, identify coordinates with $`\mathbb Z^r`$ and thicken each set by $`[0,1)^r`$. Their sum lies in the discrete sum plus $`C+[0,1)^r`$, so the Brunn–Minkowski inequality proves (4) on this pair. Let $`u,v`$ be the respective largest coset sizes. Adding one largest $`V'`$-coset to every $`U`$-coset yields distinct cosets and a total of at least $`(1+(v/u)^{1/r})^r|U|`$ points after adding $`C`$. Interchange the sets for a second bound. At least one gives (4), according as $`v/u`$ is at least or at most $`|V'|/|U|`$.

Take $`U=B,V'=T`$ and use $`|T|\ge |B|/2^r`$. This proves the sharp estimate

```math
                   \frac{|2A|}{|A|}\ge(3/2)^r .                    \tag{5}
```

The independent binary cube attains equality, and $`r=0`$ gives the trivial bound. For native powers $`r\ge d`$ whenever $`n\ge d`$. Consequently the sufficient test (1) itself requires $`1+\lfloor n/(d+1)\rfloor>(3/2)^{d(h+1)}`$, regardless of how small the Mahler measure is.
