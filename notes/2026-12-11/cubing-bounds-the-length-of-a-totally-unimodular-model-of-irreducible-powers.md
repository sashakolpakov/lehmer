# Cubing bounds the length of a totally unimodular model for irreducible powers

Let $`\beta\ne0`$ be an algebraic number of degree $`d`$ which is not a root of unity. Suppose the columns $`v_0,\ldots,v_{n-1}`$ of an integer totally unimodular matrix have exactly the rational linear dependencies of $`1,\beta,\ldots,\beta^{n-1}`$. In other words, the maps sending the $`i`$th standard basis vector to $`v_i`$ and to $`\beta^i`$ have the same kernel over $`\mathbb Q`$. Then

```math
                 n-1<\tfrac92 d .
```

If $`\beta`$ has a real conjugate, the stronger bound $`n-1<3d`$ holds. The entries of a totally unimodular matrix may have either sign. No height or discriminant bound is required.

If these columns also faithfully encode the binary sums of a multiplier at a prime, their number of distinct sums is at least $`2^{\min(d,n)}`$, using the initial independent columns. In particular the support exceeds $`2^{2(n-1)/9}`$, or $`2^{(n-1)/3}`$ under the real-conjugate hypothesis. Irreducibility here concerns the *full* rational model. Merely having one noncyclotomic irreducible factor in a larger recurrence does not establish this hypothesis.

## A finite window detects a degree drop under cubing

Suppose $`n-1\ge3d`$. The first $`d`$ columns are independent over $`\mathbb Q`$. Choose a set of $`d`$ rows on which their determinant is nonzero, hence $`\pm1`$ by total unimodularity. These rows give coordinates on the entire rational column span. By Cramer's rule the expansion of any column in the initial column basis has entries in $`\{-1,0,1\}`$: each numerator is a minor of the original matrix up to sign, or is zero because of a repeated column. In particular the unique monic relation through $`v_d`$ is the monic minimal polynomial $`P`$ of $`\beta`$ and it has all coefficients in $`\{-1,0,1\}`$. Its nonzero constant coefficient is therefore a unit.

Identify the first $`d`$ columns with the integral power basis in $`\mathbb Z[X]/(P)`$. In these coordinates $`v_i`$ equals the coefficient vector of $`X^i\bmod P`$ for **every** $`i<n`$: this holds rationally by the dependency hypothesis, and both vectors are integral since $`P`$ is monic. This identification agrees with reduction modulo three. More explicitly, the selected row matrix on the basis is invertible over $`\mathbb Z`$; any new column equals the indicated integral combination on those rows and hence on every row. Any selected columns independent over $`\mathbb Q`$ stay independent modulo three because they have a nonzero minor of full column rank and every such minor is $`\pm1`$.

Suppose for contradiction that $`\beta^3`$ also has degree $`d`$. Then $`v_0,v_3,\ldots,v_{3(d-1)}`$ are independent. Adding $`v_{3d}`$ gives the monic minimal polynomial $`Q`$ of $`\beta^3`$ as the unique monic relation of degree $`d`$, again with all coefficients in $`\{-1,0,1\}`$ by Cramer's rule on a suitable basis minor. In the reduced coordinate ring,

```math
              P(X^3)=P(X)^3=0\qquad\text{in }\mathbb F_3[X]/(\bar P),
```

where the coefficients are read modulo three. Thus $`\bar P`$ is a monic degree-$`d`$ relation on the decimated columns. So is $`\bar Q`$. The first $`d`$ of those columns are still independent modulo three, hence $`\bar P=\bar Q`$. The integers $`-1,0,1`$ have distinct residues modulo three, which yields $`P=Q`$ over $`\mathbb Z`$. Cubing therefore maps every root of $`P`$ to a root of $`P`$, by field conjugation. All iterated cubes of $`\beta`$ belong to this finite set. Two coincide, forcing $`\beta`$ to be a root of unity. This proves that $`\deg(\beta^3)<d`$.

## How many successive drops can occur

Set $`K_j=\mathbb Q(\beta^{3^j})`$ and $`d_j=[K_j:\mathbb Q]`$. Each $`[K_j:K_{j+1}]`$ is at most three, since the generating element satisfies the corresponding cubic binomial over $`K_{j+1}`$. If the real-conjugate hypothesis holds, take that embedding throughout. A reducible cubic over the resulting real base has a root in that base, and the cubic binomial has exactly one real root. It must be $`\beta^{3^j}`$ in this embedding. Thus a strict drop always has factor three.

In general a strict drop has factor two or three. For each $`J\ge1`$, the roots of $`X^{3^J}-\beta^{3^J}`$ in its splitting field over $`K_J`$ have the form $`\beta\zeta^a`$, with $`\zeta`$ a primitive $`3^J`$th root of unity. The Galois action on root labels is faithful and has the form $`a\mapsto ba+c`$, with $`b`$ invertible modulo $`3^J`$. Its order therefore divides $`3^J\varphi(3^J)=2\cdot3^{2J-1}`$. The degree $`[K_0:K_J]`$ divides that same integer because the splitting field contains $`K_0`$. Consequently at most one strict drop by a factor of two can occur in the entire tower.

If the first $`j`$ transitions have all been strict, then $`3^j d_j\le3d/2`$ in general, and $`3^j d_j=d`$ with a real conjugate. Suppose $`n-1\ge9d/2`$ in general or $`n-1\ge3d`$ in the real case. At stride $`3^j`$ the original window contains sites up to exponent $`3^j\cdot3d_j`$. These strided columns are a totally unimodular submatrix, and their rational relations are precisely those of powers of the nontorsion number $`\beta^{3^j}`$. The previous argument forces another strict drop. Starting at $`j=0`$ gives infinitely many strict drops of positive integer degrees, which is impossible.

## A reducible cyclic model

If the full rational cyclic model instead has a monic annihilating polynomial $`P`$ of degree $`r`$, take the cyclic vector representing the constant one in $`\mathbb Q[X]/(P)`$. The same basis-minor argument applies to powers in this algebra. If their first $`3r+1`$ columns have a totally unimodular model and cubing preserves the cyclic dimension $`r`$, then the same two monic signed polynomials must coincide. Every nonzero complex root of $`P`$ is consequently a root of unity. This follows from closure of the full root set under cubing, even when $`P`$ has repeated factors.

A strict drop can merge several factors or their roots. Its ratio of dimensions need not be two or three when the algebra is reducible. Thus the field-degree step used above does not establish the same linear bound for every reducible cyclic model.

## A prime-sized loss in a general cyclic algebra

Suppose more generally that the full rational power model is $`R=\mathbb Q[X]/(P)`$ with cyclic vector $`1`$, that $`P`$ has degree $`r`$, and that it has at least one nonzero root which is not a root of unity. Let $`q`$ be an odd prime with $`qr\le n-1`$. The rational dimension $`r'`$ of the algebra generated by $`X^q`$ inside $`R`$ satisfies

```math
                      r-r'\ge q-2.
```

Indeed $`P`$ is monic with signed or zero coefficients by the same basis-minor argument. Let $`Q`$ be the monic minimal annihilating polynomial of $`X^q`$ in this finite algebra, of degree $`r'`$. The first $`r'`$ decimated columns form a primitive integer basis of their column lattice, and coefficients of every decimated column through exponent $`qr`$ in this basis are again in $`\{-1,0,1\}`$. Write the remainder of $`P(Z)`$ modulo $`Q(Z)`$ in this basis by setting $`Z=X^q`$. Frobenius modulo $`q`$ makes its coefficient vector zero in $`\mathbb F_q[X]/(\bar P)`$. The integral basis minor ensures that all the remainder coefficients are divisible by $`q`$. Their magnitudes are at most $`1+(r-r'+1)`$: the terms of degrees below $`r'`$ contribute at most one to each coordinate, and there are at most $`r-r'+1`$ later terms, each contributing at most one. If $`r-r'\le q-3`$, the remainder would vanish integrally. Then $`P(X^q)=0`$ in $`R`$, so $`P(Z)`$ divides $`P(Z^q)`$. Every complex root would have all its iterated $`q`$th powers in the finite root set. This contradicts the nontorsion root.

### A bounded excess over a nontorsion irreducible factor

Assume a nontorsion irreducible factor of $`P`$ has root $`\beta`$ and degree $`d`$; put $`c=r-d`$. Choose any odd prime $`q>c+2`$ and put

```math
                     B_q=(q/2)^{\lfloor\log_2(q-1)\rfloor}.
```

Then in every such totally unimodular model

```math
 n-1\lt q(1+c)B_q d .
```

If the factor has a real conjugate, one may replace $`B_q`$ by one. Thus bounded excess over a nontorsion factor suffices for a uniform positive exponential rate; with varying excess the bound has the displayed dependence.

For the proof, project the cyclic algebra onto $`\mathbb Q(\beta)`$ by evaluation at $`\beta`$. At stride $`q^j`$ the subalgebra generated by $`X^{q^j}`$ has dimension $`r_j`$ and maps onto the field generated by $`\beta^{q^j}`$ of degree $`d_j`$. Its kernel lies in the original kernel of dimension $`c`$, hence $`d_j\le r_j\le d_j+c`$. Whenever $`q^{j+1}r_j\le n-1`$, the reduced entries are a submatrix of the original totally unimodular model, and the prime-sized loss gives $`r_j-r_{j+1}\ge q-2>c`$. This forces $`d_{j+1}<d_j`$.

If the chosen embedding is real, a strict degree drop under a $`q`$th power has factor $`q`$. To see this let the real root be $`z`$, its relative degree $`e`$ over the real field containing $`z^q`$, and suppose $`1<e<q`$. The relative norm has the form $`z^e\zeta`$ where $`\zeta`$ is a $`q`$th root of unity, since every conjugate over that field is $`z`$ times such a root. Its being real forces $`\zeta=1`$ for odd $`q`$. Then both $`z^e`$ and $`z^q`$ belong to the base field, and Bézout puts $`z`$ there as well, a contradiction.

In general the affine Galois calculation with $`q^J`$ in place of $`3^J`$ bounds the product of all local degrees by divisibility into $`q^{2J-1}(q-1)`$. Every local degree below $`q`$ is coprime to $`q`$. The product of the strict factors below $`q`$ therefore divides $`q-1`$, and at most $`\lfloor\log_2(q-1)\rfloor`$ such factors occur. As long as all prior transitions have been strict this gives $`q^j d_j\le B_q d`$, with $`B_q=1`$ sufficient in the real case. Since $`r_j\le(1+c)d_j`$, the opposite of the claimed length bound would fund another drop at every stride, an impossibility.

## Arbitrary bounded integral minors

Let $`B\ge1`$ bound the magnitudes of every square minor of an integer representation with the same rational dependencies as the powers of a nontorsion algebraic number $`\beta`$ of degree $`d`$. For every real-conjugate source,

```math
                         B\ge (n-1)/(4d).
```

More explicitly, for integral $`\beta`$ take any odd prime $`q>2B`$. The bounds $`n-1<qd`$ in the real-conjugate case and $`n-1<q B_q d`$ in general hold with the same $`B_q`$ as above.

To check this, suppose enough strided columns are present. Their monic minimal polynomial is integral since any positive power of an algebraic integer is integral. Each coefficient is a ratio of two integer minors by Cramer's rule, with nonzero denominator and numerator of absolute value at most $`B`$. Hence those integer coefficients have magnitude at most $`B`$. The initial and decimated bases each have a nonzero maximal-column-rank minor of magnitude at most $`B<q`$, so both remain independent modulo $`q`$. The initial polynomial is monic and integral; consequently every native power expansion is integral, and the rational column equality to that expansion is already an integer-vector equality before reduction. At a degree plateau, the two monic relations thus agree modulo $`q`$ by Frobenius. As their coefficients lie between $`-B`$ and $`B`$, they agree exactly. The root-of-unity contradiction and prime-power field tower apply as before. Bertrand's postulate supplies an odd prime strictly between $`2B`$ and $`4B`$ when $`B`$ is the integer maximum minor, giving the stated real bound for algebraic integers.

There is a stronger obstruction whenever the primitive integer minimal polynomial $`F=\sum_{j=0}^d a_jX^j`$ has a nonunit extreme coefficient. For $`n\ge d`$,

```math
                 B\ \ge\ \max(|a_d|,|a_0|)^{\,n-d}.
```

Write $`L_m=\sum_{i=0}^m\mathbb Z\beta^i`$. For $`m\ge d`$ the index $`[L_m:L_{m-1}]`$ equals $`|a_d|`$. Indeed, an integral relation expressing $`b\beta^m`$ over the previous lattice is divisible in $`\mathbb Z[X]`$ by primitive $`F`$, by Gauss's lemma, hence $`a_d\mid b`$. The multiple $`X^{m-d}F`$ attains $`b=a_d`$. This gives index $`|a_d|^{n-d}`$ over the initial power basis. The equal rational dependencies identify these nested lattices isomorphically with the corresponding column lattices. Upon projection to any $`d`$ rows witnessing an initial nonzero determinant, this index is at most the magnitude of that determinant since the larger lattice still lies in $`\mathbb Z^d`$. Reversing the column list and dividing all powers by $`\beta^{n-1}`$ gives the bound with $`|a_0|`$. For a nonintegral source $`|a_d|\ge2`$, so the exponential bound implies the stated real linear bound as well. Widths $`n<d`$ already satisfy it from $`B\ge1`$.

## A rank budget across all primes

A further finite bound applies with arbitrarily many irreducible factors if $`P(0)\ne0`$. For each prime $`q`$ let $`r_q`$ be the cyclic dimension after taking $`q`$th powers in the rational algebra. Then

```math
 \sum_{q\ {\rm prime}} (r-r_q)\le \frac{r\ln r}{2\ln 2},
 \qquad
 \sum_{\substack{q\ {\rm odd\ prime}\\qr\le n-1}}(q-2)
                     \le \frac{r\ln r}{2\ln 2}.
```

The second bound assumes a non-torsion root and a totally unimodular model of the indicated window. In particular $`n\ll r^{3/2}\ln(2r)`$ as an elementary consequence of the rank losses and the prime number theorem.

To see the first inequality, give each distinct complex root $`\alpha`$ of multiplicity $`m_\alpha`$ the labels $`(\alpha,j)`$ for $`1\le j\le m_\alpha`$. Let $`X`$ be uniform on all $`r`$ labels. Under $`(\alpha,j)\mapsto(\alpha^q,j)`$ the image size is exactly $`r_q`$. Indeed, the local order of a zero at a nonzero root is preserved by the substitution $`Z\mapsto Z^q`$, whose derivative there is nonzero. Hence the multiplicity required over a common value $`\alpha^q`$ is the maximum of the multiplicities in its fiber. For a fiber of size $`k`$ use $`\ln k\ge2\ln2(1-1/k)`$ for integers $`k\ge1`$. Averaging shows that the entropy still unknown after observing the image is at least $`(2\ln2)(r-r_q)/r`$.

Classify roots according to whether their quotient is a root of unity. Within each class, choose a basepoint and record the quotient by that basepoint as a tuple of its prime-power-order components, taking one common finite cyclic group of roots of unity for all the classes. The observation $`(\alpha^q,j)`$ reveals the original class, its multiplicity level, and all the prime-power-order components apart from possibly the one at $`q`$. The sum over $`q`$ of the remaining conditional entropies is at most $`\ln r`$: in a chain-rule ordering, conditioning on all other primary coordinates gives no more entropy than conditioning only on earlier ones. This proves the rank budget. Combining with the prime-sized loss gives the second inequality. To read its asymptotic, put $`t=(n-1)/r`$. The sum of primes through $`t`$ is of order $`t^2/\ln t`$ for large $`t`$. Solving $`t^2/\ln t\ll r\ln(2r)`$ gives $`t\ll\sqrt r\ln(2r)`$. This sublinear-rank conclusion leaves the general linear-density question open.


## A difference test for nonnegative digit columns

Suppose the full cyclic model has $`0/1`$ columns, a monic integral annihilator $`P`$ of degree $`r`$ with the integral power coordinates above, and at least one nontorsion root. For any integer $`t\ge1`$ and any prime $`q`$,

```math
 q>\tfrac12\|(1-X^t)P\|_1
 \quad\Longrightarrow\quad n-1\lt q(r+t).
```

Here the norm means the sum of absolute coefficient values. For $`t=1`$ it measures variations of the ordered coefficient sequence, with zeros on both sides. This gives a linear bound independent of irreducibility when a shift $`t=O(r)`$ makes that variation bounded.

Indeed, write $`H=(1-X^t)P`$. Its positive coefficients sum to $`V=\|H\|_1/2`$, as do the absolute values of its negative coefficients. If the necessary sites are present, evaluating $`H(X^q)`$ at the matrix columns gives an integer vector reducing to zero modulo $`q`$ by Frobenius. Each coordinate of this vector is the sum of a selection of coefficients of $`H`$, since the columns are binary. It lies in $`[-V,V]`$, so it must vanish integrally when $`V<q`$. Thus $`P(Z)`$ divides $`(1-Z^{qt})P(Z^q)`$. Any nontorsion root and then all its iterated $`q`$th powers must be roots of $`P`$, contradicting finiteness.

The argument also permits any nonzero integral multiplier $`C(X)`$ with $`C(1)=0`$ and with all nonzero roots roots of unity, using the threshold $`\|CP\|_1/2`$ and span $`r+\deg C`$. For columns in $`\{-1,0,1\}`$ one may use the threshold $`\|CP\|_1`$.

## What prime faithfulness adds

Suppose the model is an integer totally unimodular matrix on the original marked powers in $`C_p`$. Assume binary words have the same matrix endpoint exactly when they have the same prime endpoint, and $`y\ne0`$. If the columns are dependent, let $`r`$ be the first index at which a column depends rationally on its predecessors (indices begin at zero). The monic relation $`P`$ here has signed or zero coefficients by the basis-minor argument. It reads zero at $`y`$ since its positive and negative positions are two binary words with the same matrix endpoint. Every shift with all positions still in the window reads zero as well and hence is a matrix relation by the reverse implication. These shifts give the rational cyclic model with annihilator $`P`$ throughout the window. Its degree is $`r`$ since the initial columns are independent. Also $`P(0)\ne0`$: otherwise the shorter ternary polynomial $`P(X)/X`$ would still read zero at $`y`$ and give a dependency among those initial columns. In the independent case $`r=n`$ and the binary support already has size $`2^n`$.

Put $`k=\lfloor n/r\rfloor`$. Any integer combination of at most $`k`$ original generators, counted with signs and repetitions, that vanishes in the prime group must vanish in the full rational cyclic model. To prove this, take $`k`$ disjoint consecutive blocks of $`r`$ sites. Each block is a basis over the rationals since multiplying by $`X`$ is invertible modulo $`P`$. Cramer's rule with a primitive minor expresses any original column using digits in $`\{-1,0,1\}`$ on any one block. This equality also preserves the prime reading: one can use the homomorphism from the full column lattice to $`C_p`$ obtained by evaluating the integral power coordinates modulo $`P`$ at $`y`$. Assign one summand in the integer combination to each of separate blocks. Their expressions then make a **single** ternary word, and prime faithfulness for its two binary parts yields the claim.

In particular, if a proper factor $`F\in\mathbb Z[X]`$ of $`P`$ satisfies $`F(y)=0`$ at the prime and $`\deg F<r`$, then

```math
                              n\lt r\|F\|_1.
```

Indeed, otherwise its signed coefficient sum would fit in the block allocation, forcing a relation of smaller degree in the rational cyclic model. This gives a linear bound with bounded coefficient cost of the actual reading factor even if the complementary factors have large total degree.

At $`n=\lfloor\log_2p\rfloor`$ and $`\mathrm{ord}_p(y)>p^{1/3}`$, some monic irreducible factor of $`P`$ vanishing at $`y`$ is noncyclotomic for every sufficiently large $`p`$. A cyclotomic factor of order $`m`$ would give $`y^m=1`$ and $`\varphi(m)\le r`$. The product formula gives $`\varphi(m)^2/m\ge1/2`$, so $`m\le2r^2\le2n^2<p^{1/3}`$ there. This contradiction explains how a reading factor can be selected in the high-order application.

