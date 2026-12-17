# A rank test for ordinary prime-cycle sums on long spans

Let $`x`$ have multiplicative order at least $`n=\lceil\log_2 p\rceil`$ in the prime field $`\mathbb F_p`$. Let $`Y_n(x)`$ count the ordinary binary subset sums of $`1,x,\ldots,x^{n-1}`$. On positions $`0,\ldots,h`$ choose any integer matrix $`U`$ with $`r\ge1`$ linearly independent rows over $`\mathbb Q`$. Define

~~~math
 K_z=(z^{|i-j|})_{0\le i,j\le h},\qquad
 G(z)=U K_z U^{\mathsf T},\qquad
 V=\sum_{|I|=r}|\det U_I|.
~~~

Here $`U_I`$ retains the columns indexed by $`I`$, and $`V\le\prod_i\|U_{i,*}\|_1`$ by expansion of the minors. For any positive stride $`b`$ put $`y=x^b`$ and let $`k_+,k_-`$ be the nullities of $`G(y),G(y^{-1})`$ over the prime field. No endpoint condition is imposed on the rows.

**Theorem.** For $`n\ge256`$, if $`g=\ln Y_n(x)/n\le1/55`$, one has

~~~math
 (k_++k_-)\ln p
 \le \frac{\ln p}{12}\big((r-1)\ln2+2\ln V\big)
       +\frac{3}{80}bh .                                                  \tag{1}
~~~

Moreover $`|k_+-k_-|\le2`$. If every row polynomial vanishes at $`y`$ then $`k_+=k_-`$ even if its value at $`y^{-1}`$ is unknown. On any sequence with $`g\to0`$ and $`k=k_++k_->0`$ there is the uniform estimate

~~~math
 g\max\left\{\frac{2bh}{kn},
       \frac{(r-1)\ln2+2\ln V}{k\ln(1/g)}\right\}\ge \ln2-o(1).          \tag{2}
~~~

In particular, for fixed $`\delta,C,L>0`$, a nullity $`k_+\ge\delta r`$ forces a uniform positive exponent whenever $`bh\le Crn`$ and $`V^{1/r}\le L`$. This permits spans of order $`rn`$ while counting subset sums at width $`n`$.

For an explicit graph example take any forest with $`r\ge64`$ edges on the given positions. Use one row $`e_i-e_j`$ per oriented edge. If $`bh\le rn/2`$ and $`G(y)`$ has nullity at least $`r/8`$, then $`Y_n(x)>e^{n/55}`$. Thus slow growth forces a rank bound simultaneously on every such forest. No assertion that one of the forests must lose this much rank is needed for the bound.

## A stable determinant of degree at most twice the span

For $`|z|<1`$ the Hermitian part of $`K_z`$ is positive definite. To see this, write $`z=\rho e^{i\phi}`$. At $`0\le\rho<1`$ the matrix $`K_\rho`$ is positive definite by integrating the modulus squared of a trigonometric polynomial against the strictly positive Poisson kernel $`(1-\rho^2)/|1-\rho e^{i\theta}|^2`$. The Hermitian part of $`K_z`$ is the average of the two unitary diagonal conjugates of $`K_\rho`$ with phases $`e^{\pm i j\phi}`$. Consequently the Hermitian part of $`G(z)`$ is positive definite by the real full row rank of $`U`$. The integer polynomial $`D(z)=\det G(z)`$ has no roots in the open unit disk. Its constant term is $`\det(UU^{\mathsf T})>0`$.

Each minor of $`K_z`$ of order $`r`$ has degree at most $`2h`$ and coefficient one-norm at most $`2^{r-1}`$. For ordered row and column indices $`i_a,j_a`$ write $`l_a=\min(i_a,j_a)`$ and $`s_a=\max(i_a,j_a)`$ for $`1\le a\le r`$. The minor is zero if any $`l_{a+1}\le s_a`$. Otherwise it is

~~~math
 z^{\sum_a(s_a-l_a)}\prod_{a=1}^{r-1}(1-z^{2(l_{a+1}-s_a)}).
~~~

Indeed factor $`z^{|i-j|}=z^{i+j}t^{\min(i,j)}`$ with $`t=z^{-2}`$. The matrix with entries $`t^{\min(i,j)}`$ is $`L\mathop{\mathrm{diag}}(1,t-1,\ldots,t^h-t^{h-1})L^{\mathsf T}`$, where $`L_{ij}=\mathbf1_{j\le i}`$. For a minor of $`L`$ at rows $`i_a`$ the Cauchy–Binet indices $`v_a`$ give determinant one precisely when $`0\le v_1\le i_1<v_2\le i_2<\cdots<v_r\le i_r`$, and zero otherwise. For both minors together the sums run over $`0\le v_1\le l_1`$ and $`s_a<v_{a+1}\le l_{a+1}`$. Each diagonal sum telescopes, giving the formula as a polynomial identity. Its degree is at most $`2(s_r-l_1)\le2h`$ by disjointness of the intervals. Applying Cauchy–Binet twice to $`G`$ now gives

~~~math
             \deg D\le2h,\qquad \|D\|_1\le2^{r-1}V^2 .                 \tag{3}
~~~

The degree bound is independent of the number of rows.

## Each lost dimension contributes a prime factor

If $`g\le1/55`$, the fixed-scale inverse theorem supplies a reciprocal monic irreducible nontorsion unit polynomial $`P`$ marked at $`x`$, of degree $`d\le\ln(p)/12`$ and log Mahler measure $`H<3/160`$. A conjugate of its root has modulus strictly below one, since the product of conjugate moduli is one and Kronecker's theorem excludes all of them lying on the circle. Thus $`P`$ does not divide $`D(T^b)`$. [Fixed-scale marked factor and height bound](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

Consider the endomorphism given by $`G(T^b)`$ on $`(\mathbb Z[T]/P)^r`$. Its determinant is the nonzero integer $`\prod_{P(\alpha)=0}D(\alpha^b)`$ by diagonalization over $`\mathbb C`$. After reduction modulo $`p`$ it acts on a quotient $`\mathbb F_p^r\oplus\mathbb F_p^r`$ by $`G(y)\oplus G(y^{-1})`$: the simultaneous evaluations are onto, since $`x,x^{-1}`$ are distinct roots of $`P`$ modulo $`p`$. The cokernel on the original space surjects onto the cokernel on this quotient. Thus the integer determinant is divisible by $`p^{k_++k_-}`$, including when either root of $`P`$ is repeated modulo $`p`$. Evaluating using (3) gives

~~~math
       (k_++k_-)\ln p\le d\big((r-1)\ln2+2\ln V\big)+2bhH.
~~~

This proves (1). For (2) use the simultaneous inverse estimate $`H+(d/n)(v-\ln v-C)\le g+Cg^3`$ for $`v=\ln(1/g)`$ in the same inequality. Here $`v-\ln v-C\sim v`$ and $`(\ln p)/n\to\ln2`$. The bound is uniform in all matrix and stride parameters. [Simultaneous degree and measure bound, (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

Finally, for the vectors $`v_\pm=(y^{\pm i})_{0\le i\le h}`$ one has

~~~math
 G(y)+G(y^{-1})=(Uv_+)(Uv_-)^{\mathsf T}+(Uv_-)(Uv_+)^{\mathsf T}.
~~~

This gives the rank-two comparison and equality of the two nullities when $`Uv_+=0`$. In the forest example the rows are independent, by deleting leaves, and $`V\le2^r`$. With $`k_+\ge r/8`$ the left side of (1) divided by $`r\ln p`$ is at least $`1/4-2/r\ge7/32`$. The right side is at most $`(\ln2)/4+3n/(160\ln p)<7/32`$ for $`n\ge256`$, since $`(\ln p)/n>11/16`$. At smaller widths the elementary support bound $`Y_n(x)\ge\min(n+1,p)`$ suffices. This proves the example.

## A bound independent of the span when the normal space is small

Suppose $`h\ge1`$, $`y^2\ne1`$, and the rows of $`U`$ are a basis for a primitive sublattice of $`\mathbb Z^{h+1}`$. Write $`s=h+1-r\ge1`$. Let $`N`$ be an integral basis of its orthogonal lattice and put $`\Delta=\det(NN^{\mathsf T})`$. The same nullities satisfy the alternative bound

~~~math
       (k_++k_-)\ln p\le d(\ln\Delta+s\ln4)+2bsH .                      \tag{4}
~~~

Thus when $`s,b,\Delta`$ are bounded, even one lost dimension gives a uniform positive exponent, independently of how far apart the sites lie. At growing codimension the estimate also applies if $`k_++k_-`$ is a fixed positive proportion of $`s`$, $`bs=O((k_++k_-)n)`$ and $`\ln\Delta=O(s)`$. These assertions follow by applying the varying-scale inverse bound to (4).

For the proof the matrix $`J(z)=(1-z^2)K_z^{-1}`$ is tridiagonal. Its boundary diagonal entries are one, its interior ones are $`1+z^2`$, and its adjacent off-diagonal entries are $`-z`$, as direct multiplication verifies. The polynomial $`D_0(z)=\det(NJ(z)N^{\mathsf T})`$ has degree at most $`2s`$. It has no zero in the open disk. The inverse of an invertible matrix with positive definite Hermitian part also has positive definite Hermitian part, by conjugation of that part by the inverse. Compression of $`K_z^{-1}`$ to the independent real rows of $`N`$ preserves this property, and $`1-z^2\ne0`$ inside the disk. [The Kac–Murdock–Szegő matrix and its tridiagonal inverse, Higham](https://nhigham.com/2021/07/06/what-is-the-kac-murdock-szego-matrix/)

Put $`Q=(NN^{\mathsf T})^{-1/2}N`$, which has orthonormal rows. Bounding the determinant of $`QJ(z)Q^{\mathsf T}`$ by $`\|J(z)\|_2^s`$ gives

~~~math
 |D_0(z)|\le\Delta\,4^s\max(1,|z|)^{2s}.
~~~

Indeed the absolute row and column sums of $`J(z)`$ are at most $`(1+|z|)^2`$. Over the prime field the row spaces of $`U,N`$ are $`W`$ and $`W^\perp`$ by primitivity and the dimension count, including when these spaces intersect. At either $`z=y`$ or $`z=y^{-1}`$, multiplication by $`K_z`$ maps the radical of its restriction on $`W`$ isomorphically to the radical of $`K_z^{-1}`$ on $`W^\perp`$. Thus the two nullities are also the nullities of $`NJ(z)N^{\mathsf T}`$ at these points. The same multiplication-determinant argument as above, now with $`D_0`$ and its displayed bound, proves (4).
