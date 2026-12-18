# How small a modular theta coefficient can exclude a first drop

The parity product of the minimum Graeffe scores equals the modular unit $`\Delta(z)/\Delta(31z)`$ when the degree-ten benchmark survives. Its Euler product terminates after a first drop. There is also modularity **before minimization**. Every competing polynomial has a theta series on the same group, and one coefficient bounds its Mahler measure. The coefficient sufficient to exclude a competitor can be exponentially small in its degree. [Score product and the two alternatives](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md) · [Construction of the theta series](a-fixed-level-theta-series-for-the-first-two-binary-digits.md)

## The estimate

For precision, the raw score is $`G_n=\min_P 2^{\deg P}\|P^{[n]}\|_1`$, where $`P^{[n]}`$ raises every root to its $`n`$th power with multiplicity. The series $`\sum_n G_nq^n`$ admits no meromorphic modular model of integral weight on a finite-index subgroup. The level-31 identity uses the separate bits $`(G_{64m^6}/1024)\bmod2`$. The normalized Hecke averages of a divisor sum of the **unrestricted log scores** approach the Fourier coefficients of a weight-two Eisenstein series on growing index ranges. Their first coefficient tends to $`\inf_P\ln M(P)`$, so the relative shape also occurs when that amplitude tends to zero. The theorem below instead bounds the measure of an individual candidate. [Raw-series theorem](../2026-12-16/why-the-integer-score-series-has-no-meromorphic-modular-model.md) · [Relative Hecke estimate](relative-modular-approximation-on-a-growing-range-of-fourier-indices.md)

Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d\ge4`$, with minimal polynomial $`P`$ and Mahler measure $`M`$. Write $`A`$ for multiplication by $`\alpha`$ in the power basis of $`\mathbb Z[\alpha]`$. Fix an integer $`h\ge d`$. For independent uniform binary vectors $`U,V\in\{0,1\}^d`$ put $`Z=U+A^h V`$. For $`a\in(\mathbb Z/4)^d`$ define

~~~math
 K_a=\Pr(Z=a\bmod4\mid Z=a\bmod2),\qquad
 B=\frac{\ln18432}{12},\qquad D=\max\{0,B-(h/d)\ln M\}.
~~~

**Theorem.** For every $`d\ge512`$ and $`d\le h\le4d+1`$,

~~~math
                K_a\ge2^{-d/4096}\quad\Longrightarrow\quad M>59/50.       \tag{1}
~~~

The degree-ten benchmark is below $`1.1763`$. Thus even one coefficient meeting (1) excludes that competitor. Conversely, if $`M\le1.18`$, every parity has **more than** $`2^{d/4096}`$ occupied residues modulo four, since its conditional probabilities sum to one. The two binary blocks therefore have more than $`2^{(1+1/4096)d}`$ distinct subset sums already modulo four. At $`h=d`$ these are the first $`2d`$ consecutive powers. A bound for arbitrary displacements and degrees is

~~~math
                   K_a\le 2^{1/32-dD^2/131072}.                          \tag{2}
~~~

For instance, (2) still gives exponential decay in $`d`$ for every $`M\le1.1763`$ and $`d\le h\le5d`$, since $`1.1763^{60}<18432`$. A sequence with $`K_a=\exp(-o(d))`$ must have $`\liminf (h/d)\ln M\ge B`$ as $`d\to\infty`$. [Rational benchmark comparison](a-theta-coefficient-that-excludes-a-benchmark-drop.md#an-auxiliary-polynomial-for-a-short-congruence)

The coefficient is $`[q^{2d}]\Theta_a=2^d K_a`$, where $`\Theta_a`$ is a holomorphic form of weight $`d`$ on $`\Gamma(256)`$. Sum the coset theta series for $`(8\mathbb Z)^{2d}`$ with residues $`2z-1`$ over $`z\bmod4`$ satisfying $`[I\ A^h]z=a`$. The vectors of squared length $`2d`$ have every entry equal to $`1`$ or $`-1`$ and count exactly the binary solutions. There are $`2^d`$ inputs at each parity. The even lattice has Gram matrix $`128I`$ and level 256. [Coefficient construction and theta values](a-fixed-level-theta-series-for-the-first-two-binary-digits.md#the-coefficient-and-its-value-on-the-imaginary-axis) · [Müller and Scheithauer on the theta transformation law](https://www.mathematik.tu-darmstadt.de/media/algebra/homepages/scheithauer/publications/invariants.pdf#page=2)

## From the coefficient to a signed permutation modulo four

Assume $`K_a>0`$ and put $`l=\log_2(1/K_a)`$, $`C=A^h`$. The binary polarization and two-minor bounds give a permutation matrix $`\Pi`$ with $`r=\mathrm{rank}_{\mathbb F_2}(C-\Pi)\le12l/\log_2(4/3)`$. Indeed if $`t`$ is the largest number of common rows supporting two nonsingular minors on disjoint column sets, the bounds give $`K_a\le(3/4)^{t/2}`$ and $`r\le6t`$. [Polarization estimate](the-second-binary-carry-in-every-parity-fiber-of-two-power-bases.md#the-quadratic-form-for-the-next-digit) · [Two-minor estimate](../../research/lehmer-mahler-measure/why-two-adjacent-power-bases-exceed-three-to-the-degree.md#a-quantitative-bound-for-two-bases)

At the specified parity, $`V`$ is uniform and determines $`U`$. Partition the cube by $`(C-\Pi)V\bmod2`$. In each of the at most $`2^r`$ cells, every coordinate of $`U`$ equals one permuted bit of $`V`$ or its complement. In integer coordinates $`U=b-SV`$ there, for a signed permutation $`S`$ with underlying permutation $`\Pi`$. On some cell at least $`2^{-r}K_a`$ of the **whole** cube attains the target. Thus $`(C-S)V\bmod4`$ has an atom of at least this size under unrestricted uniform $`V`$.

Set $`G=\mathrm{im}(C-S\bmod4)`$ and $`R=\dim_{\mathbb F_2}(G/2G)`$. Choose $`R`$ columns whose images form a basis of $`G/2G`$. Fixing the other bits leaves $`2^R`$ different sums in this quotient. Every atom has probability at most $`2^{-R}`$, whence

~~~math
                        R\le r+l\le32l.                                 \tag{3}
~~~

In Smith normal form exactly $`R`$ diagonal entries of $`C-S`$ contribute nonzero cyclic factors to $`G`$. Dropping entries divisible by four gives an integer matrix $`E`$ of rational rank $`R`$ congruent to $`C-S`$ modulo four, and $`|G|\le4^R`$.

## Positions with common displacement and sign

Write $`Se_i=\epsilon_i e_{\pi(i)}`$ for $`0\le i<d`$ and $`b_i=\pi(i)-i`$. Select all positions, or select those with $`b_i\ge-\gamma d`$ for a parameter $`0<\gamma\le1`$. In the second case the selected size $`m`$ is at least $`\gamma d/(1+\gamma)`$, since the displacements sum to zero and each is at most $`d`$. Assume $`m\ge32(R+1)`$.

For every spacing $`j\ge1`$, the commutator $`A^jS-SA^j`$ modulo four has image size at most $`4^{2R}`$ and rank at most $`2R`$ modulo two. Indeed $`C`$ commutes with $`A^j`$, and the integer commutator with $`E`$ has rank at most $`2R`$. Except at at most $`2j`$ positions, both $`i+j`$ and $`\pi(i)+j`$ lie within the basis. The corresponding columns are

~~~math
                   \epsilon_i e_{\pi(i)+j}-\epsilon_{i+j}e_{\pi(i+j)}.
~~~

The columns with distinct destinations give edges in a graph of maximum degree two. Each destination occurs at most once in each slot. At least half the edge columns are independent modulo two, by taking a spanning forest, including a single edge from each cycle of length two. This accounts for at most $`4R`$ columns. When the destinations agree but the signs differ, the columns are twice distinct basis vectors up to sign. They generate a group of order two to the power of their number, accounting for at most $`4R`$ more.

At least $`(m-2j-8R)_+`$ pairs at spacing $`j`$ therefore share sign and displacement in the selected set. Let $`L`$ be the size of its largest such class and $`v=m-8R`$. Counting unordered pairs gives

~~~math
          \frac{m(L-1)}2\ge\sum_{j\ge1}(v-2j)_+\ge\frac{v(v-2)}4,
          \qquad L\ge\frac{v^2}{2m}\ge\frac m4.                         \tag{4}
~~~

Fix a class of size $`L`$, with displacement $`b`$ and sign $`\sigma`$. Then $`|b|\le d-L`$, since the class fits in the overlap of two intervals of length $`d`$ separated by $`b`$. Put $`k=h-b\ge1`$.

## The norm on this class

Work modulo four and write $`w=(A^k-\sigma I)e_0`$. Let $`s`$ be the least number of initial powers $`w,Aw,\ldots,A^{s-1}w`$ generating the image of $`A^k-\sigma I`$. Its columns are the first $`d`$ powers. Each of the first $`s`$ strictly increases the subgroup generated by its predecessors. Equality at any step would make that subgroup invariant under $`A`$ and all later vectors would belong to it. Thus any choice of $`t`$ vectors in a block of $`s`$ consecutive powers generates a group of order at least $`2^t`$. Invertibility of $`A`$ permits translating the block.

For each $`i`$ in the chosen class, the defect column is $`A^{\pi(i)}w`$ and belongs to $`G`$. If $`s>0`$, partitioning the positions $`\pi(i)`$ into consecutive blocks of length $`s`$ gives $`L\le2R\lceil d/s\rceil`$. Thus, also for $`s=0`$,

~~~math
                   s\le\frac{2Rd}{L-2R}\le\frac{11Rd}{m}.              \tag{5}
~~~

For $`X=\sigma A^k`$, lift the column factorization of $`X-I\bmod4`$ through its $`s`$ generators to integers. This gives $`X=I+4W+E_0`$ with integral $`W,E_0`$ and $`\mathrm{rank}_{\mathbb Q}E_0\le s`$. Use the auxiliary polynomial

~~~math
                  Q(T)=(T-1)^8(T+1)^2(5T^2+6T+5).
~~~

A matrix which is a multiple of $`m_0`$ entrywise up to a matrix of rank $`s`$ has determinant divisible by $`m_0^{d-s}`$, by multilinearity in its columns. This works over both the integers and the Gaussian integers. It gives $`4^{d-s}\mid\det(X-I)`$ and $`2^{d-s}\mid\det(X+I)`$. The factorization

~~~math
                5(5T^2+6T+5)=(5T+3-4i)(5T+3+4i)
~~~

shows that each linear factor at $`X`$ has determinant divisible by $`4^{d-s}`$ over the Gaussian integers, because its constant contribution at $`I`$ is $`8\pm4i`$. Multiplying and cancelling the odd factor $`5^d`$ gives $`2^{4(d-s)}\mid\det(5X^2+6X+5)`$ over the integers. Hence $`2^{22(d-s)}\mid\det Q(X)`$. The determinant is nonzero because $`\alpha`$ is nontorsion and the primitive irreducible quadratic has no algebraic-integer roots.

On the unit circle $`|Q(z)|<2^{22}/18432`$. Applying the maximum principle to $`Q`$ and its reversal bounds $`|Q(z)|`$ by that same constant times $`\max(1,|z|)^{12}`$ everywhere. Multiplication over the conjugates of $`\sigma\alpha^k`$, with multiplicity, now gives

~~~math
                         M^{12k}>18432^d\,2^{-22s}.                     \tag{6}
~~~

The unit-circle estimate follows by writing $`t=(1-\Re z)/2`$ and bounding $`t^4(1-t)|4-5t|<1/18`$ on $`[0,1]`$. [Calculation of the two extrema](a-theta-coefficient-that-excludes-a-benchmark-drop.md#an-auxiliary-polynomial-for-a-short-congruence) · [Auxiliary polynomials for Mahler measure, Dubickas and Mossinghoff](https://www.impan.pl/shop/publication/transaction/download/product/83734#page=9)

## Constants and the remaining question

For (1) choose all positions. By (3) its hypothesis gives $`R\le d/128`$, hence $`d\ge32(R+1)`$ for $`d\ge512`$. Equation (4) gives $`L\ge225d/512`$ and (5) gives $`s\le8d/217<d/27`$. Since $`k\le h+d-L`$, we have $`12k\le55d`$ for $`h\le4d+1`$. By (6), $`M^{55}>18432/2^{22/27}>9216>(59/50)^{55}`$. The last comparison is an integer inequality after multiplication by $`50^{55}`$.

For (2) write $`u=\sqrt{(R+1)/d}`$. If $`u\le1/64`$, choose $`\gamma=u`$. Then $`m\ge ud/2\ge32(R+1)`$, $`s\le22ud`$ by (5), and $`k\le h+ud\le h(1+u)`$. Thus (6) yields $`D\le (B+(484/12)\ln2)u<30u`$. If $`u>1/64`$, use $`D\le B<1\le64u`$. In both cases $`dD^2/64^2\le R+1\le32l+1`$, which is (2). An empty coefficient satisfies (2) directly.

The earlier sufficient coefficient threshold approached one half as the degree grew. Equation (1) allows the threshold to tend to zero exponentially. A hypothetical polynomial below the benchmark can still have exponentially small mass in every residue. Excluding those dispersed competitors requires an arithmetic estimate beyond the theta transformation law. [Earlier concentration threshold](a-theta-coefficient-that-excludes-a-benchmark-drop.md)
