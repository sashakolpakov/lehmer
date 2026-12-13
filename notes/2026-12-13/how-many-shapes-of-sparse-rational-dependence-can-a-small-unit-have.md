# How many shapes of sparse rational dependence can a small unit have?

Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d`$, and let $`R`$ be the rank of the multiplicative group of all its conjugates modulo roots of unity. A circuit of size $`k`$ is a minimally $`\mathbb Q`$-linearly dependent set of $`k`$ distinct powers. Translate its exponents by their minimum and put them in increasing order to define its shape. For each $`k\ge2`$ there is a constant $`C_k`$ such that

```math
 R\ge k-1\quad\Longrightarrow\quad
 \#\{\text{circuit shapes of size }k\}\le C_k.                            \tag{1}
```

The constant is uniform in the field, the unit, the exponents and the heights of the rational coefficients. In particular, arbitrarily large rational coefficients can be allowed at once. Earlier signed-relation counts fixed the coefficient bound before applying a unit-equation theorem. [Bounded-coefficient patterns](../../solved-conjectures/research/lehmer-mahler-measure/removing-every-bounded-signed-relation-from-a-small-mahler-measure-witness.md#a-prime-exponent-that-eliminates-all-sparse-relations)

If $`R\ge k-1`$, choose one positive exponent difference from each circuit shape of size $`2,\ldots,k`$. This gives a set of at most $`C_2+\cdots+C_k`$ integers that meets the difference set of **every** rational dependence supported on at most $`k`$ powers. Indeed its support contains a circuit. The list of integers may depend on $`\alpha`$. Any finite interval of exponents can then be colored with at most $`2(C_2+\cdots+C_k)+1`$ colors so that every $`k`$ or fewer powers of a single color are independent. Greedy coloring suffices for the graph of these forbidden differences.

## Selecting conjugates for independent groups of columns

Normalize a circuit shape as $`e=(0,e_2,\ldots,e_k)`$. Suppose its positions have been partitioned into at least two nonempty groups $`J`$. For every group its columns $`\{\alpha^{e_j}:j\in J\}`$ are independent over $`\mathbb Q`$ by minimality. There are disjoint sets $`I_J`$ of embeddings with the following simultaneous properties,

```math
 |I_J|=|J|,\qquad \det(\sigma(\alpha)^{e_j})_{\sigma\in I_J,\,j\in J}\ne0,
 \qquad \{\sigma(\alpha):\sigma\in\bigcup_J I_J\}
                  \text{ is affinely independent modulo torsion}. \tag{2}
```

For each $`J`$, the full embedding matrix restricted to its columns has rank $`|J|`$. This follows by expressing powers in a rational basis and using invertibility of the matrix of all embeddings on that basis. On the ground set of pairs $`(\sigma,J)`$ form two matroids. The first is the direct sum of the row matroids of these matrices, one per group. The second is represented by the augmented vectors $`([\sigma(\alpha)],1)`$ here, where the brackets denote the torsion class in the rationalized lattice. Thus independence means affine independence of the classes. The augmented vectors have rank $`R+1`$, since the norm of the unit gives $`\sum_\sigma[\sigma(\alpha)]=0`$, putting zero in the affine span of all the classes. Copies for the various groups are parallel.

Give $`(\sigma,J)`$ weight $`|J|/d`$. For each matroid these weights are the inclusion probabilities of a random independent set. For the first, take a full row basis in each group and apply a uniform Galois element of the normal closure. Galois conjugation preserves the nonvanishing minors and acts transitively on the embeddings. For the second, take $`k`$ members of a basis of augmented conjugate vectors, apply a uniform Galois element, and label each resulting member by a random group with probabilities $`|J|/k`$. This realizes the stated weights since $`R\ge k-1`$. Consequently the weight of any subset is at most its rank in either matroid. Every partition of the ground set therefore has first rank on one part plus second rank on the other at least the total weight $`k`$. By matroid intersection there is a common independent set of size $`k`$. It attains every summand rank in the first matroid and proves (2). [Edmonds' matroid intersection theorem, Theorem 11](https://theory.stanford.edu/~jvondrak/CS369P/lec10.pdf#page=5)

## Cutting the possible exponent tuples down to points

Work on the lattice $`\{a\in\mathbb Z^k:a_1=0\}`$. For any $`k`$ conjugates with affinely independent torsion classes $`\lambda_i`$, form the determinant

```math
 D(a)=\det(\lambda_i^{a_j})_{1\le i,j\le k}.
```

Every circuit tuple is a zero. On each coset of a subgroup the zeros of this determinant form a union of at most $`B_k`$ cosets of subgroups of that subgroup, with $`B_k`$ depending only on $`k`$. To see this, expand the determinant into $`k!`$ signed characters of the subgroup multiplied by fixed nonzero constants. For each zero partition the terms into minimal vanishing subsums. In each part divide by one term. The ratio vector belongs to a multiplicative group of rank at most $`k-1`$, being the image of the subgroup under the ratio characters after the constants go into the equation's coefficients. The uniform nondegenerate unit-equation bound gives a bounded number of vectors for each part. A prescribed list of vectors has as fiber either the empty set or one coset of the common kernel of their characters. Every point in the fiber is still a zero. There are boundedly many partitions and parts. This proves the assertion and gives an effective, generally very large $`B_k`$. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04)

Start with the entire lattice. For any positive-rank candidate coset containing a circuit $`e`$, choose a nonzero subgroup vector $`b`$ and group the positions by their common $`b_j`$. There are at least two groups since $`b_1=0`$. Use (2) to select the rows of $`D`$. Along the line $`e+tb`$ its expansion is a sum of exponentials in $`t`$. Distinct assignments of the slope groups to the rows have distinct exponential bases because the difference of two permuted slope vectors has coordinate sum zero, and affine independence distinguishes every such nonzero vector. For the assignment that takes $`J`$ onto $`I_J`$, the coefficient is, up to sign, the product of the nonzero minors in (2), by the determinant expansion within each group. Distinct exponentials are linearly independent as functions on the integers by the Vandermonde determinant. Thus $`D`$ is not identically zero on this coset.

The ratio characters in the preceding zero-set argument take values in the torsion-free group generated by $`\lambda_i/\lambda_k`$ for $`i<k`$. Indeed the exponents of every permutation term have the same sum, and these generator ratios are multiplicatively independent modulo torsion. A common kernel of full rank would contain a positive multiple of every subgroup element and therefore contain every element itself. Its fiber would be the entire coset, contradicting the line calculation. Each child containing a circuit thus has strictly lower rank. Repeating gives at most $`B_k^{k-1}`$ rank-zero cosets, hence at most that many normalized circuit tuples. This proves (1).

## A finite prime test with an absolute bound on the weighted overlap

For this degree conclusion take $`k\ge3`$. If $`R<k-1`$, some power of $`\alpha`$ has degree at most $`D_k=3^{(k-2)^2}`$. Indeed the finite Galois group acts on the torsion-free multiplicative lattice via a finite subgroup of $`\mathrm{GL}_R(\mathbb Z)`$. Reduction modulo three is injective on that subgroup. A prime-order matrix $`I+3^a U`$, with $`a\ge1`$ and some entry of $`U`$ prime to three, cannot have prime order $`l\ne3`$ by expansion modulo $`3^{a+1}`$, or order three by expansion modulo $`3^{a+2}`$. The number of distinct torsion classes of conjugates is consequently at most $`3^{R^2}`$. Raise to a common multiple of the orders of their torsion ratios to obtain the degree assertion. The relative norm to the field of this power is a nontorsion unit of degree at most $`D_k`$ and measure at most $`M(\alpha)`$. Write $`m(D_k)>1`$ for the minimum measure of a nontorsion unit of degree at most $`D_k`$. Positivity of the gap follows by bounded-degree coefficient finiteness and Kronecker's theorem. [Conjugate rank and the relative norm](../../solved-conjectures/research/lehmer-mahler-measure/how-the-rank-of-the-conjugates-limits-the-low-support-multiplier-count.md#preserving-the-measure-when-the-degree-drops)

For an odd prime put $`n=\lceil\log_2p\rceil`$. Retain $`x`$ if the signed power jumps through $`x^{n-1}`$ are distinct and their undirected additive graph has distance greater than $`n^3`$ from zero to $`1/2`$. At every sufficiently large retained prime, form the family of all nonzero integral relations among these powers, with at most $`k`$ sites and coefficient one-norm at most $`c n^2/\sqrt{\ln(2n)}`$ for a sufficiently small absolute $`c>0`$. To each support attach the set of its positive exponent differences. If these finite sets cannot all be met by $`C_2+\cdots+C_k`$ integers, then the weighted consecutive overlap of the binary tail satisfies

```math
                              A\le\frac{1}{2(m(D_k)^2-1)}.                  \tag{3}
```

Indeed the retained lift supplies a nontorsion unit $`\alpha`$ at which all the displayed relations vanish by the norm bound. Under $`R\ge k-1`$, (1) would supply the prescribed set of differences regardless of whether any observed relation is minimal natively. Thus $`R<k-1`$ and $`M(\alpha)\ge m(D_k)`$. Faithful adjacent comparisons and the native bound $`A\le1/[2(M(\alpha)^2-1)]`$ give (3). In particular a family of more than $`C_2+\cdots+C_k`$ observed supports with pairwise disjoint difference sets suffices. For $`k=2`$ two distinct powers of a nontorsion unit are always rationally independent. This leaves open the case in which such a bounded set of differences exists at every fixed arity while the total overlap diverges. [Retained norm bound, equation (3)](a-distance-and-two-laplacians-on-the-prime-cycle-for-the-full-mahler-gap.md#from-the-distance-to-an-approximating-character) · [Weighted-overlap theorem](the-weighted-count-of-consecutive-primitive-matches.md)

## How fast the number of rational circuit shapes can grow

There is an absolute $`c>0`$ such that at arbitrarily large arities $`s`$ the bound in (1) must satisfy

```math
                    C_s\ge (cs)^{s-1}/s.                                  \tag{4}
```

This occurs at reciprocal units of measure below $`\sqrt2`$ for which every binary mask has exponential support with the same positive rate. Thus an exponential upper bound $`C_s\le C^s`$ is already impossible for the rational circuits of these genuine geometric lists.

Take $`P(T)=T^3-T-1`$, let $`\theta>1`$ denote its real root and put $`P^*(T)=T^3P(1/T)`$. The other two roots of $`P`$ are complex conjugates of modulus $`\theta^{-1/2}<1`$. For large integers $`D`$ form

```math
                            F_D(T)=T^DP(T)-P^*(T).
```

On the unit circle $`P/P^*`$ has modulus one, winding number one by the argument principle, and bounded derivative of its argument with respect to angle. Thus $`T^D P/P^*`$ has strictly increasing argument with total increase $`2\pi(D+1)`$, giving exactly $`D+1`$ distinct simple unit-circle zeros of $`F_D`$. On a small disk centered at $`\theta`$ and outside the unit circle, $`P^*(T)/T^D\to0`$ uniformly. Rouché's theorem gives one root $`\beta_D\to\theta`$, real by uniqueness and complex conjugation. The polynomial is antireciprocal, so the remaining root is $`\beta_D^{-1}`$. The monic integral minimal factor containing $`\beta_D`$ has unit constant term and therefore must contain $`\beta_D^{-1}`$. It is reciprocal and has measure $`\beta_D<\sqrt2`$ eventually. The numbers $`\beta_D`$ are distinct for large $`D`$ because a common root greater than one would force $`P(\beta_D)=P^*(\beta_D)=0`$. The two polynomials have no common root. Consequently their degrees tend to infinity by bounded-degree finiteness at bounded measure. Each $`\beta_D`$ is the only conjugate of largest modulus. By Galois transitivity no two distinct conjugates have torsion ratio, so the degree is at most $`3^{R^2}`$ as above. The ranks of these units tend to infinity. Each has retained reductions at every sufficiently large root prime. [Retention at the reducing primes](a-distance-and-two-laplacians-on-the-prime-cycle-for-the-full-mahler-gap.md#reaching-the-limiting-value)

Fix a large $`m`$. Choose $`D>m`$ so that $`R\ge4m+2`$ and the preceding conclusions hold. Take the distinct indices $`a+Db`$ for $`a,b\ge0`$ and $`a+b\le m`$. There are $`N=(m+1)(m+2)/2`$. Since $`\beta_D^D=P^*(\beta_D)/P(\beta_D)`$, multiplying all their powers by $`P(\beta_D)^m\ne0`$ gives the values of the polynomials

```math
                  T^a P^*(T)^b P(T)^{m-b},\qquad \deg\le4m.
```

The list therefore has rational rank at most $`r_0=4m+1`$. The same construction with the positive root of $`T^D-T-1`$ gives rank at most $`m+1`$ by substituting $`T^D=T+1`$.

Let $`N_s`$ be the number of circuits of size $`s`$ in the reciprocal list. Independently retain each index with probability $`q=2r_0/N<1`$. For each resulting set $`S`$, at least $`|S|-r_0`$ elements lie outside a basis of $`S`$, and each such element belongs to a circuit of $`S`$. Every circuit has size at most $`r_0+1`$. By averaging and dividing by $`qN`$,

```math
              \sum_{2\le s\le r_0+1}q^{s-1}\frac{sN_s}{N}\ge\frac12.
```

If all the numbers $`sN_s/N`$ were at most $`(1/(4q))^{s-1}`$, the sum would be at most $`\sum_{j\ge1}4^{-j}=1/3`$. Hence for some $`s`$, a site belongs to more than $`(1/(4q))^{s-1}`$ circuits of size $`s`$, by averaging over sites. Each translated shape can contain that site at most $`s`$ ways. Since $`1/(4q)\gg m`$, this gives more than $`(c_1m)^{s-1}/s`$ shapes. All these arities satisfy $`R\ge s`$. No bounded set of arities can account for this as $`m\to\infty`$, by (1). Along an unbounded subsequence $`s\le4m+2`$, proving (4). For each chosen fixed mask, clear denominators in its finitely many circuit equations. At all sufficiently large reducing primes the mask fits the original window and all these coefficient one-norms fit its finite bound. Thus the witnesses can also occur in the genuine prime tests.

For completeness, let $`J`$ be any finite mask at $`\beta_D`$. The stable real linear functional on the power vectors takes value one at the initial site and has squared values summing to at most $`1/(M^2-1)`$ on all positive sites, where $`M=\beta_D`$. Read the bits in increasing order. Give them independent fair signs, which changes their endpoint by an affine isomorphism. After subtracting the earlier signs and dividing by the current power, the functional produces a scalar of variance at most $`1+1/(M^2-1)`$ and covariance one with the current sign. Cauchy–Schwarz gives a squared posterior mean of at least $`1-M^{-2}`$ in expectation. For a fair sign with posterior mean $`v`$, its conditional entropy deficit is at least $`v^2/2`$. The chain rule therefore gives $`\ln|\Sigma_J(\beta_D)|\ge |J|(1-M^{-2})/2`$. Since $`M\to\theta>1`$, the exponent is uniformly positive. The many rational circuits in (4) coexist with this binary growth. [The stable linear functional, equation (3)](the-mahler-measure-from-a-ratio-of-two-prime-cycle-laplacians.md#the-stable-sequences-and-the-two-constants)
