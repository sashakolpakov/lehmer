# Packing scalar copies of a flat in the short-collision quotient at every prime

A finite set of algebraic integers in a rational affine subspace can be copied into independent directions by multiplying its elements by polynomials with few coefficients. For ordinary subset sums this bounds the number of distinct endpoints in each subspace. A rank estimate transfers the bound to digit words at every sufficiently slow prime-field multiplier when the quotient identifies short collisions. Full collisions cost an additional explicitly measurable dimension.

## Scalar copies inside a bounded-digit word

Let $`F=\mathbb Q(\beta)`$ have degree $`d`$, and let $`C_j`$ be the set of values of $`j`$-site polynomials with coefficients in $`\{0,\ldots,b\}`$ at $`\beta`$, where $`b,j\ge1`$. Assume $`d\le j`$, and write $`K_*=|C_j|`$. If $`A\subseteq C_j`$ lies in a rational affine subspace of dimension $`1\le r\le d`$, then

~~~math
 |A|^{\lfloor d/r\rfloor}
 \le \bigl(K_*(b+1)^d\bigr)^{\log_2(1+bd)}.                       \tag{1}
~~~

The factor in parentheses can also be replaced by $`K_*^2`$ by splitting a word of length $`j+d-1`$ into two blocks of length at most $`j`$. An affine point contains at most one value.

Let $`E`$ be the direction of the affine subspace. Given a rational subspace $`W`$ of dimension $`w\le d-r`$, there is a multiplier $`a\in F`$ with $`\dim(aE+W)=r+w`$. Indeed a nonzero rational scalar fails precisely when it can be written $`a=v/e`$ with $`v\in W`$ and $`0\ne e\in E`$. Normalize one nonzero coordinate of $`e`$ to one, scaling $`v`$ by the same rational factor. This gives $`r`$ rational parametrizations in at most $`w+r-1`$ variables. Division in the field is rational in coordinates, using the inverse of the matrix of multiplication by $`e`$. Each parametrization has all $`d`$ output coordinates algebraically dependent since $`w+r-1<d`$. The product of the resulting nonzero polynomial relations vanishes on all these ratios. A nonzero polynomial cannot vanish on all of $`\mathbb Q^d`$, so a good nonzero multiplier exists.

Represent $`a`$ in the power basis with coefficients $`z_0,\ldots,z_{d-1}`$. At least one maximal minor of a matrix with columns a basis of $`W`$ and the multiples by $`a`$ of a basis of $`E`$ is a nonzero polynomial of total degree at most $`r`$ in the $`z_i`$. Every polynomial of total degree at most $`r`$ that vanishes on all nonnegative integer vectors of coordinate sum at most $`r`$ vanishes identically. To see this, expand in the basis of products of binomial polynomials $`\prod_i\binom{z_i}{\nu_i}`$ for multi-indices of weight at most $`r`$, and evaluate at their indices in order of increasing total weight. This gives a triangular system with diagonal one. Hence we can choose a good multiplier with nonnegative integer coefficients of sum at most $`r`$.

Starting with $`W=0`$ and enlarging it by each new $`aE`$ gives $`L=\lfloor d/r\rfloor`$ independent copies of $`E`$. The sum of the corresponding $`L`$ copies of $`A`$ contains $`|A|^L`$ distinct values since the differences lie in these independent subspaces. Convolution of the digit polynomials with the chosen multipliers places the sum inside the word of length $`j+d-1`$ with digit bound $`brL\le bd`$. For any binary subset-sum support $`S`$, the support with digits $`0,\ldots,t`$ on the same sites has size at most $`|S|^{\log_2(1+t)}`$. At length $`j+d-1`$ its binary support has size at most $`K_*(b+1)^d`$. Applying the binary cube inequality with $`t=bd`$ proves (1). [Cube sumset inequality, equation (6)](../../research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#how-many-signed-differences-a-binary-support-can-have)

## The partial quotient at one prime

Put $`n=\lceil\log_2 p\rceil`$ at an odd prime $`p`$, and choose $`x\in\mathbb F_p^\times`$ of order at least $`n`$. Let $`Y`$ be the number of ordinary binary sums on the first $`n`$ powers of $`x`$, and put $`g=(\ln Y)/n`$. Take either $`(b,a)=(1,1)`$ or $`(2,5)`$, with $`j=\lfloor n/a\rfloor`$. Let $`K`$ count distinct scalar evaluations at $`x^a`$ of words $`u\in\{0,\ldots,b\}^j`$. In this section limits concern any sequence of these inputs with $`g\to0`$ and $`p\to\infty`$. Put $`\Psi(v)=v^{3/2}/\sqrt{\ln v}`$ for $`v\ge3`$ and take a sufficiently small absolute $`c>0`$. Define

~~~math
 Q=\left\lfloor\exp\!\left(\frac{c}{g}\Psi(\ln(1/g))\right)\right\rfloor.
~~~

In $`\mathbb F_p^j`$ take the span of all $`u-v`$ for which the two evaluations agree and $`u-v`$ has at most $`Q`$ nonzero coordinates. Let $`V`$ be the quotient by this span. For a flat in $`V`$, count the distinct scalar endpoints possessing **at least one** word representative in the flat. The same endpoint can have representatives in different flats. For fixed $`0<\delta\le1`$ let $`s_\delta`$ be the least dimension of a flat in $`V`$ capturing at least $`K^\delta`$ endpoints in this sense.

**Theorem.** There is a nontorsion algebraic unit $`\alpha`$ marked above $`x`$ such that, with $`d=[\mathbb Q(\alpha^a):\mathbb Q]`$ and constants $`C_1=1`$, $`C_5=5\log_2 3`$,

~~~math
 s_\delta\ \ge\ \left(\frac{\delta}{C_a}-o(1)\right)
                       \frac{d}{\log_2(1+bd)}.                           \tag{2}
~~~

The error tends to zero uniformly along slow sequences for fixed $`\delta`$. Let $`s_\delta^{\rm all}`$ denote the same measured dimension after quotienting by all collisions, and let $`e`$ be the difference between the full and short collision ranks. Then $`s_\delta^{\rm all}+e`$ obeys the same lower bound. All three dimensions can be defined directly from the digit words at the given prime.

To prove the theorem choose the unit from the full-width transfer. With absolute positive constants, its log measure $`H_\alpha`$, degree $`d_\alpha`$ and native binary support $`Y_n(\alpha)`$ satisfy

~~~math
 H_\alpha\le g+O(e^{-c'/g}),\qquad
 d_\alpha\ll ng/\Psi(\ln(1/g)),\qquad
 \ln Y_n(\alpha)\le n(g+O(e^{-c'/g})).
~~~

These estimates hold together at every sufficiently slow eligible multiplier. [Full-width transfer and degree penalty](how-far-a-shorter-graeffe-score-controls-an-ordinary-prime-field-subset-sum.md#the-entropy-of-an-initial-segment-of-the-same-word)

For each short collision let $`W(T)=\sum_i(u_i-v_i)T^{ai}`$. Its degree is less than $`n`$, and its coefficient norm is at most $`bQ`$. Thus $`|N(W(\alpha))|\le(bQ)^{d_\alpha}\exp(nH_\alpha)<p`$ for small enough $`c`$ and small enough $`g`$. Reduction at the marking makes this norm divisible by $`p`$, so $`W(\alpha)=0`$. Put $`\beta=\alpha^a`$ and $`O=\mathbb Z[\beta]`$. Consequently $`V`$ maps linearly to $`O/pO`$ by sending the $`i`$th site to $`\beta^i`$. The scalar evaluation factors through this map. This construction uses only the collisions defining the partial quotient.

Choose one representative in the flat for each captured scalar endpoint and let $`A\subseteq O`$ be its set of native values. Distinct chosen endpoints give distinct native values. Let $`r`$ be their native rational affine dimension, so $`r\le d`$, and let $`s`$ be the flat dimension. For $`k=|A|\ge K^\delta`$ one has $`r\ge1`$ at all sufficiently large primes since the order assumption gives $`K\ge j`$. We bound the number of dimensions lost in reduction.

## Rank of the selected differences after reduction

Select $`r`$ independent differences from one base point of $`A`$. In the Minkowski space of $`F=\mathbb Q(\beta)`$ give the coordinate at each embedding $`\tau`$ the scale $`B_\tau=bj\max(1,|\tau\beta|^{j-1})`$. The scaled sup norm of each selected difference is at most one. Put

~~~math
 D=\left(\prod_\tau B_\tau\right)^{1/d}=bj\exp((j-1)\ln M(\beta)/d),
~~~

counting complex embeddings twice. The scaled norm of a nonzero algebraic integer is at least $`1/D`$ by its nonzero integral norm. Write $`\Lambda`$ for the lattice spanned by the selected differences and $`\Lambda_0`$ for its saturation in $`O`$. A half-open fundamental parallelepiped of $`\Lambda`$ in its real span contains $`[\Lambda_0:\Lambda]`$ points of $`\Lambda_0`$. They have scaled norm at most $`r`$ and mutual distance at least $`1/D`$. Comparing volumes of disjoint balls of radius $`1/(2D)`$ with that of the ball of radius $`r+1/(2D)`$ in this $`r`$-dimensional span gives an upper bound $`(1+2rD)^r`$ for the index. If $`r>s`$, at least $`r-s`$ Smith invariants of this inclusion are divisible by $`p`$, since the reductions of the differences lie in a space of dimension at most $`s`$ and the saturated lattice injects after reduction into $`O/pO`$. Thus in all cases

~~~math
 s\ge r\left(1-\frac{\ln(1+2rD)}{\ln p}\right)=(1-o(1))r.
~~~

The last estimate uses $`d\le d_\alpha\le n`$, $`j\le n`$, and $`\ln M(\beta)\le aH_\alpha\to0`$. Also $`d\to\infty`$ by bounded-degree finiteness for nontorsion units of log measure tending to zero.

## Applying the count

In the binary case the native support in (1) has $`\ln K_*\le (1+o(1))\ln K`$ directly by transfer. In the ternary case the native support is contained in the full two-fold sum of the native binary word, giving $`\ln K_*\le(\log_2 3)\ln Y_n(\alpha)`$. At the prime, partitioning the ordinary $`n`$ sites into five residue classes of $`j`$ sites and at most four extra binary sites gives $`Y\le16 K^5`$. Thus in both cases $`\ln K_*\le(C_a+o(1))\ln K`$ and $`d=o(\ln K)`$ by the degree penalty. In particular $`d\le j`$ eventually. Raising (1) to logarithms and using $`|A|\ge K^\delta`$ yields

~~~math
 \delta\lfloor d/r\rfloor\le(C_a+o(1))\log_2(1+bd).
~~~

Together with rank preservation, this proves (2). The inverse image in $`V`$ of a flat in the full quotient has dimension $`s_\delta^{\rm all}+e`$ when the flat realizes the minimum. It captures every endpoint of that flat. This proves the assertion for full collisions.

For the binary word, Louboutin's asymptotic height bound gives $`\ln d\ge((9/4)^{1/3}/3-o(1))g^{-1/3}\ln(1/g)`$. Indeed $`H_\alpha\le(1+o(1))g`$, and $`H_\alpha\ge(9/4-o(1))(\ln\ln d/\ln d)^3`$. Taking logarithms first yields $`\ln\ln d\ge(1/3-o(1))\ln(1/g)`$, and substitution gives the stated bound. By (2) the same bound holds for $`\ln(1+s_\delta)`$ and $`\ln(1+s_\delta^{\rm all}+e)`$. For example, if $`s_\delta^{\rm all}+e\le g^{-B}`$ for fixed $`B>0`$, a uniform positive original binary exponent follows on this class at every sufficiently large eligible prime. An upper bound covering all slow multipliers remains open. [Louboutin's constant as recorded by Voutier](https://arxiv.org/pdf/1211.3110#page=2)
