# The multiplicative lattice of a large reciprocal record

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ with reciprocal minimal polynomial. Let $H=\ln M(\alpha)$ and assume a **strict degree record**. This means that every nontorsion algebraic unit of degree less than $d$ has log Mahler measure strictly greater than $H$. The conclusions below hold for every sufficiently large $d$ under these hypotheses. There is an absolute ceiling on $H$ already by comparison with the golden ratio.

Write $\mathcal A$ for the $d$ conjugates and $\Gamma$ for the group they generate modulo its torsion subgroup, written additively. Set $r=d/2$. Choose one root $`u_i`$ from each inverse pair. With suitable choices the pairs are partitioned into $t$ blocks $I$ of common size $b=r/t$, with

~~~math
                t\ll H^2(\ln(3d))^{26}.
~~~

The homomorphism taking the $`i`$th basis vector to the class of $`u_i`$ gives exactly one of the following presentations.

~~~math
       \boxed{\displaystyle
       \Gamma\simeq\mathbb Z^r
       \quad\text{or}\quad
       \Gamma\simeq\mathbb Z^r/
               \bigoplus_I\mathbb Z\mathbf 1_I.}                   \tag{1}
~~~

Thus the rank is $r$ or $r-t$. In the latter case deleting any one pair per block leaves a basis of oriented conjugates. No deletion is needed in the first case.

The consequences include injectivity of [the radix products](radix-products-of-conjugates-at-degree-records.md#an-injective-set-of-products-for-every-radix-not-dividing-the-degree) for **every** radix $k\ge2$, a formula for the sum of the heights of the distinct pair products, and a lower bound on the absolute height of every Laurent monomial in the conjugates. The statements are uniform in the lengths of the products and the exponent vectors.

## The two possible lattices

Distinct conjugates have nontorsion quotient. Indeed, otherwise the relative norm to a proper power subfield is a nontorsion unit of smaller degree and log measure at most $H$, by [norm descent](../../research/lehmer-mahler-measure/mahler-gap-for-solvable-splitting-fields.md#descent-to-a-unit-without-torsion-quotients). Thus every nonzero power has degree $d$. Distinct inverse pairs give distinct rational lines in $\Gamma\otimes\mathbb Q$, since a power relation modulo torsion forces the two absolute exponents to agree by equality of the positive heights.

Apply the [independent alternating block theorem](../../research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md) to these lines. In its notation the group on the inverse pairs contains $`\prod_I A(I)`$, the alternating groups acting separately on the blocks. Two roots from distinct pairs in one block are multiplicatively independent and have joint field degree at most $2d(b-1)$. Indeed after choosing an image for the first there are at most $2(b-1)$ choices for the second. The [two-dimensional height estimate within a block](../2026-12-14/when-the-conjugates-of-complex-conjugation-detect-a-salem-unit.md) gives $H\gg\sqrt{d/b}/(\ln(3d))^{13}$, as asserted. In particular $b\to\infty$.

By the [sign dichotomy](../../research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md#the-signs-on-reciprocal-pairs) there are two possibilities.

* The group contains all independent even sign changes in each block. Then the characters on the $r$ coordinates of this sign subgroup are distinct for $b\ge3$. Averaging a relation against one character isolates the corresponding coefficient times a nonzero class in $\Gamma\otimes\mathbb Q$. This proves the free presentation.
* The orientations can be chosen so every Galois element carries the oriented half of each block to the oriented half or the entire inverse half of the target block. The group then contains the ordinary, unsigned $`\prod_I A(I)`$ on the chosen orientations. Indeed its inverse image over that product has a homomorphism to the blockwise signs, and its commutator subgroup has trivial signs and projects onto the perfect product.

In the second case a relation must be constant on each block. To see this, subtract its average over the factor $A(I)$ for one block. The result is a relation supported on the subspace of coordinate sum zero on $I$. This subspace is irreducible over $\mathbb Q$ since $A(I)$ is doubly transitive. For example a commuting orthogonal projector has constant diagonal and constant off-diagonal entries, so it is scalar on that subspace. The entire subspace cannot consist of relations, since pairwise differences are nonzero. This proves the assertion for every block. See also [the independence argument across several blocks](../2026-12-15/the-joint-angular-words-of-an-alternating-block-of-conjugates.md).

Conversely, each block sum really is a relation. The $2t$ oriented halves and inverse halves form a Galois-invariant partition of $\mathcal A$. Their products form one orbit, possibly with repetitions, of degree at most $`2t<d`$. The sum of the positive log moduli of the products is at most $H$ by subadditivity. Strictness forces each product to be torsion, as in [the block product argument (4)](radix-products-of-conjugates-at-degree-records.md#a-divisibility-constraint-on-the-blocks). Hence the integral kernel is exactly the direct sum in (1).

## All radices including two

Let $`v_a`$ denote the class of $a\in\mathcal A$. It is represented by a signed coordinate vector. For any $k\ge3$ the $`v_a`$ are distinct modulo $k\Gamma$. For $k=2$ the only coincidences are inverse pairs. Indeed a difference of two signed coordinate vectors is supported on at most two coordinates. If constant modulo $k$ on each block, it is zero coordinatewise modulo $k$ since $b>2$.

Even at radix two the full ordered products are distinct. More generally take positive integers $`w_0,\ldots,w_{s-1}`$ with $`w_j>\sum_{i<j}w_i`$ for all $j$. Then

~~~math
       (a_0,\ldots,a_{s-1})\longmapsto
                \prod_{j=0}^{s-1}a_j^{w_j},
                \qquad a_j\in\mathcal A,                              \tag{2}
~~~

is injective modulo roots of unity. In particular one may take $`w_j=k^j`$ for any integer $k\ge2$.

For distinct $a,c$ there is a homomorphism $f:\Gamma\to\mathbb Z$ with $`f(v_a)=1`$, $`f(v_c)=-1`$ and $`|f(v_z)|\le1`$ for every conjugate $z$. Assign the necessary signs to the one or two basis coordinates involved, which are consistent even when $c=a^{-1}$. Balance the sum on each block with at most two unused coordinates of values $\pm1$, possible since $b\ge4$. Set all other coordinates to zero. For two words differing last at position $j$, use the functional separating their two letters there. The difference at that position has image $`2w_j`$, larger than the absolute contribution of all earlier positions. This proves (2).

Consequently the discriminant and angular estimates [from (5) onwards](radix-products-of-conjugates-at-degree-records.md#how-many-products-remain-distinct-modulo-a-prime) apply also at the fixed radix two, under the same size hypotheses there. For the cited discriminant bound with general weights take $D=d^s$ and $`U=\sum_jw_j`$. In particular at $s=2$, $k=2$, the simultaneous reduction estimate on all positive-density subsets requires just $\ln d+dH=o(\ln\ell)$ at the auxiliary prime $\ell$.

## Ordinary products and their total height

For any nonempty $B\subseteq\mathcal A$ let $`m=|B|`$ and let $q$ count the inverse pairs fully contained in $B$. Then

~~~math
                 |BB|=\binom{m+1}2-\max(0,q-1).                      \tag{3}
~~~

The same count holds modulo torsion. An equality up to torsion between two pair products yields a relation supported on at most four oriented coordinates. Since $b>4$, (1) gives equality of the signed sums in $\mathbb Z^r$. A nonzero sum of two signed coordinate vectors determines the unordered summands, and the zero sums are exactly the inverse pairs.

Write $\mathfrak h$ for absolute logarithmic Weil height, $`\lambda_i=|\ln|u_i||`$ and $`S=\sum_{z\in\mathcal A\mathcal A}\mathfrak h(z)`$, counting each distinct product once. Then

~~~math
       \boxed{\displaystyle
         S=(d/2+1)H+\frac12\sum_{i,j=1}^r|\lambda_i-\lambda_j|,
          \qquad (d/2+1)H\le S\le dH.}                               \tag{4}
~~~

Indeed the set of products is Galois invariant, so one can sum $`\ln^+|z|`$ in place of the heights. The only repetitions among unordered pairs have product one. For each ordered pair of labels $i,j$ the four signed choices of log radii contribute $`\lambda_i+\lambda_j+|\lambda_i-\lambda_j|`$ to the sum over ordered pairs of roots. To pass to unordered pairs, add the diagonal contribution $2H$ and divide by two. Now use $`\sum_i\lambda_i=H`$ and bound each off-diagonal difference by the sum.

For example let $\Lambda$ be an integer lattice of rank $h>0$ of relations at $\alpha$ on $m$ distinct nonnegative exponent positions, and put $j=m-h$. If $m>j(j+1)/2$, the [diagonal tensor inequality (6)](../2026-12-18/the-products-of-conjugates-and-a-square-root-rank-bound-for-every-mask.md#the-diagonal-of-a-tensor-product) and (4) give

~~~math
         \frac{\ln\det\Lambda}{h}
              \ge \frac{m-j(j+1)/2}{2jh}(d/2+1)H .
~~~

Here $\det\Lambda$ denotes covolume in its span.

## A Euclidean lower bound for all monomials

For $v\in\mathbb Z^r$ put $`u^v=\prod_i u_i^{v_i}`$. In the free presentation let $w=v$. In the second presentation let $w$ be $v$ with its mean subtracted separately in each block. Thus $`\|w\|_2`$ is the distance from $v$ to the real span of the relations. We have

~~~math
      \boxed{\displaystyle
         \mathfrak h(u^v)\ge
          \frac{H}{d}
          \begin{cases}
             \|w\|_2/\sqrt3 &\text{in the free presentation},
             \\ \|w\|_2/(2\sqrt3) &\text{in the second presentation}.
          \end{cases}}                                                \tag{5}
~~~

For a uniform element $\sigma$ of the splitting group write $`L_i=\ln|\sigma u_i|`$. As these are units,

~~~math
        2\mathfrak h(u^v)=\mathbb E\left|\sum_i v_iL_i\right|,
             \qquad \mathbb E|L_i|=2H/d .
~~~

We use a moment estimate. For uniform signs independent in every subfamily of size at most four and $`Z=c+\sum_j a_j\epsilon_j`$, expansion gives $\mathbb E Z^4\le3(\mathbb E Z^2)^2$. Hölder's inequality therefore gives $`\mathbb E|Z|\ge(\sum_j a_j^2)^{1/2}/\sqrt3`$.

In the free case compose $\sigma$ on the right with independent uniform even sign changes on every block. The resulting group element remains uniform. Since $b\ge5$ these signs have the required independence. Apply the moment estimate conditional on $\sigma$, then Jensen's inequality to the Euclidean norm of $`(|v_iL_i|)_i`$. This proves the first line of (5).

In the second case choose $\lfloor b/2\rfloor$ disjoint pairs within each block so that

~~~math
                       \sum_{\{i,j\}}(v_i-v_j)^2\ge\|w\|_2^2.
~~~

Indeed in a uniform such matching the probability of any particular pair is $1/(b-1)$ for even $b$ and $1/b$ for odd $b$. The sum over all unordered pairs in one block is $`b\sum_{i\in I}w_i^2`$. Averaging proves existence.

Compose $\sigma$ on the right with the permutation that swaps a uniform even subset of these matched pairs in each block, independently across blocks. These are pure alternating permutations. For $b\ge10$ the swap signs have four-wise independence. Conditional on $\sigma$, the resulting log modulus is a constant plus a sign sum with coefficients $`(v_i-v_j)(L_i-L_j)/2`$. Moreover for a pair within one block,

~~~math
                    \mathbb E|L_i-L_j|\ge\mathbb E|L_i|=2H/d.
~~~

In fact averaging over the pure alternating permutations fixing $i$ replaces $`L_j`$ by $`-L_i/(b-1)`$, since the block product is torsion. Apply the moment estimate and Jensen's inequality on the vector of absolute coefficients as before. This proves (5).

## The minimum nonzero height

For every nonzero class of $\Gamma$ one has, for sufficiently large $d$,

~~~math
          \mathfrak h(u^v)\ge
                \left(1-\frac1{b-1}\right)\frac Hd.                  \tag{6}
~~~

The generator height $H/d$ itself is attained. In the free case conditioning the sign sum on one coordinate gives $`\mathfrak h(u^v)\ge\|v\|_\infty H/d`$, by pairwise independence. In the second case, **any height strictly below $H/d$ requires every nonconstant block to be, up to sign and addition of a constant, the indicator of a two-element subset**.

To prove this last assertion suppose $`\mathfrak h(u^v)<H/d`$ in the second presentation. Equation (5) gives $`\|w\|_2^2<12`$. Also averaging over the pure alternating permutations fixing a chosen label $i$, including independent permutations of the other blocks, replaces the log modulus by $`b w_iL_i/(b-1)`$. Consequently

~~~math
                  \mathfrak h(u^v)\ge
                      \frac b{b-1}\|w\|_\infty H/d .
~~~

The range of $v$ within each block is then strictly less than two. On each nonconstant block the integers are two consecutive values. After subtracting a constant the entries are, up to a common sign, an indicator of size $1\le k\le b/2$. The contribution to $`\|w\|_2^2`$ is $k(b-k)/b\ge k/2$, so $`k<24`$.

Fix such a block and an embedding. Average first over the pure permutations of all other blocks. Their log contributions have mean zero. By Jensen it suffices for a lower bound to consider the expected absolute sum of $k$ entries sampled without replacement from the centered list of log moduli on the chosen block. The alternating group acts transitively on these subsets for large $b$. Write $a$ for the mean absolute entry of the list. Its average over embeddings is $2H/d$.

At $k=1$ the mean absolute sum is $a$. At $k=2$ the mean with replacement is at least $a$ by Jensen. Equal indices have probability $1/b$ and contribute conditional mean $2a$. Thus the mean without replacement is at least $(b-2)a/(b-1)$.

For $`3\le k<24`$ the mean with replacement is at least $4a/3$. By Jensen we may keep just three samples. Assume $a>0$ and let $p$ be the proportion of positive entries. Conditional on whether each draw is positive, replace it by its mean $a/(2p)$ or $-a/(2(1-p))$. This decreases the expected absolute sum weakly. For three independent draws of these means the expected absolute sum divided by $a$ is $3(1-p)^2$ if $p\le1/3$, $6p(1-p)$ if $1/3\le p\le2/3$ and $3p^2$ otherwise. Each is at least $4/3$ in its range. The bound is automatic for $a=0$.

Discarding samples with a repeated index costs at most $k\binom k2 a/b$ in this last lower bound. Indeed each pair of indices agrees with probability $1/b$, and conditional on agreement every individual draw still has mean absolute value $a$. For large $b$ the mean without replacement is therefore at least $a$. Averaging over embeddings now leaves only $k=2$ possible below $H/d$, and the two-sample bound proves (6).

### Only one more height can enter the minimum

In the second presentation let $i,j$ be any two distinct slots of a single block. All such products $`u_i u_j`$ have the same height, since the blocks are transitive, the orientations move together up to simultaneous inversion and the alternating groups act doubly transitively. The products are nontorsion by (1). We obtain

~~~math
       \min_{v\, :\, [u^v]\ne0}\mathfrak h(u^v)
                 =\min\{H/d,\mathfrak h(u_i u_j)\}.                   \tag{7}
~~~

Indeed if a monomial has height below $H/d$, keep any one of its nonconstant blocks and average over the others as above. Jensen bounds its height below by the two-slot height. The right side is attained.

In particular for **odd $b$** the minimum equals $H/d$. More generally let $p,q,z$ be the fractions of positive, negative and zero entries of the centered list on one block at a given embedding. Write $D$ for the expected absolute sum of two independent draws. If the mean absolute entry $a$ is positive, let $X,Y$ be independent absolute values drawn respectively from the positive and negative parts. Then

~~~math
  D=(1+z)a+2pq\,\mathbb E|X-Y|
       \ge (1+z+|q-p|)a .
~~~

Indeed the means of $X,Y$ are $a/(2p),a/(2q)$. The same-sign draws contribute $(p+q)a$ and the draws with one zero contribute $2za$. The inequality holds also for $a=0$. If $b$ is odd, $`z+|q-p|\ge1/b`$ by integrality. Removing the diagonal gives mean at least $(bD-2a)/(b-1)\ge a$, as required.

For even $b$, the two-slot height can be smaller than $H/d$ only if **more than half the total absolute log radius of the oriented roots** lies on blocks with exactly $b/2$ positive and $b/2$ negative log radii. Indeed on every other block $`z+|q-p|=1-2\min(p,q)\ge2/b`$. Averaging over embeddings amounts to averaging these block statistics uniformly, since simultaneous inversion preserves them. Thus if at least half the mass lies on the other blocks, the average of $D$ is at least $(1+1/b)$ times the average of $a$, again sufficient after removing the diagonal.

These estimates give no absolute positive lower bound on $H$. In particular the monomial bounds are relative to the generator height, which may itself be small.
