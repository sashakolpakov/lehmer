# Which smaller fields control the number of visible slow lines

Fix distinct Galois orbits of rational multiplicative lines, represented by power-stable reciprocal nontorsion units $`\alpha_i`$ with $`\ln M(\alpha_i)\le H_0`$ for a fixed ceiling. A rational multiplicative line means equality of some nonzero signed powers up to roots of unity. Each conjugate line of one source consists of a reciprocal pair of its roots. At sufficiently large degree $`d_i=2b_i t_i`$, the pairs split into $`t_i`$ intrinsic blocks of size $`b_i`$, with $`t_i\ll_{H_0}(\ln(3d_i))^{212}`$. The signed action has the two forms used below. [Independent alternating actions and the two sign cases](../../solved-conjectures/research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md)

For a Haar random absolute Galois element $`g`$, let $`Z_i(g)`$ be the number of reciprocal pairs of source $`i`$ whose roots are fixed individually. There is a subfield $`B_i\subseteq\mathbb Q(\alpha_i)`$ of degree $`t_i`$ or $`2t_i`$. Write $`R_i(g)`$ for the number of fixed embeddings of $`B_i`$. At an unramified prime this is its number of degree-one primes. Discard finitely many small block sizes and order the remaining orbits by nondecreasing $`b_i`$, breaking ties arbitrarily. For every $`N`$ one has
```math
 \mathbb E\left(\sum_{i=1}^{N} Z_i-
                  \frac12\sum_{i=1}^{N}R_i\right)^2=\frac N2.             \tag{1}
```
Moreover, with probability one,
```math
 \sum_i Z_i=\infty\quad\Longleftrightarrow\quad\sum_i R_i=\infty,
 \qquad
 \frac{\sum_{i\le N} Z_i}{\tfrac12\sum_{i\le N}R_i}\longrightarrow 1
       \quad\text{if }\sum_iR_i=\infty.                                  \tag{2}
```
Thus the event of infinitely many visible pairs from distinct source orbits can be tested using fields of degree at most $`2t_i`$. The proof allows later block fields to intersect earlier splitting fields.

## The outer fields and the within-block groups

In the independent-sign case take $`B_i`$ to be the fixed field of the stabilizer of the block containing the pair of $`\alpha_i`$. Its degree is $`t_i`$. On a block of size $`b`$ the signed splitting group contains $`F=U_b\rtimes A_b`$, with $`U_b`$ all even sign changes, independently on all blocks. In the coherent-sign case the signed action preserves a partition of each block of roots into two halves. A pair has one root in each half. Take the stabilizer field of the half containing $`\alpha_i`$; it has degree $`2t_i`$. On each block the group $`F`$ is the pure alternating group $`A_b`$. Indeed the preimage of $`A_b^{t_i}`$ in the blockwise action is then contained in $`\{\pm1\}^{t_i}\times A_b^{t_i}`$, and its commutator maps onto the perfect alternating product with no sign components. In both cases the root stabilizer is contained in the specified stabilizer, so $`B_i\subseteq\mathbb Q(\alpha_i)`$. The product of the indicated $`F`$ on a single orbit's blocks is normal in its full signed action; the quotient embeds in an extension of $`S_{t_i}`$ by an abelian group. [Block stabilizers and coherent halves](../../solved-conjectures/research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md#the-signs-on-reciprocal-pairs)

Each $`F`$ is perfect at large $`b`$, and every nontrivial quotient of $`F`$ has a further quotient $`A_b`$. For the signed case $`[U_b,A_b]=U_b`$. The vectors with two nonzero coordinates span $`U_b`$, and each is the difference of one such vector and its image by a three-cycle fixing one of its coordinates. Since $`U_b`$ is abelian and $`A_b`$ is simple, the claim follows. The map to a nonabelian simple quotient is the unsigned projection up to automorphism.

## Independence between blocks of distinct sources at the same size

Fix a large size $`b`$ and any finite collection of source orbits of that size together with any previously selected orbits of smaller sizes. Let $`G`$ be their joint signed image. Map $`G`$ to the full earlier actions and, at size $`b`$, to the quotients by the products of the within-block groups $`F`$. Call the kernel $`N`$. Then
```math
                         N=\prod_{\text{current blocks}} F.              \tag{3}
```

For all retained orbits $`t_i\lt b_i`$, by the block-size bound. The target of the map has no $`A_b`$ section (a quotient of a subgroup). Each earlier signed action is built from abelian groups and subgroups of symmetric groups of degrees $`b_i,t_i\lt b`$. Each current quotient uses only abelian groups and subgroups of $`S_{t_i}`$. A symmetric group of smaller degree has order less than $`|A_b|`$, and the property of having no $`A_b`$ section is preserved by extensions, subgroups and finite products. The image of $`N`$ in each current orbit is normal there, and quotienting by it gives an image of $`G/N`$. Thus it contains every individual $`F`$ of that orbit, since otherwise a nontrivial quotient of $`F`$ would occur as a subgroup of this image. Hence $`N`$ is subdirect on all the individual groups in (3).

Two different blocks of the same orbit already have full projection onto their two unsigned alternating factors. If the projection for two blocks of different orbits onto $`A_b\times A_b`$ is proper, it is the graph of an automorphism. At $`b\ge7`$ every automorphism of $`A_b`$ comes from a permutation of its natural letters, and its centralizer on the letters is trivial. Consequently the two blocks of lines have a unique bijection equivariant for $`N`$. By normality its translates give the same unique matching for each possible pair of target blocks. Thus a matched ordered pair of lines from sources $`i,j`$ has at most $`b t_i t_j`$ Galois images. Pick a conjugate unit on each line. These two units are multiplicatively independent, since their lines come from different rational Galois orbits. The degree $`D`$ of their joint field is at most $`4b t_i t_j`$ by the two possible signs of each unit.

The product-of-heights theorem gives $`D h(\alpha_i)h(\alpha_j)(\ln(3D))^A\gg1`$ for an absolute $`A`$, with $`h`$ the absolute logarithmic Weil height. Since $`h(\alpha_i)\le H_0/(2bt_i)`$ and similarly for $`j`$, this forces $`b\ll H_0^2(\ln(3D))^A`$. The bound on the $`t_i`$ gives $`\ln(3D)=O_{H_0}(\ln(3b))`$. This contradiction for sufficiently large $`b`$ is uniform over the chosen collection. [Amoroso and David, Theorem 1.6](https://doi.org/10.1515/crll.1999.058) · [Matched-pair height argument within one orbit](../../solved-conjectures/research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md#ruling-out-linked-alternating-factors)

Finally, a subdirect subgroup as above whose unsigned alternating projections are pairwise full is the entire product. Induct on the number of factors. If the subgroup projected onto a product of the preceding factors and onto $`F`$ separately but not onto their product, Goursat's lemma would give a shared nontrivial quotient. A further simple quotient is $`A_b`$. A surjection of a direct product onto this simple nonabelian group factors through a single factor, because the images of all factors are commuting normal subgroups. This forces a diagonal pair of unsigned projections, which has just been excluded. This proves (3). There are only finitely many source orbits at any bounded $`b`$, since the block bound then bounds $`t_i`$ and the degree, and Northcott applies.

## Conditional visibility and its fluctuations

For each size, first reveal its joint quotient by (3) with the past known. Next reveal the signed action on its source orbits one orbit at a time. Formula (3) makes the remaining within-block groups uniform and independent on the prescribed cosets. This also holds in the absolute Galois group by Haar measure and projection. Write $`\mathcal H_i`$ for the information before revealing the within-block action of source $`i`$, including the previously revealed sources. Then $`R_i`$ is known and
```math
      \mathbb E(Z_i\mid\mathcal H_i)=\frac{R_i}{2},
       \qquad \mathrm{Var}(Z_i\mid\mathcal H_i)=\frac{R_i}{2}.            \tag{4}
```
In the independent-sign case each preserved block has a uniform permutation in a parity coset. At any one or two fixed letters the signs are independent fair bits, since at least one remaining sign can absorb the parity condition. Transitivity on letters and ordered pairs gives first and second factorial moments $`1/2,1/4`$ for the visible-pair count in that block. Its variance is $`1/2`$. There are $`R_i`$ preserved blocks. In the coherent case only blocks with both halves preserved contribute. There are $`R_i/2`$ of them, each with first and second factorial moments both one and variance one. Different blocks contribute independently in either case.

The centered variables in (4) are orthogonal martingale differences, allowing a zero increment at the intermediate reveal of a quotient. Each $`B_i`$ has transitive action on its embeddings, so $`\mathbb E R_i=1`$. Summing (4) proves (1), and in particular the difference in (1) divided by $`N`$ tends to zero in mean square. For the almost-sure ratio put $`A_i=1+\sum_{j\le i}R_j/2`$ at its intermediate reveal. The martingale with increments $`(Z_i-R_i/2)/A_i`$ has bounded second moment because $`\sum_i (A_i-A_{i-1})/A_i^2\le\int_1^\infty x^{-2}\,dx`$ with $`A_0=1`$. It converges almost surely. On the event $`A_i\to\infty`$, Kronecker's lemma gives (2). When $`A_i`$ stays bounded, only finitely many nonnegative integers $`R_i`$ are nonzero, and $`R_i=0`$ forces $`Z_i=0`$.

## A test using intersections of smaller fields

Set $`d'_i=[B_i:\mathbb Q]`$, $`w_i=1/d'_i`$ and $`W_N=\sum_{i\le N}w_i`$. Suppose $`W_N\to\infty`$. Let $`c_{ij}`$ be the number of field factors of the finite étale algebra $`B_i\otimes_{\mathbb Q}B_j`$. Burnside's lemma on ordered pairs of embeddings gives $`\mathbb E R_iR_j=c_{ij}`$. Also $`R_i^2\le d'_i R_i`$. Therefore
```math
 \mathrm{Var}\!\left(\sum_{i\le N}w_i R_i\right)
 \le W_N+2\sum_{i\lt j\le N}w_iw_j(c_{ij}-1).                              \tag{5}
```
If the second term is $`o(W_N^2)`$ along a subsequence, then $`\sum_iR_i=\infty`$ almost surely. Indeed along that subsequence the weighted count divided by $`W_N`$ tends to one in probability and the counts increase. This includes pairwise linearly disjoint $`B_i`$, for which $`c_{ij}=1`$. If instead $`c_{ij}\le C`$ uniformly on the chosen family, the second moment inequality gives $`\Pr(\sum_i R_i=\infty)\ge1/C`$: take a bound at an arbitrarily small fixed fraction of $`W_N`$, send $`N`$ to infinity and then let the fraction decrease to zero. Formula (2) transfers both conclusions to visible lines.

If $`\ln M(\alpha_i)\lt u`$ for every member of the selected family, these probabilities bound below the lower prime density of having at least $`k`$ separated slow lines for every fixed $`k`$. For each finite prefix use the visible reciprocal pairs in the common splitting field; they supply distinct high-order slow lines outside a density-zero set, by native binary counting and the cross-line norm sieve. Then increase the prefix and use monotonicity on the Haar space. The same statement holds if only classes of size at least $`n/\omega(p)`$ are kept, for any prescribed $`\omega(p)\to\infty`$ and sufficiently small fixed $`u`$. In particular the hypothesis for almost-sure divergence in (5) gives density one for each such fixed threshold. The availability of a family satisfying the correlation hypothesis in (5) under failure of Lehmer remains open. [Transfer to large slow classes at the original width](how-often-many-distinct-slow-multiplicative-lines-occur.md#counting-only-classes-containing-many-slow-multipliers)

## The full distribution within a range of degrees

Fix $`A\ge1`$. For any collection of distinct source orbits with $`D\le d_i\le D^A`$, put $`S=\sum_i Z_i`$, $`R=\sum_iR_i`$, and let $`b_*`$ be the smallest block size in the nonempty collection. Conditional on the joint action on the within-block quotients, the total variation distance satisfies
```math
 d_{\mathrm{TV}}\!\left(\mathcal L(S\mid\text{quotients}),
                 \mathrm{Poisson}(R/2)\right)
       \le C b_*^3 2^{b_*}/b_*!.                                         \tag{6}
```
This holds for all sufficiently large $`D`$ depending on $`H_0,A`$. The error tends to zero uniformly over the collection, including its cardinality and all quotient values. After averaging, the same error bounds the distance between the prime-density law of $`S`$ and the mixture obtained by drawing a Frobenius element in the normal closure of the fields $`B_i`$ and then a Poisson variable of mean $`R/2`$. For example, the density of no visible pair differs from $`\mathbb E e^{-R/2}`$ by at most the error in (6).

Indeed the smallest $`b_i`$ is at least $`D/(C_{H_0,A}(\ln(3D))^{212})`$, whereas the largest $`t_i`$ is $`O_{H_0,A}((\ln(3D))^{212})`$. Thus no joint quotient action contains any of the current $`A_{b_i}`$ as a section. The proof of (3) now applies to all sizes in the collection at once. Pair projections at equal sizes are full by the matched-pair height argument, and different sizes have nonisomorphic nonabelian simple quotients. Goursat's argument again yields the whole product of within-block groups. Given the quotients, the total $`S`$ is consequently a sum of independent contributions from active blocks, with means $`\lambda_j=1`$ or $`1/2`$ as in (4). The total of the means is $`R/2`$.

For an active block of size $`b`$ write $`X`$ for its contribution, $`\lambda=\mathbb E X`$ and $`P_\lambda`$ for a Poisson variable of mean $`\lambda`$. One has
```math
 \sum_{k\ge0}(1+k)^2
      \left|\Pr(X=k)-\Pr(P_\lambda=k)\right|
       \le C b^3 2^b/b!.
```
For the fixed-point count in a prescribed parity coset, set $`h=b-k`$. For $`k\le b`$ the unsigned derangement formula and the absolute parity difference at most $`h+1`$ bound the difference from $`e^{-1}/k!`$ by $`(b+2)\binom bk/b!`$. Here the remainder of the alternating partial sum for $`e^{-1}`$ is at most $`1/(h+1)!`$. Summing with the weights and adding the Poisson tail at $`k>b`$ proves the assertion for $`\lambda=1`$. Independent fair thinning contracts the indicated weighted sum since it only reduces the value and takes a Poisson variable of mean one to one of mean $`1/2`$. In the signed block the actual thinning differs only when all $`b`$ letters were fixed, an event of probability at most $`2/b!`$. This gives the estimate also for $`\lambda=1/2`$.

Let $`X^s`$ denote a size-biased version of $`X`$, so $`\Pr(X^s=k)=k\Pr(X=k)/\lambda`$. The preceding bound permits a coupling with $`\mathbb E|X+1-X^s|\le C b^3 2^b/b!`$. Indeed $`P_\lambda^s-1`$ has precisely the law of $`P_\lambda`$. For each of $`X`$ and $`X^s-1`$, match its common masses with $`P_\lambda`$ and transport the remainder at cost at most the sum of $`k`$ times the absolute mass differences. The displayed weighted estimate controls both costs since $`\lambda\ge1/2`$. For the sum of independent blocks, size-bias a single block chosen with probability proportional to its mean and leave the others unchanged. The Poisson size-bias inequality gives, for $`\lambda_{\rm tot}=R/2>0`$,
```math
  d_{\mathrm{TV}}(S,P_{\lambda_{\rm tot}})
     \le (1-e^{-\lambda_{\rm tot}})\mathbb E|S+1-S^s|
     \le C\max_j b_j^3 2^{b_j}/b_j! .
```
All laws in this calculation are conditional on the given quotients. For large block sizes the maximum is attained at $`b_*`$ or bounded by its value there. When $`R=0`$, both variables vanish. This proves (6). [Chen, Fang and Shao, Theorem 2](https://www3.stat.sinica.edu.tw/statistica/oldpdf/A23n45.pdf#page=4)
