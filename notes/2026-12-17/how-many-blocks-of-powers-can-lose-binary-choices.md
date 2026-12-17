# How many blocks of powers can lose binary choices?

At an odd prime $`p`$, put $`n=\lceil\log_2p\rceil`$. For a multiplier $`x`$ of order at least $`n`$ let $`Y_n`$ count the subset sums of $`1,x,\ldots,x^{n-1}`$ and put $`g=(\ln Y_n)/n`$. Take $`m\ge q\ge2`$ sites on an arithmetic progression of nonzero integer stride and span at most $`Cn`$, with $`C`$ fixed. Choose a random $`q`$-element block of these sites by **any law in which each pair has the same inclusion probability**. A block has a collision if two different binary subsets in it have equal sums at $`x`$. All probabilities below concern the choice of the block.

If the collision probability stays above a fixed $`\eta>0`$ and $`q`$ is fixed, then $`g`$ has a uniform positive lower bound. For $`q\to\infty`$ under the same probability condition,

~~~math
                 \liminf g\left(\frac{\ln q}{\ln\ln q}\right)^3
                      \ \ge\ \frac9{32}.                                      \tag{1}
~~~

If with probability at least $`\eta`$ one endpoint has at least $`2^{a q}`$ binary representations on the chosen block, for a fixed $`0<a<1`$, the constant in (1) improves to $`9/4`$. Having at most $`2^{(1-a)q}`$ distinct endpoints on that fraction of blocks suffices.

For example, when at least two thirds of seven-site blocks have a collision and the progression has span at most $`24n`$, the full word has $`Y_n>\exp(n/55)`$ at every eligible prime.

These bounds allow a collision to omit arbitrarily many sites of its block, with different signs and omissions on each block. The earlier pair-incidence estimate gave $`1/12`$ for a fixed positive fraction, and $`9/32`$ when every block had a signed relation using every site. [Earlier design bounds](../2026-12-16/ordinary-binary-growth-from-pair-incidences-among-overlapping-collisions.md)

## Rank from pair probabilities

Let $`z\ne0`$ be algebraic of degree $`D`$. On the consecutive powers $`1,z,\ldots,z^{m-1}`$, take the block law above and write $`r_B`$ for the rational rank of its $`q`$ powers. Then

~~~math
 \mathbb E\frac{q-r_B}{r_B}
   \le \frac{q-1}{m-1}\left\lfloor\frac{m-1}{D}\right\rfloor
   \le \frac{q-1}{D}.                                                        \tag{2}
~~~

In particular $`\Pr(r_B<q)\le(q-1)^2/D`$, and $`\mathbb E r_B\ge qD/(D+q-1)`$ by convexity. Both $`\log_2`$ of the support size and the negative base-two logarithm of the largest fair binary atom are at least $`r_B`$. Indeed condition on every site except an independent sublist of size $`r_B`$. All choices on the remaining sites have distinct sums.

To prove (2), use rational coordinates in $`\mathbb Q(z)`$ and view each power as a vector $`v_i`$ in $`\mathbb R^D`$. Real rank in these coordinates equals rational rank. Pad the list at its upper end to $`KD`$ sites, where $`K=\lceil m/D\rceil`$. It partitions into $`K`$ bases, since multiplication by $`z^D`$ is invertible. For a real parameter $`t_i`$ per padded site put

~~~math
 A(t)=\sum_i e^{t_i}v_i v_i^{\mathsf T},\qquad
 F(t)=\ln\det A(t)-K^{-1}\sum_i t_i.
~~~

Cauchy–Binet gives a positive determinant-squared term for each of the $`K`$ disjoint bases. Their geometric mean times $`K`$ gives a lower bound on $`\det A(t)`$ equal to a positive constant times $`\exp(K^{-1}\sum_i t_i)`$. Hence $`F`$ is bounded below. At a minimizer of $`F(t)+\epsilon\|t\|^2`$, which exists by coercivity, we have $`\epsilon\|t\|^2\le F(0)-\inf F`$. Thus $`\nabla F(t)=-2\epsilon t\to0`$ as $`\epsilon\downarrow0`$. Differentiating the log determinant shows that all the numbers $`l_i=e^{t_i}v_i^{\mathsf T}A(t)^{-1}v_i`$ tend to $`1/K`$.

Normalize each $`A(t)^{-1/2}v_i`$ to a unit vector $`u_i`$. These vectors have the same ranks on all sublists as the original powers, while $`\sum_i l_i u_i u_i^{\mathsf T}=I`$. For each original site the sum of its squared inner products with the other original sites is consequently at most $`1/\min_i l_i-1`$, using all padded sites first and then discarding terms. The Gram matrix of a block has rank $`r_B`$ and trace $`q`$. Cauchy–Schwarz on its eigenvalues gives

~~~math
             \sum_{i,j\in B,\,i\ne j}|\langle u_i,u_j\rangle|^2
                       \ \ge\ q^2/r_B-q .
~~~

Each pair occurs with probability $`q(q-1)/(m(m-1))`$. Average this inequality, insert the per-site upper bound, divide by $`q`$, and let $`\epsilon\downarrow0`$. The result is (2) because $`K-1=\lfloor(m-1)/D\rfloor`$. If instead the largest pair probability is at most $`L`$ times the balanced value, the right-hand side of (2) is multiplied by $`L`$.

## Returning to the original prime

Along any sequence with $`g\to0`$, there is a monic irreducible nontorsion unit polynomial $`P`$ with $`P(x)=0\bmod p`$, degree $`d\ll ng/\ln(1/g)`$, and $`H=\ln M(P)\le g+O(e^{-c/g})`$ for an absolute $`c>0`$. Until the end of the proof assume

~~~math
                          d\ln q+CnH\lt\ln p .                                  \tag{3}
~~~

Every binary equality on every block lifts to $`\alpha`$, a complex root of $`P`$. Indeed, shift the corresponding nonzero signed difference to have minimum exponent zero. Its resultant with $`P`$ is divisible by $`p`$ and its absolute value is at most $`q^d e^{CnH}`$. It must vanish. Conversely every native equality reduces at $`x`$, so the binary partition on each block is preserved. [All-prime inverse, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

Reverse the progression if necessary to give it positive stride $`h`$. Remove its common initial power and use $`z=\alpha^h`$ in (2). The element $`\beta=N_{\mathbb Q(\alpha)/\mathbb Q(z)}(\alpha)`$ is a nontorsion unit of degree at most $`D=[\mathbb Q(z):\mathbb Q]`$, since $`\beta^h=z^{[\mathbb Q(\alpha):\mathbb Q(z)]}`$. Also $`\ln M(\beta)\le H`$, by taking the product of the expanding parts over all embeddings. As $`H\to0`$, its degree must tend to infinity by finiteness at bounded measure and degree. Louboutin's bound then gives

~~~math
 H\ \ge\ (9/4-o(1))
           \left(\frac{\ln\ln D}{\ln D}\right)^3,
~~~

since the function on the right eventually decreases. [Louboutin's constant in Voutier, page 2](https://arxiv.org/pdf/1211.3110#page=2)

A collision gives $`r_B\le q-1`$, so its probability is at most $`(q-1)^2/D`$. An endpoint with at least $`2^{aq}`$ representations gives $`r_B\le (1-a)q`$ by the independent-sublist bound, so its probability is at most $`(q-1)(1-a)/(aD)`$. At fixed $`q`$, (3) holds along $`g\to0`$, and either fixed positive occurrence probability would bound $`D`$. This contradicts the degree divergence. At growing $`q`$ it suffices to consider sequences where the scaled expression in (1) is bounded. Then $`g\to0`$ and $`g\ln q\to0`$, so (3) holds since $`\ln p/n\to\ln2`$. The two incidence assumptions give $`D=O_\eta(q^2)`$ and $`D=O_{\eta,a}(q)`$, respectively. Substituting those upper bounds in the decreasing height estimate and using $`H\le(1+o(1))g`$ gives the two stated constants.

For the seven-site example suppose $`n\ge256`$ and $`g\le1/55`$. The explicit all-prime inverse gives $`d\le(\ln p)/12`$ and $`H<3/160`$. Inequality (3) holds since $`(\ln7)/12+(24\cdot3/160)\,256/(255\ln2)<1`$. The occurrence hypothesis gives $`D\le(7-1)^2/(2/3)=54`$. Every nontorsion algebraic unit of degree at most 54 has measure at least the degree-ten benchmark, which exceeds $`e^{3/160}`$. Applying this to $`\beta`$ gives a contradiction. For $`n\le255`$, successively adding a nonzero direction increases the support until it fills the field, giving $`Y_n\ge\min(p,n+1)>e^{n/55}`$. [Explicit inverse and small-width estimate](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [Mossinghoff, Rhin and Wu, minimal measures through degree 54](https://doi.org/10.1080/10586458.2008.10128872) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

A uniform lower bound for unrestricted multipliers would require controlling inputs where sparse block collisions become rare. The rank inequality allows this and quantifies how often those blocks must preserve their binary choices.

## Common targets, including when each block is dissociated

Let $`\mathcal T\subset\mathbb F_p`$ have size at most $`L`$. Count a hit when **some nonempty subset** of a tested block sums to a member of $`\mathcal T`$. Write $`\eta`$ for the probability of a hit. Even with no repeated sums inside any tested block, a hit probability bounded below gives a positive full-word exponent at fixed $`q,L,C`$, provided $`m\ge4qL/\eta`$. The targets and the design may vary with the prime.

Indeed, apply the same lift using $`d\ln(2q)+CnH<\ln p`$ to preserve equalities between any two observed readings. Use exponents relative to the progression start, scaling the targets by the same nonzero scalar. At $`z`$ all hits now belong to one rational linear subspace $`W`$ of dimension $`l\le L`$: choose one native reading for each observed target and take their span. At a hit there is a nontrivial linear combination of the block vectors in $`W`$, allowing zero. Augment the block's normalized vectors by an orthonormal basis of $`A(t)^{-1/2} W_{\mathbb R}`$, the image of the real span. This list of $`q+l`$ vectors has rank at most $`q+l-1`$ at a hit, and hence squared off-diagonal Gram mass at least one by the same trace inequality. Summing over **all padded sites** against the orthonormal basis gives $`\sum_i\|\mathrm{proj}_{A(t)^{-1/2}W_{\mathbb R}}u_i\|^2\le l/\min_i l_i`$. Each original site is included with probability $`q/m`$ by pair balance. Thus the block-to-basis pairs, counted in both orders, add at most $`2l qK/m`$ to the limiting expected Gram bound. This gives

~~~math
 \eta\le \frac{q(q-1)}{m-1}\left\lfloor\frac{m-1}{D}\right\rfloor
               +\frac{2Lq}{m}\left\lceil\frac mD\right\rceil
      \le\frac{q(q-1+2L)}{D}+\frac{2qL}{m}.                            \tag{4}
~~~

Under the size assumption on $`m`$ this forces $`D\le2q(q-1+2L)/\eta`$. The positive rate follows from the degree argument above. At growing $`q`$, if $`L=O(q)`$ and $`\eta`$ stays bounded below, the same argument yields the $`9/32`$ constant in (1). The term involving $`L/m`$ accounts for hits on fixed sites shared by many blocks.

The dimension $`L`$ in (4) can also come from the **rank of a containing progression**. Suppose the successful readings belong to a set $`b_0+\sum_{i=1}^{R}[-K_0,K_0]_{\mathbb Z} b_i`$ of residues, with $`K_0\ge1`$. Put $`L=R+1`$. In the preceding proof, a sufficient lifting condition is

~~~math
 d\left[\ln(q(L+1))+L\ln(\sqrt L K_0)\right]+CnH\lt\ln p.             \tag{5}
~~~

Give each reading one presentation by an integer vector of length $`L`$ with leading entry one. Choose a maximal independent sublist of these parameter vectors of rank $`l\le L`$. A nonsingular $`l`$-column minor and Cramer's rule express each remaining vector in that basis after clearing the common denominator. Every coefficient, including the denominator, is bounded by $`(\sqrt L K_0)^L`$ by Hadamard. The same cleared relation holds for the corresponding prime-field readings, with a signed polynomial of span at most $`Cn`$ and coefficient one-norm at most $`q(L+1)(\sqrt L K_0)^L`$. It either vanishes identically or lifts by (5). The native readings therefore span dimension at most $`l`$, and the proof of (4) applies. This gives the positive rate in particular at fixed $`q,R,K_0,C`$ under the same lower bounds on hit probability and $`m`$. For $`q\to\infty`$ and fixed $`R`$, the constant $`9/32`$ also holds if $`K_0`$ grows at most polynomially in $`q`$, since (5) still holds along every sequence on which the scaled exponent in (1) is bounded.

## One set of exponent gaps for every collision

For a support $`S\subset\{0,\ldots,m-1\}`$ of a nonzero signed collision, its positive gaps are the integers $`j-i`$ with $`i,j\in S`$ and $`i<j`$. Let $`\tau_q`$ be the smallest size of a set of gaps that intersects the positive gaps of **every** collision with at most $`q`$ occupied sites. The value is zero if there are no such collisions. At a native multiplier of degree $`D`$,

~~~math
     \tau_q\le (q-1)^2\,\frac{2m-1}{2m}
                      \left\lfloor\frac{2m-2}{D}\right\rfloor
                 <\frac{2(q-1)^2m}{D}.                                     \tag{6}
~~~

This also holds at the prime mark under (3). No design hypothesis is needed. In particular, $`\tau_q/m\ge\delta>0`$ forces a positive full-word exponent at fixed $`q`$. For $`q\to\infty`$ with the same lower density it gives the constant $`9/32`$ in (1). The earlier bound for this same minimum was $`2q(q-1)^3m/D`$ and gave $`9/256`$ at growing $`q`$. [Earlier hitting set of gaps](../2026-12-16/ordinary-binary-growth-from-pair-incidences-among-overlapping-collisions.md#one-set-of-distances-hitting-every-short-collision)

For the proof construct the unit vectors above on the longer list of $`2m-1`$ consecutive powers, padding to a multiple of $`D`$ as before. By compactness take one limiting Gram matrix as $`\epsilon\downarrow0`$, with entries $`G_{ij}`$ on the unpadded list. Every dependent sublist remains dependent, since the appropriate Gram determinant is zero before passage to the limit. Its diagonal stays one, and each off-diagonal row has squared mass at most $`\lfloor(2m-2)/D\rfloor`$. Define weights on positive gaps by

~~~math
 c_b=\frac1m\sum_{0\le i\lt 2m-1-b}|G_{i,i+b}|^2,\qquad
 \sum_{b=1}^{2m-2}c_b\le \frac{2m-1}{2m}\left\lfloor\frac{2m-2}{D}\right\rfloor .
~~~

For every collision on $`s`$ sites, with $`2\le s\le q`$, translate its support by each of $`0,\ldots,m-1`$. Each translate is dependent, since its relation is multiplied by a common power of the native multiplier. Its Gram matrix has trace $`s`$ and rank at most $`s-1`$. Thus the sum of squared inner products over its **unordered** pairs is at least $`s/(2(s-1))`$. Averaging the translations gives

~~~math
        \sum_{i,j\in S,\,i\lt j} c_{j-i}\ge \frac{s}{2(s-1)}.
~~~

Indeed each fixed pair of sites in $`S`$ ranges over a subset of the starting indices in the sum defining its weight. At least one of the $`\binom s2`$ pairs now has weight at least $`1/(s-1)^2`$. The single set of gaps $`b<m`$ with $`c_b\ge1/(q-1)^2`$ hits all the supports, and the total weight gives (6). Translation only takes place after lifting, so the resultant cutoff uses the original span $`Cn`$. The density hypothesis in (6) gives $`D<2(q-1)^2/\delta`$. Applying the degree argument for (1) proves the growth claims.

The weights give a fractional version with no dependence on $`q`$. Assign nonnegative weights $`w_b`$ to gaps $`1\le b<m`$. Require $`\sum_{i<j,\,i,j\in S}w_{j-i}\ge1`$ for each collision support, counting repeated gaps with multiplicity. Taking $`w_b=2c_b`$ shows that the minimum total weight is less than $`4m/D`$ even for **all** native collision supports simultaneously. The same conclusion holds for every family whose modular relations lift, including all supports when the labeled word partition is preserved. A minimum total weight at least $`\delta m`$ on any such family gives $`D<4/\delta`$ independently of its support sizes.
