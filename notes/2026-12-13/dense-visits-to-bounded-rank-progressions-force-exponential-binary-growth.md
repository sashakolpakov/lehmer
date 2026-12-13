# Dense visits to bounded-rank progressions force exponential binary growth

Let $`n=\lceil\log_2 p\rceil`$ and let $`\Sigma_J(x)`$ consist of the subset sums of the powers $`x^j`$ at indices in $`J\subset[0,n)`$. Write $`\Sigma_n(x)`$ for all indices. Fix an integer $`r\ge1`$, $`0<\epsilon<1`$ and $`0<\eta\le1`$. At every sufficiently large prime in $`X<p\le2X`$, with at most $`X^{1-\epsilon/2}`$ exceptions, the following holds simultaneously for all multipliers of order greater than $`2n`$ and all translated generalized arithmetic progressions $`B`$ on up to $`r`$ generators. Assume
```math
              |B|\le p^{1-\epsilon},\qquad
              J=\{0\le j\lt n:x^j\in B\},\qquad |J|\ge\eta n.
```
Then
```math
      \ln|\Sigma_n(x)|\ge c_{r,\epsilon}n,\qquad
      \ln|\Sigma_J(x)|\ge c_{r,\epsilon,\eta}n                         \tag{1}
```
with positive constants. In the first bound even an arbitrarily small *fixed* visit fraction gives the same full-orbit growth exponent. The onset can depend on that fraction. The size of the progression is its cardinality in the prime field, allowing arbitrary coincidences among its presented elements. Dilation of the orbit by any common nonzero scalar is included by dilating the progression inversely.

The same conclusion applies to arbitrary sets of cardinality at most $`p^{1-\epsilon}`$ with doubling constant bounded by $`K`$, with the growth constant depending on $`K,\epsilon`$. The Green–Ruzsa theorem contains each such set in a coset progression of rank $`O_K(1)`$ and size $`O_K(|B|)`$. For large $`p`$ this size is at most $`p^{1-\epsilon/2}`$ and less than $`p`$, so the subgroup in the prime field is trivial. Apply (1) to the containing progression for the full support. The visiting-sites bound follows from the mask inequality below applied to the original visits. [Green and Ruzsa, Theorem 1.1](https://arxiv.org/pdf/math/0505198#page=2)

For rank one the bound applies to translated intervals of length $`p^{1-\epsilon}`$. At the smaller square-root cutoff a stronger conclusion gives injectivity on a whole equal-cardinality layer. For higher ranks the proof below uses a short polynomial relation among differences of the visiting powers. [Exact equal-cardinality result at the square-root cutoff](dense-visits-to-a-square-root-interval-force-distinct-binary-sums.md)

## An integer polynomial for every sufficiently dense visit set

Choose $`K=\lceil 8r/\epsilon\rceil`$ and $`D=\lceil4(K+1)/\eta\rceil`$. One interval of length at most $`D`$ contains $`K+1`$ distinct visits for all large $`n`$, by partitioning the full index range and counting visits. Translate its chosen indices by the first one, obtaining $`0=t_0<t_1<\cdots<t_K<D`$. Write the box underlying $`B`$ with coordinate intervals $`[0,L_i-1]`$. For the $`K`$ differences from the first visit, choose any representatives with coordinates in $`[-(L_i-1),L_i-1]`$ in the untranslated coordinate system. All linear combinations with coefficients in $`[0,h]`$ lie in a symmetric box of widths at most $`2Kh(L_i-1)+1`$. Coordinatewise covering shows its image is covered by at most $`(2Kh+1)^r`$ translates of $`B`$, hence has size at most $`(2Kh+1)^r|B|`$.

Set $`h=\lceil[2(3K)^r |B|]^{1/(K-r)}\rceil`$. The $`(h+1)^K`$ combinations outnumber their possible values. A collision, divided by the first power, gives
```math
           Q(x)=0,\qquad Q(T)=\sum_{i=1}^K a_i(T^{t_i}-1),\qquad
                |a_i|\le h .                                          \tag{2}
```
The $`t_i`$ are distinct and some $`a_i`$ is nonzero, so $`Q`$ is a nonzero integer polynomial. The anchor coefficient is determined by the other coefficients. There are at most
```math
           X^{K(1-\epsilon)/(K-r)+o(1)}\le X^{1-3\epsilon/4+o(1)}
```
possible $`Q`$ on the dyad, because $`D,K`$ are fixed. This catalogue is independent of the multipliers, translates and generators.

## What lifts at the remaining primes

Take $`m_0=\lfloor\epsilon\log_2 X/16\rfloor`$. For every primitive irreducible factor $`P`$ of a catalogued $`Q`$ and every nonzero signed word polynomial $`W(T)=\sum_{j<m_0}w_jT^j`$ with $`w_j\in\{-1,0,1\}`$, exclude primes dividing the resultant whenever it is nonzero. There are at most $`3^{m_0}\le X^{\epsilon/8}`$ possible words. Each nonzero resultant has logarithmic magnitude $`O_{r,\epsilon,\eta}((\ln X)^2)`$. For example, the leading-coefficient product formula gives
```math
            |\mathrm{Res}(P,W)|\le m_0^{\deg P}M(P)^{m_0},
```
where $`M(P)`$ is multiplicative Mahler measure. Primitive integer factors have $`M(P)\le M(Q)`$, and $`M(Q)\le\sum|\mathrm{coefficients}(Q)|\le2Kh`$. Each nonzero resultant has at most $`O_{r,\epsilon,\eta}(\ln X)`$ dyadic prime divisors. Combining the counts gives at most $`X^{1-\epsilon/2}`$ primes for large $`X`$.

At each remaining prime choose a primitive irreducible factor $`P`$ of (2) vanishing at $`x`$. Such a factor exists since its content divides a nonzero coefficient of modulus at most $`h<p`$ for all large $`p`$. For a complex root $`\alpha`$ of $`P`$ we have
```math
             W(x)=0\ \Longleftrightarrow\ W(\alpha)=0
                         \qquad(\deg W\lt m_0)                             \tag{3}
```
for signed words. The forward implication follows from the sieve. For the reverse implication apply Gauss's lemma and reduce the integral divisibility modulo $`p`$. The full partition into equal binary sums therefore agrees through width $`m_0`$. All translates of this window have the same partition after multiplication by a nonzero scalar.

If that prefix is dissociated, it gives $`2^{m_0}`$ sums. Otherwise $`P`$ divides a nonzero signed word. Remove monomial factors of the word, permissible since $`P`$ cannot be the polynomial $`T`$. The extreme coefficients of the remaining word have absolute value one, so $`\alpha`$ is a unit. All conjugates have modulus less than two by dominance of the leading term for a signed polynomial. These unit factors, of degree at most $`D`$, belong to a fixed finite list by the elementary symmetric coefficient bounds. None is cyclotomic for all sufficiently large $`p`$ since its possible root orders are bounded on the list while $`\mathrm{ord}_p(x)>2n`$. In particular, outside the reductions of this finite list, the entire prefix is dissociated whenever the visit hypothesis holds.

This already gives a positive exponent on the visiting sites. One block of length at most $`m_0`$ contains at least $`\eta n/\lceil n/m_0\rceil`$ visits. In the dissociated case all these sites have distinct binary sums. On the finite unit list there is one integer $`l`$, depending only on $`D`$, such that every listed nontorsion unit has a conjugate of modulus at least $`2^{1/l}`$, by Kronecker's theorem and finiteness. In the chosen block keep the most frequent residue class of visits modulo $`l`$. At that conjugate the highest differing term strictly dominates the sum of all earlier magnitudes, giving distinct binary sums. Equation (3) transfers the distinctions to the prime.

## A full-orbit lower bound independent of the visit fraction

At a remaining prime in the finite-list case, the density of $`J`$ yields $`D+1`$ visiting indices in arithmetic progression with a positive stride $`d`$ bounded solely in terms of $`D,\eta`$. To see this use the finite Szemerédi theorem on a block of sufficiently large fixed length of density at least $`\eta/2`$. Write $`e=[\mathbb Q(\alpha^d):\mathbb Q]`$. There are only finitely many choices for $`\alpha,d`$. [Szemerédi's progression theorem](https://doi.org/10.4064/aa-27-1-199-245)

If $`e>r`$, take the first $`e`$ consecutive differences along the index progression. These modular differences have the form $`c(x^d)^i`$, $`0\le i<e`$, for one nonzero $`c`$. Every difference has a representative in the centered box used above. The same covering argument with $`e`$ coefficients gives a nonzero integer polynomial $`F`$ of degree less than $`e`$ and coefficient height at most $`C_{e,r}|B|^{1/(e-r)}`$ vanishing at $`x^d`$. Its value at $`\alpha^d`$ is a nonzero algebraic integer because of the degree $`e`$. Its norm in $`\mathbb Q(\alpha^d)`$ is divisible by $`p`$ under the reduction at hand. On the other hand its norm has modulus at most $`C_{\alpha,d,e,r}|B|^{e/(e-r)}`$ by the conjugate bounds. Thus $`|B|\gg p^{1-r/e}`$ with constants uniform on the finite list. Comparing exponents gives
```math
                 e\le \lfloor r/\epsilon\rfloor                       \tag{4}
```
for all sufficiently large $`p`$. When $`e\le r`$, (4) holds directly. This uses the positive-density covering argument for a fixed native source, now applied after extracting a finite list from the prime data. [Fixed-source volume obstruction](../2026-12-12/the-rank-and-volume-needed-to-cover-ordinary-powers-in-a-prime-cycle.md#covering-a-positive-fraction-of-the-powers)

In the field $`\mathbb Q(\alpha^d)`$ the relative norm $`\gamma=N_{\mathbb Q(\alpha)/\mathbb Q(\alpha^d)}\alpha`$ is a nontorsion unit. Its factors are $`\alpha`$ times roots of unity because every conjugate over that field has the same $`d`$-th power. Furthermore $`M(\gamma)\le M(\alpha)`$, by multiplying the conjugate triangle bounds on $`\max(1,|\gamma|)`$ over the embeddings of the smaller field. If $`\gamma`$ generates a proper subfield the resulting product counts its Mahler measure with multiplicity. Define $`g_a`$ as the infimum of $`\ln2`$ and all positive log Mahler measures of nontorsion units of degree at most $`a`$, taking $`\ln2`$ if no unit occurs. Then $`g_a>0`$ by finiteness of bounded-degree monic polynomials of measure at most two and Kronecker's theorem. By (4),
```math
                   \min(\ln2,\ln M(\alpha))\ge g_{\lfloor r/\epsilon\rfloor}.
```
At every width $`m`$, the algebraic binary growth theorem gives $`\ln|\Sigma_m(\alpha)|\ge0.44m\min(\ln2,\ln M(\alpha))`$. The finite-width inequality follows from concatenation and subadditivity of log support. When $`M(\alpha)<2`$ a signed word of full width $`n`$ has norm at most $`n^D M(\alpha)^n<p`$ for such a fixed source and all sufficiently large $`p`$. Thus (3) in that case holds at full width. When $`M(\alpha)\ge2`$, or the prefix is dissociated, the width $`m_0`$ suffices. Taken together these estimates give, for example,
```math
       c_{r,\epsilon}=\min\{\epsilon (\ln2)/100,
                          0.44g_{\lfloor r/\epsilon\rfloor}\}.
```
The universal subset-sum inequality for a mask gives $`\ln|\Sigma_J(x)|\ge |J|\ln|\Sigma_n(x)|/(2n-1)`$. Indeed take a uniformly random lexicographically first binary representative of a full subset sum. Its restriction to any set of indices is also the first representative of that restricted sum. Shearer's inequality for the $`2n-1`$ translates of $`J`$ clipped to the window gives the estimate, since each index occurs $`|J|`$ times and each translated mask has at most $`|\Sigma_J(x)|`$ possible partial sums by dilation. In particular $`c_{r,\epsilon,\eta}=\eta c_{r,\epsilon}/2`$ works. [Algebraic binary growth theorem](https://arxiv.org/pdf/1810.13363#page=1) · [Arbitrary-mask subset-sum inequality](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md)

## Strictness at the degree threshold

One can replace the index of $`g`$ in the full-orbit bound by $`\lceil r/\epsilon\rceil-1`$. In fact there is a fixed power gain at the threshold. Fix a nontorsion unit $`\alpha`$ and put $`e_*=\min_{j\ge1}[\mathbb Q(\alpha^j):\mathbb Q]`$. If $`e_*>r`$ and a translate on $`r`$ generators contains at least $`\eta n`$ of its powers at a degree-one reduction, then for all sufficiently large such primes
```math
                      |B|\ge p^{1-r/e_*+c_{\alpha,\eta,r}}             \tag{5}
```
for some $`c_{\alpha,\eta,r}>0`$. This strengthens the exponent bound for a positive fraction of the powers of a fixed source.

Write $`D_\alpha=[\mathbb Q(\alpha):\mathbb Q]`$. Take a small constant $`\xi>0`$ depending on $`\alpha`$, to be specified below. Partition the full window into blocks of lengths between $`\xi\ln p/3`$ and $`\xi\ln p`$. For $`\xi\le1`$ this is possible for large $`p`$, and at least one block has visit density at least $`\eta`$. Partition this block into consecutive disjoint intervals of a sufficiently large fixed length $`L_0(\eta,D_\alpha)`$, discarding an incomplete interval. A positive fraction of them have density at least $`\eta/2`$ for large $`p`$. Each such interval contains, by the finite progression theorem, $`D_\alpha+1`$ visits in arithmetic progression with stride $`1\le d\le L_0`$. Choose one progression per such interval. Pigeonholing over the finitely many pairs consisting of stride and residue class of the start modulo the stride gives two starts $`a,a+dT`$ with the same pair and
```math
                   c_{\alpha,\eta}\xi\ln p\le dT\le\xi\ln p .          \tag{6}
```
Indeed a single pair occurs in a positive fraction of the intervals, whose extreme chosen starts consequently have this separation.

Set $`\beta=\alpha^d`$ and $`e=[\mathbb Q(\beta):\mathbb Q]\ge e_*`$. The first $`e`$ consecutive differences in each chosen progression, divided by one common nonzero field scalar, are the reductions of
```math
     1,\beta,\ldots,\beta^{e-1},\qquad
                  \beta^T,\beta^{T+1},\ldots,\beta^{T+e-1}.            \tag{7}
```
Use coordinates of the power basis of $`\mathbb Z[\beta]`$. The first block is the coordinate unit basis; the columns of the second block are integer vectors. The zonotope $`Z`$ formed from all $`2e`$ segments from zero to these columns has
```math
                      \mathrm{vol}(Z)\gg_{\alpha,d} M(\beta)^T .      \tag{8}
```
Indeed in the embedding space, using the real and imaginary coordinates of a complex pair, the centered zonotope of the first block contains a product of real intervals and complex disks of fixed positive radii. The second block is the image under multiplication by $`\beta^T`$. Adding the products yields a product with each radius at least a fixed constant times $`\max(1,|\sigma\beta|^T)`$. Divide the embedding volume by the fixed covolume of the power basis to get (8).

Choose a constant $`A_{\alpha,d}\ge2`$ so that for $`h=\lfloor p^{1/e}/(A_{\alpha,d}M(\beta)^{T/e})\rfloor`$, every difference of distinct native digit sums on (7) for digits in $`[0,h]`$ has norm of absolute value less than $`p`$. This is possible since each conjugate of such a difference has modulus at most $`C_{\alpha,d}h\max(1,|\sigma\beta|^T)`$. Thus distinct native sums remain distinct in the prime field.

The number of native sums is $`\gg_e h^e\mathrm{vol}(Z)`$ provided $`\xi`$ is sufficiently small. Here is a uniform rounding estimate with the growing parameter $`T`$. In power-basis coordinates the largest column norm in (7) is at most $`C_{\alpha,d}\exp(C_\alpha dT)`$, by applying the fixed inverse embedding matrix to the conjugates, where $`C_\alpha`$ may be taken larger than one plus the maximal positive log modulus of a conjugate of $`\alpha`$. Also $`\ln M(\beta)\le d\ln M(\alpha)`$. By (6) we can fix $`\xi=\xi(\alpha)>0`$ so small that $`h\ge p^{1/(2D_\alpha)}`$ and all column norms are $`o(h)`$. The stride is bounded independently of $`p`$, giving uniformity of the multiplicative constants. Every integer point in the image of the smaller coefficient box $`[h/4,3h/4]^{2e}`$ is realized by integer coefficients within $`[0,h]`$. Round the $`2e`$ coefficients and correct the resulting integral error using the first $`e`$ unit columns. The rounding error has sup norm $`o(h)`$ so these corrections are allowed. Finally the integer points of that smaller image number $`\gg_e h^e\mathrm{vol}(Z)`$: every point in the image of $`[3h/8,5h/8]^{2e}`$ lies within a unit lattice cube centered at an integer point of the smaller image, by rounding the output and absorbing the correction in the first block. Comparing volumes gives the count even for the varying shape $`Z`$.

On multiplying the native sums by the common field scalar from (7), they are contained in the image of the centered coordinate box coverable by $`(4eh+1)^r`$ translates of $`B`$. Hence
```math
       |B|\gg_{\alpha,d,r}
          h^{e-r}M(\beta)^T
          \gg_{\alpha,d,r} p^{1-r/e}M(\beta)^{rT/e}.                  \tag{9}
```
Since $`\ln M(\beta)=de\ln M(\alpha)/D_\alpha`$ by counting conjugates, (6) gives $`M(\beta)^{rT/e}\ge p^{c}`$ for some $`c=c_{\alpha,\eta,r}>0`$. Bounding the finitely many choices of $`d`$, and decreasing $`c`$ to absorb constants, proves (5). In the finite-list application, if $`e_*\ge r/\epsilon`$ then $`e_*>r`$ and (5) contradicts the size hypothesis for all large $`p`$. Thus $`e_*<r/\epsilon`$. Apply the relative norm argument to a stride attaining this minimum. This gives the claimed strict integer ceiling. When that ceiling is one the nontorsion unit alternative is impossible, since the rational algebraic units are $`\pm1`$.

For a small check of (7) and (8), take $`\beta^2=\beta+1`$ in its usual power basis. At separations $`T=4,8,12`$ the two-block planar zonotopes have areas $`15,91,612`$, respectively. These are the sums of the absolute determinants over the six pairs of columns. Direct enumeration with coefficients $`0,\ldots,8`$ gives $`989,4465,6561`$ distinct integer vectors, respectively. This checks the two-block construction at fixed digit sizes. The proof uses $`h`$ large enough compared with the column norms for its volume estimate.

## Coverage using repeated powers from any dense set of positions

Fix $`0<\theta<1`$ and $`0<\eta\le1`$. There is a constant $`c_\theta>0`$, independent of $`\eta`$, such that at typical primes any eligible multiplier with $`\ln|\Sigma_n(x)|<c_\theta n`$ has the following property. For **every** set $`J`$ of at least $`\eta n`$ indices, each element of the prime field is a sum of at most $`\lfloor p^\theta\rfloor`$ terms from $`\{x^j:j\in J\}`$, with repetition. Thus the existence of even one such set of indices requiring more summands forces exponential binary growth on the full orbit.

To prove this put $`A=\{0\}\cup\{x^j:j\in J\}`$, $`K=2^{4/\theta}`$, and $`A_i=2^i A`$ in additive sumset notation. Every $`A_i`$ contains the original selected powers. If $`|A_i|\le p^{1-\theta/4}`$ and $`|A_i+A_i|\le K|A_i|`$, the bounded-doubling corollary gives a full-orbit growth exponent $`c_\theta`$ depending only on $`K,\theta`$. Otherwise every doubling before the size threshold expands by a factor greater than $`K`$. Within $`\lfloor(\theta/2)\log_2 p\rfloor`$ doublings the size must exceed $`p^{1-\theta/4}`$, since $`K^{\lfloor(\theta/2)\log_2 p\rfloor}>p`$ for large $`p`$. The iterated Cauchy–Davenport inequality gives $`u A_i=\mathbb F_p`$ with $`u=\lceil(p-1)/(|A_i|-1)\rceil\le2p^{\theta/4}`$. The total number of original summands is at most $`2p^{3\theta/4}\le p^\theta`$. Zero can be discarded from each representation.

There is a converse characterization of the obstruction in terms of additive structure alone. If the selected powers lie in an affine rank-$`r`$ box of size at most $`p^{1-\epsilon}`$, then the sums of at most $`h`$ of them lie in at most $`(h+1)^{r+1}`$ translates of the original box. Fix the number of terms to fix the translated origin and cover each dilated coordinate interval separately. Consequently $`h=\lfloor p^{\epsilon/(2(r+1))}\rfloor`$ summands cannot cover the field for large $`p`$. Conversely, if a positive-density selection fails to cover the field with $`p^\theta`$ summands, the preceding growth argument necessarily finds an $`A_i`$ of bounded doubling and size at most $`p^{1-\theta/4}`$ containing that selection, even for an arbitrary list. Its containing progression has bounded rank and size at most $`p^{1-\theta/8}`$ for large $`p`$. The passage from this additive obstruction to (1) uses the exact power recurrence.

Consequently on a common relative-density-one set of primes, any sequence of high-order marks with full support exponent strictly below this constant in the limit superior has $`o(n)`$ visits in every such progression. To take all fixed positive visit densities, diagonalize the dyadic exceptional bounds for $`\eta=1,1/2,1/3,\ldots`$. The remaining Lehmer problem includes candidates whose powers avoid every progression of bounded rank and cardinality $`p^{1-\epsilon}`$ in this sense.
