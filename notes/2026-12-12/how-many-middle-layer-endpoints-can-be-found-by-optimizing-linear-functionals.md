# How many middle-layer endpoints can be found by optimizing linear functionals

Let $`u`$ be any fixed nontorsion algebraic unit. Write $`S_n(u)`$ for the subset sums of its powers $`u^0,\ldots,u^{n-1}`$, $`K_n=|S_n(u)|`$ and $`h=\lim_n n^{-1}\log K_n`$. All logarithms are natural. Partition the positions into $`b`$ consecutive blocks of positive lengths $`m_i`$. Prescribe exactly $`k_i`$ ones in each block and let $`L`$ be the set of resulting endpoints. Write $`\Delta=\sum_i|m_i-2k_i|`$. Uniformly over all such choices at this fixed unit,

```math
 \log K_n-h\Delta-O_u\!\big(b\log(2+n/b)\big)
       \ \le\ \log|L|\ \le\ \log K_n.
```

In particular, **every** profile with $`b=o(n)`$ and $`\Delta=o(n)`$ retains the entire ordinary exponential rate $`h>0`$. Yet even if each block is allowed its own real linear functional on the number field, the number of words obtainable as strict maximizers across **all** such interval partitions with at most $`b=o(n)`$ blocks and all their weight profiles is $`\exp(o(n))`$. Thus the constrained endpoints retain the full rate and enumerating their linear extremizers yields zero rate. Both cardinality statements on the native configurations transfer at natural width to all sufficiently large scalar reductions of any fixed $`u`$ with $`M(u)<2`$, including Lehmer’s Salem number. No sparse relation or sign restriction on the conjugates is assumed.

## An equal-weight count at every multiplier

The following inequality works in any field at every nonzero input. Put $`A=S_m(x)`$, $`D=A-A`$, $`C_m=D\cap x^{-m}D`$, and let $`L_{2m,m}`$ denote the set of endpoints of $`2m`$-bit words of weight exactly $`m`$. Then

```math
 |L_{2m,m}|\ \ge\ \frac{|A|^2}{(m+1)|C_m|}
       \ \ge\ \frac{|S_{2m}(x)|}{(m+1)|C_m|}.
```

Choose one representative for each endpoint in $`A`$ and group these representatives by weight. If the class sizes are $`a_0,\ldots,a_m`$, at least $`\sum a_j^2\ge |A|^2/(m+1)`$ ordered pairs of endpoints come from words of the same weight. Keep the first word and complement every bit of the second. Concatenating gives exactly $`m`$ ones, and the original pair $`(v,w)`$ now has endpoint $`v+x^m(T-w)`$ with $`T=\sum_{j<m}x^j`$. At a fixed value of this expression, any two possible second coordinates differ by an element of $`C_m`$, and each second coordinate determines the first. This proves the inequalities. One can replace $`|C_m|`$ by the largest actual multiplicity of an endpoint in the two-block decomposition into distinct block values. This gives a directly measured finite-prime criterion.

## Consecutive blocks in all signatures

Let $`r`$ count the conjugates of $`u`$ on the unit circle, counting a conjugate pair twice. If a word is split before a last block of length $`m`$, then its endpoint has at most $`C_u(1+m)^r`$ decompositions into the two distinct block values. The prefix may have any length $`l`$. Fix a decomposition and compare another one to it. The difference $`v`$ of the last block values is an algebraic integer, and $`u^l v`$ is a difference of prefix values. At an embedding $`\sigma`$ of modulus $`R=|\sigma u|>1`$ this bounds $`|\sigma v|`$ by $`1/(R-1)`$. When $`R<1`$, the last block gives the bound $`1/(1-R)`$, and when $`R=1`$ it gives $`m`$. The box contains $`O_u((1+m)^r)`$ elements of the fixed order: in Minkowski coordinates cover it by that many translates of a fixed bounded box and use lattice discreteness. The prefix value is determined once the last value is chosen. The same bound holds when either block has any fixed restrictions on its bits. [The two-block carry estimate](how-two-block-carries-bound-the-upper-edge-of-the-ordinary-graph.md#the-size-of-the-carry-set-at-a-fixed-source)

For completeness, subadditivity gives $`h=\inf_{m\ge1}m^{-1}\log K_m`$. Stripping the last block at each boundary gives $`K_{jm}\ge K_m^j/[C_u(1+m)^r]^{j-1}`$. Taking $`j\to\infty`$ gives

```math
 e^{mh}\ \le\ K_m\ \le\ C_u(1+m)^r e^{mh}.
```

There is an expanding conjugate by Kronecker's theorem. Choose an integer stride $`a`$ for which its modulus to the power $`a`$ is at least two. On those stride positions every binary word has a different value, since the largest differing power exceeds the sum of the smaller ones in modulus. Thus $`h\ge(\log2)/a>0`$.

Apply the equal-weight inequality with the same carry bound. The central layer of $`2s`$ sites has at least $`K_{2s}/[C_u(1+s)^{r+1}]`$ endpoints, also at $`s=0`$ after increasing the constant. For an $`m`$-site block of weight $`k`$, take $`s=\min(k,m-k)`$. Use the first $`2s`$ sites at weight $`s`$ and fill all other sites with the same fixed bit to reach $`k`$. This supplies at least $`e^{2s h}/[C_u(1+m)^{r+1}]`$ endpoints.

Concatenate these constrained blocks. The two-block multiplicity bound, applied as each last block is stripped, shows that at most $`\prod_{i=2}^b C_u(1+m_i)^r`$ tuples of their distinct endpoints give one outcome. Hence the log cardinality is at least $`(n-\Delta)h-O_u(b+\sum_i\log(1+m_i))`$. Concavity gives $`\sum_i\log(1+m_i)\le b\log(1+n/b)`$, and the fixed-source estimate for $`K_n`$ absorbs its additional $`O_u(\log(2+n))`$ into the same error. This proves the claimed comparison. At natural width $`n=\lfloor\log_2p\rfloor`$, a nonzero difference of native binary words has absolute norm at most $`n^dM(u)^{n-1}`$, where $`d=[\mathbb Q(u):\mathbb Q]`$. For fixed $`u`$ with $`M(u)<2`$ this is less than $`p`$ eventually, so the full binary partition, including each of its constrained subsets, is preserved at every scalar reduction.

## An absolute finite-width estimate in varying degree

For every algebraic unit of degree $`d`$, allowing the source and its signature to vary with the width, the same profile satisfies

```math
 \log|L|\ \ge\ \log K_n-(\log2)\Delta-Cd b\log(2+n/b)
```

with an absolute constant $`C`$. This estimate uses no lower bound for the Mahler measure. If all binary word equalities at the finite mark agree with this lift at width $`n`$, the same estimate applies to the actual finite support and every profile there. More precisely a lower loss of $`\sum_i\log K_{|m_i-2k_i|}`$ suffices in place of $`(\log2)\Delta`$.

At a join of two blocks of lengths $`l,r`$, the upper-block difference in a shared decomposition is at most $`l`$ at every expanding embedding, by dividing a lower difference by $`u^l`$, and at most $`r`$ at every other embedding. In Minkowski space with the maximum norm of the real and complex coordinates, distinct algebraic integers in this order are at least one apart by their nonzero integral norm. Disjoint open balls of radius $`1/2`$ around the possibilities, compared with the containing ball in real dimension $`d`$, give at most $`(1+2(l+r))^d`$ choices. At an individual leaf of length $`m_i`$, use this bound for the two equal data halves in the equal-weight construction. Padding the remaining $`t_i=|m_i-2k_i|`$ sites loses at most a factor $`K_{t_i}`$ from the unrestricted leaf count since $`K_{m_i}\le K_{m_i-t_i}K_{t_i}`$.

Join adjacent leaves in a binary tree by dividing each consecutive list of leaves into two nearly equal counts. Nodes at depth $`j`$ have disjoint spans of total length at most $`n`$, and number at most $`2^j`$. Their combined log multiplicity is at most $`d\,2^j\log(1+2n/2^j)`$ by concavity; $`t\log(1+2n/t)`$ is increasing in $`t`$. The tree has depth at most $`\lceil\log_2 b\rceil`$. Summing the bound from the bottom gives $`O(db\log(2+n/b))`$, by summing the geometric weights $`2^{-i}(1+i)`$. The leaf costs apart from $`\sum_i\log K_{t_i}`$ obey the same bound. The product of unrestricted leaf sizes dominates $`K_n`$, proving the claim. In particular for $`L_0=n/b\to\infty`$, even $`d\le\sqrt{L_0}`$ gives $`o(n)`$ error at the exactly central weights, independently of the individual block lengths.

## Keeping a fixed fraction at Lehmer’s Salem number

Suppose $`\beta`$ is Salem of degree $`d`$, $`k\ge2`$ is fixed, and $`\beta^k<\sqrt2`$. Use $`m`$ consecutive blocks of $`k`$ sites. In each prescribe any weight strictly between zero and $`k`$, with independent choices across the blocks. The constrained endpoints occupy a positive fraction, depending only on $`\beta,k`$, of the full support $`S_{km}(x)`$ at every scalar reduction $`x`$ and every $`m`$. For Lehmer's degree-ten Salem number $`\lambda=1.17628\ldots`$, this applies to $`k=2`$: precisely one bit in *every* adjacent pair is enough, even with linearly many pairs.

Indeed, in block $`i`$ put one bit in its first pair, and fix the remaining $`k_i-1`$ bits among the other $`k-2`$ sites for that block's prescribed weight $`k_i`$. Varying just the pair orientations gives a translate of $`(x-1)S_m(x^k)`$. The number $`\beta^k`$ is again Salem of degree $`d`$: any other conjugate over $`\mathbb Q(\beta^k)`$ would have the same modulus as $`\beta`$, and $`\beta`$ is its only expanding conjugate. The sharp all-prime estimate for Salem numbers below $`\sqrt2`$ thus gives, when $`x\ne1`$,

```math
 |S_m(x^k)|\asymp_{\beta,k}\min\{p,\beta^{km}m^{d-2}\}
             \asymp_{\beta,k}|S_{km}(x)|.
```

The primes admitting $`x=1`$ divide the fixed nonzero norm of $`\beta-1`$. Their full supports have bounded size, so the same positive-fraction statement holds there after decreasing its constant. Lehmer's polynomial takes value $`-1`$ at one. The same comparison also holds natively by the corresponding native count. [All-prime Salem count below the square root of two](../../solved-conjectures/research/lehmer-mahler-measure/many-distinct-binary-sums-at-every-prime-reduction-of-a-salem-number-below-the-square-root-of-two.md) · [Adjacent-pair encoding for prescribed counts](../2026-12-09/how-many-prime-subset-sums-survive-exact-local-hamming-weights.md#adjacent-swaps-and-their-translates)

## Allowing every linear optimum and every set of cuts

Embed the powers in $`\mathbb Q(u)\otimes_{\mathbb Q}\mathbb R`$, of real dimension $`d`$. At a fixed profile optimize a score $`\sum_i\ell_i(z_i)`$ over all allowed words, where $`z_i`$ is the unscaled block value and each $`\ell_i`$ is an arbitrary real linear functional. This includes optimizing any single linear functional of the full endpoint, by absorbing the scalar multiplying each block into its functional. If the maximizing word is strict, every selected site in its block scores strictly above every unselected site there: swapping an offending pair would contradict strictness. Choose a threshold $`t_i`$ between these scores; the extreme weights zero and $`m_i`$ allow thresholds outside the score range. The word is therefore determined by $`n`$ strict signs on at most $`b(d+1)`$ real parameters, from the linear forms $`\ell_i(u^j)-t_i`$ on each block. Conversely any such strict sign choice is the unique maximizing word at its resulting weight profile.

A central arrangement of $`n`$ hyperplanes in dimension $`D`$ has at most $`2\sum_{j=0}^{D-1}\binom{n-1}{j}`$ chambers, with coefficients above $`n-1`$ read as zero. Adding one hyperplane creates at most as many new regions as are cut out on it, giving the bound by induction. There are $`\binom{n-1}{a-1}`$ interval partitions into $`a`$ pieces. Consequently the number of strict extremizers, allowing all choices of at most $`b`$ blocks, independent functionals on them, and arbitrary profiles, is at most

```math
  \sum_{a=1}^b\binom{n-1}{a-1}\,2\sum_{j=0}^{a(d+1)-1}\binom{n-1}{j}.
```

This is $`\exp(o(n))`$ whenever $`b(d+1)=o(n)`$, in particular at every fixed source with sublinear many blocks. Every exposed vertex of the real convex hull of a fixed profile is among the words counted. Indeed a linear functional exposing a vertex can be perturbed within its exposing cone to avoid the finitely many ties between distinct sites in each block. The resulting maximizer within that profile is unique. Under an injective reduction the cardinality bound holds for the residues of all these native extremizers.

The scale in the number of independently scored blocks is sharp. For even $`n=2m`$, use $`m`$ adjacent pairs and prescribe exactly one site in every pair. Either choice in a pair can be made uniquely optimal by its own linear functional because its two site vectors differ. The set of their endpoints is a translate of $`(u-1)S_m(u^2)`$, so it already has positive exponential rate. Earlier bounds on exposed words in the unconstrained cube use a single functional and threshold zero. [Exposed words without layer constraints](../2026-12-09/how-many-ordinary-binary-words-are-isolated-at-a-slow-prime.md#an-exact-check-on-the-limits-of-singleton-counting)
