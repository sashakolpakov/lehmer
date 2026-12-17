# Two binary power bases directly in finite characteristic

Let $`K`$ be any finite field of characteristic $`p\ge5`$, let $`B`$ be an invertible $`d`$ by $`d`$ matrix over $`K`$, and let $`U,V`$ be independent uniform binary vectors in $`K^d`$. Put $`r=\min_S\mathrm{rank}_K(B-S)`$ over signed permutation matrices. In nats,

~~~math
 H(U+BV)\ \ge\ \tfrac32d\ln2+
                      \frac{r}{144}\ln(256/245).                        \tag{1}
~~~

The first term is exactly the entropy for a signed permutation. Thus equality with that term characterizes signed permutations in every such field. [Integral two-block estimate](a-surplus-over-the-two-basis-bounds-for-ordinary-binary-powers.md) · [Finite-field collision-entropy comparisons](../2026-12-09/the-fair-collision-cost-of-many-nonrepeating-power-bases.md)

## Testing the sum of opposite readings

Write $`P=U+BV`$, $`M=U-BV`$. Both have entropy $`H(P)`$ by bit complementation. Together they recover both inputs, since two and $`B`$ are invertible. Under the joint law, $`P+M=2U\in\{0,2\}^d`$. Relative entropy against the product of the two marginals is at least minus the logarithm of the product law's probability of this event.

Under the product law the sum is $`U+U'+B\xi`$, where $`U,U'`$ are independent fair cubes and $`\xi=V-V'`$ is independent of them. Define $`v:K\to[0,1]`$ to be one at $`0,\pm1`$, one half at $`\pm2`$, and zero elsewhere. For a fixed shift $`w`$, the probability that the sum of two fair bits plus $`w`$ lies in $`\{0,2\}`$ is $`v(w)/2`$. The five residues are distinct even at characteristic five. Independence over coordinates gives

~~~math
 2H(P)-2d\ln2=I(P;M)
       \ \ge\ d\ln2-\ln\mathbb E\prod_i v((B\xi)_i).                   \tag{2}
~~~

Suppose $`t`$ common rows of $`B`$ admit two disjoint sets of $`t`$ columns giving nonsingular minors. Let $`\mu`$ be the law of $`B\xi`$ on those rows. Parseval gives $`\sum_z\mu(z)^2\le(70/256)^t`$. Indeed each difference digit contributes $`\cos^4(\pi a/p)`$ to the squared modulus of the characteristic function, with $`a`$ the trace to $`\mathbb F_p`$ of its character argument. Keep only the columns of the two minors and apply Cauchy–Schwarz between their products. Each minor preserves uniformity on the dual vector space. The additive trace of each uniform coordinate is uniform in $`\mathbb F_p`$. The mean of $`\cos^8(\pi a/p)`$ is $`\binom84/2^8`$ since its nonconstant frequencies have absolute values at most four. Using $`\sum_{w\in K}v(w)^2=7/2`$ yields

~~~math
 \mathbb E\prod_i v((B\xi)_i)\le(245/256)^{t/2}.
~~~

For $`k`$ the rank distance to all monomial matrices (arbitrary nonzero scalars), one can take $`t\ge k/6`$. Thus the entropy surplus in (2), after division by two, is at least $`k\ln(256/245)/24`$. [Two-minor rank bound](../../research/lehmer-mahler-measure/why-two-adjacent-power-bases-exceed-three-to-the-degree.md#a-quantitative-bound-for-two-bases)

Alternatively choose a minimizing monomial matrix $`M_0`$ and project along the image of $`B-M_0`$. The projections of $`U+BV`$ and $`U+M_0V`$ are identical. Eliminate $`k`$ pivot coordinates for that image and condition on the independent monomial input pairs in the pivot coordinates. The remaining $`d-k`$ coordinates, up to a fixed translation, are independent sums of two bits with coefficients $`1,c_i`$. At least $`r-k`$ entries in the whole monomial are nonsigned, since changing those entries to signs would give a signed permutation at distance at most $`k`$ plus their count. At least $`r-2k`$ survive. Each nonsigned scalar gives four distinct values and entropy $`2\ln2`$. A signed scalar gives $`(3/2)\ln2`$. Projection and conditioning therefore give a surplus at least $`(r-5k)\ln2/2`$. If $`k\ge r/6`$ use the two-minor estimate. If $`k\lt r/6`$ use the projection estimate. This proves (1).

## A scalar subset sum at the original prime

Take two length-$`d`$ blocks at sites $`[0,d)`$ and $`[h,h+d)`$, $`h\ge d`$, and any $`x\in\mathbb F_p^\times`$. Suppose a monic $`Q\in\mathbb F_p[T]`$ of degree $`d`$ and nonzero constant term divides every signed difference on the two blocks that vanishes at $`x`$. Constant shifts of both blocks preserve the assertion. Define

~~~math
 a=\max_{\substack{|u|\lt d\\ c=\pm1}}\deg\gcd(Q,T^{h-u}-c).
~~~

For the ordinary fair endpoint $`Z`$ at $`x`$ on the two blocks, or on a full window containing them,

~~~math
 H(Z)\ge \tfrac32 d\ln2+
        \frac{\ln(256/245)}{1440}\,(d-2a)_+.                           \tag{3}
~~~

Indeed the scalar endpoint on the blocks determines the remainder modulo $`Q`$ by the difference hypothesis. The remainder has the form in (1) with $`B`$ multiplication by $`T^h`$ in the power basis of $`\mathbb F_p[T]/Q`$. Extra independent bits can only increase entropy.

Take a signed permutation at rank distance $`r`$ and partition its columns by displacement $`u`$ and sign $`c`$. In each class the corresponding difference columns are distinct basis powers multiplied by $`T^{h-u}-c`$, up to an invertible power of $`T`$. This multiplication has kernel dimension at most $`a`$, so each class has at most $`r+a`$ members. The commutator of the signed permutation with the shift by $`j`$ has rank at most $`2r`$. On the interior sites its nonzero columns are signed edges of a graph of maximum degree two, whose rank is at least half its number of nonzero edges. Counting same-class pairs gives

~~~math
 \sum_{j\ge1}(d-4r-2j)_+\ \le\ d(r+a-1)/2 .
~~~

If $`r\lt d/4`$, bounding the sum below by $`(d-4r)(d-4r-2)/4`$ gives $`d^2-10dr+16r^2+8r\le2da`$. For $`r\ge d/4`$ the bound $`r\ge(d-2a)_+/10`$ is immediate. This proves (3). If every tested gcd is trivial, the same count gives the stronger $`r>d/8`$. A common divisor $`(T-y)^d`$ at a nonzero scalar $`y`$ gives $`a\le1`$ whenever $`h+d\le p`$, irrespective of the order of $`y`$, because the tested binomials are separable. [Commutator and class count](../../research/lehmer-mahler-measure/why-two-adjacent-power-bases-exceed-three-to-the-degree.md#multiplication-by-a-separated-power)

At the original width $`n=\lceil\log_2p\rceil`$, (3) gives exponential growth in $`n`$ when applicable with $`d`$ proportional to $`n`$. The common-divisor hypothesis need not supply this many dimensions for unrestricted multipliers.
