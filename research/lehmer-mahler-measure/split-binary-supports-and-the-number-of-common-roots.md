# Split binary supports and the number of common roots

Let $`s_n(x)`$ count the distinct binary subset sums of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$, with $`x\ne0`$. Say that $`y\ne0`$ preserves the collisions of $`x`$ if every pair of binary words equal at $`x`$ is equal at $`y`$. Two tests use only scalar support sizes. At every prime, $`s_{2m}(x)<3s_m(x)-3`$ rules out any second preserving root. For each fixed $`q\ge2`$ and $`\epsilon>0`$, the same conclusion holds at width $`qm`$ if

```math
                s_m(x)>(q^{-2}+\epsilon)p.                                      \tag{1}
```

and $`p,m`$ are sufficiently large in terms of $`q,\epsilon`$. In particular, at two blocks the threshold $`(p+3)/3`$ from the dimension bound below is not asymptotically sharp for geometric powers. The second test applies at logarithmic widths $`qm=\lceil C\log p\rceil+O_q(1)`$. A lower bound for the scalar support on the shorter window is part of its hypothesis. [Common roots of binary collisions](how-many-multipliers-can-preserve-the-same-binary-collisions.md)

## A dimension bound below the prime cardinality

Suppose $`k\ge2`$ distinct multipliers, including $`x`$, preserve the collisions at width $`n\ge k`$. Split the positions into any two masks. If their scalar support sizes are $`1\le a\le b`$, then

```math
 s_n(x)\ \ge\ b+\sum_{j=1}^{a-1}\min(k,b-j)
    \ \ge\ b+ka-\frac{k(k+1)}2 .                                    \tag{2}
```

When $`b-a\ge k`$ the first bound is $`b+k(a-1)`$. The sum formula also covers an empty mask, for which $`a=1`$, and sizes $`b\le k`$. With two equal-length consecutive blocks, (2) gives $`s_{2m}(x)\ge(k+1)s_m(x)-k(k+1)/2`$. For $`k=2`$ this proves the first test and rules out a second root whenever $`s_m(x)>(p+3)/3`$.

To see the transfer to Euclidean dimension, evaluate the words simultaneously at the $`k`$ marks. The two joint supports $`A,B\subset\mathbb F_p^k`$ and their joint sum have the same cardinalities as their scalar projections: set the unused bits to zero to apply collision preservation. The first $`k`$ consecutive power columns are independent by Vandermonde. Thus $`A,B`$ both contain zero and their union spans dimension $`k`$.

Choose a basis from this union, and in each successive coordinate replace every parallel fiber of each set by the initial segment $`0,\ldots,h-1`$ of the same size $`h`$. This simultaneous compression cannot enlarge the sumset. For each decomposition of a projected sum, Cauchy–Davenport gives at least $`\min(p,h_1+h_2-1)`$ points in the original sum fiber. The compressed intervals in that fiber are nested. Compression preserves downward closure in coordinates already treated, because fibers over smaller such coordinates contain those over larger ones. It also preserves each basis vector in its assigned set: that set contains both the vector and zero. After the last compression both sets are downsets in $`\{0,\ldots,p-1\}^k`$, and the sum contains every basis vector. If the ordinary integer sum reached coordinate $`p`$, the two downsets' segments on that coordinate axis would fill the whole modular line. Another basis vector would increase the sum above $`p`$, which is impossible. Thus their ordinary sum has Euclidean dimension $`k`$ and cardinality at most $`s_n(x)`$.

Ruzsa's dimension theorem for two finite Euclidean sets gives (2). Its hypothesis $`a+b\ge k+2`$ holds since the dimensions of the two affine spans sum to at least $`k`$. The theorem gives a lower bound even in its small-cardinality cases, and suffices without an equality classification. [Ruzsa, *Additive combinatorics and geometry of numbers*, Theorems 1.2 and 2.1](https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM2006.3/ICM2006.3.ocr.pdf#page=922)

## Positive-density blocks

More generally, fix integers $`q,k\ge2`$ and $`\delta>0`$. If $`k`$ distinct multipliers including $`x`$ preserve every collision at width $`qm`$ and $`a=s_m(x)\ge\delta p`$, then uniformly as $`p,m\to\infty`$,

```math
                            q^k a\le p+o_{q,k,\delta}(p).                \tag{3}
```

Thus positive scalar density bounds sharing independently of the prime: any fixed $`k\ge2`$ with $`q^k\delta>1`$ is eventually impossible. Taking $`k=2`$ proves (1). Split into $`q`$ consecutive blocks. Their joint supports $`A_i\subset\mathbb F_p^k`$ are centrally symmetric up to translation, each has size $`a`$, and the total sumset has at most $`p`$ points. Every nonzero linear functional takes at least $`h=\min(p,1+\lfloor m/k\rfloor)`$ values on each $`A_i`$. Every consecutive group of $`k`$ power columns forms a Vandermonde basis, so it has a nonzero projection among its columns. Each such binary term increases a proper projected sumset by at least one.

Let $`U=\bigcup_i A_i`$. Distinct blocks satisfy $`|A_i+A_j|\le p`$. Ruzsa's triangle inequality gives $`|A_i-A_i|\le p^2/a`$ by comparison with a different block, and symmetry gives the same size for $`A_i+A_i`$. Thus $`|U+U|/|U|=O_{q,\delta}(1)`$. The Green–Ruzsa theorem encloses $`U`$ in a proper coset progression of bounded rank and size $`O_{q,\delta}(p)`$. Its subgroup is trivial for large $`p,m`$. A subgroup of dimension at least two exceeds the size bound. A line as subgroup would cover $`U`$ using only $`O_{q,\delta}(1)`$ parallel lines, contradicting the projection bound $`h`$ for a nonzero functional vanishing on that line. [Green and Ruzsa, Theorem 1.1](https://arxiv.org/pdf/math/0505198#page=2)

Let $`R\ge1`$ bound the rank of the resulting proper progression $`P`$ in terms of $`q,\delta`$. Its sides of length at least $`(h/2)^{1/R}`$ span $`\mathbb F_p^k`$: otherwise some nonzero functional kills all their generators, so its image on $`P`$ has at most $`h/2`$ points. Choose $`k`$ independent long sides as a basis. Let $`\pi_j`$ delete coordinate $`j`$ in this basis. The sum of the blocks lies in $`qP`$. By fixing the other progression coefficients and using properness to count their ranges,

```math
             \left|\pi_j\left(\sum_i A_i\right)\right|
              \le q^{R-1}|P|(2/h)^{1/R}
              \qquad (1\le j\le k).                                    \tag{4}
```

Compress the blocks in these coordinates successively. For any direction $`t`$ the fiber form of Cauchy–Davenport gives $`\sum_i C_t A_i\subset C_t(\sum_i A_i)`$, where $`C_t`$ denotes compression along that coordinate. For $`t\ne j`$, projection of a compressed set satisfies $`\pi_j C_t A\subset C_t(\pi_j A)`$. Indeed, at a fixed projected fiber the left side has the maximum size of the initial segments over the deleted coordinate, while the right side counts the union of the original fibers. Compression along $`j`$ leaves $`\pi_j A`$ unchanged. Iterating these inclusions bounds every deleted-coordinate projection of the final modular sum by (4).

Let $`D_i`$ be the resulting downsets. Their ordinary sum $`W=\sum_iD_i`$ cannot reach $`p`$ in any coordinate for sufficiently large $`h`$. Otherwise the modular sum would contain the whole corresponding axis line, whose projection still has $`p`$ points upon deleting any other coordinate, in contradiction to (4). Thus $`|W|\le p`$, and (4) also bounds every ordinary projection $`|\pi_j W|`$.

Each $`D_i+[0,1]^k`$ has volume $`a`$. Brunn–Minkowski gives their sum $`W+[0,q]^k`$ volume at least $`q^k a`$. For the upper estimate, enlarge the integer downset $`W`$ along each axis by $`\{0,\ldots,q-1\}`$. At step $`j`$ this adds $`q-1`$ points per nonempty fiber because each such fiber is an initial interval. The number of those fibers is at most $`q^{k-1}|\pi_j W|`$ even after the earlier enlargements. Thickening the final integer set by the unit cube gives

```math
                q^k a\le p+O_{q,k,\delta}(p h^{-1/R}),
```

which proves (3).

Neither test asserts that a short scalar block reaches positive density at every eligible multiplier. In the absence of that hypothesis the unconditional order-$`\log p`$ bound on the number of common roots and the sub-$`\log p/\log\log p`$ sufficient condition toward Lehmer remain distinct. [Unconditional bound and its scope](how-many-multipliers-can-preserve-the-same-binary-collisions.md#an-unconditional-combinatorial-bound)

## Growth from the last digit

Suppose $`k\ge2`$ distinct nonzero multipliers, including $`x`$, preserve all collisions at $`x`$ through width $`N\ge k`$. Put $`s_j=s_j(x)`$. At every individual step $`k\le j\le N`$ one has

```math
                     (s_j-s_{j-1})^k\ge s_{j-k+1}^{\,k-1}.             \tag{5}
```

In particular, $`s_j-s_{j-1}<\sqrt{s_{j-1}}`$ rules out a second preserving multiplier at width $`j`$, even for a sparse support. More generally, summing (5) over any interval $`k\le a\le b\le N`$ gives $`s_b-s_{a-1}\ge\sum_{j=a}^b s_{j-k+1}^{1-1/k}`$. Thus a proposed chain of scalar support sizes can be tested at each step or over any interval.

Write $`J_j`$ for the joint binary support, $`T`$ for the diagonal matrix of the multipliers, and $`v=(1,\ldots,1)`$. Padding shorter words by zeros gives $`|J_j|=s_j\le p`$. For $`j\ge k`$ the set $`J_j`$ contains zero and spans the full space by Vandermonde, so it contains no full affine line. On every line parallel to $`v`$ occupied by $`TJ_{j-1}`$, adding $`\{0,v\}`$ gains at least one point. Since $`J_j=TJ_{j-1}+\{0,v\}`$, its projection along $`v`$ has at most $`s_j-s_{j-1}`$ points.

Take $`A=J_{j-k+1}`$. The inclusions $`T^i A\subseteq J_j`$ for $`0\le i<k`$ bound the sizes of the projections of $`A`$ along all $`T^{-i}v`$ by this same increment. Those directions are a basis by Vandermonde on the inverse multipliers. In that basis the discrete Loomis–Whitney inequality bounds $`|A|^{k-1}`$ by the product of its $`k`$ coordinate projection sizes, proving (5). The finite projection inequality also follows from the entropy chain rule: for a uniform point of $`A`$, summing the entropies after deleting each coordinate counts every original conditional entropy at least $`k-1`$ times, since removing earlier conditioning coordinates can only increase it.
