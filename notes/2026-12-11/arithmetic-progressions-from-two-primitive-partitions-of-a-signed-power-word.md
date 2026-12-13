# Arithmetic progressions from two primitive partitions of a signed power word

Take a list $`a_1,\ldots,a_n`$ in $`\mathbb F_p`$ and write $`S`$ for its ordinary binary subset sums. The application takes $`a_i=y^{i-1}`$ and $`n=\lfloor\log_2p\rfloor`$. Suppose a signed subword has two different partitions into primitive zero sums. Then $`S`$ contains a progression of at least $`\min(p,5)`$ distinct terms. More generally, if a cell in the intersection of the partitions lies on no cycle shorter than $`k`$, the resulting progression has at least $`\min(p,k+1)`$ terms. There is also a criterion using the joint distribution of several pairs of sites in independently chosen partitions.

## Disjoint readings of the same difference

Choose signs $`v_i=\pm a_i`$ on an occupied set of sites. A primitive part is a nonempty set whose prescribed signed sum vanishes and whose nonempty proper subsets all have nonzero sum. Form the **simple** bipartite graph of two complete primitive partitions $`\Pi,\Theta`$ of the same occupied word. A left part $`B`$ and a right part $`C`$ have one edge precisely when their cell $`B\cap C`$ is nonempty. Orient it from left to right and give it the label

```math
                  z_e=\sum_{i\in B\cap C}v_i.
```

The labels have zero divergence at every vertex. If $`B\subseteq C`$, then primitivity of $`C`$ implies $`B=C`$. Thus the common parts are isolated two-vertex components with zero edge label. Remove exactly these components. Every remaining cell is a nonempty proper subset of both parts and has a nonzero label. If the two partitions differ, there is at least one remaining cell.

Suppose $`q`$ pairwise disjoint sets of physical sites each give a signed representation of the same $`z\ne0`$, with coefficients $`\pm1`$ on each set. Within one such set, take either all sites with coefficient $`-1`$ or all sites with coefficient $`+1`$. The second ordinary reading exceeds the first by $`z`$ in the group. Choosing the second reading on the first $`j`$ sets, for $`0\le j\le q`$, produces a translated progression of difference $`z`$. Its number of distinct terms is $`\min(p,q+1)`$. The coefficients used here may change the word's prescribed signs.

## A progression from a cell or a bundle of cells

Take a remaining edge $`e=uv`$. It cannot be a bridge, since summing the divergence over one side of a bridge gives its nonzero label up to sign. In the graph with $`e`$ removed put $`d=\mathop{\mathrm{dist}}(u,v)`$. For each $`j=0,\dots,d-1`$ take the cut around the radius-$`j`$ ball about $`u`$ in this graph. Every edge of a cut joins distance levels $`j`$ and $`j+1`$, so the cuts are edge-disjoint. In the original graph each of these cuts also crosses $`e`$. By zero divergence the cut edges other than $`e`$ represent its label up to the orientation signs. Together with the cell $`e`$ this gives $`d+1`$ disjoint representations on physical sites. Consequently

```math
 \text{longest progression length in }S\ \ge\ \min(p,d+2).
```

The shortest cycle through $`e`$ has length $`d+1`$. Because this graph is simple and bipartite, this length is at least four. If the longest progression has length $`L<p`$, **every crossed cell in every pair of partitions lies on a simple alternating cycle of length at most $`L-1`$**.

The same argument permits a marked set $`F`$ of edges joining disjoint vertex sets $`U,V`$. Let $`z_F`$ be the sum of their labels with signs taken outward from $`U`$. If $`z_F\ne0`$, the distance $`d=\mathop{\mathrm{dist}}_{G-F}(U,V)`$ is finite. Otherwise the vertices reachable from $`U`$ form a cut whose divergence is $`z_F`$. Take balls about the whole set $`U`$. Each ball with radius less than $`d`$ separates every marked edge with the same sign as before. Its unmarked boundary gives a new representation of $`z_F`$. The progression again has at least $`\min(p,d+2)`$ terms. For one cell, the unit-resistance effective resistance between its endpoints in $`G-e`$ is at most $`d`$, by retaining a shortest path. It therefore gives a computable lower bound in the same formula.

## A circulation around a cycle of layers

Assign each vertex an index in $`\mathbb Z/k\mathbb Z`$ for $`k\ge3`$. Suppose the endpoints of each edge have equal or consecutive indices. For each $`j`$ sum the labels of edges from layer $`j`$ to $`j+1`$, with minus signs on edges oriented the other way. Denote this sum by $`w_j`$. Summing vertex divergences over layer $`j`$ gives $`w_j=w_{j-1}`$. Thus one nonzero $`w_j`$ produces $`k`$ disjoint representations of its value and an ordinary progression of at least $`\min(p,k+1)`$ terms.

Suppose every nonempty signed return on distinct physical sites, with either choice of signs, has at least $`g`$ sites. Then a nonempty boundary occupying fewer than $`g`$ sites already guarantees nonzero flux. In particular, if all $`k`$ layer boundaries are nonempty and their union uses fewer than $`kg`$ sites, at least one boundary has this property. This test can be read from the layer map and the cell sizes.

This can detect progressions even when every cell lies on a square. On a circular ladder with two rows of length $`k\ge4`$ even, orient both rows forward and the rungs from top to bottom. Give the horizontal edges from column $`j`$ to $`j+1`$ top value $`u_j=1+(j\bmod2)`$ and bottom value $`3-u_j`$. Give rung $`j`$ value $`u_{j-1}-u_j`$. These labels have zero divergence and are all nonzero when $`p>3`$. Reorient the graph from one bipartition class to the other, negating labels on reversed edges. Taking one site per resulting label, the incident triples at the two vertex classes give two primitive partitions. Indeed a zero-sum triple of nonzero elements has no proper zero subsum. The column sums are all three, so the progression has at least $`\min(p,k+1)`$ terms.

## A criterion using the probabilities of pairings

Choose the two partitions independently, from any two laws on primitive partitions of the same signed word with $`m`$ occupied sites. For an ordered tuple $`I=(i_1,\ldots,i_{2j})`$ of distinct sites, let $`P_j(I)`$ be the probability under the first law that each successive pair $`(i_1,i_2),\ldots,(i_{2j-1},i_{2j})`$ belongs to one part and that the resulting $`j`$ parts are distinct. Define $`Q_j`$ using the second law. Write $`I'=(i_2,\ldots,i_{2j},i_1)`$ and let $`m_\times`$ be the number of sites outside common parts. If $`S`$ has longest progression length $`L<p`$, then

```math
 \mathbb E m_\times\ \le\sum_{j=2}^{\lfloor(L-1)/2\rfloor}
                          \sum_I P_j(I)Q_j(I').
```

Indeed, for fixed partitions the two pairing events give a simple cycle of $`2j`$ distinct cells, with one chosen site per cell. Conversely each such cycle $`C`$ contributes $`2j\prod_{e\in C}|e|`$ tuples, where $`|e|`$ is the cell's number of sites. Choose any starting cell; the requirement that the first pair share a left part fixes the traversal direction. Every crossed cell belongs to a cycle of length at most $`L-1`$. The charge $`\sum_{e\in C}|e|`$ on one cycle is at most the number of tuples it contributes. Sum over cycles and use independence to obtain the inequality.

In particular consider a sequence with $`m\to\infty`$ and $`p\to\infty`$. If $`\mathbb E m_\times\to\infty`$ and, for each fixed $`j\ge2`$, the inner sum is bounded uniformly in the sequence, then the longest progression grows without bound. One sufficient estimate is that both joint pairing probabilities are $`O_j(m^{-j})`$ uniformly over all tuples. The estimate must hold for simultaneous pairs in distinct parts. Single-pair marginal probabilities do not imply it.

There is a direct lower bound on crossed mass for a common choice of law. For each subword $`V`$ let $`Z(V)`$ count its complete partitions into a fixed collection of allowable primitive parts, with $`Z(\varnothing)=1`$. Use a word $`W`$ maximizing $`R=Z(W)^{1/|W|}\ge1`$ over nonempty subwords, and take two independent uniform partitions. Conditional on the first partition, any of its parts $`B`$ also occurs in the second with probability $`Z(W\setminus B)/Z(W)\le R^{-|B|}`$. If allowable parts have size at least $`g`$, then $`\mathbb E m_\times\ge m(1-R^{-g})`$. The outstanding issue at high-order geometric powers is an upper bound on the short alternating-cycle correlations in the display, or another construction giving nonzero flux through a growing cycle of layers.

## A locality obstruction for distinct lists

Even exponentially many primitive partitions and a small fixed rate for the ordinary subset sums can coexist with universally short overlap cycles on a list of distinct entries. Fix an even $`t\ge4`$ and write $`T=t(2t+1)`$. Choose an integer $`B`$ with $`2T<B<2^{2t}`$. For $`k`$ lanes use the $`n=2tk`$ distinct entries $`B^j,2B^j,\ldots,2t B^j`$ in lane $`0\le j<k`$. Take any prime $`2^n<p<2^{n+1}`$ and let $`k`$ grow. The ordinary endpoint set has digits $`0,\ldots,T`$ in base $`B`$, since $`1,\ldots,2t`$ realize all these integer sums. Its largest integer representative is $`T(B^k-1)/(B-1)<p/2`$ for all sufficiently large $`k`$. Every modular three-term progression consequently satisfies its second-difference equation in the integers. Since each second-difference digit has absolute value at most $`2T<B`$, reduction modulo $`B`$ successively forces each digit to satisfy that equation. A nonconstant progression must vary in some digit. Its length is therefore at most $`T+1`$, and one lane attains equality. The normalized logarithm of the endpoint count is the fixed value $`\ln(T+1)/(2t)`$, which tends to zero as the choice of $`t`$ increases.

Pair the $`2t`$ entries within each lane into $`t`$ complementary pairs summing to $`(2t+1)B^j`$. Assign both signs positive in half the pairs and negative in the others. Each match of a positive pair to a negative pair forms a primitive zero part. The two opposite pairs have distinct entries in $`[1,2t]`$ before scaling, and their common sum exceeds every entry. Independent bijections between the positive and negative pairs therefore give at least $`((t/2)!)^k`$ primitive partitions. Every zero subword has zero signed sum in each lane, by the same digit separation. So every primitive part lies in one lane, and every cycle of cells uses at most $`2t`$ distinct sites. This example specifies arbitrary distinct entries. The unresolved arithmetic restriction is that consecutive entries of the original list must share one common ratio modulo $`p`$.
