# How many sums of products of ordinary endpoints cover a prime field?

Fix a nontorsion algebraic unit $\alpha$ of degree $d$, write $P$ for its minimal polynomial and $H=\log M(P)>0$. For each prime with a root $x$ of $P$ modulo $p$, put $n=\lceil\log_2p\rceil$ and let $A$ consist of the subset sums of $1,x,\ldots,x^{n-1}$. For a positive integer $r$, let $J_r(p,x)$ be the smallest number of summands needed to represent **every** residue as a sum of products of $r$ members of $A$. The empty subset gives zero, and $1\in A$, so padding is allowed.

For every fixed $r$, uniformly in the choice of the root, one has

~~~math
 \lim_{p\to\infty}\frac{\log J_r(p,x)}{\log p}
       =\frac1d\max\left(0,1-\frac{rH}{\log 2}\right).
~~~

Moreover, the least product degree at which $J_r$ stays bounded is exactly $\lceil\log 2/H\rceil$. This holds with the number of summands allowed to depend on $P$. When $rH<\log 2$, even $p^{o(1)}$ summands cover a fraction tending to zero. The [eight-summand theorem](the-product-degree-for-eight-sums-of-products-of-ordinary-endpoints.md) treats the separate question of a prescribed budget.

## How many distinct residues a sum can reach

Use the complex embeddings of $K=\mathbb Q(\alpha)$, counting a conjugate pair twice. At an embedding $\sigma$, a native binary sum has absolute value at most $n\max(1,|\sigma\alpha|)^{n-1}$. Every sum of $J$ native products of $r$ such endpoints therefore lies in an embedding box with radii

~~~math
 B_\sigma=J n^r\max(1,|\sigma\alpha|)^{r(n-1)}.
~~~

The order $\mathbb Z[\alpha]$ is a fixed full lattice in the real and complex embedding space. Surround its points with disjoint translates of a bounded fundamental domain. Since all radii are at least one, the number of points in the box is at most $C_P\prod_\sigma B_\sigma$. Reduction cannot increase that number. In particular,

~~~math
  |J A^{(r)}|\le C_P J^d n^{rd}e^{r(n-1)H},
  \qquad A^{(r)}=\{a_1\cdots a_r:a_i\in A\}.
~~~

This gives the claimed lower bound on the exponent of $J_r$ and the density assertion below the threshold.

## Covering by consecutive blocks

For a width $w$, write $S_w(x)$ for the ordinary subset sums at that width. Take $w=r(n-1)+1$. Split the powers through exponent $w-1$ into $r$ blocks starting at $j(n-1)$, $0\le j<r$, with lengths $n-1$ except for the final block of length $n$. A binary sum on block $j$ is a product of one member of $A$, $j$ copies of $x^{n-1}\in A$, and $r-1-j$ copies of one. Hence

~~~math
                    S_w(x)\subseteq r A^{(r)}.
~~~

There is a constant $C_P$ such that, for every sufficiently large $w$ and every reducing prime, digits capped at $b=\lceil C_P(1+(p e^{-wH})^{1/d})\rceil$ cover the field at width $w$. To recall the argument, map real coefficient cubes into the power basis of $\mathbb Z[\alpha]$. The image of the centered unit cube of width $w-d+1$ has volume $\gg_P e^{wH}$. This follows by completing an exterior-power minor of the final $d$ columns by basis columns at the start. Minkowski's theorem applied to the index-$p$ evaluation ideal gives a nonzero kernel element in the cube dilated by $O_P((p e^{-wH})^{1/d})$. Its first $d$ successive powers-of-$\alpha$ multiples are linearly independent kernel elements with representatives of width $w$. Reducing the coordinates of a target in this basis gives a real word of the stated height up to a fixed factor. Its difference from an integral representative is a real multiple of $P$. Rounding the coefficients of the cofactor gives integral digits with an additional cost at most $\|P\|_1/2$ in each position. Translating the signed digit box gives the nonnegative cap. [Volume, ideal and rounding proof](a-finite-degree-cutoff-when-capped-subset-sums-miss-one-residue.md#how-a-fixed-source-fills-the-cyclic-group)

Since $b S_w(x)=\mathbb F_p$, the block inclusion gives $J_r(p,x)\le rb$. Now $w=r n-O_r(1)$ and $n=(\log p)/\log2+O(1)$. This gives the upper exponent and an actual bounded budget as soon as $rH\ge\log2$. There are infinitely many reducing primes, for example the completely split primes of the splitting field. The result concerns every such root at all sufficiently large reducing primes. An absolute upper bound on this least product degree as $P$ varies would give an absolute positive lower bound on $H$.
