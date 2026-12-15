# Near-complete equal partitions of sampled power positions

Let $p$ be prime and $x\in\mathbb F_p^\times$. Label the $m$ positions of $1,x,\ldots,x^{m-1}$, allowing repeated values. Let $b$ be the maximum number of positions on which all binary subset sums are distinct. Fix $r\ge2$. On a mask $J$ of $N$ positions, choose $r$ pairwise disjoint parts with equal cardinalities and equal sums. Write $D$ for the minimum number of positions left out, allowing all parts to be empty. Then

~~~math
                   D\le C_r b\quad\text{for every mask},
                   \qquad D\le64b\quad(r=3).
~~~

For $N\ge C'_r b$, the parts can have a common **nonzero** sum while leaving at most $C'_r b$ positions out. Both bounds hold for every choice of signs at the positions. In the other direction, for a uniform $N$-site mask, with probability at least $`1-4\,2^{-s/2}`$, every equal-sum packing covers fewer than $s$ sites if $s\ge36\mathrm e^3N^2/b$ and $p$ is odd. Here $s$ is a positive integer. This probability bound holds simultaneously for every multiplicity $r\ge2$, even when the parts have different sizes. For a prescribed signing the same estimate holds, and replacing $36$ by $64$ permits signs chosen after the mask is seen.

## How many sites a maximal partition misses

The deterministic assertions work for any list of nonzero elements in an abelian group. Take a packing of maximum size and let $U$ consist of its $D$ unused sites. There are no $r$ disjoint nonempty equal-size, equal-sum parts in $U$, since these could be adjoined to the packed parts. Write $Y_U$ for the number of binary subset sums on $U$. The cyclic shift on $r$ colors gives

~~~math
       D\log\frac r{r-1}\le(r-1)\log((D+1)Y_U).                          \tag{1}
~~~

Indeed record the size and sum of the first $r-1$ color classes. The final size and sum are then determined. Let $S$ denote the cyclic shift matrix. On each record fiber the principal submatrix of $(I-S)^{\otimes D}$ is the identity. Any nonzero off-diagonal entry would move a nonempty set of sites forward from every color, with equal numbers and equal sums moved from each color. The matrix has rank $(r-1)^D$ over the reals. Counting the $r^D$ colorings proves (1). In particular the full mask has at least $(3/2)^{D/2}/(D+1)$ binary sums when $r=3$. [Cyclic-shift bound](../2026-12-09/how-many-disjoint-positive-representations-can-share-one-value.md#a-cyclic-shift-matrix-for-genuinely-disjoint-representations)

For $D\ge b$ the representative version of Sauer–Shelah gives $Y_U\le(\mathrm eD/b)^b$. Choose the lexicographically first representative of each sum. Every set of coordinates shattered by these words is dissociated, since a larger of two equal-sum patterns there could always be replaced by the smaller one. This argument continues to apply after any signing, which preserves the dissociated subsets by complementing the negatively signed coordinates. Set $t=D/b$. Since $D+1\le(t+1)^b$, (1) implies

~~~math
       t\log\frac r{r-1}\le(r-1)[1+\log t+\log(t+1)].                    \tag{2}
~~~

This bounds $t$ by a constant depending only on $r$. For $r=3$ the left side exceeds the right at $t=64$ and has the larger derivative thereafter. [Subset-count bound](disjoint-equal-weight-subset-collisions-in-a-prime-cycle.md#the-lower-bound-for-every-list)

To require a nonzero common sum, we first show that every $L=\lceil A_r b\rceil$ sites contain one such packing for sufficiently large $A_r$. Suppose otherwise. Call a nonempty zero-sum subset primitive if it contains no proper nonempty zero subsum. Among primitive $j$-sets containing a fixed site, there are at most $B_r^{j-1}$ choices. Otherwise deleting that site gives an $r$-sunflower by the fixed-petal theorem. Restoring the site gives a nonempty proper core in each primitive set, so the disjoint petals have the same nonzero sum and size. For $r=2$ take $B_2=2$, since two distinct sets already form a sunflower. [Primitive-set argument](../2026-12-09/when-disjoint-positive-representations-can-have-nonzero-sum-at-the-original-prime.md#removing-all-zero-subsums) · [Fixed-petal sunflower theorem](https://github.com/openai/math/blob/main/preprints/An-exponential-bound-for-sunflowers-November-24-2026/README.md)

Retain sites independently with probability $u=1/(4B_r)$. Every primitive set has size at least two because the sites are nonzero. The expected number surviving is at most $Lu\sum_{j\ge2}(uB_r)^{j-1}=Lu/3$. Deleting one site per surviving primitive leaves some sublist of size at least $L/(6B_r)$ with no nonempty zero subsum. Its equal-sum parts would necessarily have nonzero sum. Applying (1) on this sublist gives

~~~math
  \frac{L}{6B_r}\log\frac r{r-1}
       \le(r-1)[\log(L+1)+b\log(\mathrm eL/b)].
~~~

As in (2), choosing $A_r$ sufficiently large contradicts this inequality for every $b\ge1$. Reserve $L$ sites for such a packing and maximally pack the complement, leaving at most $C_r b$ further sites out. Add the reserved parts if the common sum of the complement packing is zero. This proves the claimed bound with $C'_r=C_r+A_r+1$. The proof works in every prime characteristic.

The linear dependence on $b$ is necessary for general cyclic lists. Take $N-b+1$ copies of $1$ and one copy of each $(N+1)2^j$ for $0\le j<b-1$. Choose $p>(N+1)2^{b-1}+N$. The rank is exactly $b$. Equality of subset sums determines the number of ones by reduction modulo $N+1$ and then each singleton indicator by binary expansion. No singleton can belong to disjoint equal-sum parts.

## A random mask and all its weighted relations

Fix a nonempty set $W\subset\mathbb F_p^\times$ of $w$ coefficients. A $W$-relation is a nonempty set of positions whose powers sum to zero with one coefficient from $W$ at each site. For a uniform $N$-mask and every $1\le k\le N$, the expected number of $W$-relations on exactly $k$ sites, counting coefficient choices, is at most

~~~math
                       \left(\frac{2\mathrm e^3 w^2N^2}{bk}\right)^{k/2}.  \tag{3}
~~~

To prove this, give a uniform $k$-subset of all $m$ positions independent uniform coefficients from $W$. The collision probability of its sum is at most $[\mathrm e^2(2m-1)/b]^k/\binom mk$. The constant-weight proof for ordinary coefficients uses only the exponential-moment bound for the character values $z_i=\chi(x^i)$, followed by sampling one position per block of a random balanced partition. In the weighted experiment the corresponding single-site Fourier factors are $z'_i=w^{-1}\sum_{a\in W}\chi(a x^i)$. For arbitrary complex $c_i$, Jensen's inequality gives

~~~math
    \mathbb E_\chi\exp\!\left(\sum_i\Re(\overline{c_i}z'_i)\right)
      \le\frac1w\sum_{a\in W}\mathbb E_\chi
           \exp\!\left(\sum_i\Re(\overline{c_i}\chi(a x^i))\right)
      \le \exp\!\left(\frac{2m-1}{2b}\sum_i|c_i|^2\right).
~~~

Multiplication by each nonzero $a$ permutes the characters. A prescribed negative sign at a site conjugates its character value, which is absorbed by conjugating $c_i$ there. The block argument therefore bounds the weighted collision probability by the same expression for $k\le m/2$. For $k>m/2$ that expression already exceeds one by $\binom mk\le(\mathrm e m/k)^k$. [Exponential-moment and random-partition proof](disjoint-equal-weight-subset-collisions-in-a-prime-cycle.md#the-upper-bound-for-powers)

The mass at zero is at most the square root of the collision probability. There are $w^k\binom mk$ possible inputs, and the chance of including the sites of any one in the random mask is at most $(N/m)^k$. Multiplying these bounds and using the same binomial estimate gives (3).

For any positive integer $s\ge4\mathrm e^3w^2N^2/b$, the probability that the mask contains a relation of size at least $s$ is at most $`\sum_{k\ge s}2^{-k/2}<4\,2^{-s/2}`$. Outside that event a maximal disjoint collection of relations uses fewer than $s$ sites in total, because its union is again a relation whenever the collection is nonempty. Deleting these sites leaves every remaining nonempty weighted sum nonzero. In particular $`W=\{\pm1,\ldots,\pm(B-1)\}`$ modulo $p$ gives injectivity of the entire digit box $`\{0,\ldots,B-1\}`$ on the remaining sites when $2\le B\le p$.

At an odd prime use $`W=\{1,-1,-2\}`$. Assign coefficient $1$ to one part and $-1$ to another in each pair of equal-sum parts. For odd $r\ge3$, first assign $1,1,-2$ to three parts and pair the rest. Their whole occupied set is a $W$-relation. This argument treats every multiplicity at once. Enlarging to $`W=\{\pm1,\pm2\}`$ absorbs every signing simultaneously, including signs selected using the sampled mask. The estimates control the random-mask question when $N/b$ is small. A uniform lower bound for $b/m$ on the required prime multipliers remains open.
