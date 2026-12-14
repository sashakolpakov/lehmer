# Forcing isolated diagonals at the scale of the dissociated rank

Let $x$ be a nonzero multiplier in an odd prime field and let $a$ be the length of its power list $1,x,\ldots,x^{a-1}$. Let $b$ be the largest number of positions with all binary subset sums distinct. The following construction uses the original group and the actual subset sums. It applies in particular to the short eligible lists in the cyclic problem.

**Either $b>(a-4)/4$, or there is a cyclic ordering of at least half of the original positions with both of the following properties, for all sufficiently large $b$.**

* All cyclic intervals of length at most $\lfloor b/1000\rfloor$ are dissociated.
* Inside **every** interval of length $m=2b+2$ there is a subinterval of some length $b/1000<j\le2b+2$ giving at least $2^j/(m(m-1))$ isolated diagonals, as defined below.

In particular a family of disjoint witnessing intervals covers a fixed positive fraction of all original positions if $b=o(a)$ and $b\to\infty$. Both the lower and the upper length cutoffs are absolute multiples of the true rank. Under the prime problem's order condition the powers are distinct, and $a\le 3^b$ because a maximal dissociated selection represents each of the other sites by a signed sum. Thus $b\to\infty$ automatically as the eligible widths grow.

## Joining two genuinely dissociated sets

Let $U,V$ be disjoint lists of $k$ positions each, separately dissociated in a finite abelian group. There are selections of at least $k/(32e)-1$ sites in **each** whose union is dissociated. To prove this, let $Z(z)$ sum $z^{|S|}$ over sign assignments on supports $S\subseteq U\cup V$ whose signed sum is zero, including the empty assignment. Uniform character averaging gives
```math
             Z(z)=\mathbb E_\chi\prod_{i\in U\cup V}
                                   (1+2z\Re\chi(v_i)).
```
For $0\le z\le1/2$, use Cauchy–Schwarz for the two halves. Pointwise on $-1\le y\le1$,
```math
      (1+2zy)^2\le (1+4z^2)\left(1+\frac{4z}{1+4z^2}y\right).
```
The linear factors on the right are nonnegative. On either dissociated half their product has character average one, by expanding it and using orthogonality. This proves $Z(z)\le(1+4z^2)^k$.

From each half take exactly $u=\lfloor k/(16e)\rfloor$ positions uniformly, independently between halves. A prescribed support of size $h$ is included with probability at most $(u/k)^h$. Let $D$ be the largest size of a signable support contained in the sample, or zero if it has none. Then $`\mathbb E e^{D/2}\le Z(\sqrt e\,u/k)`$, since each maximum has at least one signing counted by the sum. Hence
```math
             \mathbb E D\le 2\ln Z(\sqrt e\,u/k)\le 8e u^2/k.
```
Some sample meets this upper bound. Greedily delete disjoint signed zero supports until the remaining sample is dissociated. Their union is signable, so the total number deleted is at most $D$. Each half has at least $u-8eu^2/k\ge k/(32e)-1$ survivors. The final inequality follows by rounding down the maximizer $k/(16e)$ of this quadratic, whose derivative lies in $[0,1]$ on the range in question.

## Ordering a fixed proportion of the original list

Fix $0<\epsilon<1$ with $s=\lfloor\epsilon b/2\rfloor\ge2$. The integer translates of a largest dissociated selection, intersected with the original exponent interval, are still dissociated: translation just multiplies all sums by a nonzero scalar. Each original site occurs in exactly $b$ such translates, and there are fewer than $2a$ translates. As long as at least $\epsilon a$ sites remain unused, some translate therefore contains at least $s$ unused sites. Greedily choose disjoint blocks of exactly $s$ sites in this way. Together they cover more than $(1-\epsilon)a$ positions.

Arrange the blocks around a cycle. Reserve disjoint pools of $k=\lfloor s/2\rfloor$ sites at the two ends of each block. At each junction apply the two-set construction to the last pool of one block and the first pool of the next. The pools used at distinct junctions are disjoint. Place the resulting protected sites at the corresponding ends, and put all other sites in the middle of their own block. Each entire block is still dissociated. Any interval of length at most $\lfloor k/(32e)-1\rfloor$ meets at most two blocks, and at a junction it lies wholly in the jointly dissociated protected sets. A single block, if needed, may simply be ordered arbitrarily. At $\epsilon=1/2$ this gives the first assertion, since $k=b/8+O(1)$ and $256e<1000$.

## Why every longer window must contain many diagonals

For a $j$-site ordered interval let $u,v$ be its two end values and $A$ the ordinary subset sums of its $j-2$ middle sites. Its count $r$ is the number of $z$ for which exactly two of $z,z-u,z-v,z-u-v$ are in $A$, at opposite corners of that labeled square. A dissociated interval has $r=0$.

Assume $a\ge4b+4$ so every $m=2b+2$ consecutive sites on the constructed cycle are distinct. Let $Y$ count the endpoints on one such window. Selecting one lexicographically first word for each endpoint gives a family of shattering dimension at most $b$: if a shattered set supported an equality, an earlier equal pattern could replace a later one inside its representative. By Sauer–Shelah,
```math
           Y\le\sum_{i=0}^b\binom{2b+2}{i}
             =2^{m-1}-\tfrac12\binom{m}{b+1}<2^{m-1}.
```
The elementary word-substitution inequality on this same window is
```math
             1-2^{-m}Y\le\sum_{J\subseteq[1,m]}2^{-|J|}r_J ,
```
where $J$ ranges over its intervals of length at least two. To recall why, connect equal words by substitutions on shorter intervals first. At an endpoint the end-bit table has two components precisely at an isolated diagonal, requiring one further substitution. A substitution on $J$ can occur in $2^{m-|J|}$ contexts. At least $2^m-Y$ edges are needed to connect all fibers. [Finite word-substitution proof](isolated-diagonals-of-random-squares-in-the-original-cyclic-subset-sums.md#counting-substitutions-of-words)

The right side thus exceeds $1/2$. There are $m(m-1)/2$ candidate intervals, and every interval through length $\lfloor b/1000\rfloor$ contributes zero. One of the others supplies the claimed count. Partitioning the retained cycle into disjoint windows of length $m$ and omitting its remainder gives at least $\lfloor a/(2m)\rfloor$ disjoint witnesses. Their union has size at least $(1/4000-o(1))a$ when $b=o(a)$ and $b\to\infty$.

The open step in this formulation is to exclude counts as large as $2^j/O(b^2)$ on all those disjoint witnesses at an eligible input with small $b/a$. A saving by a fixed exponential factor there would be sufficient.
