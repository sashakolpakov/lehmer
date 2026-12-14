# How much of a slow power list can be packed by interlaced minimal returns?

Let $I$ consist of $n$ integer positions among the powers of a nontorsion algebraic unit. Write $D$ for the largest number of positions with distinct binary subset sums. A minimal support is an inclusion-minimal nonempty set of positions carrying a signed zero sum. Fix $K\ge1$. Call a support eligible if it is minimal and $|S+S|>K|S|$, where the sumset uses its integer exponents. Two disjoint supports interlace in a given order if four of their sites alternate between the two supports.

If $D/n$ tends to zero, fix any $k\ge2$ and $0<\theta<1$. One can find **a single collection of disjoint eligible supports** with the following property. In any of a prescribed list of orders, the collection can be grouped into batches of $k$ pairwise interlacing supports, with the batches covering at least $(1-\theta)n-o(n)$ original sites. The grouping can depend on the order. Even exponentially many prescribed orders are allowed, with the exponential rate fixed in advance. This applies in particular to reading by residue classes at every stride $1\le s\le n$, sweeping through each class in increasing order.

There is a finite positive estimate in the other direction. If one order has no batch of $k$ pairwise interlacing disjoint eligible supports, then

```math
           \frac{D}{n}\ \ge\ \frac{c_K}{16k^3+2},       \tag{1}
```

where $c_K>0$ is the fraction in the bounded-additive-doubling avoidance theorem. For the family of *all* minimal supports take $c_K=1$ in (1). Independent fair signs on dissociated positions give at least $2^D$ distinct binary sums. The estimate and packing both apply to the original short prime lists because their signed supports agree with those of a nontorsion algebraic unit whenever a collision occurs. [Avoidance of minimal supports of bounded doubling and transfer to the prime list](avoiding-all-minimal-returns-of-bounded-additive-doubling.md)

## Choosing the supports once for all the orders

Call a pair of successive sites of one support an arc. Require one arc from each of the $k$ distinct supports in a batch with endpoints in the order
```math
       u_1<\cdots\lt u_k\lt v_1<\cdots\lt v_k,\qquad (u_i,v_i)\text{ an arc}.
```
This gives the pairwise interlacing claimed above. Let $\mathcal O$ be the finite nonempty list of orders. Suppose $q$ is a positive integer with
```math
     b=k^2q^{-2/3}<1,\qquad |\mathcal O|\,2^n b^{\theta n}<1.                   \tag{2}
```
One collection suffices for all its orders, and in each order the batches cover at least $(1-\theta)n-qD/c_K$ sites. This holds even if batches are removed greedily in any order until no further batch is available. For $|\mathcal O|\le e^{An}$ with fixed $A$, condition (2) requires only a constant $q$ depending on $A,k,\theta$.

First give the sites independent uniform colors among $q$ colors. In a given order, the probability that some collection of disjoint monochromatic blocks of size at least three covers at least $\theta n$ sites and has no $k$ crossing arcs is at most
```math
               \sum_{j\ge\theta n}\binom nj (k^2q^{-2/3})^j.                   \tag{3}
```
Indeed, choose the covered sites. By the set-partition bijection of Chen, Deng, Du, Stanley and Yan, each partition of these $j$ sites with no $k$ crossing arcs gives a distinct walk of $2j$ half-steps through Young diagrams with at most $k-1$ rows. At each half-step one may stay still or change one row by one box, with the direction fixed by the parity of the step. There are at most $k$ choices per half-step. A fixed partition into $v\le j/3$ blocks is monochromatic on each block with probability $q^{v-j}$. This proves (3). Bound it by $2^n b^{\theta n}$ and use (2) to fix a coloring for which no prescribed order admits such a collection. [Chen, Deng, Du, Stanley and Yan, Definition 2.1 and Theorem 3.2](https://math.mit.edu/~rstan/pubs/pubfiles/135.pdf#page=8)

Within each color choose a maximal collection of disjoint eligible supports. The unused sites of that color contain no eligible support. By bounded-doubling avoidance, a fraction $c_K$ of their sites avoids every other minimal support and hence is dissociated. The number of unused sites is at most $D/c_K$ per color. In the version that allows all minimal supports the unused sites are themselves dissociated. All chosen supports have at least three sites, since distinct powers of a nontorsion unit cannot be equal or opposite.

Now remove crossing batches from this packing in any prescribed order. Arcs crossing at a common cut belong to distinct blocks because arcs within one block have disjoint interiors. Removing complete blocks preserves the arcs of all surviving blocks. The leftover has no $k$ crossing arcs and so covers fewer than $\theta n$ sites. This proves the claimed coverage. For (1) take one order, $\theta=1/2$ and $q=8k^3+1$. Then $b<1/4$ and (2) holds. In the absence of a batch the bound on uncovered sites gives (1).

One can also prescribe the right-end order of the $k$ supports by an arbitrary permutation, allowing the marked pairs to skip other sites of the same support. The set partition of $2k$ sites specified by pairs $(i,k+\pi(i))$ has permutability one. The number of partitions of $j$ sites avoiding it is at most $C_\pi^j$ for a constant depending only on $\pi$. In (2) and (3) replace $k^2$ by $C_\pi$. Each extracted copy marks two sites in each of $k$ distinct supports across the same cut. A finite list of patterns can be required for the same packing by including every order and pattern in the union bound. [Gunby and Pálvölgyi, Theorem 3.2](https://arxiv.org/pdf/1707.07809#page=4)

## What a batch supplies on the two sides of a cut

Choose a signing on each support in the common packing. Their disjoint union is one signed zero sum, giving an actual collision of two binary words. In any chosen batch the intervals from the first to the last site of each support overlap pairwise in their interiors. Hence there is a cut separating every support in the batch into two nonempty parts. For each support let $z_i$ be the signed sum on its left sites. It equals minus the signed sum on its right sites and is nonzero by minimality. The $k$ equalities use disjoint original sites throughout.

Consequently the two sets of attainable binary sums on opposite sides of this cut each contain a translate of the same set of sums of subsets of $z_1,\ldots,z_k$. For the left side start with all negatively signed left sites and switch to the positive sites in any chosen supports. On the right side start with all positively signed right sites and switch to the negative sites. Each switch adds the same $z_i$ to both readings. If the $z_i$ have a signed dependence, that dependence gives nonempty signed zero sums supported entirely on each of the two sides, using the same selected supports. The packing theorem supplies the equalities for arbitrarily large fixed $k$ on a putatively slow sequence. Controlling the new targets uniformly enough to deduce growth for every input remains open.
