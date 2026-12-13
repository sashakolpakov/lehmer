# A power-law comparison between a cube collision and its balanced slice

For a list of $`g_0,\ldots,g_{n-1}`$ in any abelian group, let $`C_n`$ be the probability that two independent uniform subsets have the same sum. Put $`t=\lfloor n/4\rfloor`$. Let $`D_n`$ be the probability that two uniformly chosen disjoint, ordered $`t`$-subsets have the same sum. There are absolute constants $`c>0`$, $`A>1`$ and $`n_0`$ such that for every list of length $`n\ge n_0`$,

```math
       C_n\ge e^{-cn}\quad\Longrightarrow\quad
       (C_n/4)^A\ \le\ D_n\ \le\ O(n)C_n .
```

In particular, when $`\log n=o(-\log C_n)`$ and $`-\log C_n=o(n)`$, the two negative logarithms are within absolute constant factors. The upper bound follows by conditioning the two independent words on exactly $`t`$ differences in each direction, an event of probability comparable to $`1/n`$. The proof below gives the lower bound from the exponential independence bound of Frankl and Rödl at a single fixed set of proportions. [Conditioning identity and the qualitative comparison](one-balanced-subset-sum-count-for-the-cube-collision.md#passing-from-the-collision-to-a-single-intersection-size).

## Two graphs of controlled size

For an integer $`u\ge 16`$ let $`h_u=\lfloor 3u/2\rfloor`$. The vertices of $`J_u`$ are all $`h_u`$-subsets of a $`3u`$-set. Two vertices are adjacent when each has exactly $`u`$ elements outside the other. There exist absolute $`\kappa>0`$ and $`u_0\ge 16`$ such that the independence number satisfies

```math
             \alpha(J_u)\le |V(J_u)|e^{-\kappa u}
                       \qquad(u\ge u_0).
```

Indeed the forbidden intersection is $`h_u-u`$. Its distance from the minimum possible intersection $`0`$ is at least $`u/2-1`$, and its distance from the maximum $`h_u`$ is $`u`$. Both are at least $`(3u)/10`$. These parameters satisfy the uniform forbidden-intersection theorem. [Frankl and Rödl, *Forbidden intersections*](https://doi.org/10.1090/S0002-9947-1987-0871675-6). [Uniform-layer statement, Keevash and Long, Theorem 1.1](https://people.maths.ox.ac.uk/keevash/papers/franklrodl-journal.pdf#page=1).

Each $`J_u`$ is vertex transitive. For a finite vertex-transitive graph $`J`$, its fractional chromatic number equals $`|V(J)|/\alpha(J)`$. Summing any fractional coloring over all vertices gives the lower bound, and averaging a largest independent set over the automorphism group attains it. Form the categorical product $`J_s\times J_r`$, in which an edge requires an edge in each factor. Zhu's product theorem gives its fractional chromatic number as the smaller of the two fractional chromatic numbers. The product is vertex transitive, so for $`r\ge s\ge u_0`$ its independent sets have density at most $`e^{-\kappa s}`$. [Zhu, *The fractional version of Hedetniemi's conjecture is true*, Theorem 2](https://doi.org/10.1016/j.ejc.2011.03.004).

## Embedding the edges at the prescribed difference size

Choose a sum fiber of density at least $`C_n`$ in the cube. Such a fiber exists because the sum of squared fiber densities is $`C_n`$. For a uniform random subset, the probability of having size outside $`[9n/20,11n/20]`$ is at most $`2e^{-n/200}`$ by Hoeffding's inequality. Take $`c\le 1/400`$ and $`n\ge400\log 4`$ so that this tail is at most $`C_n/2`$. Some layer of size $`k`$ in this interval then has a family $`\mathcal F`$ in the chosen fiber of relative density $`\delta\ge C_n/2`$.

Set

```math
 s=\max\{u_0,\lceil\kappa^{-1}\log(4/C_n)\rceil\},
 \qquad b=\lfloor t/s\rfloor-1,\qquad r=t-bs.
```

Here $`s\le K\log(4/C_n)`$ with $`K=u_0+1+\kappa^{-1}`$. Decreasing $`c`$ to at most $`1/(32K)`$ and taking $`n\ge32K\log 4`$ gives $`s\le n/16`$. For $`n\ge 32`$ this ensures $`t\ge2s`$, $`b\ge1`$ and $`s\le r<2s`$.

To embed a vertex of $`J=J_s\times J_r`$, replace each of the first $`3s`$ sites by $`b`$ distinct copies and use each of the last $`3r`$ sites once. Selecting a first-factor site selects all its copies. The $`3t`$ sites so used give weight $`w=b h_s+h_r`$ to every vertex. Use a fixed set of $`k-w`$ additional sites in every vertex. There is room because

```math
 \tfrac32t-\tfrac{b+1}{2}\le w\le\tfrac32t,\qquad
 w\le 9n/20,\qquad w+n-3t\ge11n/20.
```

For the last inequality, use $`b+1\le t/s`$, $`s\ge16`$ and $`t\le n/4`$. The resulting vertices all have size $`k`$, and the two directed differences along every edge each have size $`bs+r=t`$.

Permute the $`n`$ ambient sites uniformly. Each embedded vertex now lies in $`\mathcal F`$ with probability $`\delta`$. For a subset $`S`$ of vertices of a graph, the number of its internal undirected edges is at least $`|S|-\alpha(J)`$, since deleting one endpoint per internal edge leaves an independent set. The expected number of edges with both ends in $`\mathcal F`$ is consequently at least

```math
       (\delta-e^{-\kappa s})|V(J)|\ge \delta |V(J)|/2 .
```

After the permutation, the two directed differences of each fixed oriented edge are a uniformly distributed disjoint ordered pair of $`t`$-subsets. They have equal sums whenever both vertices lie in the chosen fiber. There are fewer than $`|V(J)|^2/2`$ undirected edges, and $`|V(J)|\le2^{3(s+r)}\le2^{9s}`$. It follows that $`D_n\ge\delta/|V(J)|\ge (C_n/4)^A`$ with $`A=1+9K\log2`$. The constants and the construction apply also when the generated group is infinite.

## Exact compositions at the Mahler test primes

Let $`H=\log M(P)`$ for the minimal polynomial of a nontorsion algebraic unit of degree $`d`$, and put $`L=\log(3d)`$. For any sequence with $`H\to0`$, at a proportion tending to one of primes in $`[dL^{10},2dL^{10}]`$, the one-layer native collision satisfies $`-\log C_p=p(H+O(H^3))`$. Also $`\log p=o(pH)`$ by Dobrowolski's bound. The power-law comparison therefore gives, uniformly in the signature,

```math
 (1-o(1))pH\ \le\ -\log D_p\ \le\ (A+o(1))pH .
```

For the noncrossing matching count $`E_p`$, the rotation inequalities $`(t+1)D_p/p\le E_p\le(t+1)D_p`$ change either bound by only $`O(\log p)`$. Thus the same two bounds hold for the uniformly sampled matching with its prescribed left-to-right signs. A uniform positive exponent for these counts would require a degree-independent lower bound on $`H`$. [Prime-period cube estimate](counting-integer-cube-pairs-in-a-prime-period-ideal.md#passing-to-the-finite-prime-period-quotient). [Rotation bounds for the native matching](one-balanced-subset-sum-count-for-the-cube-collision.md#a-noncrossing-matching-on-the-full-cycle).

## What prescribed sites see in a successful relation

Let $`q`$ be the signed-digit law with masses $`1/4,1/2,1/4`$ at $`-1,0,1`$. Under the product law $`q^p`$, let $`B`$ be the event that the signed sum is zero in $`G`$. We may also include the requirement that exactly $`t`$ digits have each sign. Write $`\nu=q^p(\,\cdot\mid B)`$ when $`\Pr(B)>0`$. For **every** prescribed set $`S`$ of $`k`$ distinct sites, scattered or consecutive, one has

```math
 D_{\rm KL}(\nu_S\Vert q^k)\le \frac{k}{p}\log\frac1{\Pr(B)},
 \qquad
 \|\nu_S-q^k\|_{\rm TV}\le
 \sqrt{\frac{k}{2p}\log\frac1{\Pr(B)}} .
```

Indeed $`B`$ is cyclically invariant because rotation multiplies the sum by a unit. The $`p`$ translates of $`S`$ cover every coordinate exactly $`k`$ times. The entropy chain rule and monotonicity under additional conditioning give $`\sum_j {\rm Ent}(\nu_{S+j})\ge k\,{\rm Ent}(\nu)`$. In the sum of cross-entropies relative to the product law each coordinate also occurs $`k`$ times, now with equality. Subtraction and cyclic invariance give the relative entropy inequality, since $`D_{\rm KL}(\nu\Vert q^p)=-\log\Pr(B)`$. Pinsker's inequality gives the total variation estimate.

Here $`\Pr(B)=C_p`$ for the full cube and $`\Pr(B)=w_p D_p`$ for the exact composition, with $`w_p\asymp1/p`$. Thus if $`H\to0`$, the digits of a uniformly sampled successful balanced relation on any $`k=o(1/H)`$ sites approach the independent law in total variation at the good primes. The same holds for a full-cube relation conditioned on success. Conversely, a detectable bias of size $`\delta`$ in any event on $`k`$ fixed sites of the full successful cube forces the explicit exponent $`-\log C_p/p\ge 2\delta^2/k`$. For example, if the successful words omit a collection of local patterns of product probability $`b`$, data processing for relative entropy gives the stronger bound $`-\log C_p/p\ge k^{-1}\log(1/(1-b))`$.
