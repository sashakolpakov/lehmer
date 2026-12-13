# Long progressions in many directions through one ordinary binary endpoint

Let $`p`$ be an odd prime and $`y\ne0`$ in $`\mathbb F_p`$. For $`T\subseteq[0,n)`$, let $`S_T`$ be all ordinary subset sums of the powers $`y^i`$ on those sites. Write $`S=S_{[0,n)}`$, $`K=|S|`$ and $`h=(\ln K)/n`$. A positive integer before a set denotes a Minkowski sum, so the site digits in $`qS_T`$ range from zero through $`q`$.

For every dyadic integer $`2\le q<p`$, some translate of $`qS_T`$ lies inside $`S`$ on a mask of size $`N`$ satisfying

```math
 \frac{qN}{n}\ge
 1-\frac{\sqrt{2h}(\sqrt q-1)}{\sqrt2-1}-\frac{2(q-1)}n .
```

In particular, $`qh\le1/64`$ gives $`N\ge n/(2q)`$. Every point here is an ordinary binary endpoint at the original width.

* A single midpoint belongs to a progression of $`q+1`$ distinct points in at least $`(K^{N/(2n-1)}-1)/2`$ unoriented directions. Under $`qh\le1/64`$ this is at least $`(K^{1/(4q)}-1)/2`$.
* Put $`H_2(t)=-t\ln t-(1-t)\ln(1-t)`$ and take its inverse on $`[0,1/2]`$. The endpoint set contains a proper generalized arithmetic progression centered at that midpoint, with side length $`q+1`$ on each of $`r\ge cH_2^{-1}(h)N/q^2`$ axes, for an absolute $`c>0`$.
* For each $`1\le t\le r`$, at least $`2^{t-1}\binom rt`$ distinct unoriented step directions each yield at least $`(q+1)^{r-t}`$ Dirichlet eigenvalues at most $`1-\cos(\pi/q)`$ on the endpoint set. Taking $`t\sim r/2`$ gives exponentially many directions with exponentially many such eigenvalues per direction in every fixed positive rate band where $`N\gg n`$ and $`q`$ is fixed.

At $`n=\lfloor\log_2p\rfloor`$ and $`h\le1/128`$, the largest dyadic $`q\le 1/(64h)`$ satisfies $`q>1/(128h)`$ and $`q<p`$. The many-direction progression length therefore grows at least on the scale $`1/h`$. The existing bound in the unit direction gives a larger constant. At fixed positive $`h`$ the guaranteed length stays bounded. The fixed-band criterion for Lehmer asks for lengths tending to infinity. [Unit-step bound and fixed-band criterion](arithmetic-progressions-in-the-ordinary-subset-sums-of-a-prime-power-list.md#the-three-point-test-and-the-length-already-forced-at-every-prime)

## Doubling the digit range inside an endpoint fiber

The iteration applies to arbitrary site values in an abelian group. Start at $`T_0=[0,n)`$. On a mask $`T_j`$ of size $`N_j`$ the largest binary endpoint fiber $`F`$ has at least $`2^{N_j}/|S_{T_j}|\ge2^{N_j}/K`$ words. A fiber shatters a set of sites when it realizes every bit pattern there. If its largest shattered mask has size $`d`$, Sauer–Shelah gives $`|F|\le\sum_{i\le d}\binom{N_j}i`$. The fair binomial lower tail bound therefore allows a shattered submask $`T_{j+1}`$ of size

```math
 N_{j+1}=\max\left(0,\left\lfloor\frac{N_j}2-
                   \sqrt{\frac{N_j\ln K}{2}}\right\rfloor\right).
```

Let $`x`$ be the fiber value. For any ternary word on $`T_{j+1}`$, choose a representative of $`x`$ with bit zero at every requested positive step and bit one at every negative step. Flipping those bits gives $`x+S_{T_{j+1}}-S_{T_{j+1}}\subseteq S_{T_j}`$. By complementing bits, the difference set is a translate of $`2S_{T_{j+1}}`$. Thus a translate of $`2^jS_{T_j}`$ in $`S`$ contains a translate of $`2^{j+1}S_{T_{j+1}}`$. This repeats the single-fiber construction within its retained mask. [Single-fiber and ternary-box estimates](../2026-12-09/how-many-distinct-ordinary-endpoints-share-a-large-ternary-interior.md)

We have $`N_j\le n/2^j`$. After multiplying the lower recurrence by $`2^{j+1}/n`$, the decrease in $`2^jN_j/n`$ is at most $`\sqrt{2h}\,2^{j/2}+2^{j+1}/n`$. Summing the two geometric series proves the claimed estimate. For its simplified form use $`q/n=qh/(\ln K)\le1/(64\ln2)`$, since $`K\ge2`$. At an individual width one may instead use the exact binomial quantile with $`|S_{T_j}|`$ at each step. Already the first step gives a positive limiting fraction at every fixed $`h<\ln2`$ by the binomial entropy estimate.

## Counting the directions and the proper subbox

Write the obtained translate as $`u+qS_T`$. Since $`q`$ is even, its midpoint $`z=u+(q/2)\sum_{i\in T}y^i`$ is an ordinary endpoint. For every $`v\in S_T-S_T`$ and integer $`|j|\le q/2`$, the point $`z+jv`$ belongs to the box, by reading one ternary expansion of $`v`$. The $`q+1`$ points are distinct when $`v\ne0`$. Identifying the two orientations thus gives at least $`(|S_T|-1)/2`$ directions.

Choose the lexicographically least binary representative of each full endpoint and sample these $`K`$ words uniformly. Each restriction is least for its restricted sum, since replacing it by a smaller representative would decrease the entire word while preserving its endpoint. Its entropy on sites $`J`$ is consequently at most $`\ln |S_J|`$. Intersect the integer translates of $`T`$ by the $`2n-1`$ shifts from $`1-n`$ through $`n-1`$ with the window. Each index is covered exactly $`N`$ times. Every intersection gives at most $`|S_T|`$ sums, since translating sites dilates their powers. Shearer's inequality gives $`N\ln K\le(2n-1)\ln|S_T|`$. [Fractional sumset inequalities](https://arxiv.org/abs/0901.0055)

Every shattered mask of the full set of least representatives has distinct binary sums by the same replacement argument. Sauer–Shelah and the binomial entropy bound yield such a mask $`D`$ of size at least $`nH_2^{-1}(h)`$. Averaging translates of $`D`$ over the same shifts gives a binary-dissociated subset of $`T`$ of size at least $`N|D|/(2n-1)`$. In $`C_p`$, every binary-dissociated set contains a proportion at least $`c_0/q^2`$ having no nonzero relation with coefficients in $`[-q,q]`$ when $`q<p`$. The retained digit box is proper since differences of digit choices have coefficients in that range. Fix all other coordinates of the original box to $`q/2`$ to keep its midpoint. [Finite extraction with the quadratic dependence](../2026-12-09/how-many-permutations-of-one-prime-power-list-recover-every-binary-word.md#extracting-positions-with-a-wider-digit-alphabet) · [Hare and Yang, Proposition 3.3](https://doi.org/10.4153/S0008439518000620)

## Dirichlet eigenvalues in each direction

For $`v\ne0`$, take $`D_v=I-(T_v+T_{-v})/2`$ with functions extended by zero off $`S`$. For each direction sharing the original midpoint, a path on $`q+1`$ consecutive vertices gives first Rayleigh quotient at most $`1-\cos(\pi/(q+2))`$, using the first sine vector there. If its ends touch in the cyclic graph, the additional edge decreases the quotient of this positive vector.

In the proper box, choose $`t`$ axes with coefficients $`\pm1`$ to form a diagonal step. Since $`q\ge2`$, properness distinguishes all steps up to their overall sign. Each choice of the other $`r-t`$ digits gives a separate path in that direction. Start each positive axis at zero and each negative axis at $`q`$, and move along the diagonal through $`q+1`$ points. Properness makes the paths disjoint. Take the first sine vector on the $`q-1`$ internal vertices of each path, with zero values at the two ends. An internal vertex has both step neighbors on its own path. The test vectors on different paths therefore have zero cross terms. Their span has Rayleigh quotient at most $`1-\cos(\pi/q)`$, and min–max gives the claimed multiplicity. These eigenvalues belong to the specified Dirichlet operators as their step varies. The corresponding counting question for the full affine graph remains separate.

There is also a simultaneous test for a single graph using the selected power generators. Write $`v_1,\ldots,v_r`$ for the axes. Identify its internal digit cube $`\{1,\ldots,q-1\}^r`$ with its image and extend functions there by zero elsewhere. Both $`v_i`$-neighbors of each internal point are in the ambient proper box, with the expected coordinates. Hence the quadratic form of $`D_{v_i}`$ on this subspace is exactly that of the one-dimensional Dirichlet difference operator in coordinate $`i`$. For any $`1\le m<q`$, take the span of the tensor products of the first $`m`$ sine modes in each axis. Its dimension is $`m^r`$, and every vector in it has Rayleigh quotient at most $`1-\cos(m\pi/q)`$ simultaneously for all $`r`$ coordinate directions. Consequently every probability-weighted average of these $`r`$ step operators has at least $`m^r`$ eigenvalues below or equal to that bound. Taking $`m=2`$ and $`q\ge4`$ yields $`2^r`$ eigenvalues at most $`2\pi^2/q^2`$ for one Cayley graph restricted to the ordinary endpoint set. Its generating powers are the extracted mask and can depend on the multiplier and the prime.

For the unrestricted walk on $`C_p`$ these simultaneous tests also give an explicit additive-character count. Let $`w_i`$ be the generator probabilities, $`\delta=1-\cos(m\pi/q)`$, and $`B`$ the set of additive frequencies $`\xi`$ with $`\sum_i w_i(1-\cos(2\pi\xi v_i/p))\le2\delta`$. The Fourier projection to $`B`$ captures at least half the squared norm of each normalized test vector, by its energy bound. Summing over an orthonormal basis of the $`m^r`$ test space gives at least $`m^r/2`$. Each normalized character has constant squared modulus $`1/p`$, and the test space is supported on just $`(q-1)^r`$ points. The same sum is therefore at most $`|B|(q-1)^r/p`$. Consequently $`|B|\ge(p/2)(m/(q-1))^r`$. These frequencies refer to the chosen generator average.

## Using more than two digits in a fiber

Suppose the current cap is $`Q`$. For $`1\le b\le Q`$ the largest fiber of the alphabet $`\{0,\ldots,b\}`$ on the current mask has relative size at least $`1/|bS_T|`$. If its largest fully shattered set has size $`d`$, the generalized Sauer bound gives

```math
 \Pr\left(\mathrm{Bin}\left(N,\frac1{b+1}\right)\le d\right)
 \ \ge\ |bS_T|^{-1}.
```

Indeed, compressing each coordinate downwards preserves word count and cannot create full shattering. For a shattered mask containing the compressed coordinate, every pattern on its other coordinates must occur with value $`b`$. The corresponding original coordinate fiber was full, so all patterns were already possible. For a mask omitting the compressed coordinate the projection is unchanged. The compressed downset has at most $`d`$ coordinates equal to $`b`$ in each word. Counting those words proves the bound.

Full shattering allows digit changes from $`-b`$ through $`b`$ around one point. Writing $`Q=bu+v`$ with $`0\le v<b`$ gives a translate of $`(2bu+v)S_{T'}`$ inside $`QS_T`$. The cap grows by at most a factor of two. Meanwhile $`|bS_T|\ge |S_T|`$ and the binomial success probability decreases with $`b`$. The guaranteed shattered dimension from this count is therefore at most the one from the binary estimate on the same mask. The binary construction already doubles the whole cap. Sharper information about the actual fibers could improve the result.
