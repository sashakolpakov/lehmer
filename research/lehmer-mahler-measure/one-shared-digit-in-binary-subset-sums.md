# One shared digit in binary subset sums

For a nonzero complex number $`x`$ let $`S_n(x)`$ be the subset sums of $`1,x,\ldots,x^{n-1}`$, put $`s_n=|S_n(x)|`$, and set $`s_0=1`$. The limit $`q=\lim_n s_n^{1/n}`$ exists by submultiplicativity and belongs to $`[1,2]`$. Every finite count satisfies

```math
 s_n\ \ge\ F_n(q)=
 \begin{cases}
 \displaystyle\frac{q^{n+1}-(2-q)^{n+1}}{2(q-1)},&q>1,\\[6pt]
 n+1,&q=1 .
 \end{cases}
```

This bound comes from counting pairs of block values that agree after moving one digit across the cut. It is exact for $`x=1`$ and $`x=2`$ at every width. If $`1<q<2`$ the lower bound exceeds $`q^n`$ at every positive width. As $`n\to\infty`$ at fixed $`q>1`$, its ratio to $`q^n`$ tends to $`q/(2(q-1))`$.

## Counting along the cut

For $`a,b\ge1`$ the map $`(u,v)\mapsto u+x^a v`$ from $`S_a(x)\times S_b(x)`$ onto $`S_{a+b}(x)`$ is constant under displacement by $`(x^{a-1},-x^{-1})`$. Draw a directed edge whenever this displacement stays inside the product. Each component is a path because the displacement has infinite additive order. The number of distinct output values is at most the number of paths, which equals the number of vertices minus the number of edges.

There are at least $`s_{a-1}`$ choices for the first coordinate of an edge start, since $`S_a`$ contains both $`S_{a-1}`$ and $`S_{a-1}+x^{a-1}`$. There are exactly $`2s_b-s_{b+1}`$ choices for the second coordinate, since $`S_{b+1}=xS_b+\{0,1\}`$. The choices are independent. Hence

```math
 s_{a+b}\le s_as_b-s_{a-1}(2s_b-s_{b+1}).                    \tag{1}
```

In particular, two blocks sharing one binary position satisfy $`s_{a+b-1}\le s_a s_b/2`$ for all $`a,b\ge1`$. For $`b\ge2`$ use (1) at $`a,b-1`$ and $`s_{a-1}\ge s_a/2`$. The case $`b=1`$ is equality. This shared-position inequality holds directly in $`\mathbb F_p`$ as well. When $`s_a<p`$ the product contains no entire orbit of the displacement, since its first coordinate traverses the field, so the same path count applies. When $`s_a=p`$, the right-hand side is at least $`p`$ because $`s_b\ge2`$.

The shared-position inequality also follows from Petridis's minimal-growth lemma. Take the two choices of the shared digit as the middle set. Adding either singleton to the first outer block preserves its size, so the full two-point set minimizes the expansion ratio. Applying the lemma to the other outer block gives the factor one half. [Petridis, Proposition 2.1](https://arxiv.org/pdf/1101.3507#page=4)

For example, let $`T`$ be the first width giving the whole prime field. Such a width exists since each new nonzero digit strictly enlarges every proper support by at least one. For $`n\ge2`$ take $`k=\lceil(T-1)/(n-1)\rceil`$, with $`T\ge2`$. Iterating the shared-position inequality gives the finite-field certificate

```math
 p=s_{1+k(n-1)}\le 2(s_n/2)^k,\qquad
 s_n\ge 2(p/2)^{1/k}.
```

Thus a bound for binary coverage at a particular multiplier can be used at every shorter width there.

Taking $`a=n`$ and $`b=n-1`$ in (1) also gives for $`n\ge2`$

```math
 s_{2n-1}\le\frac{s_n^2-(2s_{n-1}-s_n)^2}{2}.
```

Dropping the square and iterating $`n\mapsto2n-1`$ already gives $`s_n\ge 2q^{n-1}`$. For the stronger bound, multiply (1) by $`z^b`$, sum for $`b\ge1`$ and divide by $`\sum_{b\ge1}s_bz^b`$. As $`z\uparrow1/q`$ the denominator diverges, since $`s_b\ge q^b`$. For each fixed $`a`$ the shifted series divided by the original tends to $`q^a`$, by changing the index and removing a finite prefix. Thus

```math
 s_a\ge q^a+(2-q)s_{a-1}.
```

Iteration gives the stated formula. Equivalently $`F_n(q)=\sum_{j\ge0}\binom{n+1}{2j+1}(q-1)^{2j}`$, where terms with $`2j+1>n+1`$ vanish. In particular $`F_n`$ is nondecreasing on $`[1,2]`$. The recurrence remains compatible with $`q`$ arbitrarily close to one.

## The prime-field count at its critical exponent

Let $`h_*`$ be the infimum of $`\log q`$ over all nontorsion algebraic units, and write $`q_*=e^{h_*}`$. We have $`q_*<2`$, for example by the golden ratio and its relation $`x^2=x+1`$, which gives $`s_3=7<8`$. Suppose $`h_*>0`$, fix $`C>0`$ with $`\delta=C h_*<1/2`$ and take $`n=\lceil C\log p\rceil`$. On a density-one set of primes,

```math
 \min_{\substack{y\in\mathbb F_p^\times
                 \\ \mathrm{ord}(y)\ge(\log_2p)^2}}
 \frac{|S_n(y)|}{p^\delta}
 \ >\ \frac{q_*}{2(q_*-1)}.                            \tag{2}
```

The right-hand constant is strictly greater than one. Thus at the exact critical exponent, the number of eligible multipliers with $`|S_n(y)|\le p^\delta`$ is zero on density-one primes. This answers the equality question left by the strict-threshold alternatives. Positivity of $`h_*`$ is the outstanding Lehmer gap. [The two strict alternatives and the native lifting estimate](counting-small-binary-supports-at-a-fixed-positive-exponent.md) · [Binary growth and Mahler measure, Theorem 1](https://arxiv.org/pdf/1810.13363#page=1)

Here are the details of the precision needed in lifting. Fix any constant $`K>q_*/(2(q_*-1))`$. A candidate with $`|S_n(y)|\le Kp^\delta`$ on $`X<p\le2X`$ has a frequent polynomial label from a list of $`O_C(nM)`$ per width with $`M=K(2X)^\delta`$, outside $`O_C(M^2\log(2n))`$ exceptional pairs. The list construction applies because $`\delta<C\log2`$. At each nontorsion label $`P`$ use one representative per distinct native value $`s=|S_n(\alpha_P)|`$, and sample representatives independently and uniformly. If the reduced support size is $`m`$, the reduced collision probability is at least $`1/m`$. Its contribution from equal native representatives is $`1/s`$. Thus $`s>(1+\epsilon)m`$ would give an extra collision probability at least $`\epsilon/((1+\epsilon)M)`$. For each $`P`$, norms of differences bound the sum of these extra probabilities over all dyadic primes and roots by $`O_C(\log(2n))`$. This bound counts reduced roots with multiplicity at most the valuation of the norm, as in the lifting estimate. Summing over the list excludes $`O_C(\epsilon^{-1}nM^2\log(2n))`$ further pairs for $`0<\epsilon\le1`$. A cyclotomic label of degree below $`n`$ gives only orders below the eligibility cutoff for large primes. [Frequent factors and pair-norm calculation](counting-small-binary-supports-at-a-fixed-positive-exponent.md#from-a-frequent-collision-to-the-cardinality-of-the-native-support)

Choose $`\epsilon=X^{-\tau}`$ with $`0<\tau<1-2\delta`$. Outside density-zero primes each candidate therefore satisfies $`m\ge F_n(q_*)/(1+\epsilon)`$ by monotonicity. Now $`q_*^n\ge p^\delta`$ and $`F_n(q_*)/q_*^n\to q_*/(2(q_*-1))`$. To obtain the strict inequality in (2), choose $`0<\sigma<\min(\tau,C\log(q_*/(2-q_*)))`$. Exclude primes where $`\lceil C\log p\rceil-C\log p\le X^{-\sigma}`$. They lie in $`O_C(1)`$ intervals of total length $`O_C(X^{1-\sigma})`$, by the mean value theorem. At the other primes the rounding factor $`q_*^{n-C\log p}`$ exceeds one by at least $`(\log q_*)X^{-\sigma}`$. This absorbs both $`\epsilon`$ and the relative deficit $`((2-q_*)/q_*)^{n+1}`$ in $`F_n(q_*)`$. Larger supports already satisfy (2). If $`h_*=0`$, the threshold $`p^{Ch_*}=1`$ is excluded at every prime as soon as the positions include $`1`$.

For any fixed multiple of the critical threshold, counting several shared digits bounds the degrees of all contributing units. This gives a finite list of exact rate minimizers and a bounded total prime-field count. [Critical-rate degree bound and census](bounded-degree-at-the-critical-binary-growth-rate.md#prime-field-census-at-the-critical-rate)

## An almost invariant character in a full subset sum

For $`x=2`$ and any odd prime $`p`$, take $`n=\lceil\log_2 p\rceil`$. Ordinary binary notation shows $`S_n(2)=\mathbb F_p`$. For the normalized undirected Cayley walk averaging translations by $`\pm2^j`$ over the $`n`$ sites, the character $`u\mapsto e^{2\pi i u/p}`$ has Laplacian eigenvalue

```math
 \frac1n\sum_{j=0}^{n-1}\bigl(1-\cos(2\pi\,2^j/p)\bigr)
 \le \frac{2\pi^2}{3n}\frac{4^n-1}{p^2}
 < \frac{8\pi^2}{3n}.
```

This example also meets the order cutoff on density-one primes. A dyadic prime with $`\mathrm{ord}_p(2)\le(\log_2(2X))^2`$ divides the product of $`2^j-1`$ through that bound, whose logarithm is $`O((\log X)^4)`$. Thus a vanishing normalized Cayley gap is compatible with full binary coverage even among the eligible multipliers. The multiplicative shift in the affine walk carries additional information. [Spectral count for the affine walk](counting-eigenvalues-at-the-edge-of-the-binary-affine-walk.md)
