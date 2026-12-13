# Counting primitive signed relations by arity at an algebraic power

For a nontorsion algebraic unit $`\alpha`$, let $`a_j(\alpha)`$ count the primitive signed relations on $`j`$ distinct powers $`\alpha^i`$ normalized so that the smallest exponent is zero. Count the two overall sign choices separately. Primitivity means that no nonempty proper subset of the assigned signed terms sums to zero. Put
```math
 A(\alpha)=\sup_{j\ge2}a_j(\alpha)^{1/(j-1)},\qquad
 b(\alpha)=\lim_{n\to\infty}\frac{\ln |S_n(\alpha)|}{n},
```
where $`S_n`$ is the set of ordinary binary sums of the first $`n`$ powers. Submultiplicativity gives the limit. If no relation exists, take $`A=0`$. Write $`R`$ for the largest modulus of a conjugate of $`\alpha`$ and $`M`$ for its Mahler measure. There are absolute constants, independent of degree and arity, such that
```math
       \frac{1}{4(1+A(\alpha))}\le b(\alpha)\le\ln M,\qquad
       A(\alpha)\le 32\left(1+\frac{2\ln2}{\ln R}\right).                \qquad(1)
```

In particular, for every Salem number $`1<\beta\le2`$ one has
```math
              1+A(\beta)\asymp\frac{1}{\ln\beta}
```
with absolute implicit constants. Thus a uniform Salem gap is equivalent to a single absolute exponential bound on the number of primitive signed exponent patterns at every arity and every Salem number. The bounds concern the supremum over arities. For a general unit the same comparison up to constants holds when the number of expanding conjugates is bounded, since $`\ln M\le e\ln R`$ with $`e`$ those conjugates counted with multiplicity. Controlling the gap for arbitrary units remains open.

## A binary tree encodes a primitive zero sum

Evaluate a relation at a conjugate $`z`$ with $`|z|=R>1`$. In any collection of at least two nonzero complex numbers summing to zero, some pair has moduli whose ratio lies in $`[1/2,2]`$. Otherwise, in decreasing order each magnitude is strictly less than half the preceding one. Their sum after the first has magnitude less than the first magnitude. Replace a comparable pair by its sum and continue. Every term at an intermediate stage comes from a subset of original leaves. Primitivity guarantees that a proper merged subset has nonzero value. The final pair sums to zero. This gives a rooted ordered full binary tree with the signed original monomials as leaves, with no restriction that siblings be consecutive sites.

At each child of a merge, divide its signed polynomial by its lowest monomial to get a normalized shape. For two child shapes $`U,V`$ already specified, write their translations as $`X^aU,X^bV`$. The comparable magnitudes at the chosen conjugate impose
```math
   \left|(b-a)\ln R+\ln|V(z)|-\ln|U(z)|\right|\le\ln2 .
```
There are at most $`L=1+2\ln2/\ln R`$ possible integer offsets $`b-a`$, however small the child values may be. The offset and the two normalized children determine the normalized parent exactly. The child values must be nonzero even at the final merge. A tree on $`j`$ leaves has $`j-1`$ merges. There are at most $`4^{j-1}`$ tree shapes and $`2^j`$ choices of leaf signs, hence
```math
                 a_j(\alpha)\le 2^j 4^{j-1}L^{j-1}.
```
Every primitive relation admits at least one such encoding, and each completed encoding gives at most one normalized signed relation. This proves the upper bound in (1). The argument uses only evaluation at one expanding conjugate. If $`P(X)=Q(X^s)`$ is the irreducible polynomial of $`\alpha`$, primitivity puts all exponents in a single residue class mod $`s`$: the $`s`$ classes are independent over $`\mathbb Q(\alpha^s)`$ by the degree formula. Thus $`a_j(\alpha)=a_j(\alpha^s)`$ at every arity, and the upper bound may use the largest conjugate of $`\alpha^s`$. This matters for radicals of large degree.

## Counting ordinary binary endpoints

Take independent Bernoulli bits with probability $`q`$ of one and an independent second copy. In one coordinate the difference is zero with probability $`b_0=1-2q(1-q)`$ and has each nonzero sign with probability $`q(1-q)`$. As $`q`$ runs from zero to one half, $`u=q(1-q)/b_0`$ runs from zero to one half and $`b_0=(1+2u)^{-1}`$. The equality probability is $`(1+2u)^{-n}Z_n(u)`$, where $`Z_n(u)`$ is the sum of $`u^{|\mathrm{supp}\,F|}`$ over signed returns on the original interval, including the zero word. Every signed return decomposes into disjoint primitive signed returns by successively removing a minimal zero subsum. Choosing one such decomposition per return and then allowing arbitrary collections gives
```math
 \ln Z_n(u)\le n\sum_{j\ge2}a_j(\alpha)\ln(1+u^j).
```
There are at most $`n`$ translates of each normalized shape. Cauchy–Schwarz bounds the equality probability below by $`1/|S_n|`$. Choose $`u=1/[4(1+A)]`$. Since $`Au\le1/4`$, the sum on the right after division by $`n`$ is at most $`u(Au)/(1-Au)\le u/3`$. Also $`\ln(1+2u)\ge4u/3`$. Thus $`\ln|S_n|\ge n u`$ at every width. For the other direction, the conjugate bounding box of native endpoints has at most $`C_\alpha(n+1)^{\deg\alpha}M^n`$ lattice points for fixed $`\alpha`$. Taking the limit gives $`b\le\ln M`$. [Finite-field formulation and the native bounding estimate, Lemma 5](https://arxiv.org/pdf/1810.13363#page=4)

The uniform unit-equation bound makes $`a_j`$ bounded independently of $`\alpha`$ at each fixed $`j`$. Consequently, if a sequence of Salem numbers tends to one, the arities witnessing the divergent supremum in (1) must themselves tend to infinity. This explains why solving any fixed number of sparse equations would leave a gap. [Amoroso and Viada, Theorem 6.2](https://doi.org/10.1215/00127094-2009-056)

## Reading the arity bound in the finite cyclic group

For any nonzero $`y\in\mathbb F_p`$ and any width $`n`$, let $`a_{j,n}(y)`$ count the primitive signed returns normalized to start at zero with last exponent less than $`n`$. Define $`A_n(y)=\max_{2\le j\le n}a_{j,n}(y)^{1/(j-1)}`$, using zero if every count is zero. The biased-digit proof uses only translation of exponents and disjoint decomposition of zero sums. It gives directly
```math
              \ln |S_n(y)|\ge n/[4(1+A_n(y))]
```
at every prime. Thus an absolute uniform bound for this finite statistic at the required high-order marks on density-one primes would imply the full Mahler gap. The statistic counts all pattern sizes on the original $`n`$ positions.

For each fixed Salem number $`1<\beta<2`$ there is a more precise converse. On every sufficiently large reducing prime and every reduced root $`y`$ at the natural width $`n=\lfloor\log_2p\rfloor`$,
```math
        A_n(y)=
        \max_{2\le j\le n} \bigl(a_{j,n}(\beta)\bigr)^{1/(j-1)} ,
```
where the right-hand counts use precisely the same restricted interval in characteristic zero. Indeed a nonzero evaluated signed word has absolute norm at most $`n^{\deg\beta}\beta^{n-1}<2^n`$ for sufficiently large $`n`$ at this fixed source. Divisibility by $`p`$ is impossible. This also applies to each proper signed subsum, preserving primitivity in both directions. The right side increases to $`A(\beta)`$ as $`n\to\infty`$. On a positive-density set of split primes the reduced roots have order greater than $`p^{1/3}`$, after a density-zero exclusion by the norms of $`\beta^j-1`$. Consequently these actual high-order prime-field arity counts recover $`1/\ln\beta`$ up to uniform absolute factors in the limit at each source. The starting prime for exact lifting may depend on the source. [Split-prime order estimate, Lemma 6](https://arxiv.org/pdf/1810.13363#page=4)
