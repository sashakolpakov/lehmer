# Adaptive arithmetic progressions and rational dependence of small binary-support multipliers

Fix $`C>0`$, $`0<\delta<1/2`$ and $`n=\lceil C\log p\rceil`$. Write $`B_p`$ for the residues of multiplicative order at least $`(\log_2p)^2`$ at which the binary sums of $`1,x,\ldots,x^{n-1}`$ take at most $`p^\delta`$ values. A translated rank-$`r`$ progression has the form

```math
       b+\left\{\sum_{i=1}^r j_i g_i:0\le j_i\lt L_i\right\},
       \qquad V=\prod_{i=1}^r L_i .
```

Here $`V`$ counts parameter choices, so it equals the cardinality for a proper progression. Fix $`r\ge1`$ and $`\theta>0`$. Let $`\rho`$ be a native source counting exponent from the fixed-exponent inverse theorem. For small $`\delta/C`$ its sharper choice is $`\Gamma_C(\delta)\sim\delta^2/(2C\log(C/\delta))`$. Assume

```math
                       (r+2)\rho+(r+1)\theta\lt1 .                     \tag{1}
```

At a density-one set of primes **every** such progression of volume $`V\le p^\theta`$ contains at most $`2(2^r-1)`$ elements of $`B_p`$, provided $`\delta/C`$ is sufficiently small. A set containing at most one of each opposite pair meets it in at most $`2^r`$ elements. In particular every arithmetic progression of length at most $`p^\theta`$ contains at most two eligible multipliers when $`3\rho+2\theta<1`$. The start and generators are arbitrary at each prime. For each fixed $`r`$ a further smallness assumption on $`\delta/C`$ gives an upper bound of $`(e^\gamma+o(1))(r+1)\log\log(r+1)`$ as $`r\to\infty`$, where $`\gamma`$ is Euler's constant. An explicit bound for every rank appears in (4). [Native source list](counting-small-binary-supports-at-a-fixed-positive-exponent.md) · [Sidon bound and prescribed rational lines](additive-sidon-and-affine-spacing-for-small-binary-support-multipliers.md)

## A common rational affine space

On a dyad $`X<p\le2X`$, the source theorem supplies a Galois-invariant list of algebraic units, of cardinality $`X^{\rho+o(1)}`$ including their conjugates, accounting for all eligible residues outside $`X^{2\delta+o(1)}`$ exceptional primes. Their degrees are at most $`n`$, and their logarithmic Mahler measures are at most $`H_0<\log\sqrt2`$ for small $`\delta/C`$. In particular all conjugates have modulus at most $`e^{H_0}`$. The bounded number of possible widths on a dyad does not affect the exponent.

Any $`r+2`$ parameter points of the progression have an affine dependence with integer coefficients summing to zero, of magnitude $`O_r(V)`$. Use columns $`(1,j_1,\ldots,j_r)`$ and a minimal dependent subset. Alternating minors of a full-rank row subsystem give a nonzero dependence, padded with zeros. Each determinant uses a coordinate row at most once, giving the product bound even if the columns have smaller rank. The same coefficients give a modular dependence on the corresponding residues.

Charge all signed coefficient lists with these bounds and with zero sum. Only $`r+1`$ coefficients are free. For each list multiply all the nonzero values of its linear form on ordered native root tuples. This product is a nonzero rational integer by Galois invariance and integrality. The total number of form values over all the lists is at most $`X^{(r+2)\rho+(r+1)\theta+o(1)}`$ and each value has modulus $`O_r(X^\theta)`$. Excluding the prime divisors of these products gives an overall exceptional count at most

```math
                 X^{\max(2\delta,\,(r+2)\rho+(r+1)\theta)+o(1)} .    \tag{2}
```

Fix a prime above a remaining $`p`$ in the splitting field of the source list, then choose one root over each eligible residue. These choices work simultaneously because each monic polynomial splits in that field. A modular zero with a nonzero native value would divide the charged product. Every $`r+2`$ of the lifted points from a single progression are consequently affinely dependent over $`\mathbb Q`$. Thus all these lifts belong to a rational affine space of dimension at most $`r`$.

In the common number field $`K`$, the integers in its rational direction space form a lattice of rank at most $`r`$. The integral points of the affine space have at most $`2^r`$ classes modulo twice this lattice. Two in one class have integral half-sum and half-difference. Unless they are equal or opposite, both halves have mean squared conjugate modulus at least one by the norm. The parallelogram identity gives a sum of those means at most $`e^{2H_0}<2`$. This proves the sign-transversal bound. If the affine space omits zero it contains no opposite pair. If it contains zero, the zero parity class has no unit, because an algebraic integer divisible by two has norm divisible by two. This proves the total bound.

The same result holds when only the cardinality of the progression image is bounded by $`p^\theta`$. Its difference box has at most $`2^r`$ times that cardinality, by covering it with translates of the original box. The discrete John theorem embeds this symmetric box in a proper coset progression of rank at most $`r`$ and comparable size for fixed $`r`$. Its subgroup must be trivial since its size is less than $`p`$. Translating back supplies a containing box of volume $`O_r(p^\theta)`$, which has the same exponent in (2). [Tao and Vu, Corollary 1.18](https://arxiv.org/pdf/math/0701005#page=7)

## Rational relations of bounded length

For each fixed $`k\ge2`$ there is $`h_k>0`$ with the following property. If $`\alpha_1,\ldots,\alpha_k`$ are nonzero algebraic numbers of absolute logarithmic Weil height below $`h_k`$, then in every nondegenerate rational relation $`\sum_i a_i\alpha_i=0`$ their ratios are roots of unity of orders dividing $`M_k=\prod_{\ell\le k,\ \ell\,\mathrm{prime}}\ell`$. Nondegenerate means no nonempty proper subsum vanishes, with every coefficient nonzero. The coefficient sizes are unrestricted.

The effective theorem of Amoroso and Viada gives this on the rational degree-one hyperplane. One may take the reciprocal of $`k(935k^5\log(k^2))^{k(k+1)^2}`$. The projective height of the tuple is at most the sum of its individual heights. Their theorem puts such a point on a torsion coset contained in the hyperplane. Distinct characters on its subtorus are linearly independent, so each group of terms with the same restricted character vanishes. Nondegeneracy leaves one group, hence torsion ratios. Mann's theorem gives their stated orders. [Amoroso and Viada, Theorem 1.1](https://iris.unito.it/retrieve/0630f714-d1ca-4a2c-bf92-9b8e6623c880/Commentarii3.pdf) · [Mann, Theorem 1](https://doi.org/10.1112/S0025579300005210)

Here is a proof of the qualitative height threshold using one-dimensional equidistribution and Mann's theorem. In a putative counterexample sequence with heights tending to zero, pass to a subsequence for all pairs. Each ratio is then a fixed root of unity, a sequence of roots of unity of orders tending to infinity, or nontorsion throughout. Group indices whose ratios are fixed roots of unity and choose a rational basis among the torsion multipliers in each group. Replacing each group by its basis preserves its rational span. If a nondegenerate relation crosses groups, this leaves a nonzero relation on the basis vectors. If there is just one group, Mann already applies.

For each resulting algebraic number $`a`$ use the phase vector $`v_a(\sigma)=\sigma(a)/|\sigma(a)|`$ over the embeddings of the common field, with normalized inner product. The inner product for $`a,b`$ is the mean phase of $`a/b`$. Between groups it tends to zero by Bilu's theorem, since the ratio sequence is strict and its height tends to zero. Inside a group the Gram matrix is precisely the embedding Gram matrix of its fixed root-of-unity basis, which is positive definite by separability. Consequently the least eigenvalue of the combined Gram matrix stays bounded away from zero. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

Normalize the coefficients of the resulting relation to have maximum absolute value one. For each $`\eta>0`$ the proportion of embeddings with $`|\log|\sigma(a)||>\eta`$ is at most $`2h(a)/\eta`$ by the product formula. Outside their union the linear combination of phases has magnitude at most $`k(e^\eta-1)`$, since the combination of the actual conjugates is zero. Everywhere its magnitude is at most $`k`$. Taking limits, then letting $`\eta`$ decrease to zero, shows that its mean square tends to zero, contradicting the Gram bound.

## The number of torsion multiples in the progression

For the lifted progression let $`d\le r+1`$ be the dimension of its rational linear span, assumed positive. Choose the height ceiling small enough for the preceding theorem at every arity through $`r+2`$. Alternatively, keep the original Mahler ceiling and omit the finite list of source polynomials of degree below $`H_0/\min_{2\le k\le r+2}h_k+1`$. Let $`M=M_{r+2}`$. Each minimal linearly dependent subset has at most $`d+1`$ elements, so it lies entirely within one coset of $`\mu_M`$. The spans of these classes form a direct sum. Indeed if the union of bases from the classes were dependent, it would contain a minimal dependence within one basis. Thus at most $`d`$ residue classes modulo multiplication by $`\mu_M(\mathbb F_p)`$ are occupied.

Within a class divide by an anchor, giving roots of unity with rational span of dimension $`d_j`$, where $`\sum_j d_j=d`$. For an elementary first bound, the unit-length embedding columns of the $`M`$ roots in $`\mathbb Q(\zeta_M)`$ satisfy $`\sum_v vv^*=(M/\varphi(M))I`$ by orthogonality of Fourier rows. Taking the trace after projection to a $`d_j`$-dimensional subspace bounds the class size by $`d_jM/\varphi(M)`$. The following refinement has the optimal leading constant for a root-of-unity set of given rank.

For any squarefree conductor $`m`$, nonempty $`S\subset\mu_m`$ and $`0<t<1`$,

```math
   \dim_{\mathbb Q}\langle S\rangle
      \ \ge\ |S|^t\prod_{\ell\mid m}
             \min\{1,(\ell-1)/\ell^t\}.                              \tag{3}
```

Induct on the number of prime divisors. For a prime $`\ell\mid m`$ sort the fibers according to their $`\ell`$th-root factor by decreasing cardinality. The first $`\ell-1`$ phases are linearly independent over $`\mathbb Q(\zeta_{m/\ell})`$ since cyclotomic degrees multiply and the sole relation among the $`\ell`$ phases is their sum. Hence the rank is at least the sum of the ranks of these fibers after their phases are removed. If the normalized fiber sizes are $`x_1\ge\cdots\ge x_\ell`$, then $`\sum_{i<\ell}x_i^t`$ is a concave function on the ordered probability simplex. Its vertices are uniform on the first $`j`$ positions. The value there is $`j^{1-t}\ge1`$ for $`j<\ell`$ and $`(\ell-1)/\ell^t`$ for $`j=\ell`$. This proves (3). It holds for arbitrary conductors using just their prime divisors. Over the squarefree conductor field the successive powers of $`\zeta_m`$ through degree $`m/\mathop{\mathrm{rad}}(m)-1`$ give independent representatives of the cosets of $`\mu_{\mathop{\mathrm{rad}}(m)}`$. Their ranks add and $`\sum s_i^t\ge(\sum s_i)^t`$. [Martin and Reiner, *Cyclotomic and simplicial matroids*](https://arxiv.org/abs/math/0402206)

For the union of our classes the ranks again add. In particular its full cardinality is at most

```math
 \min\left\{2(2^r-1),\ d\,\frac M{\varphi(M)},
 \inf_{0\lt t\lt 1}\left[d\prod_{\ell\mid M}
       \max\{1,\ell^t/(\ell-1)\}\right]^{1/t}\right\}.               \tag{4}
```

For a sign transversal one may double its size within the same linear span by adding negatives before using the last two bounds. Put $`y=\log d`$ and $`t=\log(y-1)/\log y`$ for large $`d`$. The factors in (3) at primes larger than $`y`$ equal one because $`\log(z-1)/\log z`$ increases for $`z>2`$. Each remaining factor is at least $`1-1/\ell`$. Now $`d^{1/t}=d(1+o(1))`$, so Mertens' product theorem gives the asserted $`(e^\gamma+o(1))d\log\log d`$ upper bound. The leading constant is attained in every sufficiently large rank up to a relative error tending to zero. Take $`m`$ to be the product of primes up to $`(\log d)/2`$ and put $`a=\lfloor d/\varphi(m)\rfloor`$. Choose a prime $`q>a+2`$ coprime to $`m`$. The $`a`$ sets $`\zeta_q^j\mu_m`$ for $`0\le j<a`$ have independent spans, of total dimension $`a\varphi(m)\sim d`$ and size $`am\sim e^\gamma d\log\log d`$. The prime number theorem gives $`\log m\sim(\log d)/2`$ here. If necessary, adding independent roots from a further coset fills the remaining dimension. This last optimality concerns the rank estimate for roots of unity. The modular conclusion is the upper bound (4). [Mertens’ product theorem](https://users.renyi.hu/~magap/classes/ceu/19_fall_analytic_number_theory/classical_analytic_number_theory.pdf#page=11)
