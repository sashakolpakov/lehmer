# The largest multiplicative fiber of the ordinary Salem subset sums

Let $`A_n(x)`$ be the set of distinct binary subset sums of $`1,x,\ldots,x^{n-1}`$. Define the integer
```math
 P_n(x)=\max_{t\ne0}\#\{(u,v)\in A_n(x)^2:uv=t\}.
```
Pairs are ordered, and each distinct endpoint is used once. At **every fixed Salem number** $`1<\lambda<\sqrt2`$, writing $`H=\log\lambda`$, one has
```math
       \lim_{n\to\infty}\frac{\log n}{n}\log P_n(\lambda)=2(\log2)H.
```
At **every sufficiently large degree-one reduction** $`x`$ of this fixed $`\lambda`$, the entire table of nonzero product multiplicities agrees with the native one up to relabeling when $`n=\lfloor\log_2p\rfloor`$. The same limit holds as these primes grow. The attaining lower bound uses products of the ordinary endpoints with zero shifts on both factors.

This identifies exactly the coefficient of $`n/\log n`$ in the maximal multiplicative fiber. A positive lower bound on this coefficient independent of the small Salem source would imply a Salem gap. For general small algebraic units the upper bound below still applies with $`H=\log M(\beta)`$; the matching lower construction uses the Salem binary window. The results allow the prime or width limit first at each fixed source.

## Upper estimate and exact transfer

For a fixed algebraic unit $`\beta`$ of degree $`d`$ and positive $`H=\log M(\beta)`$ each conjugate of an endpoint $`u`$ is bounded by $`n\max(1,|\sigma\beta|^{n-1})`$. Thus every nonzero product $`t`$ has absolute norm at most $`n^{2d}e^{2(n-1)H}`$. Its distinct first factors have principal ideals dividing $`(t)`$ in the maximal order of $`K=\mathbb Q(\beta)`$.

For fixed $`K`$ the number of divisors of an integral ideal of norm at most $`e^B`$ is at most $`\exp((\log 2+o_K(1))B/\log B)`$ as $`B\to\infty`$. Indeed split the prime ideal factors at norm $`y=B/(\log B)^3`$. There are $`O_K(y)`$ prime ideals of norm at most $`y`$ since a rational prime has at most $`d`$ places above it. Each exponent contributes $`O(\log B)`$ to the logarithm of the divisor count. For larger prime ideals the sum of exponents is at most $`B/\log y`$, and $`e+1\le2^e`$ for each exponent $`e`$. For any fixed first-factor ideal the number of its generators satisfying the endpoint bounds is $`O_\beta((n+1)^d)`$. Their nonzero integral norms bound the logarithmic embedding vectors on both sides by $`O_\beta(n)`$, and ratios of generators are units. Count points of the fixed unit lattice in that box, with finite torsion. The polynomial loss is negligible on the $`n/\log n`$ scale. Taking $`B=2nH+O_\beta(\log n)`$ gives the upper constant $`2(\log2)H`$. [Dirichlet's unit theorem](https://www.jmilne.org/math/CourseNotes/ANT.pdf) · [Bounds for general fractional linear maps](how-many-ordinary-endpoints-can-share-a-shifted-product.md)

For two native products, their difference has absolute norm at most $`2^d n^{2d}e^{2(n-1)H}`$ when nonzero. If $`2H<\log2`$ this is below $`p`$ eventually. Products and endpoints thus transfer injectively, with the zero entries preserved. The argument uses no average over primes.

## Constructing many factorizations with both factors in the binary set

Use the real embeddings $`\sigma_+,\sigma_-`$ sending the fixed Salem number to $`\lambda,\lambda^{-1}`$. We use the established binary window over the order $`\mathcal O=\mathbb Z[\lambda]`$: for every fixed compact interval $`J\subset(0,(1-\lambda^{-1})^{-1})`$ and fixed bound on the unit-circle coordinates, all sufficiently large $`n`$ represent every order point $`z`$ satisfying
```math
      \lambda^{-(n-1)}\sigma_+(z)\in J,\qquad \sigma_-(z)\in J
```
and that neutral-coordinate bound. This is the input that turns a construction with algebraic integers into a construction with ordinary binary words. [Native interior theorem for both real places](../2026-12-09/exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md#reaching-the-midpoint-in-both-real-places) · [Binary window in the Salem order](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md)

Fix $`0<\epsilon<1`$. Take the largest even integer $`k\le2(1-\epsilon)nH/\log n`$. Choose $`k`$ distinct degree-one prime ideals of the maximal order $`\mathcal O_K`$ in the trivial narrow class, of norms $`q_i\ll_K k\log(2k)`$. The prime ideal theorem in a narrow class supplies this many primes, since those of residue degree at least two contribute $`O_K(\sqrt X)`$ up to norm $`X`$. Choose totally positive generators $`a_i`$. They may be chosen to satisfy
```math
  0<\sigma_\pm(a_i)\le C_K\sqrt{q_i},\qquad |\sigma(a_i)|\le1
  \quad\text{at every neutral embedding}.
```
Indeed the logarithms of totally positive units form a full lattice in the hyperplane of weighted sum zero (complex places have weight two). Prescribe the same negative logarithm at every neutral place and split the remaining $`\log q_i`$ equally between the two real places. Make the fixed negative logarithm larger in absolute value than a covering radius of the lattice. A totally positive unit moves the generator's logarithms within this fixed radius of the target. [Prime ideal theorem in strict ray classes, Theorem 2.1](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/DCE43D12573DE107CAC946F0CCE93F5F/S0004972716001325a.pdf#page=4)

For each half-size subset $`I\subset\{1,\ldots,k\}`$ let $`b_I=\prod_{i\in I}a_i`$. These elements have distinct ideals. Both real logarithms of each $`b_I`$ are $`O_K(k\log(2k))`$ in absolute value, by the same two-sided unit approximation. The two real logarithms together are at most
```math
            (k/2)\log(C_K^2\max_i q_i)
            \le (1-\epsilon/2)nH
```
eventually. All its neutral moduli are at most one. Partition the two real logarithms into boxes of side one. There are $`O_\lambda(n^2)`$ such boxes. Retain one subfamily of at least $`\binom{k}{k/2}/O_\lambda(n^2)`$ subsets in a single box. Their complements also occupy a single box of side one, since $`b_I b_{I^c}=\prod_i a_i`$.

We now place all retained first factors in the binary window using a common positive scalar, and all their complements using another. Here are details to ensure integrality in the correct order. Put $`D_0=[\mathcal O_K:\mathcal O]`$. Any target archimedean logarithmic vector $`(t_v)_v`$ with weighted sum $`S`$ tending to $`+\infty`$ can be matched within a bounded error depending only on $`K`$ by $`g=D_0 m u`$, with $`m`$ a positive rational integer and $`u`$ a totally positive unit. Take $`m`$ the nearest integer to $`e^{S/d}/D_0`$. Use the unit lattice to approximate the weighted-zero vector $`t-(S/d)\mathbf1`$. The rounding in $`m`$ adds $`o(1)`$ to each logarithm. Thus multiplication by $`g`$ puts every maximal-order integer in $`\mathcal O`$.

For a retained box with real logarithms between $`L_\pm`$ and $`L_\pm+1`$, use the targets
```math
 t_+=(n-1)H-L_+-C,\qquad t_-=-L_--C,\qquad
 t_v=-C\ \text{at the neutral places}.
```
Take $`C`$ fixed and greater than the rounding and unit-lattice errors plus three. The weighted sum is at least $`\epsilon nH/2-O_\lambda(1)`$. The common scalar $`g`$ therefore places both normalized real values of all $`g b_I`$ inside one fixed compact subinterval of $`(0,1)`$, and their neutral moduli are bounded by one. Use a second scalar $`g'`$ for the complementary box. The native binary window gives $`g b_I,g' b_{I^c}\in A_n(\lambda)`$ for every retained $`I`$ at all sufficiently large widths. Every pair has the same nonzero product $`g g'\prod_i a_i`$. Distinct ideals of $`b_I`$ give distinct first factors, hence distinct ordered factorizations. Consequently
```math
 \log P_n(\lambda)\ge k\log2-O_\lambda(\log n).
```
Taking the limit inferior and then letting $`\epsilon\downarrow0`$ proves the lower constant. All lattice constants and the width threshold may depend on $`\lambda`$.

## More than two factors

For any fixed integer $`l\ge2`$, define $`P_{n,l}`$ by counting ordered $`l`$-tuples with a prescribed nonzero product. For the same small Salem sources,
```math
 \lim_{n\to\infty}\frac{\log n}{n}\log P_{n,l}(\lambda)=l\log(l)\,H .
```
The transfer to every sufficiently large reducing prime at the natural width requires $`lH<\log2`$. In particular the two-, three- and four-factor tables all transfer for Lehmer's number.

For the upper estimate use the norm cutoff $`\exp(l\,nH+O_{\lambda,l}(\log n))`$, where the leading exponent is $`l\cdot n\cdot H`$. A prime ideal of exponent $`e`$ in the product has $`\binom{e+l-1}{l-1}\le l^e`$ allocations across the factors. For the small prime ideals its logarithmic contribution is $`O_l(\log(e+1))`$ for $`e\ge1`$, so the same split proves the upper constant. The number of unit choices is polynomial for fixed $`l,K`$. For the lower estimate take $`k`$ a multiple of $`l`$ with $`k=l(1-\epsilon)nH/\log n+O_l(1)`$ and partition the distinct prime ideals into $`l`$ labeled blocks each of size $`k/l`$. The number of ordered partitions is $`l^k/\exp(O_l(\log k))`$. For each block the sum of the two real logarithms has the same strict slack below $`nH`$ used for the two-factor proof. Select one common tuple of log boxes for all $`l`$ factors, losing at most $`O_{\lambda,l}(n^{2l})`$. Use a separate fixed scaling integer for each box. Distinct ordered partitions yield distinct ordered tuples of ordinary endpoints, all with the same product.

## A finite target for the full gap

At $`n=\lfloor\log_2p\rfloor`$, write $`Y_n=|A_n(x)|`$. Lehmer's conjecture is equivalent to the existence of absolute $`c_1,c_2>0`$ such that, for all sufficiently large $`p`$ and all $`x`$ of order above $`p^{1/3}`$, at least one of the following holds:
```math
              Y_n\ge e^{c_1 n},\qquad P_n(x)\ge e^{c_2 n/\log n}.
```
The forward implication uses the ordinary all-prime criterion. Its ceiling convention changes the subset-sum count by at most a factor two at the floor width. If the conjecture fails, fix a nontorsion unit with $`H<\min(c_1,c_2/(2\log2),(\log2)/2)`$. A positive density of primes admit a degree-one reduction of order above $`p^{1/3}`$, by the splitting-prime and small-order norm estimates. The embedding box gives $`\log Y_n\le nH+O_\beta(\log n)`$. The upper product estimate and exact transfer apply to this unit in every signature and contradict the second alternative as well. Thus a subexponential lower bound for the largest product multiplicity specifically at the remaining slow marks would suffice. The Salem construction above identifies the precise coefficient supplied by a fixed source. [All-prime ordinary support criterion](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#consequence-for-the-gap) · [High-order reductions](which-position-permutations-preserve-all-ordinary-binary-collisions.md#descent-and-the-prime-criterion)

## An explicit factorizable product at width 88

At the marked root $`x=73305401628558440997814828`$ modulo $`p=2^{89}-1`$, complementary subsets of the six factors $`1+x^{2^i}`$ for $`0\le i<6`$ give binary polynomials. Distribute a total monomial shift of 56 between the two factors, retaining assignments whose degrees are below 88. The single residue 130967513335903441455575795 then has at least 2,592 distinct ordered factorizations by ordinary endpoints. The accompanying integer verifier counts the distinct first factors and checks every complementary product, independently of the asymptotic theorem. [Prime and mark](../2026-12-09/how-forward-and-reversed-integer-readings-bound-the-original-binary-collisions.md) · [Finite certificate](verify_ordinary_product_fiber.py)
