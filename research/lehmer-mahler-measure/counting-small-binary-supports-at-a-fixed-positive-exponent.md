# Counting small binary supports at a fixed positive exponent

Fix $`C>0`$ and let $`n_p=\lceil C\log p\rceil`$. Write $`S_n(x)`$ for the binary subset sums of $`1,x,\ldots,x^{n-1}`$, and let $`N_p(C,\delta)`$ count $`x\in\mathbb F_p^\times`$ of order at least $`(\log_2 p)^2`$ with $`|S_{n_p}(x)|\le p^\delta`$. Logarithms without a subscript are natural. For sufficiently small fixed $`u=\delta/C>0`$ with $`\delta\lt1/2`$, outside a density-zero set of primes,

```math
 N_p(C,\delta)\le p^{\Gamma_C(\delta)+o(1)},\qquad
 \Gamma_C(\delta)=\frac{\delta}{2L(u)}
    \left(u+\frac{113}{2940}u^3+O(u^4)\right),\qquad
 L(u)>1,\quad L(u)e^{-L(u)}=u.                                           \tag{1}
```

The inner error has an absolute implied constant. The outer limit is $`p\to\infty`$ at fixed $`C,\delta`$. In particular the exponent in (1) is asymptotic to $`\delta^2/(2C\log(C/\delta))`$ as $`\delta/C\downarrow0`$. The elementary count from averaging all pairs of binary words is $`O_C(p^\delta\log p)`$ when $`\delta\lt C\log2`$. A logarithmic exceptional-multiplier bound for some positive exponent remains open and is equivalent to Lehmer's conjecture. [Logarithmic count equivalence](binary-sums-at-power-preimages-of-a-fixed-unit.md).

Let $`\mathcal U`$ denote the monic irreducible nontorsion unit polynomials in $`\mathbb Z[T]`$. For $`0\lt\delta\lt\min(C\log2,1/3)`$, outside a density-zero set of primes,

```math
 N_p(C,\delta)=
 \sum_{\substack{P\in\mathcal U
                   \\ |S_{n_p}(\alpha_P)|\le p^\delta}}
            \#\{x\in\mathbb F_p:P(x)=0\}.                               \tag{2}
```

Here $`\alpha_P`$ is any complex root. The root sets in (2) are disjoint, each root is eligible, and reduction preserves **every equality and inequality between binary words** at length $`n_p`$. More generally fix an integer $`j\ge1`$. If $`(2j+1)\delta\lt1`$ and $`\delta\lt C\log2`$, the bijections also preserve all equalities between sums of $`j`$ binary words. Thus when $`j=2`$ the full ordered-difference triangle link, with its multiplicities, agrees with the one over the integers of the indicated number field. No uniform Mahler gap is assumed.

## A short list of factors on the full window

On a dyad $`X\lt p\le2X`$ let $`M=(2X)^\delta`$. There are $`O_C(1)`$ possible values of $`n_p`$, so fix one $`n`$. Take a difference $`F`$ of two independent fair binary words and condition on $`F\ne0`$. Write $`c_{p,x}=\Pr(F(x)=0)`$ and $`a_P=\Pr(P\mid F)`$ for monic irreducible $`P\in\mathbb Z[T]`$. The averaged discriminant inequality gives

```math
 \sum_{X\lt p\le2X}\sum_{x\in\mathbb F_p^\times}
 c_{p,x}\left(c_{p,x}-\max_{P(x)=0}a_P\right)
 \le \frac{3n\log(2n)}{\log X}.                                        \tag{3}
```

The maximum is zero for an empty list. The inequality follows by comparing irreducible factors of two independent nonzero differences at the same reduced root and charging disagreement to their resultant. [Averaged discriminant proof, (1)](an-averaged-resultant-bound-for-full-length-prime-field-collisions.md).

At $`|S_n(x)|\le p^\delta`$ the collision probability without conditioning is at least $`1/M`$ by Cauchy–Schwarz. The identical-word probability $`2^{-n}`$ is $`o(1/M)`$ when $`\delta\lt C\log2`$. Outside $`O_C(M^2\log(2n))`$ pairs $`(p,x)`$, (3) therefore supplies $`P(x)=0`$ with $`a_P\ge1/(4M)`$. The list $`\mathcal P`$ of all such frequent factors, formed before reducing at any prime, has at most $`4nM`$ members because $`\sum_P a_P\le n`$. Discard $`P=T`$, which has no nonzero root modulo $`p`$. Each remaining factor is a unit polynomial: trimming powers of $`T`$ from a signed word leaves extremal coefficients equal to $`\pm1`$. Its degree satisfies $`d\lt n`$ and $`M(P)\le\sqrt n`$ by multiplicativity of Mahler measure and the Euclidean coefficient bound.

## From a frequent collision to the cardinality of the native support

For each $`P\in\mathcal P`$ independently, let $`s_P=|S_n(\alpha_P)|`$ and choose one binary representative for each distinct value. Draw two representatives uniformly. For a distinct pair their difference $`G`$ has a nonzero integral norm of log absolute value at most $`d\log n+n\log M(P)`$. Across the dyad there are at most

```math
 \frac{d\log n+n\log M(P)}{\log X}=O_C(\log(2n))                       \tag{4}
```

pairs $`(p,x)`$ with $`P(x)=G(x)=0\bmod p`$. Indeed distinct roots at one prime yield distinct maximal ideals of index $`p`$ in $`\mathbb Z[\alpha_P]`$. By the Chinese remainder theorem their product index divides the absolute norm of $`G(\alpha_P)`$. This also works at ramified primes and in the power order. Average (4) over the two representatives, counting zero when they coincide. The sum of the additional collision probabilities after reduction is $`O_C(\log(2n))`$ per $`P`$.

At any root with $`|S_n(x)|\le p^\delta`$ the total collision probability of these representatives is at least $`p^{-\delta}`$, regardless of their modular weights. The native contribution is $`1/s_P`$. If $`s_P>2p^\delta`$, the extra contribution exceeds $`1/(2M)`$. Summing (4) over the list therefore discards $`O_C(n M^2\log(2n))`$ further pairs and leaves a factor with $`s_P\le2p^\delta`$ at every small-support multiplier. This is where using uniform **distinct native values**, after selecting the factor with fair words, improves the degree bound.

## Bounding the degree and counting its polynomials

For any irreducible $`P`$ of degree $`d\le n`$, each successive block of $`d`$ powers is an independent set in $`\mathbb Q(\alpha_P)`$. The number of subset sums of a real vector list is at least its number of linearly independent sublists. Deleting a nonzero vector $`v`$ and adding it back gains at least one sum in each nonempty fiber of the quotient by $`\mathbb Rv`$, giving the assertion by induction. Apply this to power-basis coordinates in $`\mathbb R^d`$. From $`k=\lfloor n/d\rfloor`$ disjoint bases, any independent $`i`$-tuple has at least $`k(d-i)`$ continuations. Dividing the counts of ordered tuples by their factorials and summing gives

```math
                 s_P\ge(1+\lfloor n/d\rfloor)^d.                         \tag{5}
```

[Native dimension bound with partial blocks](bounded-binary-doubling-recovers-every-native-quinary-relation.md).

Let $`u_X=\log(2M)/n=u+O_C(1/\log X)`$. For $`s_P\le2M`$, first use $`s_P\ge2^d`$ to get $`t=d/n\le u_X/\log2`$. For sufficiently small $`u`$ this lies below $`1/e`$. Now (5) gives $`t\log(1/t)\le u_X`$. Inverting the increasing branch yields $`d\le n u_X/L(u_X)`$. At a native support of size at most $`2M`$ the unconditioned fair collision probability is at least $`1/(2M)`$. The monotone atom bound first gives $`H=\log M(P)=O(u_X)`$ for a nontorsion factor. The degree-independent fair binary comparison then gives

```math
 H-\frac{113}{2940}H^3+O(H^4)\le u_X,\qquad
 H\le u_X+\frac{113}{2940}u_X^3+O(u_X^4).                               \tag{6}
```

For a Salem source one can use $`H\le u_X`$ exactly when $`u`$ is small: for $`1\lt\lambda=M(P)\le2`$, the interval $`[0,1/(\lambda-1)]`$ is covered by its two images under $`z\mapsto(z+i)/\lambda`$, $`i=0,1`$. Iteration gives a cover by $`s_P`$ intervals scaled by $`\lambda^{-n}`$. [Monotone comparison and inversion](an-averaged-resultant-bound-for-full-length-prime-field-collisions.md#the-algebraic-factor-at-logarithmic-length). [Uniform seven-site bound](biased-binary-differences-and-the-largest-polynomial-residue-class.md).

Let $`\rho=1.324717\ldots`$ be the real root of $`X^3-X-1`$. For each fixed $`1\lt T\lt\rho`$, Dubickas and Konyagin bound the number of normalized degree-$`d`$ integer polynomials of measure at most $`T`$ by $`T^{d(1/2+16\log\log d/\log d)}`$ for sufficiently large $`d`$. Choose a fixed log cap just above (6) and below $`\log\rho`$, as permitted for sufficiently small $`u`$. Bounded degrees contribute a bounded number of polynomials. Multiply by at most $`d`$ modular roots, sum over the permitted degrees, and decrease the cap to the bound in (6). This yields $`X^{\Gamma_C(\delta)+o(1)}`$. A cyclotomic label $`\Phi_m`$ with degree less than $`n`$ has $`m=O(n^{3/2})`$, using $`\varphi(m)\gg m^{2/3}`$. Its reduced roots have order at most $`m`$, below the eligibility threshold for large $`X`$. The discarded $`O_C(nM^2\log(2n))`$ pairs affect a density-zero set of primes for $`\delta\lt1/2`$. This proves (1). [Dubickas–Konyagin, *On the number of polynomials of bounded measure*, Theorem (ii), p. 327](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3).

## Exact partitions and a disjoint union of reduced root sets

For $`s_P\le2M`$, the set of sums of $`j`$ binary words at $`\alpha_P`$ has at most $`(2M)^j`$ values. Choose one representative per value. Comparing each pair by (4), now with the bound $`d\log(jn)+n\log M(P)`$, discards $`O_{C,j}(nM^{2j+1}\log(2n))`$ dyadic primes across $`\mathcal P`$. At every remaining root, two sums of $`j`$ words coincide precisely when they already coincide in characteristic zero. Zero padding includes all smaller numbers of summands. In the small-$`u`$ range one may replace the factor $`nM`$ counting possible polynomials at this step by $`X^{\Gamma_C(\delta)+o(1)}`$ using (5)–(6), including the $`O(n^{3/2})`$ cyclotomic labels. Thus the stronger conditions $`2\delta\lt1`$ and $`2j\delta+\Gamma_C(\delta)\lt1`$ suffice there.

For distinct $`P,Q\in\mathcal P`$, their nonzero resultant has log absolute value $`O(n^2+n\log n)`$ by the root-product bound. After discarding $`O_C(n^3M^2)`$ primes their reduced root sets are pairwise disjoint. For any nontorsion $`P\in\mathcal P`$, the nonzero resultants with $`T^i-1`$ for $`1\le i\le(\log_2(2X))^2`$ have log absolute value at most $`d\log2+i\log M(P)`$. Summed over $`i`$ and all such $`P`$, these exclude only $`O_C(M(\log X)^6)`$ primes and force every remaining root to be eligible.

Finally every unit polynomial on the right of (2) belongs to $`\mathcal P`$. Its fair collision probability is at least $`p^{-\delta}`$, and removing the zero word difference leaves probability at least $`1/(4M)`$ in the conditional law for large $`X`$. Conversely each eligible small-support multiplier has a label with $`s_P\le2M`$ by (3)–(4). The exact partition makes $`s_P=|S_n(x)|`$ there. The pairwise disjointness, the order test, and the trivial reduction of native equalities now give (2) in both directions. All exceptional counts are per dyad. Whenever their exponents are strictly less than one, their union has relative prime density zero.

## The critical exponent of the logarithmic count

For each monic irreducible nontorsion unit polynomial $`P`$ put $`h(P)=\lim_{j\to\infty}j^{-1}\log|S_j(\alpha_P)|`$. Concatenation gives subadditivity, so the limit is the infimum of the finite ratios. Define $`h_*=\inf_P h(P)`$. For any fixed $`0<\delta<\min(1/3,C\log 2)`$, the exact classification gives the following alternatives.

- If $`\delta/C<h_*`$, then $`N_p(C,\delta)=0`$ outside a density-zero set of primes. Indeed every native support has log size at least $`n_ph_*> \delta\log p`$, so (2) is an empty sum.
- If $`\delta/C>h_*`$, then for every fixed $`L>0`$ a positive lower proportion of primes have $`N_p(C,\delta)>L\log p`$. This second implication also holds for larger $`\delta`$.

For the second assertion take any fixed source with $`h(P)<h'<\delta/C`$. Then $`|S_j(\alpha_P)|\le e^{h'j}`$ for all sufficiently large $`j`$. At any reduced root $`x_0`$ and any $`y^b=x_0`$, grouping the $`n_p`$ sites modulo $`b`$ shows $`|S_{n_p}(y)|\le e^{h'n_p}\le p^\delta`$ whenever $`b\le c\log p`$, for a sufficiently small fixed $`c>0`$. The argument only uses the upper bound on each block. On primes splitting in the field of $`P(T^m)`$, with $`m`$ a sufficiently large fixed primorial, the fixed-wheel count gives more than $`L\log p`$ distinct such multipliers of high order on a positive lower proportion. It works regardless of the factorization of $`P(T^b)`$. [Fixed-wheel count](how-many-small-ramified-fields-represent-residues-at-one-prime.md#how-many-arbitrary-exceptions-the-equivalence-permits).

For a fixed Salem source $`1<\lambda<2`$, the elementary real interval covering above and the conjugate embedding upper bound $`|S_n(\lambda)|\ll_\lambda n^{\deg\lambda}\lambda^n`$ give $`h(P)=\log\lambda`$. In particular $`h_*\le\log(1.176280818\ldots)`$ by Lehmer's degree-ten example. Positivity of $`h_*`$ is precisely the uniform binary-growth question. At equality, the count is zero on density-one primes throughout $`0<\delta=C h_*<1/2`$. A digit shared across two blocks gives a uniform finite-width factor above the exponential rate. [Proof of the equality case](one-shared-digit-in-binary-subset-sums.md#the-prime-field-count-at-its-critical-exponent)
