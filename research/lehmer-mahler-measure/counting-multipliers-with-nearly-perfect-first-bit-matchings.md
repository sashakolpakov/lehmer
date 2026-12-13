# Counting multipliers with nearly perfect first-bit matchings

Let $`n=\lfloor c\log p\rfloor`$, $`x\in\mathbb F_p^\times`$ and $`W=2^n`$. Match words with opposite first bits and equal sums on $`1,x,\ldots,x^{n-1}`$. Let $`\tau_n(x)`$ be the smallest unmatched fraction, and let $`N_p(\epsilon)`$ count the $`x`$ of order at least $`(\log_2p)^2`$ with $`\tau_n(x)\le\epsilon`$. For $`0<c<1/(2\log2)`$ and sufficiently small fixed $`\epsilon>0`$, on a density-one set of primes,
```math
                 N_p(\epsilon)\le p^{O(c\epsilon^4)+o(1)}.                 \tag{1}
```
There is no hypothesis on the size of the full subset-sum set. Bound (1) also holds at $`c=1/(2\log2)`$. For each $`0<c<1/(2\log2)`$, Lehmer is equivalent to $`N_p(\epsilon)=O(\log p)`$ for some fixed $`\epsilon>0`$ on a density-one set of primes. At lengths strictly below the endpoint, formula (5) counts these multipliers exactly by the roots of native irreducible polynomials. Formula (6) gives the limiting prime mean contributed by one primitive source.

## Recovering a matching from one irreducible factor

Fix a dyad $`X<p\le2X`$ and one of its boundedly many lengths $`n`$. Draw two independent uniform words and condition on their being different. Write $`G`$ for the difference polynomial, $`b_{p,x}=\Pr(G(x)=0)`$, and $`a_Q=\Pr(Q\mid G)`$ for monic irreducible factors over the rationals. Let $`a_{p,x}`$ be the largest $`a_Q`$ with $`Q(x)=0\bmod p`$, or zero if none occurs. The averaged resultant bound gives
```math
       \sum_{X\lt p\le2X}\sum_{x\ne0} b_{p,x}(b_{p,x}-a_{p,x})
                                     \ll n\log(2n)/\log X.                 \tag{2}
```
A matching with $`(1-\epsilon)W`$ matched endpoints accounts for that many ordered nonidentical pairs, so $`b_{p,x}\ge(1-\epsilon)/(W-1)`$. Outside $`O_{c,\epsilon}(nW^2\log(2n))`$ prime–residue pairs, each such point has $`b_{p,x}-a_{p,x}\le1/(nW)`$. Choose a maximizing factor $`Q`$. At most $`W(W-1)(b_{p,x}-a_{p,x})`$ ordered pairs coincide modulo $`p`$ and fail to coincide at a complex root $`\alpha`$ of $`Q`$. Deleting those edges from any matching costs at most $`W/n`$ endpoints. Thus $`\tau_n(\alpha)\le\tau_n(x)+1/n`$. For $`2c\log2<1`$ the number of excluded primes is $`o(X/\log X)`$. This argument only needs the loss of a small fraction of words when lifting the match. [Averaged resultant inequality and proof](an-averaged-resultant-bound-for-full-length-prime-field-collisions.md).

The factor has degree $`d<n`$. It is a unit polynomial after monomial factors are removed. It is noncyclotomic for an eligible residue, since a cyclotomic factor of degree $`d`$ has order $`k\ll d\log\log(3d)`$ and the reduced order divides $`k`$. [Totient bound used in the finite-field transfer](https://arxiv.org/pdf/1810.13363#page=5).

## Counting the native factors

Form the real power-basis columns $`v_j`$ of $`\alpha^j`$ and let $`G_n=\sum_{j<n}v_jv_j^{\mathsf T}`$. Put $`\ell=v_0^{\mathsf T}G_n^{-1}v_0`$. The real functional with coefficient vector $`G_n^{-1}v_0/\ell`$ takes value one on $`v_0`$. Its fair-bit tail has variance $`(1-\ell)/(4\ell)`$. A real law of variance $`V`$ and its unit translate have total variation at least $`1/\sqrt{1+12V}`$, by convolving with the uniform law on a unit interval and bounding its density. The two conditional observations at the marked bit differ by that translate. Therefore
```math
       \tau_n(\alpha)\ge\sqrt{\frac{\ell}{3-2\ell}},\qquad
       \ell\le\frac{3\tau_n(\alpha)^2}{1+2\tau_n(\alpha)^2}.               \tag{3}
```
[Variance and translation proof](how-many-bits-a-first-bit-matching-must-change.md#arbitrary-compositions-of-short-rules).

Write $`H=\log M(\alpha)`$, $`t=d/n`$. The degree and measure satisfy the joint bound
```math
              t\log(2\cosh(2H/t))\le-\log(1-\ell).                       \tag{4}
```
Indeed, for the unimodular multiplication matrix $`T`$, deleting the first column from the window gives $`1-\ell=\det G_{n-1}/\det G_n`$. The corresponding $`\ell`$ decreases with increasing window size. Thus $`-n\log(1-\ell)\ge\log(\det G_{2n}/\det G_n)`$. Write $`U=G_n^{-1/2}T^nG_n^{1/2}`$. The latter ratio is $`\det(I+UU^*)`$. Put $`U`$ in complex upper triangular Schur form. Apply Cauchy–Binet to the matrix with blocks $`I,U`$, retaining the minors that choose one column from each pair of matching column indices. Their squared determinants sum to $`\prod_{\sigma}(1+|\sigma\alpha|^{2n})`$. Its logarithm is $`\sum_\sigma\log(2\cosh(n|\log|\sigma\alpha||))`$ since the unit has determinant of modulus one. Convexity and $`\sum_\sigma|\log|\sigma\alpha||=2H`$ prove (4). [Power-coordinate matrices and endpoint leverage](how-much-of-the-first-bit-a-single-character-detects.md).

For $`v=\log((1+2\epsilon^2)/(1-\epsilon^2))`$ and $`K=\sup_{z\ge0} z/\log^2(2\cosh z)<\infty`$, (3)–(4) imply $`tH\le K v^2/2+o(1)`$, by setting $`z=2H/t`$. In particular $`H\le v/2+o(1)`$, below the log of the plastic number for small fixed $`\epsilon`$. Dubickas and Konyagin bound the number of normalized degree-$`d`$ polynomials of log measure at most a fixed $`h`$ in that range by $`\exp((1/2+o_d(1))dh)`$. Partition the range of $`H`$ into fixed small intervals and use the upper endpoint in each. Bounded degrees contribute finitely many labels. Each polynomial has at most $`d`$ roots modulo $`p`$. Sum over $`d<n`$ and let the interval width tend to zero to get exponent $`cK v^2/4+o(1)`$ in (1). [Dubickas–Konyagin, Theorem (ii)](https://doi.org/10.4064/aa-86-4-325-342).

## An exact count by irreducible polynomial

Let $`\mathcal U`$ be the monic irreducible polynomials of nontorsion algebraic units. For $`P\in\mathcal U`$ write $`\alpha_P`$ for any complex root and $`r_p(P)`$ for the number of its distinct roots in $`\mathbb F_p`$. Put $`\Gamma=cK v^2/4`$ with $`K,v`$ as above. If $`0<c<1/(2\log2)`$ and $`\epsilon>0`$ is sufficiently small, then on a density-one set of primes

```math
 N_p(\epsilon)=
 \sum_{\substack{P\in\mathcal U\\ \tau_n(\alpha_P)\le\epsilon}}r_p(P).
 \tag{5}
```

The root sets in (5) are disjoint and every root is eligible. At each root, two binary words give equal sums precisely when they do at $`\alpha_P`$. In particular (5) includes equality at the threshold.

For a fixed length in the dyad, list all $`P\in\mathcal U`$ with $`\tau_n(\alpha_P)\le\epsilon+1/n`$. Each has a nonidentical pair of coincident words, so $`\deg P<n`$. The native degree and measure argument above bounds the list by $`X^{\Gamma+o(1)}`$. For every listed polynomial and every nonzero signed difference $`F`$ that does not vanish at $`\alpha_P`$, charge the prime divisors of its nonzero integral norm. Its logarithmic absolute norm is at most $`d\log n+(n-1)H`$, so this costs $`O_c(\log(2n))`$ primes in the dyad. There are fewer than $`3^n`$ nonzero differences. Excluding $`X^{\Gamma+c\log 3+o(1)}`$ primes therefore preserves the whole binary partition at every listed root. For sufficiently small fixed $`\epsilon`$ this exponent is less than one, since $`c\log 3<1`$.

Distinct listed polynomials have a nonzero resultant of logarithmic absolute value $`O_c(n^2)`$, by the product formula for their root differences. Excluding its prime divisors for each pair costs $`X^{2\Gamma+o(1)}`$ primes. To guarantee the order condition, use the nonzero resultants of each listed $`P`$ with $`T^j-1`$ for $`1\le j\le(\log_2(2X))^2`$. Each has logarithmic absolute value at most $`d\log2+jH`$, so these exclusions cost $`X^{\Gamma+o(1)}`$ primes. We can take $`2\Gamma<1`$. These bounds apply to all the boundedly many lengths in the dyad. At every surviving prime the one-factor transfer puts each multiplier counted on the left of (5) on the list. The exact partition and the order condition now give both directions of (5). [Norm and resultant comparisons for binary words](counting-small-binary-supports-at-a-fixed-positive-exponent.md#exact-partitions-and-a-disjoint-union-of-reduced-root-sets).

## When a logarithmic bound holds

At $`c=1/(2\log2)`$ the total number of exceptional pairs above is $`O(X\log X\log\log X)`$. Only $`o(X/\log X)`$ primes can have more than $`(\log X)^4`$ exceptional residues. The other primes have at most this polylogarithmic contribution in addition to the native count, proving (1) at the endpoint.

For each fixed $`c,\epsilon`$ in (5), $`N_p(\epsilon)=O(\log p)`$ on a density-one set of primes **if and only if** no nontorsion algebraic unit $`\alpha`$ has $`\tau_k(\alpha)\le\epsilon`$ at any finite length $`k`$. In that case (5) gives $`N_p(\epsilon)=0`$ on a density-one set. If such a finite witness exists, every fixed multiple of $`\log p`$ is exceeded on a set of positive lower prime density.

Indeed, let $`x_0`$ be a reduction of the witness and $`y^b=x_0`$. Reveal all bits at indices not divisible by $`b`$. The remaining experiment has $`\lceil n/b\rceil`$ bits at $`x_0`$. Revealing more information only increases prediction accuracy, reduction cannot increase it, and increasing the length can only decrease $`\tau`$. Thus $`\tau_n(y)\le\tau_{\lceil n/b\rceil}(x_0)\le\tau_k(\alpha)`$ whenever $`b\le n/k`$. For every fixed $`L`$, the fixed-source prime sieve supplies more than $`L\log p`$ different eligible $`y`$ with such $`b`$ on a set of positive lower prime density. Its denominator cutoff may be any fixed positive multiple of $`\log p`$. Under Lehmer (3)–(4) give a positive lower bound for the native unmatched fraction whenever the powers are dependent. At shorter independent windows every word is distinguished. If Lehmer fails the limiting first-bit estimate supplies a finite native witness for every positive threshold. This proves the stated equivalence with Lehmer. [Fixed-source preimage count](binary-sums-at-power-preimages-of-a-fixed-unit.md#counting-genuinely-different-high-order-multipliers) · [Limiting first-bit estimate](reading-the-first-bit-of-a-geometric-subset-sum.md).

## The mean contribution from one primitive source

Fix $`0<c<1/\log 2`$, $`A>0`$, $`0<\epsilon<1`$, and a nontorsion unit $`\alpha`$ whose minimal polynomial $`P`$ has $`P(T^b)`$ irreducible for every $`b\ge1`$. On $`X<p\le2X`$ count the distinct eligible $`y`$ with $`\tau_n(y)\le\epsilon`$ and $`P(y^b)=0`$ for some $`1\le b\le A\log X`$. Write $`k_\epsilon`$ for the least $`k`$ with $`\tau_k(\alpha)\le\epsilon`$, taking $`k_\epsilon=\infty`$ when the threshold is never attained. The dyadic prime mean of this count, divided by $`\log X`$, tends to

```math
                \min\!\left(A,\frac{c}{k_\epsilon-1}\right),
                \qquad \frac{1}{\infty}=0 .                               \tag{6}
```

Here $`k_\epsilon\ge2`$ since the marked bit is perfectly readable at length one. The limit is unchanged on deleting any set of relative prime density zero.

For $`\beta^b=\alpha`$, irreducibility makes $`1,\beta,\ldots,\beta^{b-1}`$ a basis over $`\mathbb Q(\alpha)`$. The observed native sum therefore determines the separate sums of digits in all $`b`$ residue classes of exponents. Only the class of zero contains the marked bit, and all other classes are independent of it and that class. Thus $`\tau_n(\beta)=\tau_{\lceil n/b\rceil}(\alpha)`$. For finite $`k_\epsilon`$ the native qualifying exponents are exactly those with $`b(k_\epsilon-1)<n`$.

For a fixed $`b`$ put $`Q=P(T^b)`$. In the ordinary difference law of (2), the probability of a collision at a root $`y`$ of $`Q\bmod p`$ that fails at $`\beta`$ is $`b_{p,y}-a_Q`$. For each difference with nonzero value at $`\beta`$, the sum of the numbers of such roots over dyadic primes is at most $`(bd\log n+(n-1)\log M(P))/\log X`$, where $`d=\deg P`$. Indeed each distinct root supplies a different maximal ideal of norm $`p`$ in $`\mathbb Z[\beta]`$ containing that value. Their product index divides its absolute norm. Average over the differences and sum over $`b\le A\log X`$. Apart from $`X^{c\log 2+o(1)}`$ prime–residue pairs, deleting non-native edges loses at most $`1/\log X`$ of the words. A larger loss would require $`(W-1)(b_{p,y}-a_Q)>1/\log X`$. Consequently the modular and native unmatched fractions differ by at most $`1/\log X`$, with the modular fraction always the smaller one. [Norm estimate in the power order](counting-small-binary-supports-at-a-fixed-positive-exponent.md#from-a-frequent-collision-to-the-cardinality-of-the-native-support).

Fix $`0<a<A`$. On $`a\log X\le b\le A\log X`$, only finitely many values of $`\lceil n/b\rceil`$ occur, with a bound independent of $`X`$. The positive gaps between their native unmatched fractions and $`\epsilon`$ have a positive minimum whenever any occur. Thus above this cutoff the qualifying exponents agree exactly with the native ones for all sufficiently large surviving primes, including finite native values equal to $`\epsilon`$. The prime-mean theorem for distinct high-order preimages gives mean $`B+o(\log X)`$ through any fixed positive multiple $`B`$ of $`\log X`$. The normalized counts are uniformly integrable. It therefore allows the excluded primes to be dropped. The endpoint $`(n-1)/(k_\epsilon-1)`$ differs from $`c\log X/(k_\epsilon-1)`$ by $`O(1)`$ throughout the dyad when $`k_\epsilon`$ is finite. Bounding this endpoint from both sides by fixed multiples of $`\log X`$ gives the same limiting mean. The contribution from $`b<a\log X`$ has normalized upper mean at most $`a+o(1)`$. Letting $`a`$ tend to zero proves (6). [Exact prime mean and within-prime discrepancy](the-exact-prime-mean-of-binary-power-preimages.md).

## What a failure of this transfer requires at longer windows

For this section a prescribed family may vary with the word length. Its choice is independent of the multiplier.

Take $`0<c<1/\log2`$. Fix in advance, for each $`n`$, a nonempty family $`\mathcal D_n`$ of nonempty subsets of the digit positions with $`|\mathcal D_n|\le\exp(hn+o(n))`$ and $`c(h+\log2)<1`$. On a density-one set of primes, every eligible multiplier with a matching having at least $`W/n`$ endpoints whose paired words differ on a set in $`\mathcal D_n`$ admits one native factor as above. At most $`W/n`$ endpoints of **any** matching fail to transfer to that factor.

For the proof, draw a uniform word, draw a uniform mask from $`\mathcal D_n`$, flip precisely those positions, and take the difference polynomial $`F`$. If the matching in the hypothesis exists then $`b^F_{p,x}=\Pr(F(x)=0)\ge1/(n|\mathcal D_n|)`$. Draw an independent ordinary difference $`G`$ with the earlier law. The same squarefree-discriminant argument as in (2) gives
```math
     \sum_{p,x} b^F_{p,x}(b_{p,x}-a_{p,x})\ll n\log(2n)/\log X.
```
In detail, if $`F(x)=0`$ choose one of its rational irreducible factors vanishing at $`x`$. Independently $`G`$ vanishes there without containing that chosen factor with probability at least $`b_{p,x}-a_{p,x}`$. The two distinct factors then meet modulo $`p`$, which is charged to the discriminant of the squarefree part of $`FG`$. The deterministic degree and coefficient bounds for the two differences are exactly those in (2). The number of exceptional pairs with $`b_{p,x}-a_{p,x}>1/(nW)`$ and the asserted mask frequency is $`O_c(n^2 W|\mathcal D_n|\log(2n))`$, negligible relative to the number of primes. The asserted matching gives a signed difference of positive probability under the ordinary word law. An irreducible factor of this difference vanishes at the residue, so the maximum is positive and attained. Deletion of non-native edges now works as before.

For example, let $`0<\theta<1/2`$ satisfy $`c(\log2-\theta\log\theta-(1-\theta)\log(1-\theta))<1`$. Take the union of the masks of weight outside $`[\theta n,(1-\theta)n]`$ and the masks with at most $`\theta(n-1)`$ changes between successive coordinates. The binomial bound gives the specified family size with $`h=-\theta\log\theta-(1-\theta)\log(1-\theta)`$. Consequently any multiplier at which no native factor captures all matchings up to the stated deletion must have fewer than $`W/n`$ matched endpoints of those types in every matching. Almost every pair in a nearly perfect matching there changes a positive proportion of the digits and alternates between changed and unchanged positions a linear number of times. This leaves open the contribution of these unrestricted matchings at longer lengths.

There is a second way to secure the same transfer at these longer lengths. Fix a nonempty collection of at most $`\exp(sn+o(n))`$ signed difference polynomials of positive width at most $`n`$, with $`c(s+\log2)<1`$. Draw $`F`$ uniformly from this collection. At any root of one of its members $`b^F_{p,x}\ge\exp(-sn-o(n))`$. The same mixed-law bound transfers every matching there with loss at most $`W/n`$ outside a density-zero set of primes. A nonzero signed relation of width $`o(n)`$ after shifting its first position to zero qualifies, as does one with a bounded number of occupied positions anywhere. Hence a residue evading the transfer must also avoid every such prescribed family of seeds.
