# How often many distinct slow multiplicative lines occur

At a prime $`p`$ let $`n=\lfloor\log_2p\rfloor`$. Fix $`u>0`$ and take all $`y\in\mathbb F_p^\times`$ of order greater than $`p^{1/3}`$ whose binary subset sums of $`1,y,\ldots,y^{n-1}`$ have cardinality at most $`e^{un}`$. Let $`C_p(u)`$ be the largest number of these residues one can select with no pair satisfying $`y^a=z^b`$ for $`1\le a\le n^4`$, $`1\le|b|\le n^4`$. For sufficiently small fixed $`u`$, outside a set of primes of density zero, this is exactly the number of classes defined by that comparison. [Full-width equivalence of the short power comparisons](removing-the-largest-multiplicative-classes-of-slow-binary-sums.md)

Write $`\delta_u(k)`$ for the lower relative density of primes with $`C_p(u)\ge k`$. If Lehmer's conjecture fails, then for every fixed $`u>0`$,
```math
                         \sum_{k=1}^\infty\delta_u(k)=\infty.              \tag{1}
```
The same holds for lower dyadic relative densities. In particular, any summable upper bound on these lower densities for all sufficiently large $`k`$ at one fixed $`u>0`$ implies Lehmer. One example is $`O(1/(k(\ln k)^{1+\varepsilon}))`$ for any fixed $`\varepsilon>0`$. For sufficiently small fixed $`u`$ the same test works after discarding every class of size less than $`n/\omega(p)`$ for any prescribed $`\omega(p)\to\infty`$. Each prime limit in this statement is at fixed $`k`$. Mere divergence of uncapped prime means can arise from moving exceptional sets. The proof instead uses the whole distribution of each fixed finite collection before increasing its size. [Earlier mean bound from finite collections](../../solved-conjectures/research/lehmer-mahler-measure/counting-multiplicatively-unrelated-exceptions-in-a-prime-cycle.md#roots-visible-at-a-prime)

## From visible reciprocal pairs to distinct slow classes

Under failure choose primitive power-stable nontorsion units $`\alpha_j`$ with $`H_j=\ln M(\alpha_j)\to0`$ on distinct Galois orbits of rational multiplicative lines. Indeed the stable power field of a line has a primitive unit on that line whose log Mahler measure is no larger than the original. Each fixed orbit has a strictly positive such minimum, and Northcott finiteness forces the selected degrees to tend to infinity. We can choose all $`H_j\lt u`$ and below the nonreciprocal gap, so each minimal polynomial is reciprocal. Power stability excludes different conjugates with torsion quotient. Equal Weil heights then imply each line of conjugates consists of exactly one reciprocal pair. [Stable power fields and the minimum on a line](../../solved-conjectures/research/lehmer-mahler-measure/counting-multiplicatively-unrelated-exceptions-in-a-prime-cycle.md#the-smallest-measure-and-degree-on-one-line) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

Take a fixed finite selection of these units and choose a place of the joint splitting field over each unramified prime. A pair is visible when Frobenius fixes each root individually. Its two roots reduce into the prime field. At each such root the native conjugate box gives at most $`(C(n+1))^{\deg\alpha_j}e^{n H_j}`$ binary sums, at most $`e^{un}`$ for sufficiently large $`p`$. Reduction preserves the upper bound. Outside a density-zero set of primes all selected roots have order exceeding $`p^{1/3}`$, by multiplying norms of $`\alpha_j^a-1`$ up to $`a=(2X)^{1/3}`$ on each dyad. Distinct lines have no equal signed powers, so their reductions give distinct representatives in the definition of $`C_p(u)`$ outside a further density-zero set. Indeed for the finite list the product of the nonzero absolute norms of the relevant differences of powers through $`n^4`$ has logarithm $`O((\ln X)^{12})`$. The list is fixed before each use of Chebotarev. Hence $`C_p(u)`$ dominates the total visible-pair count of the list for the density calculations below.

Choose any $`N`$ distinct such orbits. If $`Z_N`$ is the total number of visible pairs in their joint splitting group, then $`\mathbb E Z_N=N/2`$. Each summand is half the fixed-root count of a transitive action, with mean one by Burnside's lemma. For each integer $`k`$, Chebotarev and the comparison above give $`\delta_u(k)\ge\Pr(Z_N\ge k)`$. The right-hand side has finite support at fixed $`N`$, so
```math
                  \sum_{k\ge1}\delta_u(k)\ge
                  \sum_{k\ge1}\Pr(Z_N\ge k)=N/2.
```
Arbitrarily large $`N`$ prove (1). No independence of the splitting fields is needed. For example (1) implies $`\limsup_{k\to\infty} k(\ln k)^{1+\varepsilon}\delta_u(k)=\infty`$ for every $`\varepsilon>0`$.

For one sufficiently large source of degree $`2bt`$, its pairs form $`t`$ blocks of size $`b`$, with $`t\ll(\ln(3bt))^{212}`$ at our fixed measure ceiling. The action on the pairs contains the direct product $`A_b^t`$, with one alternating group per block. In particular $`b\to\infty`$ and $`t\ln(2t)=o(b)`$. We use below the two alternatives for the signs proved in the same block theorem. [Alternating actions on the blocks](../../solved-conjectures/research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md) · [Sign action on reciprocal pairs](../../solved-conjectures/research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md#the-signs-on-reciprocal-pairs)

## A positive density at every threshold when block counts stay bounded

Suppose infinitely many of these distinct source orbits have $`t\le T`$ for some fixed $`T`$. If $`Z`$ counts the visible pairs of one such source, then $`\mathbb E Z=1/2`$ under its uniform Galois group. In fact twice $`Z`$ is the number of fixed roots in a transitive action. Also $`\mathbb E Z^2\le T+1`$. To see this, condition on the quotient of the pair action by $`A_b^t`$ and let $`J`$ be the number of preserved blocks. The restrictions on these blocks are independent uniform permutations in prescribed parity cosets. For $`b\ge4`$ such a permutation has first and second factorial moments of its fixed-point count equal to one by transitivity on individual letters and ordered pairs. The unsigned fixed-pair count has conditional second moment $`J^2+J`$. Block transitivity gives $`\mathbb E J=1`$, and $`J^2\le T J`$ proves the bound.

For any $`s`$ such orbits, the sum of their visible-pair counts has mean $`s/2`$ and second moment at most $`s^2(T+1)`$ by Cauchy–Schwarz, including all cross terms in the joint splitting group. It exceeds or equals $`s/4`$ with probability at least $`1/(16(T+1))`$ by the second moment inequality. Taking $`s=4k`$ yields
```math
                 \inf_{k\ge1}\delta_u(k)\ge1/(16(T+1)).
                                                                         \tag{2}
```
This argument works for arbitrary intersections of the splitting fields.

## A lower tail from all the blocks of one source

It remains to treat a subsequence with $`t\to\infty`$. For any such source write $`G`$ for its signed permutation group. There is a subgroup of index at most $`4^t t!`$ acting independently on the blocks in one of two ways. In the first sign case the block theorem supplies the product of the groups $`U_b\rtimes A_b`$, with $`U_b`$ the even sign changes on the $`b`$ letters. The full group has order at most $`(2^b b!)^t t!`$, giving the stated index. In the other case orient the pairs in each block so every group element has only blockwise constant signs. The preimage of $`A_b^t`$ is then contained in $`\{\pm1\}^t\times A_b^t`$ and surjects onto $`A_b^t`$. Its commutator therefore contains the pure alternating product, since $`A_b`$ is perfect. The full signed group in this orientation has order at most $`(2 b!)^t t!`$, giving the same index for that product.

For uniform $`A_b`$ the probability of exactly $`l`$ fixed letters is at least $`1/(4l!)`$ when $`0\le l\le b-4`$. For a chosen fixed set, the other letters must form an even derangement. Inclusion-exclusion gives total derangement proportion at least $`1/3`$; the difference between even and odd derangement counts on $`h`$ letters has absolute value $`h-1`$. For $`h\ge5`$ these imply the stated parity bound, and at $`h=4`$ the even derangements are the three double transpositions, a quarter of $`A_4`$. In the even-sign group, once the permutation has $`l\lt b`$ fixed positions the signs at these positions are independent uniform bits. Thus all these positions are visible with conditional probability $`2^{-l}`$. The pure alternating case makes them all visible.

If $`k\le b-4`$, sum these bounds on the subgroup over the distinct ways to assign exactly $`k`$ unsigned fixed letters to its $`t`$ blocks. The multinomial formula, the index bound, and Chebotarev give
```math
          \delta_u(k)\ge
             \frac{16^{-t}}{t!}\frac{(t/2)^k}{k!}.                        \tag{3}
```
The subgroup itself need not be conjugacy invariant. The event of at least $`k`$ visible pairs is conjugacy invariant and its group proportion is bounded below by counting the exhibited elements in the subgroup.

Choose $`k=\lfloor t\ln t\rfloor`$ along the subsequence. Then $`k\le b-4`$ eventually. In (3), $`(\ln(t!))/k=1+o(1)`$ and $`(\ln(k!))/k=\ln k-1+o(1)`$. Consequently
```math
      -\frac{\ln\delta_u(k)}{k}
          \le \ln(k/t)+\ln2+o(1)
          =\ln\ln k+\ln2+o(1).
```
This lower density comes from just the indicated single source for each threshold in the subsequence.

## Counting only classes containing many slow multipliers

For every sufficiently small fixed $`u>0`$ and every prescribed function $`\omega(p)\to\infty`$, (1) and (2) still hold if only classes containing at least $`n/\omega(p)`$ slow multipliers are counted. Fix the finite list of sources used at a particular threshold. For each source choose a fixed $`t_i>0`$ small enough that whenever $`z^a=b_i`$ at one of its visible roots and $`t_i n/2\le a\le t_i n`$, the binary support of $`z`$ is at most $`e^{un}`$. Indeed, splitting the positions by their residue modulo $`a`$ leaves native words long enough that the embedding-box estimate is at most $`e^{u j}`$ at each lane length $`j`$. [Binary words at each power preimage](how-large-the-prime-moments-of-one-family-of-power-preimages-must-be.md#application-to-the-count-of-slow-multipliers)

On dyads, the proportion of primes where this interval contains fewer than $`n/\omega(p)`$ exponents coprime to $`p-1`$ tends to zero. For any fixed $`\varepsilon>0`$ the coprime-exponent quantile supplies $`c(t_i,\varepsilon)n`$ such exponents outside a set of upper density at most $`\varepsilon`$, and eventually $`1/\omega(p)\le c(t_i,\varepsilon)`$. Let $`\varepsilon`$ decrease to zero and take the union over the fixed finite list. Each coprime exponent gives one preimage of the same order as $`b_i`$. At the retained primes their orders exceed $`p^{1/3}`$, and a preimage shared by two exponents would have order at most their difference. These distinct preimages all belong to the short-power class of $`b_i`$. The full-width equivalence of comparisons now places them in the same class at the original width. Thus every visible pair used in the proof supplies a class surviving this size restriction. [Annular coprime-exponent estimate](when-independent-units-have-many-power-preimages-at-the-same-prime.md#common-prime-divisors-attain-the-upper-exponent)

## Comparison with the full signed wreath product

The single-source asymptotic following (3) already occurs in the unrestricted signed permutation model. Consider the full signed group on $`t`$ blocks of $`b`$ pairs, with independent fair flips. Let $`Z`$ count the visible pairs for a uniform element. Within one preserved block the generating function of the unsigned fixed-point count at $`z\ge1`$ is $`\sum_{j=0}^b(z-1)^j/j!`$, by the factorial moments for a uniform permutation. Thinning the fixed points by their signs gives moment generating function at $`s\ge0`$ bounded by $`\exp((e^s-1)/2)`$. Apply the same unsigned formula for the uniform permutation of the $`t`$ blocks. The result is
```math
           \mathbb E e^{sZ}\le
                     \exp\!\big(\exp((e^s-1)/2)-1\big).
```
For $`e^s=2(\ln k-2\ln\ln k)`$, Markov's inequality gives $`-k^{-1}\ln\Pr(Z\ge k)\ge\ln\ln k+\ln2-o(1)`$. With $`k=\lfloor t\ln t\rfloor`$ and $`b\ge k+4`$, the counting argument for (3) gives the reverse asymptotic for this model. Realizing that model along a sequence of low-measure units would be an additional arithmetic assertion. An upper bound of the strength required in (1) for the full prime-field count remains open.
