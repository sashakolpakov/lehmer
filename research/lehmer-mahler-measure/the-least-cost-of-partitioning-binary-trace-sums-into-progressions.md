# The least cost of partitioning binary trace sums into progressions

Let $`\alpha`$ be a reciprocal nontorsion algebraic unit, and let $`H=\log M(\alpha)`$. For a finite set $`E`$ of positive integers define
```math
 T_E=\left\{\sum_{i\in E} e_i(\alpha^i+\alpha^{-i}):e_i\in\{0,1\}\right\},\qquad
 S_m(y)=\left\{\sum_{j=0}^{m-1}e_jy^j:e_j\in\{0,1\}\right\}.
```
Write $`g_k=\lim_{m\to\infty}m^{-1}\log|S_m(\alpha^k)|`$. For fixed $`s\ge2`$, partition $`[1,n]\cap\mathbb Z`$ into finite arithmetic progressions of steps at least $`s`$, allowing singletons. The number of tuples obtained by choosing one trace sum independently on each piece is the product of the piece counts. Its smallest possible logarithm satisfies
```math
 \min_{\mathcal P}\sum_{E\in\mathcal P}\log|T_E|
       =n\min_{k\ge s}g_k+O_{\alpha,s}\bigl(\log^2(2n)\bigr).       \tag{1}
```
The pieces may have different steps and unrelated starting points. The minimum on the right is attained. For every sufficiently small $`H>0`$, if $`\mathbb Q(\alpha^k)=\mathbb Q(\alpha)`$ for all $`k\ge1`$, the parity partition attains the leading rate $`g_2`$ at $`s=2`$. Every exact minimizing partition then places all but $`O_\alpha(\log^2(2n))`$ sites in nonsingleton progressions of step two. This treats a fixed source at all widths. A separate finite-width result shows that the minimum over ordinary algebraic sources admits relations across every modulus. [Finite-width minimizers](why-exact-subset-sum-minimizers-mix-exponent-classes.md#every-modulus-for-an-exact-minimizer)

## Uniform control of all the pieces

Let $`[\mathbb Q(\alpha):\mathbb Q]=2d`$, let $`\iota(\alpha)=\alpha^{-1}`$, and fix an embedding $`\sigma`$ with $`r=|\sigma\alpha|>1`$. For a progression $`E=\{a,a+k,\ldots,a+(m-1)k\}`$, where $`a\ge1`$, the field trace $`v\mapsto v+\iota v`$ maps $`\alpha^aS_m(\alpha^k)`$ onto $`T_E`$. We will prove that in every disjoint family of such progressions in $`[1,n]`$,
```math
 0\le \sum_E\bigl(\log|S_{|E|}(\alpha^{k_E})|-\log|T_E|\bigr)
       \le O_\alpha\bigl(\log^2(2n)\bigr).                          \tag{2}
```
For a singleton one can use any positive step. Neither the family size nor its largest step enters the bound.

First, if $`r^k\ge4`$, the native trace support has the full $`2^m`$ values. In a signed collision take the largest occupied index $`a+kj`$. For $`j\ge1`$ its trace has modulus at least $`(15/16)r^{a+kj}`$ at $`\sigma`$, while all earlier moduli sum to less than $`2r^{a+kj}/(r^k-1)`$. For $`j=0`$ the trace is nonzero since $`r>1`$. In particular $`g_k=\log2`$ for every such $`k`$.

For the finitely many remaining steps, an identification of two distinct ordinary sums gives a nonzero $`U=D(\alpha^k)`$, for a signed word difference $`D`$ of degree below $`m`$, with $`\alpha^{2a}U=-\iota U`$. We have $`|\sigma\iota U|\le m`$. At each embedding $`\tau`$,
```math
       |\tau U|\le m\max(1,|\tau\alpha|^{k(m-1)}).
```
Multiplying this inequality over $`\tau\ne\sigma`$ and using the nonzero integral norm gives
```math
              2a\log r\le 2d\log m+k(m-1)H .
```
Every piece with an identification and $`2^j\le m<2^{j+1}`$ therefore lies in $`[1,C_\alpha 2^j]`$. A disjoint family contains only $`O_\alpha(1)`$ such pieces at this scale.

In one fiber subtract a fixed ordinary value from each of its elements after multiplication by $`\alpha^a`$. The resulting algebraic integers $`v`$ satisfy $`\iota v=-v`$. In each embedding use the contracting one of their positive- or negative-power signed expansions to get $`|\tau v|\le m`$. Distinct points are at distance at least one in the norm $`((2d)^{-1}\sum_\tau|\tau v|^2)^{1/2}`$ by the nonzero integral norm and AM–GM. Packing radius-$`1/2`$ balls in the real $`d`$-dimensional anti-invariant space bounds the fiber by $`(2m+1)^d`$. Thus the logarithmic loss summed at scale $`j`$ is $`O_\alpha(1+j)`$. Summation gives (2). [Trace-fiber packing](binary-subset-sums-of-the-reciprocal-trace-powers.md#how-many-native-sums-have-one-trace)

By submultiplicativity $`\log |S_m(\alpha^k)|\ge m g_k`$. This and (2) prove the lower bound in (1). For the upper bound choose a fixed $`k\ge s`$ minimizing $`g_k`$, which exists since all sufficiently large steps have rate $`\log 2`$. Partition by residues modulo $`k`$. Every piece of length $`m`$ costs at most $`m g_k+2d\log(6m)`$, by the finite-width ordinary carry bound. There are at most $`k`$ pieces. [Finite-width carry bound](why-exact-subset-sum-minimizers-mix-exponent-classes.md#how-often-a-minimizer-can-descend-to-a-smaller-measure)

## Parity and a restricted prime-field test

Suppose every power generates $`\mathbb Q(\alpha)`$, so that $`\log M(\alpha^k)=kH`$. The binary word bound gives
```math
 I(kH)\le g_k\le\min(kH,\log2),\qquad
 I(v)=\sqrt{1-e^{-2v}}\,\mathrm{arctanh}\sqrt{1-e^{-2v}}-v .
```
Here $`I`$ increases and $`I(v)=v+O(v^2)`$ at zero. Hence $`I(3H)>2H\ge g_2`$ for all sufficiently small positive $`H`$. In a partition let $`w`$ count the sites in singleton pieces or pieces of step at least three. Give singletons any step with $`r^k\ge4`$. Formula (2) yields
```math
 \sum_E\log |T_E|
 \ge ng_2+\bigl(I(3H)-g_2\bigr)w-O_\alpha\bigl(\log^2(2n)\bigr).
```
The parity partition has cost at most $`ng_2+O_\alpha(\log(2n))`$. This proves the assertion about exact minimizers. The full trace list has rate $`g_1`$ by the polynomial fiber estimate, and $`g_2/g_1\to2`$ as $`H\to0`$ within these sources. [Binary word bound](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Ordinary support upper bound](why-exact-subset-sum-minimizers-mix-exponent-classes.md#how-often-a-minimizer-can-descend-to-a-smaller-measure)

For a finite-field test, fix $`0<\eta<1`$. In $`\mathbb F_p`$ use the trace parameter of a root $`x\in\mathbb F_{p^2}\setminus\mathbb F_p`$ satisfying $`x^p=x^{-1}`$. Compute $`T_E(x)`$ from $`x^i+x^{-i}`$ and write $`T=T_{[1,n]}(x)`$. **Lehmer's conjecture is equivalent to the existence of $`C,\epsilon>0`$ for which $`|T|\ge p^\epsilon`$ on a density-one set of primes for every eligible parameter satisfying**
```math
 \prod_{E\in\mathcal P}|T_E(x)|\ge |T|^{\,2-\eta}
 \quad\text{for every partition into progressions of steps at least two},
 \qquad n=\lceil C\log p\rceil .
```
Eligibility means $`\mathop{\mathrm{ord}}(x)\ge(\log_2(p^2))^2`$. Under Lehmer the bound holds for every eligible parameter. Conversely, failure gives reciprocal units with arbitrarily small $`H>0`$ for which every power generates the same field. Fix such a unit with $`CH<\min(1,\epsilon)`$ and $`g_2/g_1>2-\eta`$. The inversion Frobenius class and the order estimate give eligible reductions on a positive proportion of primes in every sufficiently large dyadic interval. [Reduction to power-reduced units](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#simultaneous-power-substitutions-and-units-on-the-same-rational-line) · [Nonsplit prime criterion](testing-lehmer-on-the-nonsplit-norm-one-tori.md#trace-and-frobenius)

All masked trace equalities transfer simultaneously. A nonzero signed difference $`V`$ of the full trace list is an algebraic integer of the fixed field of $`\iota`$. Its absolute norm is at most $`(2n)^d e^{nH}`$, by bounding each reciprocal pair of embeddings by $`2n\max(|\sigma\alpha|,|\sigma\alpha|^{-1})^n`$. For large $`p`$ this norm is smaller than $`p`$ since $`CH<1`$. Thus every reduction at a marked prime preserves the entire equality partition on words, including all restrictions to subsets of positions. On the positive-proportion nonsplit primes the full trace support consequently has size $`\exp(ng_1+o(n))<p^\epsilon`$, while (1) guarantees the displayed product condition for every partition. The argument establishes the restricted test. Obtaining a uniform positive exponent for that test remains open.
