# Simultaneously lifting all bounded-digit collisions at a slow prime

For an odd prime $`p`$ put $`n=\lceil\log_2 p\rceil`$. Let $`S_j(z)`$ be the set of all binary sums of $`1,z,\ldots,z^{j-1}`$, including zero. Write $`Y=|S_n(x)|`$ and $`g=(\ln Y)/n`$ at $`x\in\mathbb F_p^\times`$. All growth statements below concern this original binary support.

**Theorem.** Fix $`0<t<\ln2`$. Outside at most $`\exp(tn+O(n/\ln n))`$ primes in each sufficiently large dyad $`2^{n-1}<p<2^n`$, the following holds at every $`x`$ of multiplicative order at least $`n`$ with $`g\le1/55`$. There is a single monic irreducible reciprocal integer polynomial $`P`$ of a nontorsion unit, with $`P(x)=0\bmod p`$ and $`\ln M(P)<3/160`$. For every nonzero integer polynomial $`W`$ put $`m=1+\deg W`$ and $`B=\max_j|[T^j]W|`$. Then

~~~math
 \left\lceil\frac mn\right\rceil\log_2(2B+1)\,g\le t
 \quad\Longrightarrow\quad
 \bigl[W(x)=0\bmod p\bigr]\ \Longleftrightarrow\ \bigl[P\mid W\text{ in }\mathbb Z[T]\bigr].       \tag{1}
~~~

The equivalence includes rows from any number of collisions, chosen after the prime and multiplier. Common initial powers of $`T`$ may be removed before charging the width since both evaluation points are units. In particular, along a sequence with $`g\to0`$, signed rows on $`\lfloor t/(g\log_2 3)\rfloor`$ consecutive blocks of $`n`$ sites all lift. The exceptional set has relative density zero among primes.

### Counting native evaluations

The all-prime inverse theorem at $`g\le1/55`$ provides $`P`$ of degree $`d\le(\ln p)/12`$ and the stated measure, which is reciprocal by the nonreciprocal measure gap. The bounded-measure census places **all** monic irreducible nontorsion unit polynomials with this measure bound and $`d\le n`$ on a list of size $`\exp(O(n/\ln n))`$ independent of the ambient prime. We will establish (1) for every such listed polynomial marked at $`x`$. [All-prime constants and reciprocal source](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [Bounded-measure census](how-many-multipliers-at-one-prime-have-a-small-ordinary-subset-sumset.md#applying-the-census-at-a-single-prime)

For any binary subset-sum set $`S`$ in an abelian group, its $`a`$-fold sumset satisfies $`|aS|\le |S|^{\log_2(a+1)}`$ for positive integers $`a`$. Thus the set of all evaluations on one block with digits in $`[-B,B]`$ has at most $`|S|^{\log_2(2B+1)}`$ elements. It is a translate of $`(2B)S`$. The signed differences of two binary words correspond to $`B=1`$. [Binary cube sumset inequality, equation (6)](../../research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#how-many-signed-differences-a-binary-support-can-have)

Fix a listed $`P`$, a complex root $`\alpha`$, and integers $`k,B\ge1`$. Write

~~~math
 q=k\log_2(2B+1),\qquad Z=\exp(tn/q).
~~~

Only multipliers with $`Y\le Z`$ are relevant. At the first binary width $`j\le n`$ for which $`|S_j(\alpha)|>Z`$, if it exists, the support size is at most $`2Z`$. Exclude all dyadic prime divisors of the norms of its distinct **nonzero differences**. There are at most $`(2Z)^{\log_2 3}=O(\exp(tn))`$ differences, since $`q\ge\log_2 3`$. At any surviving prime with $`P(x)=0`$, all endpoints at this width have distinct reductions. Consequently $`Y>Z`$ and the selected pair $`(k,B)`$ need not be tested there. This uses the stopping argument for labeled binary partitions at a cutoff. [Earlier partition lift and bounded polynomial tests](../2026-12-15/lifting-the-full-set-of-cyclic-subset-sums-with-prescribed-extra-residues.md#stopping-at-the-first-width-with-too-many-sums)

If the support never crosses, $`|S_n(\alpha)|\le Z`$. Split each row of width at most $`kn`$ into $`k`$ consecutive blocks of width $`n`$, padding with zeros. The block sumset inequality bounds the number of possible values $`W(\alpha)`$ by $`Z^q=e^{tn}`$. For each distinct nonzero value choose one representative and exclude all dyadic prime divisors of its nonzero absolute norm. All representatives of that value have the same reduction at every mark, because the differences are divisible by $`P`$. At a surviving prime every modular zero among **all** these rows is therefore a native zero. The converse follows by reduction.

To count all the excluded primes, first note that $`Y\ge n+1`$. Starting at $`\{0\}`$, adjoining a nonzero direction grows the support by at least one until it fills the prime field, since only the full nonempty field is invariant under translation by that direction. Thus it suffices to consider $`q\le tn/\ln(n+1)`$. This gives $`k=O(n/\ln n)`$ and $`\ln(2B+1)=O(n/\ln n)`$, hence only $`\exp(O(n/\ln n))`$ parameter pairs. If $`W(\alpha)\ne0`$ in either part of the argument, its norm obeys

~~~math
 \ln |N_{\mathbb Q(\alpha)/\mathbb Q} W(\alpha)|
 \le d\ln(kn B)+kn\ln M(P)=O(n^2).
~~~

The bound follows by evaluating at each conjugate. Each norm excludes at most $`O(n)`$ dyadic primes. Combining the three counts over values, parameter pairs, and the polynomial list proves the stated exceptional exponent. Its strict inequality $`t<\ln2`$ gives relative density one for the surviving primes by the prime number theorem.

### Different collision rows at each auxiliary prime

At any eligible multiplier choose a finite nonempty set $`\mathcal L`$ of auxiliary primes. For each $`\ell\in\mathcal L`$ take a nonempty family of integer polynomials vanishing at $`x`$ modulo $`p`$, retaining at least one row with nonzero reduction modulo $`\ell`$. Rows can be differences of words in a single largest binary fiber. They can instead come from unrelated fibers or wider alphabets. After trimming initial powers of $`T`$, suppose their widths are at most $`kn`$ and their coefficients have magnitude at most $`B`$. Take the monic gcd of the nonzero reduced rows in $`\mathbb F_\ell[T]`$, remove its power of $`T`$, and call the result $`G_\ell`$. Use its reciprocal part

~~~math
 C_\ell=\gcd\!\left(G_\ell(T),\, T^{\deg G_\ell}G_\ell(1/T)\right),
 \qquad s=\max\!\left(3,\min\!\left(n,\min_{\ell\in\mathcal L}\deg C_\ell\right)\right).
~~~

For some $`D\ge1`$, suppose each root of each $`C_\ell`$ has an order $`r`$ with $`[(\mathbb Z/r)^\times:\langle\ell\rangle]\le D`$ (index one at $`r=1`$), and that with a sufficiently large absolute $`C`$,

~~~math
 \sum_{\ell\in\mathcal L}\ln\ell
 \ge C D\!\left(D\ln(2D)+\sqrt{\ln(2s)\ln(2+\ln(2s))}\right).           \tag{2}
~~~

Then on the same set of surviving primes,

~~~math
 \frac{\ln Y}{n}>\min\!\left(\frac1{55},\frac{t}{k\log_2(2B+1)}\right).                            \tag{3}
~~~

Indeed failure of (3) supplies the same $`P`$ in (1) for all the selected rows. Its monic reciprocal reduction of full degree and unit constant term divides every $`C_\ell`$. In particular $`d\le s`$ and every root order of $`P\bmod\ell`$ passes the stated index test. The powered discriminant estimate applied to $`P`$ itself with degree cap $`s`$ now gives $`\ln M(P)\ge1/5`$, contradicting the inverse height bound. If a single $`C_\ell=1`$, divisibility is already impossible and (3) holds without (2). The argument uses only common residual factors of the rows selected at each prime. In particular, different rows may remove different unwanted factors and the auxiliary primes require no prescribed counting list. [Powered discriminant for one nontorsion irreducible factor, including repeated powered roots](signed-relations-of-growing-residual-index-in-a-prime-cycle.md#passing-from-the-word-to-every-factor)

### A reversal split in one largest fiber

If a single pair of ordinary binary words in one largest fiber agrees at $`x`$ and disagrees at $`x^{-1}`$, then (3) holds with $`k=B=1`$ directly, without any auxiliary primes. Indeed whenever (1) applies, the difference of the two words vanishes at $`\alpha`$ and therefore at the conjugate $`\alpha^{-1}`$. Reduction gives equality at $`x^{-1}`$. The argument works in any fiber.

At the original binary width this implication already has a stronger exponent. The existing prime-mean theorem yields $`Y\ge p^{s_{\rm nr}-o(1)}`$ on a density-one set for a reversal failure, even on an additive quadruple and without an order cutoff, with $`s_{\rm nr}\ge0.40361289`$. This follows by Markov's inequality from its inverse-square mean. Here (1) supplies a single source for varying widths and digit caps depending on the observed support, and (2)–(3) use several different families of actual returns. Whether arbitrary slow fibers must pass such a joint gcd test remains open. [Prime mean for ordinary words and additive quadruples](../2026-12-16/the-prime-mean-of-ordinary-subset-sums-that-fail-reversal-on-additive-quadruples.md) · [Earlier quantitative reversal bound](../2026-12-12/optimizing-the-gaussian-bound-for-a-failure-of-digit-reversal.md)
