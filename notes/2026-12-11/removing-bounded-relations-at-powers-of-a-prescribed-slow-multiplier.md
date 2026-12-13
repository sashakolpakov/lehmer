# Removing bounded relations at powers of a prescribed slow multiplier

Fix integers $`k\ge2`$ and $`B\ge1`$. At a prime $`p`$ let $`n=\lfloor\log_2p\rfloor`$, let $`S_n(y)`$ be the set of binary sums of the first $`n`$ powers starting at $`1`$, and write $`h=\ln |S_n(y)|/n`$. Suppose that $`\operatorname{ord}_p(y)>p^{1/3}`$ and that $`h\to0`$ along a sequence. All logarithms below are natural. At **every** sufficiently large input prime there is an integer $`1\le s\ll 1+hn`$ and a constant $`C=C(k,B)`$ such that, for $`T=C\ln\ln n`$, at least $`cT/\ln T`$ primes $`j\in[T,2T]`$ have the following property, provided $`h\ln\ln n\to0`$.

* The elements $`z=y^{sj}`$ are distinct. No nonzero polynomial on the original $`n`$ sites with at most $`k`$ nonzero integer coefficients of magnitude at most $`B`$ vanishes at any of these elements.
* Each satisfies $`\ln |S_n(z)|\ll_{k,B} n h\ln(2/h)\ln\ln n`$, and its order is at least $`\operatorname{ord}_p(y)/(2sT)`$.
* On a fixed set of primes of relative density one the stronger support estimate $`\ln |S_n(z)|\le 2Tnh`$ holds, and all these elements can be chosen to have order exactly $`\operatorname{ord}_p(y^s)`$.

Thus $`h\ln(2/h)\ln\ln n\to0`$ gives many marks of subexponential support at every input prime. On the density-one set, $`h\ln\ln n\to0`$ suffices. Starting with order above $`\sqrt p`$ keeps the output orders above $`p^{1/3}`$. The previous estimate at a prescribed mark used $`h\ln n\to0`$ in general, or a restriction on the possible degree drops of powers. [Earlier prescribed-mark estimates](../2026-12-09/slow-binary-multipliers-without-sparse-relations-of-any-native-width.md#starting-from-a-prescribed-slow-prime-multiplier)

## Removing the full composition

The finite-rank inverse, applied at width $`n+1`$ when necessary, supplies an algebraic unit $`\alpha`$ reducing to $`y`$, with degree $`d\ll hn+1`$, log Mahler measure $`0<H\ll h+1/n`$, and native dissociated rank $`O(hn+1)`$ on the first $`n`$ sites. Indeed the input rank is at most $`1+hn/\ln2`$. For large $`n`$ the additive constants are absorbed because the sites give $`n`$ distinct endpoints. Choose the largest $`s`$ such that the minimal polynomial is $`Q(X^s)`$, and put $`\beta=\alpha^s`$, $`D=\deg Q=d/s`$, $`K=\mathbb Q(\beta)`$. Then $`Q`$ is irreducible, its exponents have gcd one, and $`\ln M(\beta)=H`$. The $`s`$ residue classes of the original powers are linearly independent over $`K`$ as lanes, since $`1,\alpha,\ldots,\alpha^{s-1}`$ form a basis over $`K`$. If their lengths are $`m_i`$, this gives

```math
 |S_n(\beta)|\le\prod_{i<s}|S_{m_i}(\beta)|=|S_n(\alpha)|.
```

The inequality partitions a consecutive binary word at $`\beta`$ into blocks of lengths $`m_i`$. For each endpoint of $`S_n(\alpha)`$ take its lexicographically first word. Every set shattered by the selected words is dissociated, since among two colliding patterns on that set the later one could always be replaced by the earlier one. Sauer's inequality therefore gives $`\ln |S_n(\alpha)|\ll nh\ln(2/h)`$. On the density-one prime set of the first-new-return estimate, all binary differences of cost at most $`n`$ lift to this finite-catalogue mark along a sequence with $`h\to0`$, so there $`|S_n(\alpha)|=|S_n(y)|`$. For every $`j`$, reduction, site inclusion and division into $`j`$ consecutive blocks give $`|S_n(y^{sj})|\le |S_n(\beta^j)|\le |S_n(\beta)|^j`$. [Finite-rank source and Sauer estimate](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md) · [Density-one transfer of all binary differences](../2026-12-09/the-first-new-cayley-return-at-an-original-width-with-small-binary-support.md)

## A squarefree power of unchanged degree

Take a squarefree integer $`u`$ such that for every prime $`q\mid u`$ the field $`K`$ contains no primitive $`q`$-th root of unity. Then

```math
                       \mathbb Q(\beta^u)=K .
```

Indeed in each successive prime step $`E=\mathbb Q(v)\supseteq L=\mathbb Q(v^q)`$ starting inside $`K`$, the degree $`a=[E:L]`$ is at most $`q`$. If $`1<a<q`$, then $`N(v)^q=(v^q)^a`$. Bézout gives a $`q`$-th root in $`L`$ of $`v^q`$; its quotient with $`v`$ is a primitive $`q`$-th root of unity in $`K`$. Thus every step has degree $`1`$ or $`q`$. When taken as the first step from $`v=\beta`$, degree $`q`$ would make its minimal polynomial a composition in $`X^q`$, contrary to the choice of $`s`$. Ordering the primes of $`u`$ with any chosen $`q\mid u`$ first shows that the total degree divides $`u/q`$. Taking their gcd gives the assertion. This uses squarefreeness. [Related degree-preserving cubes](../2026-12-09/which-prime-directions-preserve-the-degree-of-a-small-rank-source.md)

Among the primes $`q\in[T,2T]`$ exclude those for which $`K`$ contains a primitive $`q`$-th root of unity. If $`F`$ is the compositum of their cyclotomic fields then $`[F:\mathbb Q]=\prod(q-1)`$. The relative height bound over an abelian base gives $`[F:\mathbb Q]\ll H(\ln(2D))^{13}`$, so the sum of the logarithms of all these primes is $`O(\ln\ln n)`$. Here $`\ln q\le 2\ln(q-1)`$ for $`q\ge3`$ and $`H\le1`$ eventually. [Amoroso–Zannier, Theorem 1.1](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0/) · [Application to cyclotomic subfields](../2026-12-09/which-prime-directions-preserve-the-degree-of-a-small-rank-source.md#choosing-primes-outside-the-roots-of-unity-of-the-field)

## Counting the remaining bad primes

At $`\beta`$, an inclusion-minimal vanishing sum with at most $`k`$ distinct exponents, coefficients bounded by $`B`$, and smallest exponent zero has at most $`A=A(k,B)`$ possible patterns, over all widths. For each coefficient list divide by its constant term and apply the nondegenerate unit-equation theorem to the remaining coordinates in a group of rank at most $`k-1`$. Each required power determines its exponent. [Amoroso–Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27) · [Normalized pattern count](../../solved-conjectures/research/lehmer-mahler-measure/when-a-slow-geometric-list-has-no-integer-relation-of-bounded-cost.md#the-strides-that-admit-an-integer-relation)

For one pattern take $`u`$ to be the product of the distinct unexcluded primes in $`[T,2T]`$ dividing every positive exponent. Compress its exponents by $`u`$. The resulting nonzero integer polynomial vanishes at $`\beta^u`$ and has Mahler measure at most $`kB`$. The squarefree degree identity gives $`\ln M(\beta^u)=uH`$, so

```math
                         uH\le \ln(kB).
```

An unexcluded prime $`j`$ admitting a short native relation at $`\beta^j`$ divides the exponent gcd of at least one of the patterns, by taking a minimal subsum and translating. Their total log weight is therefore at most $`A\max(0,\ln(\ln(kB)/H))=O_{k,B}(\ln\ln n)`$, by Dobrowolski's lower bound at degree $`D\le n`$. The prime number theorem gives total log weight $`(1+o(1))T`$ in the interval. Choosing $`C`$ sufficiently large leaves at least $`cT/\ln T`$ good primes. [Effective degree-dependent Mahler bound](https://doi.org/10.4064/aa-74-1-81-95)

There is a second bound at any chosen scale $`Q_0\ge3`$. Give each prime $`j\in[Q_0,2Q_0]`$ for which $`K`$ contains no primitive $`j`$-th root of unity weight $`\ln j`$. Let $`L_0`$ be the total weight of those primes admitting a forbidden relation at $`\beta^j`$ **within the original width**. Then

```math
 L_0\le A\max\!\left(0,\ln\min\!\left\{\frac{\ln(kB)}H,\frac{2nQ_0}D\right\}\right).
```

Indeed, assign each such prime to one of its normalized patterns at $`\beta`$. Every assigned pattern has span below $`2nQ_0`$. Dividing by the product $`u`$ of its assigned primes leaves a polynomial of degree at most $`2nQ_0/u`$ vanishing at $`\beta^u`$, whose degree is $`D`$. Thus a total log weight $`L_0`$ of short relations forces both $`H\le\ln(kB)e^{-L_0/A}`$ and $`D/n\le2Q_0e^{-L_0/A}`$ when $`L_0>0`$. This version uses the observed interval width in addition to the height bound.

For a good $`j`$ and a test polynomial $`W`$ on the original sites, the nonzero integer norm of $`W(\beta^j)`$, taken in $`K`$, has logarithm at most $`D\ln(kB)+(n-1)jH=o(n)`$. Reduction to zero would make the norm divisible by $`p`$. This proves simultaneous transfer. The order bound follows by powering, and $`2sT\ll n\ln\ln n\ll p^{1/3}`$ gives distinct outputs. On the density-one prime set we may additionally require that no prime of $`[T,2T]`$ divide $`p-1`$. Indeed on a dyad the possible primes lie in $`[T_0/2,3T_0]`$ for $`T_0=C\ln\ln(\log_2 X)`$; the Brun–Titchmarsh bound and the prime number theorem give an excluded proportion $`O(1/\ln T_0)`$. Then every output has the same order as $`y^s`$.

The support estimates still contain a factor growing with $`n`$. They give no uniform positive lower bound for ordinary binary support at the prescribed multiplier.
