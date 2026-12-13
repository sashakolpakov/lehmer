# How many half-determinants can fail at orders approaching the prime

Let $`A_n(x)`$ consist of binary subset sums of the first $`n`$ powers starting at one, with $`n=\lceil K\ln p\rceil`$ for a sufficiently large absolute constant $`K`$. Let $`E_p(q)`$ count the multipliers $`x\in\mathbb F_p^\times`$ of exact order $`q`$ for which $`1/2`$ is missing from $`A_n(x)A_n(x)-A_n(x)A_n(x)`$. Write $`Q=\ln p`$. On a density-one set of primes, for absolute constants $`c,C>0`$ and simultaneously for all eligible integers $`k,q`$,

```math
  5\le k\le c\sqrt{\ln Q},\quad \sqrt p\lt q\le p^{1-2/k}
   \quad\Longrightarrow\quad E_p(q)\le Q\exp(Ck^4\ln(2k)).             \tag{1}
```

In particular if $`\delta=\delta(p)>0`$ satisfies $`\delta/(\ln\ln Q/\ln Q)^{1/4}\to\infty`$, then throughout $`\sqrt p\lt q\le p^{1-\delta}`$ the count is at most $`Q^{1+o(1)}`$. At orders through $`p^{1-C'/\sqrt{\ln Q}}`$ with $`C'`$ sufficiently large it is at most $`\exp(O((\ln Q)^2\ln\ln Q))`$. The width multiplier $`K`$ stays fixed as these upper limits approach the prime in exponent. The subgroup and the exact order can be selected after the prime is known. The same estimates apply to the entire candidate list of scalar reductions of nontorsion units of degree at most $`2Q`$ and Mahler measure at most two. The established fixed-width determinant estimate places all the misses, including those detected by the inverse multiplier, in this list because inversion preserves degree and Mahler measure of a unit. [Fixed-width exception list](how-many-sites-a-difference-of-two-products-of-binary-words-needs.md#a-logarithmic-window-leaving-only-a-subpower-number-of-possible-exceptions)

## Bounding the rank simultaneously for growing orders

Work on $`X\lt p\le2X`$, write $`S=\ln X`$, and use the whole catalogue of the eligible units and all their conjugates through degree $`D=\lceil2\ln(2X)\rceil`$. Its size $`J`$ is at most $`\exp(C_0 S/\ln S)`$. Fix one reduction on the algebraic integers above each prime. Every modular root of every listed polynomial can be read at this place by choosing one of its complex roots. [Fixed-measure count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

For each $`k`$ take $`V=\lceil(2X)^{(1-2/k)/k}\rceil`$. If $`k`$ independent units modulo roots of unity reduce into a single subgroup of size at most $`p^{1-2/k}`$, two of their $`(V+1)^k`$ power products with all exponents between zero and $`V`$ coincide there. A nonzero vector $`v`$ of absolute coordinates at most $`V`$ then gives the nonzero algebraic integer $`u=\prod_i\alpha_i^{v_i}-1`$ with zero reduction. All negative powers are integral. The integer norm of $`u`$ in the compositum has log absolute value at most $`D^k(\ln2+kV\ln2)`$ by the height triangle inequality. Thus the number of dyadic primes supporting any such collision is at most

```math
     J^k(2V+1)^k D^k(1+kV)\,O(1)/S .
```

Its logarithm is at most $`(1+1/k)(1-2/k)S+C_1 k S/\ln S+O(k\ln S)`$. For $`k\le 2c\sqrt{\ln S}`$ with $`c`$ sufficiently small this is at most $`S-S/(2k)`$. Summing over all these integers $`k`$ costs $`o(X/\ln X)`$ primes. At every remaining prime the chosen lifts in any one tested subgroup span a space of rank less than $`k`$ modulo torsion. [Subgroup norm sieve](../../solved-conjectures/research/lehmer-mahler-measure/exceptional-binary-generators-in-a-subgroup-of-prescribed-size.md#a-sieve-for-independent-algebraic-generators)

## Tracking the rank in the exact-order count

The bounded-rank exact-order argument counts the reductions of all units of degree at most $`D`$ and measure at most two in any division group of rank at most $`k`$. For clarity we retain the dependence on $`k`$. Group the units $`\beta`$ by dyadic intervals $`d\le d_*(\beta)\lt 2d`$, where $`d_*`$ is the minimum degree of a positive power. In each interval the argument attaches stable-field units $`\eta`$ of absolute heights at most $`(\ln2)/d`$. Take a maximal independent frame of them of size $`s\le k`$. They all belong to the field of this frame, of degree at most $`(2d)^s`$. In the case $`s=0`$ there are none, since all units in the list are nontorsion. The product inequality for independent units applied to the successive height minima gives

```math
    \prod_{i=1}^s\lambda_i
      \ge (2d)^{-s}\,[1050s^5\ln(3(2d)^s)]^{-s^2(s+1)^2}.
```

Counting lattice points in the height ball gives at most $`(s+1)!2^s((\ln2)/d)^s/\prod_i\lambda_i`$ classes modulo torsion. Consequently this count is at most $`(C_2 k^6\ln(3d))^{C_3 k^4}`$. For each occupied class the torsion estimate in the bounded-rank proof allows $`O((\ln(3d))^{12})`$ possible seeds. Each seed contributes at most $`D/d`$ reductions of one prescribed order, uniformly over all the allowed root exponents. None of the constants in these last two steps depends on $`k`$. [Stable fields, allowed torsion and exact-order fibers](../../solved-conjectures/research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md) · [Amoroso and Viada, Corollary 1.6](https://ems.press/content/serial-article-files/43285#page=5)

Put $`d=2^j`$ and enlarge the absolute constant in $`T=C_4 k^4`$. Summing the counts gives at most $`D(C_5 k^6)^T\sum_{j\ge0}2^{-j}(j+2)^T`$ reductions. By maximizing $`2^{-j/2}(j+2)^T`$ before summing the remaining geometric series, the last sum is at most $`(C_6(T+1))^{T+1}`$. This proves (1). At a shrinking exponent distance $`\delta`$ from one take $`k=\max(5,\lceil 2/\delta\rceil)`$. The first specialization follows from $`k^4\ln(2k)=o(\ln Q)`$. Taking $`k`$ of order $`\sqrt{\ln Q}`$ proves the second.

## What the norm of a single word over the primitive roots gives

Let $`n\ge2`$, $`q\mid p-1`$ and $`\varphi(q)\ge n`$. For the difference $`V`$ of two independent fair binary words let $`r_q(V)`$ count its distinct roots of order $`q`$ modulo $`p`$, and write $`\kappa_n(x)`$ for the probability of a collision. For a nonzero difference its degree is less than $`\varphi(q)`$, so $`V(\zeta_q)`$ has nonzero integer norm. Since $`p`$ splits completely at this order, its norm is divisible by $`p^{r_q(V)}`$. With $`c_q(j)=\sum_{a\in(\mathbb Z/q)^\times}\zeta_q^{aj}`$, the arithmetic-geometric mean bound on its conjugates gives

```math
 r_q(V)\ln p\le \tfrac12\varphi(q)\ln\!\left(
     \frac1{\varphi(q)}\sum_{i,j}v_i v_j c_q(i-j)\right).
```

The unconditional expected conjugate square average inside the logarithm is $`n/2`$, since distinct signed digits have zero covariance. Conditioning on $`V\ne0`$ divides it by $`1-2^{-n}`$. Jensen's inequality gives the explicit bound

```math
 \sum_{\mathop{\rm ord}(x)=q}(\kappa_n(x)-2^{-n})
 \le (1-2^{-n})\min\!\left(n-1,
     \frac{\varphi(q)}{2\ln p}\ln\!\frac{n}{2(1-2^{-n})}\right).
```

The first bound is the degree bound on a nonzero difference. At logarithmic width and $`q>\sqrt p`$, the displayed norm estimate is weaker than this degree bound because $`\varphi(q)\ge\sqrt{q/2}`$. Complete additive-character estimates over multiplicative subgroups average a whole subgroup, whereas these binary words use the first $`n`$ sites in the order of a particular generator. The growing-rank estimate still leaves open the maximal exact order $`q=p-1`$. [Kurlberg on complete subgroup exponential sums](https://arxiv.org/abs/0705.4573)
