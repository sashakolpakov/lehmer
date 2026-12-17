# Ordinary subset growth for iterated sums, products and radicals in a prime field

Start with $`0,1`$ in $`\overline{\mathbb F}_p`$. At each step take the sum, difference, product or defined quotient of two available values, or take **any** $`k`$th root of an available value. Earlier values may be reused. The output $`x`$ must belong to $`\mathbb F_p^\times`$. Set $`n=\lceil\log_2p\rceil`$ and let $`Y_n(x)`$ count the distinct ordinary subset sums of $`1,x,\ldots,x^{n-1}`$.

**Theorem.** There is an absolute $`c>0`$. For every fixed $`b\ge2`$, outside a set of primes of relative density zero, every output of order at least $`n`$ obtainable in

~~~math
                   s\le\left\lfloor\frac{\log p}{\log\log p}\right\rfloor
~~~

steps has $`Y_n(x)\ge e^{cn}`$ when all radical orders satisfy $`2\le k\le b`$. The exponent $`c`$ is independent of $`b`$, the depth and the choices of roots. With $`L=\log X`$, the number of exceptional primes in $`X<p\le2X`$ is at most

~~~math
            X\exp\!\left[-\frac{L}{\log L}
                       \big(\log\log L-O_b(1)\big)\right].                \tag{1}
~~~

All logarithms without a base are natural. With $`s\le\eta L/\log L`$ for fixed $`0<\eta<1`$, the exceptional count is $`X^{\eta+o(1)}`$. One can also allow all lists of radical orders whose product is at most $`X^\rho`$, including the empty list. With the latter step bound, the same exponent $`c`$ works outside $`X^{\eta+2\rho+o(1)}`$ primes, saving a power whenever $`\eta+2\rho<1`$.

## Excluding simultaneous reductions

If $`Y_n(x)<e^{cn}`$ and the order is at least $`n`$, then for $`c`$ sufficiently small the all-prime inverse theorem supplies a nontorsion monic irreducible integer unit polynomial $`P`$ of degree below $`n`$ with $`P(x)=0\bmod p`$ and $`\log M(P)\ll c`$, with an absolute implied constant. Indeed the largest atom of a fair word is at least $`1/Y_n(x)`$, so its negative log probability per bit is at most $`c`$. The bounded-measure census gives at most $`\exp(O(L/\log L))`$ possibilities for $`P`$ on the entire dyad. [All-prime lift at the observed atom](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom) · [Polynomial census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

There is an absolute positive measure gap for nontorsion units with solvable splitting group. One proof descends past conjugates with torsion ratios, then applies the product-of-heights theorem on an orbit in a smallest block of the permutation action. The polynomial order bound for primitive solvable groups bounds the degrees of the resulting reduced units at bounded measure. Choose $`c`$ so small that every $`P`$ above has measure below this gap. No root of such a $`P`$ belongs to a solvable Galois extension of $`\mathbb Q`$. [Solvable splitting-field gap and norm descent](../../research/lehmer-mahler-measure/mahler-gap-for-solvable-splitting-fields.md) · [Amoroso and David](https://doi.org/10.1515/crll.1999.058) · [Babai, Cameron and Pálfy](https://www.sciencedirect.com/science/article/pii/0021869382903234)

More generally, prescribe any finite Galois-invariant set $`\mathcal A`$ of algebraic numbers with solvable normal closures before choosing the prime. Write $`h`$ for absolute logarithmic height, counting all distinct conjugates separately in the sum. The number of primes in the dyad at which some eligible reduction of a member of $`\mathcal A`$ has $`Y_n(x)<e^{cn}`$ is at most

~~~math
                    \exp(O(L/\log L))\sum_{\alpha\in\mathcal A}(1+h(\alpha)).       \tag{2}
~~~

Reduction is allowed at any place at which the number is integral. For each Galois orbit take its primitive minimal polynomial $`Q\in\mathbb Z[T]`$ with positive leading coefficient. If $`x`$ reduces a root of $`Q`$ and is slow, then $`p`$ divides the nonzero integer $`\mathrm{Res}(P,Q)`$. The common root modulo $`p`$ implies divisibility even if the leading coefficient of $`Q`$ vanishes modulo $`p`$, by evaluating $`Q`$ on the roots of the monic $`P`$. If $`e=\deg Q`$, using $`\|Q\|_1\le2^e M(Q)`$ gives

~~~math
 \log|\mathrm{Res}(P,Q)|\le
      (\deg P)\big(e\log2+\log M(Q)\big)+e\log M(P).
~~~

The identity $`\log M(Q)=e h(\alpha)`$ accounts for denominators. Divide by $`\log X`$ and sum over the orbits and the common list of $`P`$ to obtain (2).

## Counting all outputs at once

A modular construction lifts step by step to one over $`\overline{\mathbb Q}`$ at a fixed place over $`p`$. All lifted operands are integral at that place. A defined division has a unit denominator there. For a root step the factorization of the monic $`T^k-u`$ reduces to a full linear factorization, allowing the desired residue root to be chosen. Every resulting characteristic-zero output has solvable normal closure: adjoin the needed roots of unity, then successively take radicals of all conjugates of the available radicands. Each new Galois group over the preceding normal field embeds in a product of cyclic groups. The union of outputs over all choices is Galois invariant.

For one fixed description let $`E`$ be the product of its radical orders. There are at most $`E`$ different outputs, including all conjugates. The maximum height after $`i`$ steps is at most $`(2^i-1)\log2`$, by the sum, product and quotient inequalities and $`h(z)=h(z^k)/k`$. Each description contributes at most $`E\exp(O(s))`$ to the sum in (2).

Retain only the $`j\le s`$ operations on which the output depends. Explore them from the output in depth-first order, visiting operands in their prescribed order. There are at most $`2j`$ operand slots. Exactly $`j-1`$ slots discover a new operation vertex. Mark these slots and label each remaining slot by $`0,1`$ or the discovery number of a previously seen operation, using distinct symbols for the constants. These marks, labels and operation types determine the expression with all reused operands. The operation types and marks have $`\exp(O_b(j))`$ possibilities for bounded radical orders. At most $`j+1`$ slots need a label, with at most $`j+2`$ choices each. Summing over $`j`$ gives at most $`\exp(s\log(s+2)+O_b(s+1))`$ descriptions, including constant outputs.

For fixed $`b`$, $`E\le b^s`$ is absorbed in the linear error in the logarithm. Formula (2) bounds the prime count by $`\exp(s\log(s+2)+O_b(s+1)+O(L/\log L))`$. Throughout the dyad the step bound in (1) permits $`s\le L/\log L+O(1)`$. Substitution gives (1), and $`s\le\eta L/\log L`$ gives exponent $`\eta`$. The bound in (1) is $`o(X/\log X)`$, yielding relative natural density one.

For unbounded radical orders record the root slots without their orders. Their values $`k\ge2`$ satisfy $`\sum\lfloor\log_2k\rfloor\le J=\lfloor\rho\log_2 X\rfloor`$. There are at most $`\binom{J+s}{s}=\exp(o(L))`$ choices of these integer parts for $`s=O(L/\log L)`$ and fixed $`\rho`$. For a given choice at most $`2^J\le X^\rho`$ lists of actual orders are possible, and each list itself gives at most $`E\le X^\rho`$ outputs. Substitution in (2) proves the unrestricted-order claim. If the list of orders is fixed in advance across descriptions, the separate factor for choosing it disappears.

The class permits arbitrarily many levels of algebraic operations. Growth for eligible residues requiring longer descriptions remains open.

## When the multiplier is itself an ordinary subset sum

The exponent improves for catalogues whose members have a nonzero power in $`\mathbb Q^{\rm ab}`$. For some absolute $`C`$, if the sum of $`1+h(\alpha)`$ over such a Galois-invariant catalogue is at most $`X\exp(-C L/\log L)`$, then on a relative-density-one set of primes every eligible reduction satisfies

~~~math
                     Y_n(x)>\frac{\sqrt p}{\sqrt{\log p}\,\log\log p}.             \tag{3}
~~~

For this version use the square-root inverse theorem. After discarding $`o(X/L)`$ primes per dyad, every eligible mark whose reciprocal collision probability is at most the right side reduces a bounded-measure nontorsion unit of degree below $`n`$ having **no nonzero abelian power**. The reciprocal collision probability is at most $`Y_n(x)`$. Consequently its minimal polynomial has no common root with the catalogue, and the proof of (2) gives the remaining prime count. The factor $`\exp(-C L/\log L)`$ absorbs both the census and the prime-density denominator. [Square-root inverse and exclusion of abelian powers](../2026-12-16/an-abelian-height-bound-for-sums-from-small-multiplicative-subgroups.md#no-abelian-power-at-a-small-binary-count)

For $`m\ge1`$ let $`A(m,k)`$ count the different complex sums of at most $`k`$ distinct $`m`$th roots of unity, including the empty sum. One may replace it by $`\sum_{0\le j\le k}\binom mj`$ in the following test. On a single set of primes of relative density one, take $`m`$ prime to $`p`$, $`1\le k\le m`$ and $`v\ge1`$. Suppose $`x^v`$ is a sum of at most $`k`$ distinct $`m`$th roots of unity in $`\overline{\mathbb F}_p`$. Then every eligible $`x`$ satisfies (3) whenever

~~~math
                  m v^2 A(m,k)\le
                    p\exp(-C' \log p/\log\log p).                        \tag{4}
~~~

For a quotient of two such sums with nonzero denominator, replace $`A(m,k)`$ by its square. No relation between the order of $`x`$ and $`m`$ is required. At $`v=1`$ this covers **every** eligible subset sum of the **whole** group of $`m`$th roots for $`m\le n-C''n/\log n`$. For even $`m`$, pairing each complex root with its negative gives $`A(m,m)\le3^{m/2}`$ and extends the range to $`m\le(2\log2/\log3)n-C''n/\log n`$. The constants can be chosen absolute.

To prove this, fix $`T=X\exp(-C_1 L/\log L)`$. For each $`m,v`$, take only the largest $`k`$ with $`mv^2 A(m,k)\le T`$ since the sum sets are nested. Omit pairs with no such $`k`$. There are at most $`v A(m,k)`$ native outputs after taking $`v`$th roots. All conjugates are included. Each has height at most $`\log(2m)`$ because the sum is integral with all conjugates of modulus at most $`m`$. For quotients the count is at most $`v A(m,k)^2`$ and the height bound is $`2\log(2m)`$. All these outputs have an abelian power, and every modular output in the claim lifts by reduction of the full group of roots and the monic power equation. The total complexity in either version is at most

~~~math
         O\!\left(T\sum_{m\le T}\frac{1+\log(2m)}m\sum_{v\le T}\frac1v\right)
            =O(T(\log(2T))^3).
~~~

Increasing $`C_1`$ absorbs the logarithms, and increasing $`C'`$ absorbs division into dyads. For a power-saving exceptional count instead use $`T=X^\eta`$ with fixed $`0<\eta<1`$. Every radical of a cyclotomic-field element has solvable normal closure, so (2) then gives $`e^{cn}`$ growth with at most $`X^{\eta+o(1)}`$ exceptional primes, using the same absolute $`c`$ as before.
