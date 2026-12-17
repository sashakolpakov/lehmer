# Scattered agreement of normalized scores with differentially algebraic series

Let $`P_0`$ be the degree-ten Lehmer polynomial, $`T_r=2^{10}\|P_0^{[r]}\|_1`$, and $`G_r`$ the minimum of $`2^{\deg P}\|P^{[r]}\|_1`$ over minimal polynomials of nontorsion algebraic units. The transform powers all roots with multiplicity. Write $`u_r=G_r/T_r`$, $`d_r=\mathop{\mathrm{den}}(u_r)`$ in lowest terms, and $`I_X=(X,2X]\cap\mathbb Z`$ for integer $`X\ge2`$.

Suppose some unit has smaller Mahler measure than $`P_0`$. For every fixed $`B(Q)=\sum b_rQ^r\in\mathbb Q[[Q]]`$ satisfying an algebraic differential equation over $`\mathbb Q(Q)`$, at every sufficiently large $`X`$,

~~~math
 \#\{r\in I_X:b_r=u_r\}
     \ll_B (X\ln^2 X)^{243/244}.                                  \tag{1}
~~~

Here the implied constant can also depend on the gap below the benchmark. The matching indices can be chosen anywhere in the block. A single prime $`p`$ and a multiplier of order at least $`n=\lceil\log_2 p\rceil`$ with at most $`e^{n/55}`$ ordinary subset sums on the first $`n`$ powers already imply (1) on every sufficiently large block satisfying $`n\le30X`$, with a constant depending only on $`B`$ and the fixed benchmark. Thus one sufficiently large block exceeding the bound certifies exponential binary growth throughout that range of prime widths.

## A finite inequality for arbitrary rational comparisons

Give each index in any $`A\subseteq I_X`$ an arbitrary rational label $`b_r=u_r`$. Let $`D\ge1`$ be any common denominator for those labels. For every integer $`2\le K\le X`$ one has

~~~math
 \sum_{r\in A}\ln(1/u_r)\le\sum_{r\in A}\ln d_r
 \ll X\ln(2X)\,\frac{K^s}{\ln(2K)}+(1+X/K)\ln D,
 \qquad s=243.                                                     \tag{2}
~~~

All implicit constants in (2) depend only on $`P_0`$. Both the labels and the common denominator may change between windows. The first inequality uses positivity of the reduced numerator.

We recall two facts about the benchmark. On finitely many choices of coefficient signs and residue classes of $`r`$, its score is represented at the indicated indices by $`\sum_{j=1}^h c_j v_j^t`$, with $`t`$ the nonnegative progression parameter, $`c_j`$ fixed nonzero algebraic integers and $`v_j`$ distinct algebraic units in a fixed number field. There is an absolute $`J`$ such that at more than $`J`$ distinct parameters the rows $`(v_1^t,\ldots,v_h^t)`$ span the full $`h`$-dimensional space. Also, for every integer $`m\ge2`$, the score $`T_r`$ is divisible by $`m`$ at most $`O(1+X/\ln m)`$ times on $`I_X`$. Both statements follow from the fixed local exponential sums and their integral minors. Each underlying base is a product of a subset of the ten roots. Each of the five reciprocal pairs contributes exponent $`-1,0,1`$ in one member of that pair, giving $`h\le3^5=s`$ even before equal bases are collected. [Benchmark types, rank, and divisor recurrence](common-denominators-of-the-score-ratios-at-a-slow-prime.md#how-often-a-divisor-recurs-in-the-benchmark)

For each such type form all nonzero determinants of its $`h`$ rows whose parameter offsets satisfy $`0=t_1<t_2<\cdots<t_h\le K`$. Let $`E_K`$ be the product of the absolute field norms of these determinants and of all the nonzero coefficients in all types. There are $`O(K^{s-1})`$ determinants. At every archimedean embedding their absolute values are $`\exp(O(K))`$ or smaller by the determinant expansion. Hence $`\ln E_K=O(K^s)`$. The number of distinct primes dividing $`E_K`$ is $`O(K^s/\ln(2K))`$, since an integer with $`a`$ distinct prime divisors is at least $`a!`$.

A prime $`\ell\nmid E_K`$ divides $`T_r`$ at most $`O(1+X/K)`$ times. Indeed consider one type in any interval of $`K`$ consecutive indices. If more than $`J`$ hits occur, select independent rows at $`h`$ of their parameters. Subtracting the smallest selected parameter from all of them preserves independence and the divisibility equations, after multiplying each coefficient by a unit. The resulting determinant is nonzero and has parameter offsets between zero and $`K`$. At any prime ideal above $`\ell`$ that matrix is invertible, while the indicated coefficients are nonzero modulo the ideal. This contradicts the vanishing of every selected score there. Summing over types and intervals gives the claim, which then also bounds every prime-power layer at $`\ell`$.

For any single prime $`\ell`$, the contribution of all its layers to $`\sum_{r\in I_X}\ln T_r`$ is $`O(X\ln(2X))`$. Indeed $`\ln T_r=O(X)`$, so the layer $`\ell^j`$ contributes at most $`O(\ln\ell+X/j)`$ up to $`j=O(X/\ln\ell)`$, by the divisor bound above. Sum this estimate over the prime divisors of $`E_K`$. For every other prime use $`d_r\mid T_r`$ and the bound $`O(1+X/K)`$ on hits per layer. The total weight of all distinct layers of the chosen denominators is at most $`\ln D`$. These two sums prove (2).

## Applying the common denominator of a comparison series

Under a first drop there is a fixed $`\delta>0`$ such that $`\ln(1/u_r)\ge\delta X`$ throughout every sufficiently large $`I_X`$, by the score limits. A small ordinary support at a prime with $`n\le30X`$ gives the same estimate with $`\delta=1/100`$ on that block. For a fixed rational differentially algebraic series the coefficients through $`2X`$ share a denominator with $`\ln D=O_B(X\ln^2(2X))`$. [Score limits and the single-prime implication](common-denominators-of-the-score-ratios-at-a-slow-prime.md#what-a-single-small-ordinary-support-forces) · [A common denominator for solutions of algebraic differential equations](quadratic-common-denominators-and-differential-transcendence-at-a-first-drop.md#a-common-denominator-for-solutions-of-algebraic-differential-equations)

Apply (2) to the matching indices. Take $`K=\lceil(X\ln^2 X)^{1/(s+1)}\rceil`$, so $`\ln(2K)\gg_s\ln X`$. After division by $`\delta X`$, the right side is $`O_{B,\delta}(K^s+X\ln^2 X/K)`$, giving (1). For a fixed D-finite series the linear coefficient recurrence gives $`\ln D=O_B(X\ln(2X))`$ by successively multiplying the nonzero leading integer polynomial values. The same proof improves (1) to $`O_{B,\delta}((X\ln X)^{243/244})`$ in that case.

For a positive-density selection with $`\ln(1/u_r)\ge\delta X`$, (2) also gives $`\ln D\gg X^{1+1/s}`$ by taking $`K`$ a sufficiently small fixed multiple of $`X^{1/s}`$. A stronger quadratic lower bound for the block's common denominator comes from the selected indices satisfying the benchmark phase and totient conditions. Estimate (2) applies even if the matching indices avoid that selection entirely. Establishing an independent comparison with enough exact matches to exclude a drop remains open. [Quadratic common-denominator bound on the selected indices](quadratic-common-denominators-and-differential-transcendence-at-a-first-drop.md#summing-the-factors-that-survive-the-minimum)
