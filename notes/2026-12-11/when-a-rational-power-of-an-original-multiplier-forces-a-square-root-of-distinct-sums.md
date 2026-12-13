# Binary sums at multipliers whose powers have small rational representatives

Let $`n=\lfloor\log_2p\rfloor`$, and let $`S_n(x)`$ be the set of binary subset sums of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. For independent uniform binary words $`U,V`$ of width $`n`$, write $`C_{p,x}=\Pr(U(x)=V(x))`$ and $`K_2(x)=1/C_{p,x}`$. Cauchy–Schwarz gives $`|S_n(x)|\ge K_2(x)`$.

Suppose a nonzero multiplier satisfies $`bx^j=a\bmod p`$, where $`j\ge1`$, $`b\ge1`$, $`a\ne0`$, $`\gcd(|a|,b)=1`$, $`p\nmid ab`$, and $`a/b\ne\pm1`$. There is a set of primes of relative density one on which, for every fixed $`0\le\gamma\lt1`$, **every** such multiplier with $`j^2|a|b\le p^\gamma`$ satisfies

```math
                     K_2(x)\ge p^{\max(1-\gamma,\,1/2)-o(1)}.             \tag{1}
```

The estimate counts the original consecutive powers of $`x`$, for any multiplicative order, including $`p-1`$. For example, at these primes every integer $`2\le x\le p^\gamma`$ satisfies (1). A more precise obstruction holds for every fixed $`0\lt\delta\lt1/2`$. There is an $`A_\delta>0`$ such that, on a density-one set of primes, $`K_2(x)\le p^\delta`$ forces **every** rational-power representation as above to satisfy

```math
             j^2|a|b>p\exp\left(-A_\delta\frac{\ln p}{\ln\ln p}\right).   \tag{2}
```

## The sum of collision probabilities over rational-power relations

Work on $`X\lt p\le2X`$ and put $`L=\ln X`$. There are at most two widths. For $`2\le R\le2X`$, use all binomials $`G(T)=bT^j-a`$ satisfying the conditions on $`a,b,j`$ and $`j^2|a|b\le R`$. For each $`j\le\sqrt R`$ there are at most $`O((R/j^2)\ln(2R))`$ such binomials, by summing $`\lfloor R/(j^2 b)\rfloor`$ over $`b`$ and both signs. It follows that

```math
       \sum_G 1\ll R\ln(2R),\qquad \sum_G j\ll R\ln^2(2R).              \tag{3}
```

Fix a nonzero difference $`W=U-V`$. Removing powers of $`T`$ and normalizing the sign gives a monic integral polynomial with constant term $`\pm1`$. Every nonzero root of $`W`$ is an algebraic unit. Since the only rational algebraic units are $`\pm1`$, no such root satisfies $`G=0`$ in characteristic zero. Thus $`\mathrm{Res}(G,W)`$ is a nonzero integer. Over the $`j`$ complex roots of $`G`$, the bound $`|W(z)|\le n\max(1,|z|)^{\deg W}`$ gives

```math
             \ln|\mathrm{Res}(G,W)|\le j\ln n+(\deg W)\ln\max(|a|,b).
```

Every distinct common root at a prime above $`X`$ costs at least $`L`$ in this logarithm. Indeed the Sylvester matrix loses at least one rank modulo $`p`$ for each distinct common root, and each lost rank contributes a factor of $`p`$ to its determinant. Constant differences have no roots. Sum over $`G`$ using (3), then average over differences of each width. Write $`\mathcal R_p(R)`$ for the set of nonzero roots represented by at least one of the binomials under consideration. The identically zero difference has probability $`2^{-n}`$. We obtain, with an absolute implied constant,

```math
       \sum_{X\lt p\le2X}\ \sum_{x\in\mathcal R_p(R)}
                (C_{p,x}-2^{-n})\ll R(1+L)^2 .                          \tag{4}
```

Use (4) at every dyadic cost cutoff $`R=2^k`$ from two through $`2X`$, including $`2X`$ itself as a final cutoff. For a given cutoff at most $`O(X/L^4)`$ pairs have collision excess above $`R(1+L)^6/X`$. There are $`O(L)`$ cutoffs, so all their exceptional primes together number $`O(X/L^3)`$. At every remaining prime a representation of cost $`q=j^2|a|b\le p`$ belongs to a cutoff $`R\le2q`$. Using $`2^{-n}\le2/p`$ gives $`K_2(x)\gg p/(q(1+\ln p)^6)`$. This proves the $`1-\gamma`$ term of (1) on a single density-one set. For $`\gamma=0`$ the conditions on $`a/b`$ make the assertion vacuous.

## Removing supports below the square-root exponent

For fixed $`0\lt\delta\lt1/2`$, discard $`O_\delta(X^{2\delta}\ln\ln X)`$ pairs on the dyad. At any remaining pair with $`K_2(x)\le p^\delta`$ there is a monic irreducible unit polynomial $`P`$ of degree below $`n`$ with $`P(x)=0\bmod p`$. Its native collision probability is at least $`(2X)^{-\delta}/2`$. This follows by applying the averaged resultant estimate with threshold $`(2X)^{-\delta}`$ and assigning a factor accounting for at least half the collision probability. The Gaussian bound for native collisions is $`2^{-n}\vartheta(M(P)^2\ln2)^n`$, where $`\vartheta(v)=\sum_{k\in\mathbb Z}e^{-vk^2}`$. Since $`\vartheta(v)\to1`$ as $`v\to\infty`$ and $`n=\log_2X+O(1)`$, this bounds $`M(P)`$ by a constant depending only on $`\delta`$. The bounded-measure polynomial count therefore gives at most $`\exp(B_\delta L/\ln L)`$ possible labels over the whole dyad. Cyclotomic labels may be retained. [Averaged resultant estimate](../../solved-conjectures/research/lehmer-mahler-measure/an-averaged-resultant-bound-for-full-length-prime-field-collisions.md) · [Gaussian bound and its application](a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md#apply-the-count-to-a-single-cyclic-group) · [Bounded-measure polynomial count](counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

For each of these polynomials, the same unit argument gives $`\mathrm{Res}(P,G)\ne0`$. Evaluating at the roots of $`P`$ gives

```math
       \ln|\mathrm{Res}(P,G)|\le(\deg P)\ln(b+|a|)+j\ln M(P).
```

Each label can therefore meet our binomials at $`O_\delta(R(1+L)^2)`$ pairs, by (3) and the same rank argument. The number of pairs on the dyad with $`K_2(x)\le p^\delta`$ and at least one representation of cost at most $`R`$ is bounded by

```math
       O_\delta\!\left(X^{2\delta}\ln\ln X+
             R(1+L)^2\exp(B_\delta L/\ln L)\right).                      \tag{5}
```

Take $`R=X\exp(-(B_\delta+2)L/\ln L)`$. The right side is $`o(X/\ln X)`$. Enlarging the constant to pass from $`X`$ to $`p`$ proves (2). For $`R=(2X)^\gamma`$, (5) gives $`X^{\max(2\delta,\gamma)+o(1)}`$ exceptions. To handle all fixed $`\gamma\lt1`$ on one density-one set, put $`\delta_k=1/2-1/k`$ and $`\gamma_k=1-1/k`$ for $`k\ge3`$. Choose successively larger starting dyads beyond which the exceptional proportion for this pair stays below $`1/k`$. On the dyads between the starts for $`k`$ and $`k+1`$, remove these exceptional primes. For any fixed $`\gamma\lt1`$, all sufficiently late stages have $`\gamma_k\ge\gamma`$ while $`\delta_k\to1/2`$. This proves the square-root term of (1).

The remaining multipliers can have large order and have every nonunit rational-power representation above the threshold in (2). The estimates leave open a uniform positive exponent for that class. Earlier bounds at rational multipliers and moving roots address smaller heights directly. [Rational multipliers of growing height](../2026-12-09/uniform-mixing-for-rational-multipliers-of-growing-height.md) · [Moving power roots](../2026-12-09/mixing-at-moving-power-roots-of-rational-multipliers.md)
