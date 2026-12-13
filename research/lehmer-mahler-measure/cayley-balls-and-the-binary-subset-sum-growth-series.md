# How binary subset sums bound ordinary Cayley balls

Let $`g_1,\ldots,g_n`$ generate an abelian group $`G`$. Write $`s`$ for the number of distinct binary subset sums, $`r=\log_2 s`$, and $`d(a)`$ for the least number of steps from $`0`$ to $`a`$ using the generators with either sign and arbitrary repetition. The growth series satisfies

```math
 \sum_{a\in G}z^{d(a)}
 \le\left(\frac{1+z}{1-z}\right)^r
 \qquad(1/3\le z\lt1).                                                \tag{1}
```

A free abelian basis gives equality throughout. The lower endpoint is sharp for general lists. Take all the nonzero residues of a prime field as generators. Then $`s=p`$ and the left side is $`1+(p-1)z`$, whereas for fixed $`0<z<1/3`$ the right side grows as a power of $`p`$ with exponent strictly below one. A related comparison bounds the number of sums when each separate digit has a prescribed maximum. [Comparison for digit boxes](sharp-comparison-of-digit-alphabets-for-subset-sums.md)

## Shortest representatives and their supports

Use one formal variable for each of the $`2n`$ signed labels. Represent each group element by the least monomial for its value, comparing total degree first and breaking ties by a fixed lexicographic order on exponent vectors. Its degree is $`d(a)`$. Every divisor of a chosen monomial is chosen, because replacing the divisor by an earlier representative and multiplying by the same remaining monomial gives an earlier representative of the original value. Both signs of an index cannot occur together, as deleting them shortens the word. This construction covers repeated labels, zero generators and elements of order two.

Let $`\mathcal J`$ consist of the supports of the chosen monomials, keeping the sign on each used index. Each squarefree monomial on such a support is itself chosen. Independently assign either sign with equal probability to each index. The compatible supports in $`\mathcal J`$ give a Boolean downset $`\mathcal F`$, a family containing all subsets of each member. Their squarefree evaluations are distinct. The binary sums in this orientation form a translate of the original binary sums, so $`|\mathcal F|\le s`$ for every orientation.

For a Boolean downset and $`t\ge1`$, put $`h=\log_2(1+t)`$. Then

```math
 \sum_{J\in\mathcal F}t^{|J|}\le |\mathcal F|^h.                       \tag{2}
```

Split on one coordinate. The upper slice is contained in the lower one. If their sizes are $`b\le a`$, induction gives the upper bound $`a^h+t b^h`$. For $`b>0`$ the expression $`(u+1)^h-u^h`$ is nondecreasing for $`u\ge1`$ and equals $`t`$ at one. Taking $`u=a/b`$ proves (2). The empty slice and zero-dimensional case follow directly.

Each signed support $`J`$ is compatible with probability $`2^{-|J|}`$. The series counting all positive multiplicities on that support is $`(z/(1-z))^{|J|}`$. With $`t=2z/(1-z)\ge1`$, equation (2) gives

```math
 \sum_{a\in G}z^{d(a)}
 \le\sum_{J\in\mathcal J}\left(\frac{z}{1-z}\right)^{|J|}
 =\mathbb E\sum_{J\in\mathcal F}t^{|J|}
 \le s^{\log_2(1+t)} .
```

This proves (1). For a free basis all supports and all multiplicities occur, and the series factors into its one-dimensional components.

## Radius needed to reach a positive fraction

Write $`B_R=\{a:d(a)\le R\}`$. For $`r>0`$ and $`0<\lambda\le\log3`$, equation (1) yields

```math
 \log|B_R|\le \lambda R+r\log\coth(\lambda/2).                        \tag{3}
```

In a finite group of size $`Q`$, suppose $`B_R`$ contains at least $`M`$ elements. If $`v=M^{1/r}/e\ge2`$, take $`z=(v-1)/(v+1)`$ in (1). Then

```math
 R\ge\frac{r}{\log((v+1)/(v-1))}
 \ge\frac r2\left(\frac{M^{1/r}}e-1\right).                           \tag{4}
```

Taking $`M=Q`$ gives a diameter lower bound. Taking $`M=\lceil\theta Q\rceil`$ gives the radius needed to reach a prescribed fraction $`0<\theta\le1`$. When $`M^{1/r}\to\infty`$ that radius is at least $`(1/(2e)-o(1))rM^{1/r}`$. The same lower bound (4) holds for the *mean* distance to a uniform element of any set of size $`M`$, by Jensen's inequality applied to $`z^{d(a)}`$ on that set.

Fix $`K>0`$ and let $`R=\lfloor Kn\rfloor`$. If $`0<r=o(n)`$, choose $`\lambda=r/(Kn)`$ in (3) to get $`\log|B_R|\le r\log(n/r)+O_K(r)`$. There is also a ball with a small outer vertex boundary at a comparable radius. Multiplying the consecutive ratios $`|B_{i+1}|/|B_i|`$ for $`\lfloor R/2\rfloor\le i<R`$ shows that some such ratio is at most $`\exp(O_K((r/n)\log(en/r)))`$. Conversely the binary support lies in $`B_n`$, and $`B_n\subset\lceil n/R\rceil B_R`$ for $`R\ge1`$ by splitting shortest words. Thus a positive uniform exponential lower bound at width $`n`$ for either support gives one for the other, allowing constants to depend on $`K`$.

For $`G=\mathbb F_p`$, take $`n=\lceil C\log p\rceil`$ and generators $`1,x,\ldots,x^{n-1}`$, where $`\mathop{\mathrm{ord}}_p(x)\ge(\log_2 p)^2`$. By the pointwise comparison and the logarithmic-width lifting theorem, Lehmer's conjecture is equivalent to the existence of fixed $`C,K,\epsilon>0`$ such that $`|B_{\lfloor Kn\rfloor}|\ge p^\epsilon`$ for every eligible multiplier at every sufficiently large prime. Under Lehmer this holds for every fixed $`C,K>0`$ with a suitable $`\epsilon>0`$. A uniform $`O(\log p)`$ bound on the radius needed to reach even one fixed positive fraction of the field suffices for Lehmer. The logarithmic diameter theorem gives full coverage in a linear number of signed steps at width coefficient at least the reciprocal Mahler gap. [Logarithmic diameter threshold](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md) Breuillard and Varjú give a different equivalence in which a polylogarithmic number of positive summands covers the field outside a density-zero set of primes. [Every-prime binary criterion](lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#consequence-for-the-gap) · [Breuillard and Varjú, Theorem 3](https://arxiv.org/pdf/1810.13363#page=2)

## Recovering short paths at exceptional multipliers

Fix $`C,K>0`$ and $`0<\delta<\min(1/2,C\log 2)`$. At eligible $`x`$ with $`s\le p^\delta`$, the finite-field inverse theorem supplies an irreducible unit polynomial $`P`$ and a reduction $`\alpha\mapsto x`$ whose native binary support has size at most $`2p^\delta`$. The number of candidate polynomials in a dyadic interval $`X<p\le2X`$ is $`X^{\rho+o(1)}`$, with $`\rho=\delta`$ always available and the smaller known counting exponent available in its stated range. These assertions allow a density-zero set of excluded primes. [Native candidate count and norm estimate](sharp-comparison-of-digit-alphabets-for-subset-sums.md#exact-reduction-of-a-longer-digit-alphabet)

If

```math
 \rho+\inf_{0<\lambda\le\log3}
 \left(2KC\lambda+\frac{\delta}{\log2}\log\coth(\lambda/2)\right)
 \lt 1,                                                               \tag{5}
```

then outside a density-zero set of primes **every two signed words of length at most $`\lfloor Kn\rfloor`$ agree modulo $`p`$ exactly when they agree at the assigned algebraic root**. In particular the native and finite balls have identical numbers of vertices at each distance through this radius. For each fixed $`C,K`$, (5) holds for all sufficiently small fixed $`\delta`$, by taking $`\lambda=\delta`$.

All differences of such words belong to the native ball of radius $`2\lfloor Kn\rfloor`$. By (3), applied at $`\alpha`$, that ball has at most $`X^{1-\rho-\eta}`$ elements for some fixed $`\eta>0`$ under (5). For each nonzero value fix one representative polynomial $`F`$ of degree below $`n`$ and coefficient sum $`\|F\|_1\le2Kn`$. Its nonzero integral resultant with $`P`$ has log absolute value at most $`(\deg P)\log(2Kn)+n\log M(P)`$. Here $`\deg P<n`$ and $`M(P)\le\sqrt n`$ for the candidates, where $`M(P)`$ is the multiplicative Mahler measure. Each representative excludes at most $`O_{C,K}(\log(2n))`$ primes in the dyad. Summing over the candidates and the bounded number of possible widths excludes $`o(X/\log X)`$ primes. All the word equivalences therefore hold simultaneously at every surviving marked root.
