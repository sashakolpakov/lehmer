# An averaged resultant bound for full-length prime-field collisions

At a point $`x\in\mathbb F_p^\times`$ consider the subset sums of $`1,x,\ldots,x^{n-1}`$. A modular collision between independent binary words is the event $`F(x)=0`$, where $`F`$ is their difference polynomial. We prove that, outside a quantitatively small set of pairs $`(p,x)`$, almost every collision at a point of high collision probability comes from a **single** irreducible factor in characteristic zero. The length can be a fixed multiple of $`\log p`$.

Write $`u=2^{-n}`$ for the probability that the two words coincide as polynomials. Take $`n\ge2`$, $`X\ge2`$, and condition the polynomial difference to be nonzero. Let $`c_{p,x}=\Pr(F(x)=0)`$ under this conditioning. For every monic irreducible factor $`Q`$ of a possible signed word, put $`a_Q=\Pr(Q\mid F)`$ over the integers. Define $`a_{p,x}`$ as the largest $`a_Q`$ with $`Q(x)=0\bmod p`$, or zero if no factor exists. Then $`a_{p,x}\le c_{p,x}`$ and

```math
 \sum_{X\le p\le 2X}\ \sum_{x\in\mathbb F_p^\times}
      c_{p,x}\big(c_{p,x}-a_{p,x}\big)
 \le \frac{3n\log(2n)}{\log X}.
\tag{1}
```

In particular, among the pairs with $`c_{p,x}\ge\tau`$, at most $`3n\log(2n)/(\epsilon\tau^2\log X)`$ have $`a_{p,x}<(1-\epsilon)c_{p,x}`$. Every other positive collision probability in this range has a genuine factor accounting for at least the indicated fraction of its nonzero collision words.

## A discriminant budget for disagreement

Choose two independent nonzero differences $`F,G`$. Normalize signs and take $`D`$ to be the monic squarefree part of their product over $`\mathbb Q`$. If the product is constant take $`D=1`$. For distinct irreducible factors $`U,V`$ of $`D`$, each distinct common root in $`\mathbb F_p`$ contributes at least one to $`v_p(\mathrm{Res}(U,V))`$. Indeed the Sylvester matrix loses at least one rank for each distinct common root, and every lost rank forces one invariant factor in Smith normal form to be divisible by $`p`$. The factorization of the discriminant includes every such resultant squared. Hence the total number of pairs $`(p,x)`$ where two distinct factors of $`D`$ meet, summed over the dyadic prime interval, is at most $`\log|\mathrm{disc}(D)|/(2\log X)`$. Constant and linear squarefree parts have no such meetings.

Put $`m=\deg D\le 2(n-1)`$. Mahler measure is multiplicative and $`M(D)\le M(F)M(G)\le n`$, using the coefficient Euclidean norms. The Vandermonde determinant on the roots, bounded by the product of its row norms, gives $`|\mathrm{disc}(D)|\le m^m M(D)^{2m-2}`$ for $`m\ge1`$. The resulting budget is at most the right side of (1).

For a nonzero $`F`$ with $`F(x)=0`$, assign one of its irreducible factors that vanishes at $`x`$, by any fixed rule. Write $`b_Q`$ for the probability of receiving label $`Q`$ at this point, with unlabelled words contributing zero. Then $`\sum_Q b_Q=c_{p,x}`$ and $`b_Q\le a_{p,x}`$. The probability that both words vanish but receive different labels is $`c_{p,x}^2-\sum_Q b_Q^2\ge c_{p,x}(c_{p,x}-a_{p,x})`$. Every disagreement costs one of the pairs counted by the discriminant. Averaging proves (1). Repeated factors, ties between labels and the zero polynomial are accounted for by squarefree reduction, the fixed rule and the initial conditioning, respectively.

## The algebraic factor at logarithmic length

Use $`C=u+(1-u)c_{p,x}`$ for the unconditioned native collision probability and $`C_Q=u+(1-u)a_Q`$ for the ordinary collision probability modulo $`Q`$. When $`C\ge\tau\ge2u`$, outside $`O(n\log(2n)/(\epsilon\tau^2\log X))`$ pairs a maximizing factor satisfies $`C_Q\ge(1-\epsilon)C`$. If $`r=\deg Q`$, conditioning on all but the first $`r`$ bits in a binary word gives $`C_Q\le2^{-r}`$, since its first $`r`$ powers are independent. Thus

```math
                  r\le\log_2\frac1{(1-\epsilon)C}.
\tag{2}
```

The factor is an algebraic unit because $`x\ne0`$ and a signed word has both extremal nonzero coefficients equal to $`\pm1`$. If $`Q=\Phi_j`$ is cyclotomic then $`\varphi(\mathrm{ord}_p(x))\le r`$: the order of its reduced root is the prime-to-$`p`$ part of $`j`$. Hence strict failure of (2) with $`r`$ replaced by that totient guarantees a noncyclotomic lift.

Let $`b=n^{-1}\log(1/((1-\epsilon)C))`$. A noncyclotomic lift at small $`b`$ satisfies

```math
                          \log M(Q)\le b+O(b^3).
\tag{3}
```

First the monotone binary atom bound $`C_Q\le\exp[-nI(\log M(Q))]`$, with $`I(0)=0`$ and $`I'(0)=1`$, ensures $`\log M(Q)=O(b)`$. The sharper comparison $`C_Q\le\exp[-n(\log M(Q)-O(\log^3 M(Q)))]`$ now gives (3). The constants are independent of degree and signature. [Monotone atom bound](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber). [Cubic-precision difference bound](biased-binary-differences-and-the-largest-polynomial-residue-class.md).

For example take $`n=\lfloor\log_2 X\rfloor`$ and $`\tau=(2X)^{-\delta}`$ with fixed small $`\delta>0`$. If there are at most $`p^\delta`$ distinct subset sums then Cauchy–Schwarz gives $`C\ge p^{-\delta}`$. Except for $`O_\epsilon(X^{2\delta}\log\log X)`$ pairs, such a point has a factor with $`r\le\delta\log_2 X+O_\epsilon(1)`$. When the totient test excludes roots of unity, its logarithmic measure is at most $`\delta\log 2+O(\delta^3)+O_\epsilon(1/\log X)`$. Under a uniform Mahler gap this gives $`O_\delta(X^{2\delta}\log\log X)`$ exceptional primes at sufficiently small fixed $`\delta`$ for the bad-prime condition of Breuillard and Varjú. Indeed their order cutoff $`(\log_2 p)\log_2\log_2\log_2 p`$ exceeds the largest order with totient at most $`\delta\log_2 X+O(1)`$ when $`\delta`$ is small, by the usual lower bound for Euler's totient. Their proof of Theorem 4 uses simultaneous resultant compatibility for all short polynomials, with an exceptional-set exponent proportional to $`\sqrt\delta`$. [Breuillard and Varjú, Theorem 4 and its proof](https://arxiv.org/pdf/1810.13363).

There is also an unconditional shrinking-exponent estimate. Set $`\eta_n=c(\log\log n/\log n)^3`$ with sufficiently small absolute $`c>0`$. For large $`n=\lfloor\log_2 X\rfloor`$, apart from $`O(e^{2\eta_n n}\log n)`$ pairs, every point with $`\varphi(\mathrm{ord}_p(x))>2\eta_n n/\log 2`$ has more than $`e^{\eta_n n}`$ subset sums. Otherwise apply (2) and (3) with $`\epsilon=1/2`$. A nontorsion lift of degree at most $`n`$ has logarithmic measure at least a fixed constant times $`(\log\log n/\log n)^3`$ by Dobrowolski, also using the positive minimum in bounded degrees. This contradicts (3) for the chosen $`c`$. The exponent $`\eta_n`$ still tends to zero. [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401).
