# A single polynomial detects the marked obstruction modulo a prime square

For every sufficiently large odd prime $`p`$ and every $`x\in\mathbb F_p^\times`$ of multiplicative order at least $`(\log_2 p)^2`$, ask for an integer polynomial $`H`$ satisfying

```math
                 H(y)\equiv p\pmod {p^2}
                 \qquad\text{for every } y\equiv x\pmod p.                 \qquad (1)
```

**Lehmer's conjecture is equivalent to the existence of absolute constants $`C,D`$ for which such a polynomial always exists with degree at most $`C\log p`$ and coefficient height at most $`D(\log p)^{3/2}`$.** Here height means the largest absolute coefficient. The equivalence persists if one may discard a density-zero set of primes. The elementary rounding argument below gives the same equivalence with height $`D(\log p)^2`$. Establishing uniform existence in (1) remains open.

Equivalently, for any one integer representative $`z`$ of $`x`$ the two tests are $`H(z)\equiv p\bmod p^2`$ and $`H'(z)\equiv0\bmod p`$, by Taylor expansion. For example, Equivalently, for any one integer representative $`z`$ of $`x`$ the two tests are $`H(z)\equiv p\bmod p^2`$ and $`H'(z)\equiv0\bmod p`$, by Taylor expansion. x=93`$ has order Equivalently, for any one integer representative $`z`$ of $`x`$ the two tests are $`H(z)\equiv p\bmod p^2`$ and $`H'(z)\equiv0\bmod p`$, by Taylor expansion. 141`$ modulo Equivalently, for any one integer representative $`z`$ of $`x`$ the two tests are $`H(z)\equiv p\bmod p^2`$ and $`H'(z)\equiv0\bmod p`$, by Taylor expansion. p=283`$. The polynomial $`F=X^4-X-1`$ has $`F(93)\equiv7p\bmod p^2`$ and $`F'(93)\equiv0\bmod p`$. Multiplying $`F`$ by $`81`$ gives (1) simultaneously at all $`283`$ lifts. [Exact replay of the example and the product-basis construction](verify_marked_prime_square_polynomial.py).

## From the link to a prescribed residue

Set $`v=(1,x,\ldots,x^{n-1})`$. Identify an integral vector of length $`n`$ with its coefficient polynomial in increasing order. Take all polynomials $`R`$ of degree less than $`n`$, with coefficients in $`[-2,2]`$, satisfying $`R(x)=0\bmod p`$. Their rational span is $`V`$. A marked integral lift is an integer vector $`w`$ reducing to $`v`$ and orthogonal to every such row. In the binary subset-sum link this gives an eigenfunction at the exact Żuk threshold $`1/2`$ with the prescribed residue labels. The previously proved equivalence says that Lehmer holds exactly when these lifts are absent for some $`n=\lceil C_0\log p\rceil`$, uniformly over the eligible primes and multipliers above. [The marked link and both directions of the equivalence](the-half-eigenspace-of-the-binary-subset-sum-link.md).

Write $`S=V\cap\mathbb Z^n`$. A marked integral lift exists exactly when $`T(x)=0\bmod p`$ for every $`T\in S`$. Indeed $`S`$ is a direct summand of $`\mathbb Z^n`$. If the residue functional kills $`S`$, choose an integral basis adapted to that summand, assign zero on it, and lift the prescribed values on the complementary basis. The resulting integral functional has the required power labels. The reverse follows by restriction and rational linearity.

Assume the marked lift fails, and choose $`T\in S`$ with $`T(x)\ne0\bmod p`$. Products of two return rows span a rational space containing $`T^2`$. Pick a basis $`U_1,\ldots,U_s`$ from among those products. Each basis element has degree at most $`2n-2`$, coefficient height at most $`4n`$, and value zero modulo $`p^2`$ at every lift of $`x`$. The last assertion uses both factors and only their reductions modulo $`p`$. Also $`s\le2n-1`$.

For **any** $`b\in\mathbb F_p`$, choose an integer $`c`$ with $`cT(x)^2=b\bmod p`$. Expand $`pcT^2=\sum_i a_i U_i`$ over the rationals. For any integer choices $`k_i`$, the integral polynomial

```math
                        H=pcT^2-\sum_i k_i U_i                            \qquad (2)
```

takes the constant value $`pb\bmod p^2`$ throughout the fiber. Rounding to nearest integers gives $`\|H\|_\infty\le 2ns\le4n^2`$.

For the sharper bound, regard the coefficient vectors of $`U_i/(4n)`$ as columns of a matrix of height $`2n-1`$, with entries in $`[-1,1]`$. The linear discrepancy bound for a bounded square matrix, padding with zero columns, rounds the fractional parts of $`a_i`$ with error $`O(\sqrt{2n-1})`$ in every row sum. One way to see the rounding step is to approximate the fractional vector by dyadic rationals. At denominator $`2^j`$, choose signs on the columns with odd numerators by Spencer's theorem, pad that submatrix to a square, and round to denominator $`2^{j-1}`$. The summed row error is bounded by the geometric series $`\sum_{j\ge1}2^{-j}O(\sqrt{2n-1})`$. Passing to a subsequence fixes the final integer rounding. Rescaling gives $`\|H\|_\infty=O(n^{3/2})`$ with an absolute constant. Taking $`b=1`$ proves the forward implication. [Spencer, *Six standard deviations suffice*](https://doi.org/10.1090/S0002-9947-1985-0784009-0). [Lovász, Spencer and Vesztergombi, *Discrepancy of set-systems and matrices*](https://doi.org/10.1016/S0195-6698(86)80041-5).

## Why a small-measure unit prevents the certificate

If Lehmer fails, given $`C,D`$ choose a fixed nontorsion algebraic unit $`\alpha`$ of degree $`d`$ and minimal polynomial $`P`$ with $`C\log M(P)<1`$. The primes splitting completely in its normal closure have positive density. Discard the finitely many discriminant primes and the density-zero set where a reduction has order less than $`(\log_2 p)^2`$. For the latter assertion, primes up to $`X`$ with a small-order reduction divide the product of the nonzero integer norms of $`\alpha^j-1`$ for $`j\le(\log_2 X)^2`$. The logarithm of this product is $`O_\alpha((\log X)^4)`$. [Order and density estimates](the-relative-kazhdan-constant-of-translation-and-one-dilation.md#uniform-control-when-the-multiplier-varies).

Pick any reduced root $`x`$ at these primes. If $`H`$ obeys the asserted size bounds, $`H(x)=0\bmod p`$, and $`H(\alpha)\ne0`$, then $`p`$ divides the nonzero integer norm of $`H(\alpha)`$. Writing $`k=\deg H`$ gives

```math
       |N(H(\alpha))|\le ((k+1)\|H\|_\infty)^d M(P)^k
                   \le p^{C\log M(P)+o(1)}\lt p .
```

Consequently $`P`$ divides $`H`$ integrally. The simple root $`x`$ of $`P\bmod p`$ lifts to a root $`y`$ of $`P\bmod p^2`$. At this lift $`H(y)=0\bmod p^2`$, contradicting (1). This also proves the reverse implication for any fixed polylogarithmic height and for the density-one formulation. At fixed $`C`$ the choice of $`\alpha`$ precedes passage to arbitrarily large primes.

## Detecting a split between two power sums at lower height

Write $`B_{n,q}(y;m)=\{\sum_{j<n}a_jy^j\bmod m:0\le a_j\le q,\ a_j\in\mathbb Z\}`$. There is a second equivalent condition using $`n=\lceil C_0\log p\rceil`$ and $`q=\lceil D_0\sqrt n\rceil`$ for some absolute $`C_0,D_0`$. At every eligible $`(p,x)`$ and **every** lift $`y`$ of $`x`$ it requires

```math
                     |B_{n,q}(y;p^2)|>|B_{n,q}(x;p)|.                   \qquad (3)
```

To see this, return to the quinary rows themselves and choose a basis $`R_i`$ of $`V`$ among them. If some $`R_i(y)\ne0\bmod p^2`$, it already gives two different sums upstairs by separating its positive and negative coefficients. Otherwise write $`pT=\sum_i a_iR_i`$ and round the coefficients as in (2). The residual polynomial has height $`O(\sqrt n)`$ because the original columns have height two. Its value at $`y`$ is $`pT(x)\ne0\bmod p^2`$, and its reduction at $`x`$ is zero. Projection onto the downstairs support is surjective, so this collision proves the strict inequality. Conversely, in the small-measure construction any difference of two digit words equal downstairs vanishes at $`\alpha`$ by the same norm estimate, hence also at the Hensel lift. The two support sizes are equal there. Allowing a wider digit range in (3) is essential to this proof of the forward implication. The result gives no constant-alphabet estimate for the discrepancy rounding.

At any fixed $`\epsilon>0`$ one can prove (1) and (3) at every sufficiently large prime for **all but at most $`p^\epsilon`$** eligible multipliers, with the length constant depending on $`\epsilon`$. Apply the existing count of surviving integral marked lifts before the constructions above. Eliminating the exceptional multipliers is precisely the uniform step required here. [The all-prime count](the-half-eigenspace-of-the-binary-subset-sum-link.md#a-gcd-test-and-the-unconditional-length-bound).

## Covering the whole cyclic group

The same rounding gives a direct test using $`C_p`$ alone. For all sufficiently large primes and all eligible multipliers, the following is also equivalent to Lehmer:

```math
                B_{n,q}(x;p)=\mathbb F_p,\qquad
                n=\lceil C_0\log p\rceil,\quad q=\lceil D_0\sqrt n\rceil . \qquad (4)
```

Indeed, as $`c`$ runs over the integers, $`cT(x)`$ runs over all residues. Rounding each $`cT`$ in the span of the quinary rows gives the same value at $`x`$ with coefficients in $`[-O(\sqrt n),O(\sqrt n)]`$. A common translation of the coefficient box makes the digits nonnegative and still gives the entire field.

Conversely, on the small-measure construction all these reductions come from integral words evaluated at the same fixed $`\alpha`$. At an embedding $`\sigma`$ every word lies in a real interval or complex disk of radius $`nq\max(1,|\sigma(\alpha)|^{n-1})`$. The Minkowski embedding of $`\mathbb Z[\alpha]`$ is a fixed lattice. Divide the product of these intervals and disks into real boxes of fixed sufficiently small side so that each contains at most one lattice point. Counting boxes gives $`O_\alpha((nq)^d M(P)^{n-1})=p^{C_0\log M(P)+o(1)}`$. Choose $`C_0\log M(P)<1`$. Then (4) fails on a positive-density set of primes. Each fixed $`\epsilon>0`$ permits (4) unconditionally for all but $`p^\epsilon`$ eligible multipliers at every sufficiently large prime, with $`C_0`$ depending on $`\epsilon`$. The digit allowance in (4) specifies the multiplicity of each individual power. [Published finite-field formulation](https://discreteanalysisjournal.com/article/8306-on-the-lehmer-conjecture-and-counting-in-finite-fields).

The construction of (1) also covers a larger finite ring. Let $`\mathfrak m=(p,X-z)\subset\mathbb Z[X]`$ and $`J=\mathbb Z[X]/\mathfrak m^2`$. In the coordinates $`t=X-z`$, its elements are $`a+bt`$ with $`a\bmod p^2`$, $`b\bmod p`$, and $`pt=t^2=0`$. Thus $`J`$ has $`p^3`$ elements. Since $`T(x)\ne0`$, $`T^2`$ is a unit in $`J`$. Every element of $`J`$ can therefore be represented by $`(a+bX)T^2`$ for integers $`a,b`$. It belongs, as an integer polynomial, to the rational span of the products of return rows and their shifts by $`X`$. Those generators have degree less than $`2n`$, height at most $`4n`$, and are zero in $`J`$. Rounding in a basis from these generators covers **every** target in $`J`$ using polynomials of degree less than $`2n`$ and height $`O(n^{3/2})`$. The target $`p`$ recovers (1). The equivalence also holds for this full-ring coverage condition because it implies (1).
