# Binary sum growth when a power hits a small rational

Let $`S_n(x)`$ be the residues of the $`2^n`$ binary words on $`1,x,\ldots,x^{n-1}`$ in the prime field $`\mathbb F_p`$. The rational numbers $`2`$ and $`-2`$ give a full-coverage result at every odd prime. More general rational targets give an estimate for the fraction of words having unique values, simultaneously for all qualifying multipliers on a set of primes of density one.

## Binary expansions in several coordinates

Suppose $`x^t=e`$ with $`e\in\{2,-2\}`$ and $`t\ge1`$. There is an absolute constant $`c`$ for which

```math
\begin{aligned}
 |S_n(x)|&=2^n &&\text{if }2^n\left(\frac{3}{4^{1/t}-1}\right)^{t/2}\lt p,
 \\ S_n(x)&=\mathbb F_p &&\text{if }n\ge\log_2p+\tfrac12t\log_2 t+ct .
\end{aligned}
```

In particular, if $`t\log(2t)=o(\log p)`$, every fixed $`\epsilon>0`$ gives complete injectivity below $`(1-\epsilon)\log_2p`$ and complete coverage above $`(1+\epsilon)\log_2p`$ for all sufficiently large $`p`$. The same conclusions hold when $`x^{-t}=e`$, since reversing a word multiplies its value at $`x^{-1}`$ by $`x^{n-1}`$.

**Injectivity.** Put $`P(T)=T^t-e`$. This polynomial is Eisenstein at two, and its roots have modulus $`2^{1/t}`$. A nonzero difference $`F`$ of binary words cannot vanish at a root of $`P`$. In the basis $`1,T,\ldots,T^{t-1}`$, each coordinate of its remainder is a signed sum of powers of $`e`$, and the largest power in any nonempty coordinate exceeds the sum of its predecessors in magnitude.

Write $`n=kt+r`$ with $`0\le r<t`$. The coefficients $`v_i`$ of the remainder have magnitude at most $`2^{k+1}`$ for $`i<r`$ and $`2^k`$ for $`r\le i<t`$. Orthogonality on the $`t`$ complex roots, followed by the geometric sum, gives

```math
 \frac1t\sum_{P(z)=0}|F(z)|^2
   =\sum_{i=0}^{t-1}4^{i/t}|v_i|^2
   \le 2^{2n/t}\frac{3}{4^{1/t}-1}.
```

The product of the $`|F(z)|`$ is the absolute value of a nonzero integral resultant. It is divisible by $`p`$ at a modular collision. The arithmetic-geometric mean inequality gives the first claim.

**Coverage.** Write $`W=\mathbb Z[T]/(P)`$ in power-basis coordinates. The kernel $`\Lambda`$ of evaluation at $`x`$ has index $`p`$ in $`W`$. Set $`a=\lfloor p^{1/t}\rfloor`$. The $`(a+1)^t>p`$ vectors with coordinates from zero to $`a`$ give a nonzero $`v\in\Lambda`$ of sup norm at most $`a`$ by subtraction. The shifts $`v,Tv,\ldots,T^{t-1}v`$ lie in $`\Lambda`$ and have sup norm at most $`2a`$, since a coordinate wraps at most once. Multiplication by $`v`$ is invertible over the number field $`W\otimes\mathbb Q`$. The shifts therefore form a real basis.

Let $`B`$ be the matrix of these columns. For any integral representative $`w`$ of a residue, rounding the coordinates of $`B^{-1}w`$ to nearest integers gives another representative $`w-Bz`$ of sup norm at most $`ta`$. Thus a box with integer side cardinality $`2ta+1`$ covers the field. With $`n=kt`$, grouping a binary word by exponent modulo $`t`$ gives independently in every coordinate an interval of $`2^k`$ consecutive integers. For $`e=-2`$ this follows by adding a last digit of weight $`(-2)^{k-1}`$ to the preceding interval of length $`2^{k-1}`$. Translating a box preserves full coverage. This already gives the elementary upper cutoff $`\log_2p+t\log_2(6t)`$.

To sharpen the error to the stated one, apply Spencer's real matrix discrepancy estimate to $`B/(2a)`$. Every submatrix formed by taking a subset of columns has a signing of sup norm $`O(\sqrt t)`$, by padding with zero columns to a square. The same bound rounds any fractional vector to a zero-one vector. For a dyadic input repeatedly round the odd entries of its numerator up or down using such a signing, from the least significant bit upwards. The errors sum to at most $`O(\sqrt t)\sum_{i\ge1}2^{-i}`$. Approximation gives the general case. Apply this to the fractional parts of $`B^{-1}w`$. The resulting $`w-Bz`$ has sup norm $`O(a\sqrt t)`$, so taking $`k=\lceil\log_2(O(1)a\sqrt t)\rceil`$ with a sufficiently large absolute constant proves coverage. [Spencer's theorem in real matrix form](https://courses.cs.washington.edu/courses/cse525/25sp/525-lecture-12.pdf#page=1) · [Lovett and Meka, *Constructive discrepancy minimization by walking on the edges*](https://doi.org/10.1137/130929400).

## Counting collisions at rational targets

Fix $`C>0`$, $`\tau,\beta\ge0`$, and a constant $`H_0\ge2`$. Take $`n=\lceil C\log p\rceil`$, with natural logarithms. Consider all $`x\in\mathbb F_p^\times`$ satisfying

```math
 x^t=b/a,\qquad 1\le t\le H_0p^\tau,\qquad
 0<|a|,|b|\le H_0p^\beta,\qquad p\nmid ab .
```

For $`b/a=\pm1`$, also require $`\mathop{\mathrm{ord}}_p(x)\ge(\log_2p)^2`$. Outside a set of primes of density zero, simultaneously for all these $`x`$, the following statements hold with any fixed exponents satisfying the indicated strict inequalities.

- If $`\delta<\min(C\log 2,1-2\beta-2\tau)`$, then $`|S_n(x)|>p^\delta`$.
- If $`\eta>0`$ and $`C\log 2+2\beta+2\tau+\eta<1`$, then the fraction of binary words that share their value with another word is at most $`p^{-\eta}`$.

To prove this, work on $`X<p\le2X`$ and fix one of the $`O_C(1)`$ possible lengths. Draw two independent uniform binary words and condition their difference $`F`$ to be nonzero. After trimming initial zeros and changing sign, the resulting polynomial is monic with constant term of absolute value one. For $`b/a\ne\pm1`$ use this polynomial as $`G`$. For $`b/a=\pm1`$ divide out all its cyclotomic factors with multiplicity. A deleted factor $`\Phi_m`$ has $`\varphi(m)<n`$ and hence $`m\ll n^{3/2}`$ by $`\varphi(m)\gg m^{2/3}`$. A reduced root of that factor has order dividing $`m`$. The order hypothesis ensures that $`F(x)=0`$ still implies $`G(x)=0`$. In both cases $`G`$ is a monic unit polynomial or the constant one, and $`M(G)\le\sqrt n`$ by the Euclidean norm bound on the signed coefficients of $`F`$.

For any admissible triple, $`G`$ and $`aT^t-b`$ have nonzero resultant. A nonzero rational power value of an algebraic unit can only be a rational unit, and the torsion roots have been removed for those two targets. The product over the roots of $`G`$ gives

```math
 \log|\mathop{\mathrm{Res}}(G,aT^t-b)|
    \le n\log(|a|+|b|)+\tfrac12 t\log n .
```

Each distinct common root in a prime field accounts for a factor of $`p`$ in this resultant, even for several roots at the same prime. Indeed multiplication by $`aT^t-b`$ on $`\mathbb Z[T]/(G)`$ has this determinant up to sign, and the distinct common roots give independent evaluation functionals in its left kernel modulo $`p`$. Sum over all triples and divide by $`\log X`$. For each realized nonzero $`F`$, there are at most $`X^{2\beta+2\tau+o(1)}`$ pairs $`(p,x)`$ under consideration at which it vanishes. Averaging gives the same bound for the sum of the conditional collision probabilities $`c_{p,x}`$. [Related averaged resultant bound for general multipliers](an-averaged-resultant-bound-for-full-length-prime-field-collisions.md).

A support of size at most $`p^\delta`$ gives $`c_{p,x}\ge(p^{-\delta}-2^{-n})/(1-2^{-n})`$ by Cauchy–Schwarz. The exceptional pairs for the first assertion thus number at most $`X^{\delta+2\beta+2\tau+o(1)}`$. For the second assertion each word in a fiber of size at least two has at least one other word with the same value. Its fraction among all words is at most $`2^n c_{p,x}`$. The dyad therefore has at most $`X^{C\log 2+2\beta+2\tau+\eta+o(1)}`$ exceptional pairs. Both exponents are below one under the respective hypotheses, giving relative prime density zero.

For example, with the fixed target $`2`$ and $`t\le p^{1/4}`$, every $`x`$ satisfying $`x^t=2`$ has more than $`p^\delta`$ binary sums for every fixed $`\delta<\min(C\log2,1/2)`$ on a density-one set of primes (for each such $`\delta`$). The same bound holds for every eligible multiplier of order at most $`p^{1/4}`$ by taking target one. The unsolved logarithmic count also includes high-order multipliers whose powers avoid these rational targets. [Finite-field counting criterion](binary-sums-at-power-preimages-of-a-fixed-unit.md).

## Powers hitting an algebraic unit of fixed degree

Let $`P`$ be a fixed monic unit polynomial of degree $`d`$ with $`P(T^t)`$ irreducible over $`\mathbb Q`$ for each exponent considered. At any root $`x`$ modulo $`p`$ of any $`P(T^t)`$ with $`n/d\le t\le H_0p^\tau`$, both preceding collision conclusions hold with $`\beta=0`$, without an order condition. Indeed $`dt\ge n`$ means that no nonzero signed difference of length $`n`$ can share a characteristic-zero root with $`P(T^t)`$. Its resultant has log absolute value at most $`dt\log n+n\log M(P)`$, by evaluating the difference on all roots of $`P(T^t)`$ and using $`M(P(T^t))=M(P)`$. Summing up to $`H_0(2X)^\tau`$ costs $`X^{2\tau+o(1)}`$ as before.

In particular take fixed $`\delta<\min(C\log2,1-2\tau)`$. Among such power preimages with $`t\le H_0p^\tau`$, a multiplier with at most $`p^\delta`$ sums must have $`t<n/d`$ outside a density-zero set of primes. This locates where the previously constructed examples with exponents proportional to $`\log p`$ can occur for each fixed source. The source can still vary. [Binary sums at power preimages and the irreducibility condition](binary-sums-at-power-preimages-of-a-fixed-unit.md).
