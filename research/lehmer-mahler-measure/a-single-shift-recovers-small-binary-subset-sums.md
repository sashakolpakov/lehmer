# A single shift recovers small binary subset sums

Fix $`C>0`$, let $`n=\lceil C\log p\rceil`$ for an odd prime $`p`$, and take $`x\in\mathbb F_{p^2}\setminus\mathbb F_p`$ with $`x^{p+1}=1`$. Set $`z=x+x^{-1}`$. Define $`C_0(z)=2`$, $`C_1(z)=z`$, and $`C_{j+2}(z)=zC_{j+1}(z)-C_j(z)`$. For an integer $`a\ge0`$ write

```math
 A_n(x)=\left\{\sum_{i=0}^{n-1}e_i x^i:e_i\in\{0,1\}\right\},\qquad
 T_{n,a}(z)=\left\{\sum_{i=0}^{n-1}e_i C_{a+i}(z):e_i\in\{0,1\}\right\}.
```

Put $`c=\log_2 3`$. Assume $`2\delta<C\log 2`$ and $`(2+c)\delta<1`$, with $`\delta>0`$. **At a density-one set of primes, take the single prescribed shift $`a=n^2`$. Simultaneously for every $`x`$ whose order $`r`$ satisfies $`\varphi(r)\ge n`$,**

```math
       |T_{n,n^2}(z)|\le p^\delta
         \quad\Longleftrightarrow\quad |A_n(x)|\le p^\delta .
```

Whenever either inequality holds, two binary words have the same scalar sum exactly when they have the same ordinary sum. In particular the two support sizes and every word multiplicity agree. There are at most $`X^{(2+c)\delta+o(1)}`$ exceptional primes in $`(X,2X]`$. The order condition includes the long periods $`r>\sqrt p`$ in the logarithmic exception criterion. At the prescribed shift $`a=n^3`$ the same result has an elementary proof.

## Why a late shift separates distinct values

For a nontorsion algebraic unit $`\alpha`$ of degree $`d\le n`$ and a signed polynomial $`D`$ of degree less than $`n`$ with $`D(\alpha)\ne0`$, consider the algebraic integer

```math
 E_{a,D}=\alpha^aD(\alpha)+\alpha^{-a}D(\alpha^{-1}).
```

If it vanishes, $`D(\alpha^{-1})`$ is nonzero and $`\alpha^{2a}=-D(\alpha^{-1})/D(\alpha)`$. At each embedding the polynomial has absolute value at most $`n\max(1,|\alpha|)^{n-1}`$, with the analogous bound at $`\alpha^{-1}`$. The absolute logarithmic height therefore gives

```math
          2a h(\alpha)\le 2(n-1)h(\alpha)+2\log n .
```

Dobrowolski's theorem and the positive lower bound in bounded degree give $`h(\alpha)\gg 1/(n\log^3(3n))`$. Thus $`E_{a,D}\ne0`$ for every $`a\ge n^2`$ once $`n`$ is large, uniformly over all the units and signed differences here. Writing $`P`$ for the minimal polynomial and $`H=\log M(P)`$, the same embedding bounds give

```math
 \log\big|N_{\mathbb Q(\alpha)/\mathbb Q}E_{a,D}\big|
       \le d\log(2n)+2(a+n)H .
```

Indeed the product of $`\max(|\alpha|,|\alpha|^{-1})`$ over all embeddings is $`e^{2H}`$, since $`\alpha`$ is a unit. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

For the elementary version we only need units satisfying a nonzero signed relation $`F(\alpha)=0`$ of degree less than $`n`$. For a sufficiently large fixed $`B`$, there are more than $`n`$ primes $`q`$ between $`2n`$ and $`Bn\log n`$ for large $`n`$, by Chebyshev's prime-counting bounds. The powers $`\alpha^q`$ are distinct, so at least one satisfies $`F(\alpha^q)\ne0`$. But $`F(\alpha^q)\equiv F(\alpha)^q=0\bmod q`$ in the ring of integers. Taking norms and using the coefficient bound gives

```math
       q^d\le |N F(\alpha^q)|
          \le n^d\exp(q(n-1)d h(\alpha)).
```

Consequently $`h(\alpha)\gg1/(n^2\log n)`$, which makes the displayed collision inequality impossible for $`a=n^3`$ once $`n`$ is large. The number of prime divisors charged below still has the same exponent with this choice.

## Counting primes where a collision survives

Work in $`X<p\le2X`$ at one of the $`O_C(1)`$ possible widths $`n`$. Set $`V=(2X)^\delta`$ and $`U=2V^2`$. The scalar map is $`\pi_a(v)=x^av+x^{-a}v^p`$. The two maps $`\pi_a,\pi_{a+1}`$ are independent over $`\mathbb F_p`$, by nondegeneracy of the trace pairing and $`x\notin\mathbb F_p`$. The two scalar windows share $`n-1`$ entries, so $`|T_{n,a+1}|\le2|T_{n,a}|`$. Hence $`|A_n(x)|\le2|T_{n,a}(z)|^2`$. If either support is at most $`p^\delta`$, then $`|A_n(x)|\le U`$.

Choose two independent uniform binary words of width $`n`$ and subtract their polynomials to obtain $`F`$. For any $`x`$ with $`|A_n(x)|\le U`$, Cauchy–Schwarz gives

```math
        \Pr(F\ne0,\ F(x)=0)\ge 1/U-2^{-n}\ge 1/(2U)
```

for large $`X`$, since $`2\delta<C\log2`$. Fix a nonzero draw. Remove initial powers of the variable and normalize the leading sign. The resulting polynomial is monic with constant term of magnitude one and has at most $`n`$ irreducible factors. Each factor $`P`$ has degree less than $`n`$ and $`\log M(P)\le\frac12\log n`$ by the coefficient square-norm bound. A cyclotomic factor $`\Phi_t`$ cannot vanish at a tested $`x`$, since $`r\mid t`$ would give $`\varphi(r)\le\varphi(t)<n`$.

For each remaining factor fix a root $`\alpha`$. Take the first prefix $`j\le n`$ with $`|A_j(\alpha)|>V`$, or take $`j=n`$ if there is none. In both cases $`|A_j(\alpha)|\le2V`$. The signed difference set is a translate of $`A_j(\alpha)+A_j(\alpha)`$, so it has at most $`(2V)^c`$ elements by the binary-to-ternary alphabet inequality. Choose one signed representative $`D`$ of each nonzero difference. For $`a=n^2`$, each norm above is a nonzero integer with logarithm $`O(n^2\log(2n))`$. The primes dividing these norms, over all factors of this one draw, number at most $`V^c(\log X)^{O(1)}`$. [Digit-alphabet inequality](sharp-comparison-of-digit-alphabets-for-subset-sums.md#counting-the-larger-words)

Outside those primes, at every reduction $`\alpha\mapsto x`$ of a factor, distinct ordinary native prefix values have distinct shifted scalar reductions. Indeed reduction sends $`E_{a,D}`$ to $`\pi_a(D(x))`$. All signed representatives of the same native difference agree at $`x`$ and hence, by Frobenius, at $`x^{-1}`$. A reduction with $`E_{a,D}=0`$ in the residue field would force $`p`$ to divide its norm. These facts also show that equal native values give equal modular sums and equal scalar sums.

If the prefix crosses $`V`$, its shifted scalar support and ordinary modular support both exceed $`V`$. Neither full window can then be small. If the prefix never crosses, its width is $`n`$ and the projection is injective on the whole ordinary modular support. Thus a prime failing the assertion with witness $`x`$ must occur on the norm list of every nonzero draw satisfying $`F(x)=0`$. Fix one such witness per failing prime. Taking expectations over the draw, the collision probability bound shows that the number of failing primes at this width is at most

```math
       2U V^c(\log X)^{O(1)}=X^{(2+c)\delta+o(1)} .
```

Summing over the widths proves the assertion. The argument also gives simultaneous recovery for every integer shift $`n^2\le a\le p^\lambda`$ on a density-one set, whenever $`(2+c)\delta+2\lambda<1`$ and $`\lambda>0`$. Summing the norm bound over these shifts costs $`X^{2\lambda+o(1)}`$ for each difference.

## The remaining count

Fix any nonnegative $`\eta(p)\to0`$. At primes where the theorem holds, counting the long-period parameters $`z`$ with $`r>p^{1/2+\eta(p)}`$ and $`|T_{n,n^2}(z)|\le p^\delta`$ counts exactly those with small ordinary support. If Lehmer fails, the power-preimage construction produces more than $`L\log p`$ distinct such parameters on a positive proportion of every sufficiently large dyadic prime interval, for every fixed $`C,\delta,L>0`$. It bounds the ordinary support itself, so the constructed parameters have small scalar support at every shift. Under Lehmer, for each fixed $`C>0`$ a sufficiently small positive $`\delta`$ gives no long-period exceptions at large primes. Thus an $`O(\log p)`$ upper count on a density-one set at one fixed positive exponent in the stated range would settle the conjecture. [Long-period construction](many-long-period-parameters-in-the-nonsplit-trace-test.md) · [Every-prime nonsplit criterion](testing-lehmer-on-the-nonsplit-norm-one-tori.md)

For small fixed $`\delta/C`$, the current unconditional upper exponent on these density-one primes is $`\delta^2/[8C(\log(C/\delta)-K_0)]`$ for an absolute $`K_0`$. Indeed ordinary support at most $`p^\delta`$ makes every phase small, and a long period supplies at least $`4p^\delta`$ phases. This upper exponent is positive at every fixed admissible $`\delta`$. [Counting parameters with many small phases](counting-small-nonsplit-trace-supports-at-every-prime.md#parameters-with-many-small-starting-phases)
