# How many rational circle maps can have a short collision at one slow multiplier?

For a primitive integer pair $`(a,b)`$ up to common sign, with $`a^2\ne b^2`$, put $`R(a,b)=\max(|a|,|b|)`$ and

~~~math
                    F_{a,b}(T)=\frac{aT+b}{bT+a}.
~~~

These fractional linear maps carry the complex unit circle to itself. Their determinants $`a^2-b^2`$ are unrestricted.

**Theorem.** Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d\ge3`$ and log Mahler measure $`H\le B`$. For every real $`R\ge1`$,

~~~math
 \#\{(a:b):R\le R(a,b)<2R,\ F_{a,b}(\alpha)
                  \text{ is an algebraic unit}\}
       \ \ll_B\ \sqrt{d\log(2d)}.                                      \tag{1}
~~~

Over **all** heights together the number is at most $`\exp(O_B(\sqrt{d\log(2d)}))`$. In particular these bounds apply to every large-degree winner of the powered-coefficient scores, with an absolute $`B`$ by comparison to the degree-ten benchmark. They also apply whenever any unit multiple of the displayed value satisfies a signed binary polynomial relation. Indeed a nonzero root of such a relation is a unit after removing initial zero coefficients and normalizing the sign. [Score comparison for all winners](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

## A common divisor for every rational slope

Work in the integer ring of $`\mathbb Q(\alpha)`$. If the ratio is a unit, the two principal ideals $`(a\alpha+b)`$ and $`(b\alpha+a)`$ agree. The ideal contains $`a(\alpha^2-1)`$ and $`b(\alpha^2-1)`$, by multiplying one linear form by $`\alpha`$ and subtracting the other. Primitivity then gives

~~~math
          |N(a\alpha+b)|\ \mid\ M,\qquad M=|N(\alpha^2-1)|>0 .          \tag{2}
~~~

In particular $`M\le 2^d e^{2H}`$. The stronger estimate $`\log M\ll_B\sqrt{d\log(2d)}`$ follows by applying the Vandermonde bound to $`1,\alpha^2,\ldots,\alpha^{2(K-1)}`$. At any complex number $`z`$ the absolute value of $`\prod_{i=1}^{K-1}(1-z^i)^{K-i}`$ is at most $`K^{K/2}\max(1,|z|)^{K(K^2-1)/6}`$. On the circle this follows by Hadamard on the Vandermonde matrix, and off it by the maximum principle and reversal. Since $`\alpha^2-1`$ divides every $`\alpha^{2i}-1`$, multiplication over the embeddings and division by $`K(K-1)/2`$ gives

~~~math
              \log M\le \frac{d\log K}{K-1}+\frac{2(K+1)}3H.
~~~

Take $`K=\lceil\sqrt{d\log(2d)}\rceil`$. The homogeneous binary form $`N(A\alpha+B')`$ is integral, irreducible of degree $`d`$, and primitive (the coefficient of $`(B')^d`$ is one). The Bombieri–Schmidt bound gives $`O(d^{1+\omega(m)})`$ primitive solutions at each nonzero signed value of absolute size $`m`$. By (2) their total is $`O(\tau(M)d^{1+\omega(M)})`$. Here $`\omega(M)\ll \log(2M)/\log\log(4M)`$ by the factorial bound and $`\tau(M)\le M`$. If $`\log M\le d^{1/4}`$ the crude bound $`\omega(M)\ll\log(2M)`$ suffices; for larger $`\log M`$ the denominator $`\log\log(4M)`$ is comparable to $`\log(2d)`$. This proves the bound over all heights. [Bombieri and Schmidt, On Thue’s equation](https://doi.org/10.1007/BF01405092) · [Evertse, Győry and Stewart, §2](https://uwaterloo.ca/pure-mathematics/sites/default/files/uploads/documents/mahlers-dio-final1.pdf#page=10)

## Counting the nearby conjugates in one height interval

Write $`z_i`$ for the conjugates, $`\theta_i`$ for their arguments, and $`w_i=\min(|z_i|,|z_i|^{-1})e^{i\theta_i}`$. For $`r=1-1/d`$ one has

~~~math
       \sum_{k\ge1}\frac{r^k}{k}\left|\sum_i w_i^k\right|^2
                       \le d\log d+O_B(d).                              \tag{3}
~~~

Indeed $`|z_i-z_j|/(\max(1,|z_i|)\max(1,|z_j|))\le |1-w_i\overline{w_j}|`$. For radii on opposite sides of one this is equality in absolute value. For radii on the same side it follows from $`|u-v|\le|1-u\bar v|`$ in the disk. The discriminant is a nonzero integer. Hence the total over ordered unequal pairs of $`-\log|1-w_i\overline{w_j}|`$ is at most $`2(d-1)H`$. Damping at $`r`$ adds at most $`\log(2/(1+r))`$ per pair, since $`|1-z|/|1-rz|\le 2/(1+r)`$ on the disk. Each diagonal term is at most $`\log d`$. Expanding the logarithms proves (3).

Put $`Z_k=\sum_i e^{ik\theta_i}`$. Then $`|Z_k-\sum_i w_i^k|\le2kH`$, by $`\sum_i|\log|z_i||=2H`$. For $`K=\lfloor\sqrt d\rfloor`$ the Fejér kernel of order $`K`$ is nonnegative and at least $`cK`$ on $`[-1/K,1/K]`$. At any center, the number of angles in this arc is at most

~~~math
 C\left(\frac dK+\frac1K\sum_{1\le k\lt K}|Z_k|\right)
 \ \ll_B\ \sqrt{d\log(2d)} .
~~~

For the last inequality apply Cauchy–Schwarz to (3) and use $`\sum_{k<K}kr^{-k}=O(K^2)`$. The error from replacing the damped points by their phases contributes $`O(KH)`$. Also, along any sequence $`d\to\infty`$ at bounded $`H`$, the empirical angles converge to uniform measure: (3) gives $`Z_k/d\to0`$ for each fixed $`k`$, so trigonometric polynomial approximation applies. This last statement holds uniformly over the stated degree and measure class.

Swap $`a,b`$ if necessary, at a cost of at most two, since this inverts the unit. Now $`|a|\ge R`$ and $`t=-b/a\in[-1,1]`$. For all sufficiently large $`d`$ at least $`4d/5`$ conjugates have $`|\mathop{\mathrm{Im}} z_i|>c_B`$ for a fixed $`0<c_B<1`$. Indeed $`|z_i|\ge e^{-B}`$, and the two angular neighborhoods of the real axis with $`|\sin\theta|\le e^B c_B`$ can be taken to have total normalized length below $`1/5`$. If every $`|z_i-t|\ge R^{-3}`$, then $`|N(a\alpha+b)|\ge R^d c_B^d R^{-3d/5}`$, contradicting (2) for $`R`$ larger than a constant depending only on $`B`$. Thus each such $`t`$ lies within $`R^{-3}`$ of a conjugate. Distinct reduced fractions in this shell have distance at least $`1/(4R^2)`$, so a conjugate serves at most one when $`R>8`$.

For $`R\ge d^{1/6}`$ the matching conjugates have arguments within $`O_B(d^{-1/2})`$ of zero or $`\pi`$, using again $`|z_i|\ge e^{-B}`$. The Fejér estimate bounds their number by $`O_B(\sqrt{d\log(2d)})`$. For $`R<d^{1/6}`$ there are $`O(R^2)=O(d^{1/3})`$ possible slopes. Bounded heights require only the same trivial count, and bounded degrees are covered by the bound over all heights. This proves (1).

## Growth of ordinary subset sums at the original prime

For prime $`p`$ let $`n=\lceil\log_2p\rceil`$ and $`Y_n(x)`$ count ordinary subset sums of the first $`n`$ powers. Let $`K_p(y)`$ be the reciprocal probability that two independent fair binary sums on these $`n`$ powers of $`y`$ agree. Fix $`\rho,\kappa\ge0`$ and $`\gamma>0`$ with $`2\rho+2\kappa+\gamma<1`$. When $`\rho=0`$ one may use any prescribed $`p^{o(1)}`$ coefficient ceiling, and likewise for $`\kappa`$ and the shift ceiling.

On a set of primes of relative density one, simultaneously for every $`x`$ of order at least $`n`$ with $`Y_n(x)\le e^{n/55}`$, the following assertion holds. In **every** height interval $`[R,2R)`$ among slopes of height at most $`p^\rho`$, at most $`C\sqrt{n\log(2n)}`$ slopes have any integer $`k`$ with $`|k|\le p^\kappa`$ for which

~~~math
                  K_p\big(x^k F_{a,b}(x)\big)\ \le\ p^\gamma .
~~~

Only nonzero defined images are counted. Thus more than this many slopes with such a deficit in one shell forces $`Y_n(x)>e^{n/55}`$ at the original multiplier. For example one may use slopes of height between $`n`$ and $`2n`$, shifts up to $`n^2`$, and any fixed $`\gamma<1`$. The number of possible slopes then has order $`n^2`$. This result leaves open the unconditional supply of slopes with a deficit.

To prove the claim, the fixed-scale inverse gives a unit $`\alpha`$ reducing to each such $`x`$, with $`H<3/160`$ and $`d=O(n)`$. In particular $`d\ge3`$ since a quadratic nontorsion unit has measure at least the golden ratio. Across a prime dyad $`X=2^{n-1}<p<2X`$ there are $`X^{o(1)}`$ possible minimal polynomials by the bounded-measure polynomial census. For each polynomial fix one root. Whether $`F_{a,b}(\alpha)`$ is a unit is independent of that choice. [Fixed-scale inverse](short-subset-sums-on-a-multiplicative-coset-at-the-original-prime.md#comparing-two-hits-by-their-centers) · [Bounded-measure census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

If $`F_{a,b}(\alpha)`$ is not a unit, neither is $`\alpha^k F_{a,b}(\alpha)`$. For the difference $`W`$ of any two unequal binary words of length $`n`$, the algebraic integer

~~~math
         (b\alpha+a)^{n-1} W\big(\alpha^k F_{a,b}(\alpha)\big)
~~~

is therefore nonzero. At every prime of the dyad where the two words agree at a defined image of a reduction, its norm is divisible by $`p`$. The log absolute norm is at most $`d\log n+(n-1)d\log(2R(a,b))+(n-1)(|k|+1)H`$, by factoring out the largest local modulus of numerator and denominator and using the unit property for negative shifts. Hence the number of primes is at most $`X^{\kappa+o(1)}`$. This estimate is uniform in the two words, so averaging it with their fair probabilities gives the same bound for the sum over primes of the excess collision probability above $`2^{-n}`$, even if one takes the maximum over defined reductions at each prime. Indeed that maximum is bounded by the sum over word pairs of the probabilities times the indicator of norm divisibility.

There are $`X^{2\rho+o(1)}`$ slope choices and $`X^{\kappa+o(1)}`$ shifts for each source. Choose $`\gamma'`$ strictly between $`\gamma`$ and $`1-2\rho-2\kappa`$. All tuples with nonunit native image together therefore cost at most $`X^{2\rho+2\kappa+\gamma'+o(1)}`$ discarded primes on requiring excess probability at most $`X^{-\gamma'}`$. This is $`o(X/\log X)`$ and gives $`K_p>p^\gamma`$ for all large retained primes. Only native unit slopes can now show the required deficit, and (1) bounds them simultaneously in every height interval. The same argument gives the smaller bound $`C\sqrt{d\log(2d)}`$ when a source degree is known.
