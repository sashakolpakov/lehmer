# The joint law of the binary modular unit across all positive heights

Let $`n=\lceil\log_2p\rceil`$ and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Let $`Y`$ count the ordinary subset sums of $`1,x,\ldots,x^{n-1}`$. Choose $`a`$ uniformly among the nonzero residues. At a real nome $`0<q<1`$ consider the centered path $`Z_{p,x}(q)`$ obtained from

~~~math
 \frac{1-q}{q\sqrt n}\sum_{j=0}^{n-1}\sum_{k\ge1}
                   \ln|1+q^k e^{2\pi i a x^j/p}|
~~~

by subtracting its expectation. This is the normalized logarithm of the word's Siegel unit at the interior height after dividing by its leading cusp value. It extends continuously to both endpoints. Define the continuous functions

~~~math
 A_m(q)=\frac{(-1)^{m-1}q^{m-1}}{m(1+q+\cdots+q^{m-1})}
 \quad (m\ge1),\qquad
 Z_*(q)=\frac1{\sqrt2}\sum_{m\ge1} A_m(q)G_m ,
~~~

where the $`G_m`$ are independent standard real Gaussians. Use the continuous extensions at $`q=0,1`$ and $`A_1=1`$. Thus $`Z_*`$ is an explicit random continuous function with covariance $`\frac12\sum_m A_m(q)A_m(s)`$. For laws on continuous paths let $`d_{\rm BL}`$ be the supremum of expectation differences in absolute value over real tests bounded by one and Lipschitz with constant one for the uniform norm.

**Theorem.** If $`(\ln Y)/n\to0`$, then $`Z_{p,x}`$ converges in law on the whole closed interval $`[0,1]`$ to $`Z_*`$. Thus a fixed positive distance from this law implies $`Y\ge e^{c n}`$ at every sufficiently large eligible prime, with $`c>0`$ depending only on the distance. There is an explicit instance: for all sufficiently large eligible primes,

~~~math
 d_{\rm BL}\big({\rm Law}(Z_{p,x}),{\rm Law}(Z_*)\big)
              \ge 3\cdot 2^{-300}
 \quad\Longrightarrow\quad Y>e^{n/55}.
 \tag{1}
~~~

A test may use the whole trajectory at the same frequency, including the maximum over heights. Near-independence of finitely many harmonics makes the same Gaussian law possible for fast multipliers too. The theorem does not assert a universal separation from the model. [Modular-unit identity and single-height estimates](the-variance-of-the-logarithmic-fourier-magnitudes-of-the-ordinary-word.md#a-positive-exponential-test-at-one-interior-height-of-the-modular-unit)

## A Gaussian comparison at all eligible multipliers

Set $`F_m(a)=n^{-1/2}\sum_{j=0}^{n-1}\cos(2\pi a m x^j/p)`$, centered by subtracting its nonzero-frequency mean. If $`p\mid m`$ the centered variable is zero. Otherwise the signed classes of the $`n`$ powers have multiplicity at most two. Additive orthogonality first on all residues, followed by conditioning on $`a\ne0`$, gives $`\|F_m\|_2\le\sqrt{p/(p-1)}`$. Expansion of the logarithms gives

~~~math
                Z_{p,x}(q)=\sum_{m\ge1} A_m(q)F_m(a).
~~~

Since $`1+q+\cdots+q^{m-1}\ge m q^{m-1}`$, the coefficients satisfy $`|A_m(q)|\le m^{-2}`$ simultaneously at every height. The expected uniform norm of the tail beyond $`K`$ is therefore at most $`\sqrt{p/(p-1)}/K`$. The same tail bound holds for the Gaussian process obtained by replacing the $`F_m`$ with centered jointly Gaussian variables having their actual covariance matrix. Both processes are continuous with the prescribed endpoint limits.

For each fixed $`K`$, the distance in law between the first $`K`$ centered harmonics and this Gaussian vector tends to zero uniformly over eligible multipliers. To recall the moment argument, take a real linear combination of the first $`K`$ harmonics and expand its powers into exponentials on all residues. For each fixed moment order $`r`$ and each list of nonzero coefficients $`|c_i|\le K`$, a minimal vanishing relation $`\sum_{i=1}^r c_i x^{j_i}=0`$ has $`O_{r,K}(n)`$ ordered exponent tuples. This is the short-interval lifting and unit-equation estimate at natural width; its constants are uniform over all eligible multipliers. Sets of tuples containing a minimal block of length at least three therefore contribute $`O_{r,K}(n^{\lfloor(r-1)/2\rfloor})`$ before the normalization, for fixed coefficients of the linear combination. Pair partitions contribute the Gaussian pair moments with the exact second moment. Tuples counted by two distinct pairings have an alternating cycle of length at least four in the union of the matchings. The choices on each connected cycle cost $`O_{r,K}(n)`$, since one exponent determines the others by the pair equations and distinctness of the original powers. Thus multiple counting costs $`O_{r,K}(n^{r/2-1})`$ for even $`r`$. Conditioning away the zero frequency changes each fixed normalized moment by $`O_{r,K}(n^{r/2}/p)`$, and centering changes its limit by zero. [All-prime moment bound with bounded coefficients](../2026-12-15/the-fluctuations-of-the-cusp-orders-for-a-cyclic-binary-word.md#all-prime-fluctuations)

Along any sequence extract a subsequence on which the finite covariance matrix converges. The moment computation and the Cramér–Wold theorem give the corresponding multivariate Gaussian limit, including singular covariance matrices. This proves the asserted uniform approximation by contradiction. The continuous linear map from these $`K`$ coordinates to paths transfers the finite-dimensional comparison to their finite sums. The two expected tail bounds then show, without any growth hypothesis, that the bounded-Lipschitz distance from the path to the Gaussian process with its actual covariance tends to zero uniformly.

## When the covariance is fixed

For $`K`$ fixed, if the unsigned frequencies $`m x^j`$ are all distinct up to sign across $`1\le m\le K`$, $`0\le j<n`$, then the all-residue covariance matrix is exactly $`I_K/2`$. Passing to centered nonzero frequencies changes each entry by $`O(n/p)`$. This condition holds along every sequence with $`(\ln Y)/n\to0`$: the inverse supplies a nontorsion algebraic unit $`\alpha`$ reducing to $`x`$, of degree $`d=o(n)`$ and log measure $`H=o(1)`$. A putative equality between different sites would give a nonzero integer norm divisible by $`p`$, bounded by $`(2K)^d e^{nH}<p`$. It is nonzero since a rational power value of a nontorsion algebraic unit cannot be a rational unit other than $`\pm1`$, and either of these would make it torsion. At the same site the frequency classes are distinct for $`p>2K`$. Sending $`K`$ to infinity gives convergence to $`Z_*`$. The positive exponential consequence follows by contradiction. [Measured degree and measure at the prime-field input](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width)

For (1), $`Y\le e^{n/55}`$ supplies $`d<n/316`$ and $`H<3/160`$. At $`K=2^{300}`$ we have $`(301\ln2)/316+3/160<\ln2`$, so the same norm argument works at this fixed cutoff for large $`p`$. The first $`K`$ harmonics have limiting covariance $`I_K/2`$ and converge jointly by the all-prime moment argument. Both tail bounds in expected uniform norm are at most $`(1+o(1))/K`$. Hence under this small-support assumption the upper limit of the distance is at most $`2/K`$. This proves (1). [Degree bound at the fixed exponent](ordinary-subset-growth-far-beyond-one-certified-score-width.md#the-degree-available-at-an-input-with-small-support)
