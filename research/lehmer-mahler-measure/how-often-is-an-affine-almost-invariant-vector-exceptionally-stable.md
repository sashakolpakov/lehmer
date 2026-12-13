# How often is an affine almost-invariant vector exceptionally stable?

For the translation $`T:z\mapsto z+1`$ and dilation $`U:z\mapsto xz`$ of $`\mathbb F_p`$, let $`\kappa(p,x)`$ be their relative Kazhdan constant on the complement of the translation-invariant vectors. Put $`s=(\log p)/\log\log p`$. At every sufficiently large prime, **all but at most $`p^\epsilon`$ multipliers**, for any fixed $`\epsilon>0`$, satisfy

```math
                  c_\epsilon/s\le\kappa(p,x)\le(\pi+o(1))/s .
```

In particular, for every fixed $`A>0`$ the number of multipliers satisfying $`\kappa(p,x)\le A/\log p`$ is $`p^{o(1)}`$ in the sense of an upper bound. This allows an exceptional multiplier at every prime. Lehmer requires a lower bound on the least displacement over all high-order multipliers. [Definitions and the uniform criterion](the-relative-kazhdan-constant-of-translation-and-one-dilation.md).

More precisely, fix $`a>4`$. Outside a set of size at most $`p^{F(a)+o(1)}`$,

```math
           s\,\kappa(p,x)\ge\frac{\pi-o(1)}{a},\qquad
           F(a)=\frac{a-2-\sqrt{a(a-4)}}4 .
```

Here $`F(a)\to0`$ as $`a\to\infty`$. The upper estimate holds for **every** multiplier. Indeed take $`m=\lfloor s\rfloor`$ and $`l=\min(m,\mathrm{ord}_p(x))`$. There is a nonzero $`\xi`$ with $`\max_{j<l}\|\xi x^j/p\|_{\mathbb R/\mathbb Z}\ll p^{-1/l}`$ by pigeonholing the $`p`$ multiples of the length-$`l`$ power vector into boxes, with $`\lfloor p^{1/l}/2\rfloor`$ intervals on each axis. The translation displacement on all these characters is $`O(1/\log p)=o(1/s)`$. If these characters fill the orbit, take constant coefficients there. Otherwise use the normalized Dirichlet sine vector on the $`m`$ consecutive sites. Its dilation displacement is $`2\sin(\pi/(2(m+1)))`$. [Fourier interval construction](gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#relative-displacement-in-the-affine-group).

## A short interval with small phases gives an integer recurrence

Set $`n=\lfloor as\rfloor`$, $`\Delta=(\log n)/n`$ and $`B=\lfloor \sqrt n/(\log n)^2\rfloor`$. Let $`r_0`$ be the least integer with $`(B+1)^{r_0+1}>2p`$, so $`r_0=(2+o(1))s`$. Suppose some nonzero Fourier orbit contains an interval on which the centered lifts $`z_j=[\xi x^j]_p`$ satisfy

```math
                        S=\sum_{0\le j\lt n}(z_j/p)^2\le\Delta .
```

Independently sample $`r_0+1`$ coefficients uniformly in $`\{0,\ldots,B\}`$, calling the result $`b=(b_i)_i`$. Extend $`z`$ by zero off the interval. For any $`-r_0\le j<n`$ the random variable $`\sum_i b_i z_{i+j}/p`$ differs from its mean by at least $`1/3`$ with probability at most $`2\exp(-2/(9B^2 S))`$ by Hoeffding's inequality. Summing over the starts gives $`o(1)`$ since $`B^2\Delta\le(\log n)^{-3}`$. More than $`p`$ coefficient vectors meet every constraint. Two of them have the same evaluation at $`x`$. Their difference defines a nonzero polynomial $`Q`$, which vanishes modulo $`p`$ at $`x`$, and all the shifted, zero-padded scalar products with $`z`$ have magnitude smaller than $`2p/3`$.

Remove the initial zero coefficients of $`Q`$. Whenever its nonzero support lies in the original interval, the scalar product is divisible by $`p`$ and therefore zero. Including negative starts in the concentration estimate ensured that the trimmed polynomial is an exact recurrence on the entire interval. Since $`n>2r_0`$ for large $`p`$, it extends the sequence over $`\mathbb Q`$. The primitive minimal recurrence $`D`$ has degree $`1\le r\le r_0`$, nonzero constant coefficient and $`D(x)=0\bmod p`$. The two shifted Hankel matrices give

```math
                M(D)^{n-2r+1}\le p(2\sqrt S)^r.                       \tag{1}
```

The factor on the right accounts for the Euclidean norms of the columns on the unit circle. [Determinant and content of the pencil](the-relative-kazhdan-constant-of-translation-and-one-dilation.md#long-intervals-with-small-translation-displacement).

## Counting the possible multipliers

Write $`t=r/s`$, so $`0\le t\le2+o(1)`$. Since $`\log(4\Delta)=-(1+o(1))\log\log p`$, (1) yields uniformly in $`r`$

```math
          \frac{r\log M(D)}{\log p}
             \le\frac{t(1-t/2)}{a-2t}+o(1).                           \tag{2}
```

For each degree use the upper bound for $`\log M(D)`$ in (1), with $`S=\Delta`$, where a negative upper bound rules out that degree. Dubickas and Konyagin's inequality (5) bounds the number of integer polynomials of degree $`r`$ with positive leading coefficient, nonzero constant coefficient and measure at most $`T\ge1`$ by $`T^{(1+\eta)r}\exp(4\sqrt r)`$ for every fixed $`\eta>0`$ and all sufficiently large $`r`$. For the finitely many smaller degrees, (1) gives $`T\le\exp(O_a(\log\log p))`$ and the elementary coefficient bound gives $`p^{o(1)}`$ possibilities. A primitive polynomial remains nonzero modulo every prime and has at most $`r`$ distinct roots there. Summing over $`r`$ and letting $`\eta\downarrow0`$ bounds the number of multipliers supporting such a window by $`p^{F(a)+o(1)}`$. Indeed the maximum in (2) over $`[0,2]`$ is attained at $`t=(a-\sqrt{a(a-4)})/2`$ and equals $`F(a)`$. [Dubickas and Konyagin, inequality (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4).

Also discard the $`O(n^2)`$ multipliers of order less than $`n`$. For each remaining multiplier, every interval of length $`n`$ on every nonzero Fourier orbit has total potential $`\sum_j|e^{2\pi i \xi x^j/p}-1|^2\ge16\Delta`$. Since $`n\Delta\to\infty`$, the selected-site interpolation argument with cells of length comparable to $`n(n\Delta)^{-1/3}`$ gives dilation displacement at least $`(\pi-o(1))/n`$ for every unit vector whose two displacements are $`O(1/n)`$. The universal sine upper bound justifies this restriction when taking the infimum at fixed $`a`$. This proves the assertion. [Interpolation proof](the-relative-kazhdan-constant-of-translation-and-one-dilation.md#uniform-asymptotics-in-growing-degree).

The symmetric four-operation Schreier gap has order $`(\log\log p/\log p)^2`$ outside the same exceptions. On each Fourier orbit taking component norms gives the permutation representation with no larger displacement for either generator. Consequently the infimum defining the relative constant can be taken there. The sum of the squared displacements is between their squared maximum and twice that value, and the Laplacian form is one quarter of this sum.

## A fixed displacement cutoff can contain arbitrarily many multipliers

Fix a nontorsion algebraic unit with minimal polynomial $`P`$ and suppose $`A>\pi\log M(P)`$. For every prescribed $`N`$, a positive density of primes have **at least $`N`$ distinct multipliers of order at least $`(\log_2p)^2`$** with $`\kappa(p,x)\le A/\log p`$. Take a fixed $`k`$ with $`k\deg P\ge N`$. The polynomial $`P(X^k)`$ is separable in characteristic zero and all its factors are nontorsion. Its Mahler measure equals $`M(P)`$, so every irreducible factor has measure at most $`M(P)`$. A positive density of primes split the entire polynomial with distinct roots. The fixed-polynomial displacement limit applies to each of its finitely many factors there. The order exception has density zero by the power-resultant bound for these same factors. This proves the lower count. For Lehmer's degree-ten example the applicable range is $`A>\pi\log(1.1762808\ldots)`$. The prime density here may depend on $`N`$. [Fixed-polynomial limit and order estimate](the-relative-kazhdan-constant-of-translation-and-one-dilation.md).

One can give a growing lower bound at almost every prime admitting a root of $`P`$. With $`H=\log M(P)`$ and $`A>\pi H`$ fixed, there are

```math
            \gg_{A,P}\frac{\log p}{(\log\log p)(\log\log\log p)}
```

distinct high-order multipliers with $`\kappa(p,x)\le A/\log p`$ at such primes, outside a set of primes of density zero.

To see this, choose $`0<\eta<1`$ with $`\pi H/(1-\eta)<A`$, and let $`K=\lfloor c_{A,P}\log p/\log\log p\rfloor`$ for a sufficiently small positive constant. Away from the density-zero order exceptions, take a root $`x_0`$ of order at least $`(\log_2p)^2`$. Each positive $`k\le K`$ coprime to $`p-1`$ has a unique $`y_k`$ satisfying $`y_k^k=x_0`$. It has the same order as $`x_0`$, and two different exponents would give different multipliers since their difference is smaller than this order. Some monic irreducible factor of $`P(X^k)`$ vanishes at $`y_k`$. Its degree $`d'`$ is at most $`k\deg P`$ and its logarithmic measure $`H'`$ is at most $`H`$. Use the dimension-uniform Minkowski box for this factor at length $`m=\lfloor(1-\eta)\log(p)/H\rfloor`$. The trace bound there is at most $`2d'\sqrt m\,\exp(-\eta\log(p)/d')`$, hence $`o(1/\log p)`$ when $`c_{A,P}`$ is small. The order exceeds $`m+1`$, so the sine vector gives $`\kappa(p,y_k)\le A/\log p`$ uniformly in these $`k`$. [Minkowski bound in growing degree](the-relative-kazhdan-constant-of-translation-and-one-dilation.md#uniform-asymptotics-in-growing-degree).

It remains to count eligible $`k`$. At all but a density-zero set of primes $`\omega(p-1)\le 6\log\log p`$, where $`\omega`$ counts distinct prime factors. Indeed $`\sum_{j\le X}2^{\omega(j)}\le\sum_{j\le X}\sum_{d\mid j}1=O(X\log X)`$. Markov's inequality on dyadic intervals, followed by the prime number theorem, gives the assertion. Set $`z=15\log\log p`$. For the prime factors $`l\le z`$ of $`p-1`$, put $`V=\prod_l(1-1/l)`$. Mertens' product theorem gives $`V\gg1/\log z`$. Inclusion-exclusion counts the $`k\le K`$ avoiding these primes as $`KV+O(2^{\pi(z)})`$. For each remaining prime factor $`l>z`$ the count among them divisible by $`l`$ is at most $`KV/l+O(2^{\pi(z)})`$. Their reciprocals sum to at most $`6/15`$, and the sum of all the errors is $`K^{o(1)}`$ by the prime number theorem at $`z`$. Thus $`\gg K/\log z`$ exponents survive. Since the primes where $`P`$ has a root have positive density, the exceptional primes removed in this argument also have relative density zero in that set.

## A prime-average criterion for Lehmer

Write $`B_A(p)`$ for the number of multipliers of order at least $`(\log_2 p)^2`$ with $`\kappa(p,x)\le A/\log p`$. Then Lehmer's conjecture is equivalent to the existence of $`A>0`$ such that

```math
 \liminf_{X\to\infty}
 \frac{\log\log X}{\log X}
 \frac{\sum_{X\le p\le 2X} B_A(p)}{\#\{p:\ X\le p\le 2X\}}=0 .
```

Under Lehmer the uniform displacement bound makes this sum eventually zero for sufficiently small $`A`$. For the converse, suppose there is a fixed nontorsion unit with $`\pi\log M(P)<A`$. The primes admitting a root of $`P`$ have a positive limiting proportion $`\beta_P`$ in every dyadic prime interval by Chebotarev. On a positive proportion of these primes the sieve product $`V`$ above is bounded below by a constant depending only on $`P`$.

Indeed the average of $`\sum_{l\mid p-1,\ l\ {\rm prime}}1/l`$ over primes $`X\le p\le2X`$ is bounded absolutely. For $`l\le\sqrt X`$ the Brun–Titchmarsh inequality and the prime number theorem bound the average contribution by $`O(1/[l(l-1)])`$. There are at most two prime divisors larger than $`\sqrt X`$ for large $`X`$. Markov's inequality lets us bound the sum by a constant depending on $`\beta_P`$ while losing less than half the root primes. On the retained primes $`\log V\ge-2\sum_{l\mid p-1}1/l`$, summing over primes. The density-zero order and divisor-count exceptions still remove a vanishing proportion. The preceding sieve now gives $`\gg_P K`$ invertible exponents. Consequently the dyadic mean of $`B_A(p)`$ is $`\gg_{A,P}\log X/\log\log X`$. If Lehmer fails such a polynomial exists for every positive $`A`$, which proves the equivalence. [Brun–Titchmarsh inequality, Lemma 11.1](https://math.dartmouth.edu/~carlp/aks0328.pdf#page=30).
