# Common square frequencies at the two cusps of the first-drop series

For a nontorsion algebraic unit with minimal polynomial $`P`$, let $`P^{[m]}`$ have the $`m`$th powers of its roots, with multiplicities. Put

~~~math
 G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1,\quad
 c_m=\mathbf{1}_{G_m\ge t^m},\quad
 J=\{1\}\cup\{m:c_m=1,\ c_{2m}=0\},\quad L=\mathop{\mathrm{lcm}}J .
~~~

The norm sums the absolute coefficients. Take $`1<t\le6/5`$, which includes the Mahler measure of the degree-ten benchmark. Use the unary theta function $`\theta(z)=\sum_{v\in\mathbb Z}q^{v^2}`$, $`q=e^{2\pi iz}`$. The two expansions are

~~~math
 A(z)=\sum_{m\in J}\theta(mz),\qquad
 B(z)=\sum_{m\in J}m^{-1/2}\theta((L/m)z).
~~~

They come from one modular form. Indeed $`B(z)=(-2iLz)^{-1/2}A(-1/(4Lz))`$, with the positive square root on the imaginary axis. This is Jacobi inversion on each summand. The dilations are holomorphic of weight one half with the common theta multiplier on $`\Gamma_1(4L)`$. We use $`4L`$ as the specified level of inversion. [Jacobi transformation](https://dlmf.nist.gov/20.7.E32) · [Buzzard, half-integral weight and dilation](https://www.ma.imperial.ac.uk/~buzzard/maths/research/notes/modular_forms_of_half_integral_weight.pdf)

**Theorem.** Every nontorsion unit has Mahler measure at least $`t`$ if and only if $`A`$ and $`B`$ have even one common **positive** Fourier index. In the first case $`A=B=\theta`$. If a unit has measure below $`t`$, the positive Fourier supports are disjoint at all indices. This covers the degree-ten benchmark. The unproved requirement is to derive the existence of a common index from the minimum scores. [First dyadic drop and the benchmark](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md) · [Earlier Fricke correlation bound](the-fricke-correlation-of-the-cusp-form-from-the-score-threshold.md)

Let $`a_*(t)`$ be the smallest positive integer $`a`$ for which $`A(az)`$ and $`B(z)`$ have a common positive Fourier index. Write $`\mathrm{sf}(u)=\prod_{p:\,v_p(u)\ {\rm odd}}p`$ for the squarefree part of $`u`$. Then

~~~math
                 a_*(t)=\min_{m,n\in J}\mathrm{sf}(Lmn).                  \tag{1}
~~~

When $`M=\min\{m:G_m<t^m\}`$ exists and tends to infinity, the exact formula gives

~~~math
 \frac{\mathrm{sf}(L)}{4M^2}\le a_*(t)\le\mathrm{sf}(L),\qquad
 \log a_*(t)=\log L+O(\sqrt M).                                         \tag{2}
~~~

On the zero-gap alternative $`M\to\infty`$ as $`t\downarrow1`$. Finding a common positive index after a dilation $`a\le L^{1-\epsilon}`$, for a fixed $`0<\epsilon<1`$ and a sequence $`t\downarrow1`$, would therefore prove a uniform positive gap. The witnessing frequency itself has no upper bound.

## Why the supports separate

The score of a degree-$`d`$ polynomial is between $`2^d M(P)^m`$ and $`4^d M(P)^m`$. Therefore all bits are one if the threshold holds, and all sufficiently late bits vanish if a single unit falls below it. In the latter case a winner at the first omission $`M`$ has $`M(\log t-\log M(P))>d\log2`$. Testing this same polynomial makes every width at least $`2M`$ fail. Every $`j<M`$ divides an element of $`J`$, by following the doubling chain from $`j`$ to its first omitted multiple of the form $`2^h j`$. Consequently

~~~math
  J\subset[1,2M),\qquad
  \mathop{\mathrm{lcm}}(1,\ldots,M-1)\mid L
    \mid\mathop{\mathrm{lcm}}(1,\ldots,2M-1).
~~~

Also $`G_m\ge12`$. The minimal polynomial has degree at least two, and a monic unit polynomial of coefficient norm two has only torsion roots. Since $`(6/5)^{13}<12`$, one has $`M\ge14`$.

All positive frequencies in each theta summand have positive real weight. A common frequency after dilation is exactly an equality $`amv^2=(L/n)w^2`$ for some $`m,n\in J`$ and positive integers $`v,w`$. This is possible precisely when $`\mathrm{sf}(a)=\mathrm{sf}(Lmn)`$, proving (1).

For every integer $`M\ge14`$ there are three distinct primes strictly between $`\sqrt{2M}`$ and $`M`$. For $`14\le M\le24`$ take $`7,11,13`$, for $`25\le M\le60`$ take $`11,13,17`$, and for $`61\le M\le128`$ take $`17,19,23`$. For larger $`M`$, use Bertrand's postulate on the three successive dyadic intervals between $`M/8`$ and $`M`$. For real endpoints $`y=M/8,M/4,M/2`$ a prime strictly between $`\lfloor y\rfloor`$ and $`2\lfloor y\rfloor`$ lies in $`(y,2y)`$. Each of the three primes occurs to the first power in $`L`$. Each of $`m,n<2M`$ contains at most one of them, so at least one occurs to odd exponent in $`Lmn`$. Thus $`a_*(t)>1`$ after every omission.

Finally, $`\mathrm{sf}(Lmn)\ge\mathrm{sf}(L)/(mn)`$ and $`1\in J`$. These give the bounds in (2). The prime powers in the lcm bound give

~~~math
 \log\frac{L}{\mathrm{sf}(L)}
 \le 2\sum_{j\ge1}\sum_{p^{2j}\le2M}\log p=O(\sqrt M).
~~~

The $`j=1`$ term uses the elementary Chebyshev bound. The remaining terms contribute $`O(M^{1/4}\log M)`$ together. Also $`\log L\gg M`$ by the lower lcm bound, and $`M>\log12/\log t`$ on a drop. This proves (2) and the assertion about $`L^{1-\epsilon}`$.
