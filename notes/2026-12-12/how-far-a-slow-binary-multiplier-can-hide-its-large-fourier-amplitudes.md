# How far a slow binary multiplier can hide its large Fourier amplitudes

Write $n=\lceil\log_2p\rceil$, $`S_n(x)=\{\sum_{i<n}b_i x^i:b_i\in\{0,1\}\}`$ and
```math
 U_x(h)=\prod_{i\lt n}|\cos(\pi h x^i/p)|,\qquad
 B_t(x)=\#\{h\in\mathbb F_p:U_x(h)\ge t\}.
```
The zero frequency is included. All unsubscripted logarithms are natural. Fix a nontorsion algebraic unit $\beta$ with $H=\log M(\beta)<\log 2$, a positive integer $m$ and $0<\kappa<1/2$. On each large dyad $X<p\le2X$, choose a prime $\ell\sim(\log_2 X)/m$. A positive proportion of the primes admit $x$ of order greater than $(\log_2p)^2$ with $v=x^\ell$ a reduction of $\beta$ and the following properties.

1. Write $K_m=|S_m(\beta)|$. If $K_m<2^m$, the ratio of the number of distinct modular sums at $x$ to the number at a characteristic-zero $\ell$-th root of $\beta$ tends to one. In particular $\log |S_n(x)|/n\to(\log K_m)/m$.
2. For every $1\le j\le p^\kappa$ with $\ell\nmid j$, **all nonzero** amplitudes at $x^j$ are at most a constant $t_0<1$. Simultaneously for every $0<t<1$,
```math
 B_t(x^j)\ \le\ \binom{n+L}{L},\qquad
 L=\left\lfloor(4e/\pi)e^{2w}\log(1/t)\right\rfloor,\qquad
 t_0=\exp[-\pi^2 e^{-2w}/2].
```
Here $w$ can be any fixed real number greater than $\max(2\log2,m\log2,\log2/(1-2\kappa))$. In particular $B_{1/2}(x^j)$ is at most a fixed power of $\log p$.
3. At the stride $\ell$ itself, for every fixed $0<t<1$,
```math
                     B_t(x^\ell)=p^{1-H/\log2+o(1)}.
```
Every test uses the full $n$ positions at the indicated multiplier. The first stride with $B_{1/2}\ge p^\eta$ is exactly $\ell$ for every fixed $0<\eta<1-H/\log2$. [Fixed-unit Fourier count](counting-large-binary-fourier-amplitudes-at-a-fixed-algebraic-unit.md)

## Selecting the roots and counting the ordinary sums

Take $\gamma^\ell=\beta$ and $K=\mathbb Q(\beta)$. For every sufficiently large prime $\ell$, $[K(\gamma):K]=\ell$. Indeed a smaller degree $1\le e<\ell$ gives $N_{K(\gamma)/K}(\gamma)^\ell=\beta^e$, so Bézout makes $\beta$ an $\ell$-th power in $K$. Over infinitely many $\ell$ these roots in $K$ would have positive absolute heights tending to zero, contradicting Northcott's theorem. Thus $[\mathbb Q(\gamma):\mathbb Q]=\ell[K:\mathbb Q]$ and $\log M(\gamma)=H$. With respect to the basis $1,\gamma,\ldots,\gamma^{\ell-1}$ over $K$, the binary word separates into $\ell$ independent lists at $\beta$. Their lengths $r_i$ are $\lfloor n/\ell\rfloor$ or $\lceil n/\ell\rceil$, with all but $o(\ell)$ equal to $m$. The number of native sums is $A_n=\prod_i K_{r_i}=\exp(n\log K_m/m+o(n))$. [Finite-block support construction](which-finite-block-collision-rates-occur-in-high-order-prime-fields.md#the-finite-block-pressure-in-a-full-degree-radical)

Primes splitting completely in the fixed normal closure of $K$ have positive density. Discard the primes dividing some $N_{K/\mathbb Q}(\beta^i-1)$ for $i\le(\log_2(2X))^2$. Their count is polynomial in $\log X$. Also discard $p=1\bmod\ell$, which costs $O(X/(\ell\log X))$ by Brun–Titchmarsh. At each remaining split prime every root $v$ has a unique $\ell$-th root $x$ and $\mathop{\rm ord}_p(x)\ge\mathop{\rm ord}_p(v)$. Such $x$ is a reduction of $\gamma$, since the minimal polynomial is $P_\beta(T^\ell)$. [Brun–Titchmarsh inequality, Lemma 2.6](https://jtnb.centre-mersenne.org/article/JTNB_2018__30_1_219_0.pdf#page=6)

Sample two independent native values uniformly, keeping one word per value. For unequal values the difference has nonzero integer norm of log absolute value at most $[\mathbb Q(\gamma):\mathbb Q]\log n+nH=O_{\beta,m}(n\log n)$. If those words collide at any reducing root then $p$ divides the norm. Summing the probability of that event over all dyadic primes costs $O_{\beta,m}(\log n)$, with at most two possible widths. Outside $O_{\beta,m}(n A_n\log n)$ primes for each width the probability of an additional collision is at most $1/(nA_n)$. Cauchy–Schwarz now gives $A_n/(1+1/n)\le|S_n(x)|\le A_n$ at every reducing root. When $K_m<2^m$ the deletions have density zero.

## Simultaneous control through polynomially many strides

For any mark $y$, the prefix lattice in length $r$ is the index-$`p`$ lattice $`\Lambda_r=\{a\in\mathbb Z^r:\sum_{i<r} a_i y^i=0\bmod p\}`$. Use its stable filtration at slope cutoff $w$. If every prefix through length $n$ has a nonzero quotient above $w$, the last two consecutive prefixes with equal quotient rank supply an irreducible marked polynomial $Q$ with
```math
      \deg Q\le(\log p)/w,\qquad \log M(Q)<(\log p)/n<\log2.
```
The argument producing this polynomial works at any nonzero $y$ and permits a cyclotomic factor. It has leading and constant coefficients of absolute value one. In the other case there is a nonempty prefix with every slope at most $w$. Its scaled dual $`e^w\Lambda_r^*`$ is weakly stable, meaning that every sublattice has covolume at least one. [Prefix dichotomy and determinant proof](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

For $\ell\nmid j$ one has $K(\gamma^j)=K(\gamma)$ by Bézout. Hence the minimal polynomial $R_j$ of $\gamma^j$ has degree between $\ell$ and $[K:\mathbb Q]\ell$ and log measure at most $jH$. In the stated range for $w$, $\deg Q<\ell$ for large $X$. Thus $R_j$ and $Q$ are distinct. The number of possible normalized $Q$ is $X^{(\log2)/w+o(1)}$ by the bounded-measure polynomial count, summing over the allowed degrees. The log absolute value of any nonzero resultant is at most
```math
  (\deg Q)(\deg R_j)\log2+(\deg Q)jH+(\deg R_j)\log2
                  =O_{\beta,m,w}\big(n^2+nj\big).
```
This follows by bounding each root difference by twice the product of its two truncated moduli. Delete the dyadic prime divisors of all such resultants for all $j\le (2X)^\kappa$ coprime to $\ell$. This removes at most $X^{2\kappa+(\log2)/w+o(1)}$ primes. At the remaining primes $R_j(x^j)=0$ for every reduction, so it is impossible for any such $Q$ to mark $x^j$. The full-low prefix therefore exists simultaneously at all the specified powers. [Dubickas and Konyagin, Theorem (iii)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3)

On that prefix the centered phases of frequency $h$ form a vector in $`\Lambda_r^*`$. Its first coordinate distinguishes the $p$ frequencies. If $h\ne0$ its norm is at least $e^{-w}$ by weak stability. Since $\log|\cos(\pi u)|\le-\pi^2 u^2/2$ on the centered interval, this proves the upper bound $t_0$. A frequency counted by $B_t$ gives a vector of $`e^w\Lambda_r^*`$ of squared norm at most $2e^{2w}\log(1/t)/\pi^2$. On its dual torus, Laplacian eigenvalues are $4\pi^2$ times these squared lengths. The spectral comparison with the Gaussian Ornstein–Uhlenbeck operator bounds their count by the number of $r$-tuples of nonnegative integers of total weight at most $L$. This is $\binom{r+L}{L}\le\binom{n+L}{L}$. [Letwin, Reis and Rothvoss, Corollary 4.4, inequality (4.5)](https://arxiv.org/pdf/2610.29238#page=19)

## Consequences for the uniform exponential rate

An unconditional example uses Lehmer's degree-ten Salem number $\tau<1.177$ and $m=16384$. The native packing bound $K_m\le(1+2m)^{10}\tau^{m-1}$ gives $(\log K_m)/m<(\log2)/4$. Thus at a positive proportion of primes $|S_n(x)|<p^{1/4}$. At every stride below $\ell\sim n/16384$ there are only polynomially many large amplitudes in $\log p$, while $B_{1/2}(x^\ell)>p^{3/4}$. For the mass carried by intermediate amplitudes at the original $x$, the Mellin comparison gives the center and width of the contributing annulus. [Native packing](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#sharpness-on-a-positive-proportion-of-primes) · [Smyth, Salem numbers survey](https://www.maths.ed.ac.uk/~chris/papers/Salem_survey0814.pdf#page=5) · [Counting the collision annulus](where-the-collision-mass-lies-when-the-largest-fourier-amplitudes-disappear.md)

There is a restricted equivalent form of the open conjecture. Prescribe any $1\le J(n)=o(n)$, $\omega(n)\to\infty$, and $0<t_n<1$ tending to one. It suffices to prove a uniform positive ordinary support exponent on a relative-density-one set of primes solely for eligible $x$ satisfying, for every $1\le j\le J(n)$,
```math
       B_{1/2}(x^j)\le n^{\omega(n)},\qquad
               \max_{h\ne0}U_{x^j}(h)\lt t_n.
```
The forward implication follows from the usual finite-field criterion, since it already gives a positive exponent for all eligible marks. Conversely, if Lehmer fails, for every requested exponent choose a fixed nontorsion unit $\beta$ with $H$ sufficiently small. Since $\log K_m/m\le H+O_\beta(\log m/m)$, one can fix $m$ with rate strictly below the requested exponent. The construction gives counterexamples at a positive proportion of primes in each large dyad. Eventually $J(n)<\ell$, the fixed polynomial bound is at most $n^{\omega(n)}$, and $t_n>t_0$. In particular an ordinary support of subpower size, a subpower count of high amplitudes, and absence of nontrivial amplitudes in any prescribed shrinking neighborhood of one can coexist along a sequence if Lehmer fails. Positive uniform growth even in this restricted class remains open. [Breuillard and Varjú, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)
