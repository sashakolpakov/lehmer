# Ordinary growth from a fraction represented on arithmetic progressions

Let $p$ be an odd prime, $x\in\mathbb F_p^\times$, and $n=\lceil\log_2p\rceil$. For independent fair bits define

~~~math
 Z=\sum_{i=0}^{n-1}\xi_i x^i,\qquad u=-n^{-1}\ln\max_y\Pr(Z=y).
~~~

At every sufficiently large prime, a word representing $1/2$ on a bounded number of arithmetic progressions of positions forces $u$ to be bounded away from zero. The progressions can have arbitrary length and stride within any fixed multiple of the original width. The multiplier can have any order, including orders dividing one or more strides.

## A bound in terms of distinct strides and edits

Fix $C\ge1$, take $1\le N\le Cn$, and suppose an integral word $W(T)$ on positions $0,\ldots,N-1$ represents $a/b$ at $x$, where $a,b$ are coprime integers with $b\ge2$ and $p\nmid b$. Suppose that

~~~math
 W(T)=E(T)+\sum_{i=1}^L\epsilon_i T^{c_i}
        (1+T^{h_i}+\cdots+T^{(v_i-1)h_i}),\qquad \epsilon_i\in\{-1,1\}.
~~~

Each displayed progression lies in the word, with $v_i\ge2$, $h_i\ge1$. Singletons go into $E$, which is supported on the same positions. Let $\mathcal H$ be the set of distinct strides, put $k=|\mathcal H|$ and set

~~~math
 J=N+\sum_{h\in\mathcal H}h,\qquad
 B=1+k+\ln\big((|a|+b)(1+L+\|E\|_1)\big).
~~~

With a positive constant depending only on $C$,

~~~math
 u\gg_C \min\left\{1,\frac nJ,\frac{\ln(2+B)}B\right\}.                 \tag{1}
~~~

The number of distinct original binary sums is at least $e^{nu}$. In particular one progression already suffices, even if its length grows with the prime. When many runs use the same fixed number of strides, their number and the total size of the edits enter the estimate through a logarithm.

### Clearing a stride that wraps around the multiplier

When $u$ is sufficiently small the all-order largest-atom estimate gives a monic irreducible unit polynomial $P$ with $P(x)=0\bmod p$. Its degree $d$ and log Mahler measure $H$ satisfy $H\ll u$ and $d/n\ll u/\ln(2+1/u)$. This input allows cyclotomic $P$. When $u$ is bounded away from zero, (1) follows immediately. [All-order inverse estimates, equation (3)](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

Take a complex root $\alpha$ of $P$. If $\alpha^h=1$ for some stride, $P$ divides $T^h-1$, so $x^h=1$ as well. Replace each progression of that stride by $v_iT^{c_i}$, preserving both evaluations. In this case $\alpha$ has order $r$ with $d=\varphi(r)\le r\le h$, hence $v_i\le1+N/d$. Call the resulting word $\widetilde W$. Let $D$ be the product of $1-T^h$ over the remaining distinct strides. At $\alpha$, $D$ is nonzero and $\widetilde W(\alpha)$ is an algebraic integer. Thus $Q=D(b\widetilde W-a)$ is nonzero at $\alpha$ and vanishes at $x\bmod p$.

For a remaining progression its own binomial factor leaves two endpoints. For the collapsed progressions use their multiplicity bound. This gives

~~~math
 \deg Q\le J,\qquad
 \|Q\|_1\le 2^k(|a|+b)(1+L+\|E\|_1)(1+N/d).
~~~

The nonzero integer resultant of $P$ and $Q$ is divisible by $p$ and has absolute value at most $`e^{JH}\|Q\|_1^d`$. Inserting the two inverse estimates gives

~~~math
 \frac{\ln p}{n}\ll_C \frac Jn u+u+\frac{Bu}{\ln(2+1/u)}.
~~~

Indeed $s\ln(1+C/s)$ increases for $s>0$. Substituting the degree bound for $s=d/n$ makes this term $O_C(u)$. The left side tends to $\ln 2$. At least one term on the right stays bounded away from zero at each prime. In the last case monotonicity of $u/\ln(2+1/u)$ gives $u\gg_C\ln(2+B)/B$. This proves (1).

## Cyclic Fourier complexity

Regard an integral sequence $w$ on $\mathbb Z/N\mathbb Z$ as a word using representatives $0\le j<N$. Its Fourier algebra norm is

~~~math
 A(w)=\frac1N\sum_{r=0}^{N-1}\left|\sum_{j=0}^{N-1}w_j e^{2\pi i jr/N}\right|.
~~~

For $A(w)\le A$, Sanders' theorem writes $w$ as a sum of at most $L(A)$ signed coset indicators, with $L(A)\le\exp(A^{4+o(1)})$ as $A\to\infty$. Each coset is one progression of stride dividing $N$. Distinct complementary divisors $N/h$ give $\sum h\le N(1+\ln(1+k))$. Singletons may be added to the error at a cost of at most $L(A)$. Consequently, if $W=w+E$ represents $a/b$, then

~~~math
 u\gg_C\frac{\ln(2+B_A)}{B_A},\qquad
 B_A=1+L(A)+\ln\big((|a|+b)(1+L(A)+\|E\|_1)\big).
~~~

Here $\ln(2+B_A)/B_A\ll1/(1+\ln(1+k))$, so the degree term in (1) is absorbed. The estimate holds simultaneously for every $N\le Cn$ and for templates and edits chosen after the prime and multiplier. For fixed $A,C,a,b$ and $u\to0$, **every** word representing this fraction therefore has $`\ln(2+\|E\|_1)\gg_C\ln(1/u)/u`$ relative to every such template, once $u$ is small enough in terms of the fixed parameters. For binary words and binary templates this error norm is their Hamming distance. [Sanders, Bounds in Cohen's idempotent theorem](https://arxiv.org/abs/1610.07092) · [Cyclic coefficient norms for integral multiples](../../research/lehmer-mahler-measure/finite-cyclic-coefficient-norms-and-regular-interlacing-for-salem-polynomials.md)

The theorem gives a sufficient condition at an individual prime. The existence of these representations, or another source of uniform exponential growth, remains open for general high-order multipliers.


## How many small-support primes can have a word close to a cyclic template?

At the original width $N=n$, let a binary word hitting $1/2$ differ in at most $\rho n$ positions from a binary template expressible as a signed sum of at most $L_n=o(n/\ln n)$ cyclic cosets. Fix $0\le\rho<1/2$. With $H_2(\rho)$ denoting binary entropy in bits, the number of primes in $X<p\le2X$, $X=2^{n-1}$, admitting such a hit and $Y_n(x)\le p^\delta$ at the same multiplier is at most

~~~math
                    X^{\delta+H_2(\rho)+o(1)}\qquad (0<\delta<1).
~~~

Here $Y_n(x)$ is the number of original binary subset sums. The template, its errors, and the multiplier may be different for each prime. For $o(n)$ edits the exponent is $\delta+o(1)$. This covers growing Fourier norm whenever its Sanders coset bound is $o(n/\ln n)$.

Indeed there are at most $(2n^2+1)^{L_n}$ templates, by specifying a modulus dividing $n$, a residue, and a sign for each coset. Each binary template allows at most $\sum_{i\le\rho n}\binom ni\le2^{nH_2(\rho)}$ words. For one fixed binary word $W$, draw two independent fair words and take their difference $D$ as an integer polynomial. The chance of $D=0$ is $2^{-n}$. Otherwise trim initial powers of $T$ and normalize the leading sign. The resulting polynomial has unit end coefficients. All its roots are algebraic integers, so its resultant with $2W-1$ is a nonzero integer. Its logarithmic absolute value is $O(n\ln(2n))$ by the coefficient norm bound on $2W-1$ and $`M(D)\le\|D\|_2\le\sqrt n`$. It has $O(\ln(2n))$ distinct prime divisors in the dyad. At each there are at most $n$ possible common roots, since the trimmed difference is monic. A constant difference gives none.

Taking the expectation bounds the sum of the excess fair collision probabilities, above the baseline $2^{-n}$, over all pairs $(p,x)$ with $2W(x)=1$ by $O(n\ln(2n))$. A support of size at most $p^\delta$ gives collision probability at least $p^{-\delta}$, so such a pair costs $\gg X^{-\delta}$ for large $X$. Summing over the word list proves the count. This argument uses the restriction to binary words only in counting edits and bounding the coefficient norm. [Earlier weighted dictionary argument](../2026-12-13/what-a-short-description-of-one-half-determinant-certifies.md) · [Published small-support prime count, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)
