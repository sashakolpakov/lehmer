# A Gaussian law for the next power in a prime cycle

We determine a distribution of frequencies using only ordinary binary sums and their independent copies at primes of one bit length. Its limit is Gaussian, with variance giving the exact infimum of Mahler measures. In particular one deterministic translation in the prime cycle suffices to test the gap.

## A comparison of two sums

Take all $n$-bit primes $p$ and all $x\in\mathbb F_p^\times$ of order greater than $n^3$. Write $L=n^8$. At each pair form the law $\mu_{p,x}$ of the sum of $L$ independent ordinary binary sums on the first $n$ powers,

~~~math
         Y=\sum_{i=0}^{n-1}\sum_{j=1}^L B_{ij}x^i\bmod p ,
~~~

with independent fair bits. Let $Y'$ be an independent copy and set

~~~math
      w_{p,x}=\Pr(Y-Y'=0),\qquad
      w_{p,x}(a)=\Pr(Y-Y'=a x^n).
~~~

In all sums below count pairs with weight one **before** the displayed probability weights. Define $h$ as the infimum of $\ln M$ over all nontorsion algebraic units.

**Theorem.** For each fixed real $s$ the following limit exists.

~~~math
 \boxed{\displaystyle
       \lim_{n\to\infty}
        \frac{\sum_{p,x}w_{p,x}\,w_{p,x}(\lfloor s n^4\rfloor)}
             {\sum_{p,x}w_{p,x}^2}
                    =\exp\big(-(e^{2h}-1)s^2\big).}                 \tag{1}
~~~

In particular take $s=1$. A sufficient and necessary estimate for the gap is a fixed positive relative loss at infinitely many bit lengths. Equivalently for some $c>0$ at such lengths one needs

~~~math
        \sum_{p,x}w_{p,x}\sum_{y\in\mathbb F_p}
             (\mu_{p,x}(y)-\mu_{p,x}(y-n^4x^n))^2
                     \ge c\sum_{p,x}w_{p,x}^2 .                      \tag{2}
~~~

Expanding the square proves the equivalence. There is no choice of multiplier to optimize or degree to identify in this inequality. The uniform lower bound remains open.

## Which spectrum is being sampled

Choose $(p,x)$ with probability proportional to $w_{p,x}^2$ and then $\xi\in\mathbb F_p$ with probability

~~~math
        \frac{1}{p\,w_{p,x}}\prod_{i\lt n}\cos^{2L}(\pi \xi x^i/p).
~~~

This is a probability by Fourier inversion. Write $[z]_p$ for the least absolute residue. We will prove

~~~math
        \boxed{\displaystyle
        n^4\,\frac{[\xi x^n]_p}{p}
             \ \Longrightarrow
             \ \mathcal N\left(0,\frac{e^{2h}-1}{2\pi^2}\right).}       \tag{3}
~~~

Variance zero denotes a point mass. The ratio in (1) is the mean cosine of $2\pi$ times the left variable times $\lfloor s n^4\rfloor/n^4$, giving (1) from (3). We can also deduce (3) by proving convergence of these characteristic functions and tightness.

## Which multipliers contribute

Write $D_n$ for $\sum_{p,x}w_{p,x}^2$ divided by the number of $n$-bit primes. For a monic irreducible polynomial $P$ of a nontorsion unit put $H(P)=\ln M(P)$ and $d_P=\deg P$. Write $c_P$ for the probability that $P$ divides a length-$`n`$ polynomial $F$ with independent coefficients of law $`\mathop{\mathrm{Binomial}}(2L,1/2)-L`$, allowing the zero polynomial. At any reduction $x$ with $P(x)=0\bmod p$ we have $w_{p,x}\ge c_P$.

First,

~~~math
                          D_n\ge e^{-2nh-o(n)} .                     \tag{4}
~~~

Fix any such unit close to the infimum. A positive proportion of the primes in each sufficiently large bit interval admit a root, by the [prime ideal argument](opposite-roots-of-one-random-polynomial-and-a-consecutive-ratio.md#why-the-strict-inequality-is-the-growth-question) in its fixed field. Excluding the divisors of the norms of $\beta^j-1$ for $1\le j\le n^3$ costs only $O_\beta(n^6)$ primes, where $\beta$ is a root. The [embedding lower bound (5)](the-mahler-infimum-from-two-consecutive-common-root-probabilities.md#a-single-factor-and-a-pair-of-factors) gives $c_P\ge e^{-nH(P)-o(n)}$ at this fixed unit. Take the lower limit before letting $H(P)$ decrease to $h$.

For the reverse comparison draw $F,G$ independently with the indicated coefficients. Then $D_n$ is the expected number of their common eligible roots in the prime field, averaged over the primes. If either word is zero its contribution is at most $2^{n+1}(C n^{-4})^n$. Otherwise write $F=R U,\ G=R V$ over the integers with $R$ a primitive common divisor of maximal degree. The remaining polynomials are relatively prime over the rationals. A common prime-field root not annihilating $R$ requires $p$ to divide the nonzero resultant of $U,V$ if at least one has positive degree. Two constant residual polynomials cannot both be zero modulo $p$ since their integer contents are bounded by $L<p$.

The log absolute resultant is $O(n^2)$ uniformly. Indeed the Mahler measure of either original polynomial is at most $\sqrt n L$ by Jensen and Parseval. An integer factor has measure no larger, and its coefficient sum is at most $2^n\sqrt n L$ by expansion over the roots. Now apply Hadamard to the Sylvester determinant. Only $O(n)$ primes in the interval can divide the resultant. Each has at most $n$ common roots because the original polynomials stay nonzero. Thus these accidental agreements cost at most $e^{-n\ln2+O(\ln n)}$ after averaging, by the prime number theorem.

Zero roots and cyclotomic factors of $R$ contribute nothing. A cyclotomic factor of degree at most $n$ has order at most $2n^2$ by $\varphi(m)\ge\sqrt{m/2}$, obtained prime power by prime power. Its reductions satisfy the same power equation. Further, any nonunit nonzero root or any unit of log measure greater than $\ln2$ shared by the two words has probability at most $n e^{-n(\ln2-o(1))}$ by conditioning on $F$ as in the [common factor estimate](the-mahler-infimum-from-two-consecutive-common-root-probabilities.md#a-common-factor-is-almost-always-unique). Charging at most $n$ prime-field roots still gives an exponentially negligible contribution since $2h<\ln2$.

For all remaining factors let $d=d_P$. Their contribution to $D_n$ is bounded above by the sum of $d c_P^2$ over $d\le n$, $0<H(P)\le\ln2$. By [estimates (3) and (4)](the-mahler-infimum-from-two-consecutive-common-root-probabilities.md#a-single-factor-and-a-pair-of-factors) the sum at degree $d$ is at most

~~~math
                         e^{-2nh-6d\ln n+O(d)}.
~~~

Thus $\ln D_n=-2nh+o(n)$, and for any fixed $\delta>0$ the part with $d\ge\delta n/\ln n$ is negligible relative to (4). There are at most $e^{(2\delta+o(1))n}$ factors of smaller degree. Those among them with $c_P<e^{-n(h+2\delta)}$ also contribute negligibly. Sending $\delta$ to zero slowly proves that with probability $1-o(1)$ under the stated law on $(p,x)$ there is a $P$ with

~~~math
             P(x)=0\bmod p,\qquad d_P\ln n=o(n),\qquad
             c_P\ge e^{-nh-o(n)},\qquad H(P)=h+o(1).                \tag{5}
~~~

Here the final estimate follows from (4) of the cited single-factor bound on $c_P$. The error bounds can be chosen uniform over the retained pairs. We only need one such factor per pair. Indeed the expected count restricted to pairs admitting no such factor is bounded by precisely the discarded contributions.

## The next phase at a unit

Fix a factor as in (5). Write $v_i$ for the column of $\beta^i$ in the power basis and let $y$ be Haar on the $d_P$-torus. Put $t_i=\langle v_i^{\mathsf T}y\rangle$ in $[-1/2,1/2)$. Consider two laws on $y$ with respective densities proportional to

~~~math
          \prod_{i\lt n}\cos^{2L}(\pi t_i),\qquad
                   \exp\left(-\pi^2 L\sum_{i\lt n} t_i^2\right).
~~~

These laws differ by $o(1)$ in total variation, uniformly for (5). Indeed the second weight dominates the first. Where $\pi^2 L\sum t_i^2\le10n$, the difference of their logarithms is $O(L\sum t_i^4)=O(n^2/L)$ by Taylor expansion. The remaining integral of the second weight is at most $e^{-10n}$, negligible relative to the integral $c_P$ of the first.

Under the first law the mean of $\cos^{2L}(\pi t_n)$ is $c_P(n+1,L)/c_P(n,L)$ with **the same** $L$ at both lengths. By [the fixed-coupling comparison (8) and (9)](the-mahler-infimum-from-two-consecutive-common-root-probabilities.md#comparing-consecutive-widths-at-one-factor) and (5), this tends to $e^{-h}$. The lower bound comes from the $n$-th root at length $n$, and the upper from $e^{-\Phi_{4L}(H(P))}$. Consequently, writing $`X=\sqrt L\,|t_n|`$, under the second law

~~~math
                    \mathbb E e^{-\pi^2 X^2}\longrightarrow e^{-h}.  \tag{6}
~~~

Indeed the Gaussian and cosine factors for this one site differ uniformly by $o(1)$ by the same Taylor comparison and the pointwise bound away from the central range.

If $h=0$, (6) gives $X\to0$ in probability. Suppose $h>0$. By the [one-dimensional Gaussian comparison](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#the-one-dimensional-comparison), $X$ stochastically dominates a variable $X_0$ with density proportional to

~~~math
          \exp\left(-\frac{\pi^2 x^2}{e^{2h}-1}\right)
                           \qquad (0\le x\le\sqrt L/2).
~~~

Indeed the actual Gram increment in logarithmic length is at least $H(P)\ge h$, and increasing that increment shifts the comparison distribution to larger absolute values. Stochastic dominance here means the probability of exceeding any threshold is at least the corresponding probability for $X_0$.

The law of $X_0$ tends to a half-normal distribution, and its mean of $e^{-\pi^2 X_0^2}$ tends to $e^{-h}$ by Gaussian integration. Couple by quantiles so $X\ge X_0$. The nonnegative difference of the two decreasing test functions has mean tending to zero by (6). For $X_0$ in any fixed compact interval a separation $X-X_0\ge\epsilon$ forces a fixed positive difference. Tightness of $X_0$ now gives $X-X_0\to0$ in probability. Reflection symmetry and the total variation comparison prove (3) for the signed variable $`\sqrt L\,t_n`$ under the first law.

## Exact transfer to the prime

For $P$ as in (5) and any integer $|a|\le n^5$ we have

~~~math
            F(x)=a x^n\bmod p\quad\Longleftrightarrow\quad
                             F(\beta)=a\beta^n .
~~~

Indeed the absolute norm of a nonzero difference is at most $(nL+n^5)^{d_P}e^{nH(P)}<p$ eventually by (5). A difference vanishing at the reduction would have norm divisible by $p$. This applies also to $a=0$, giving $w_{p,x}=c_P$. Fourier inversion now identifies the conditional cosine means of $2\pi a[\xi x^n]_p/p$ exactly with those of $2\pi a t_n$ under the first torus law.

Taking $a=\lfloor s n^4\rfloor$ proves (1) by the limit at the unit, since $a/\sqrt L\to s$. To pass from rounded to arbitrary real harmonics in (3), first take $a=1$. The cosine mean tends to one, so $[\xi x^n]_p/p$ tends to zero in probability. The rounding error in the exponent therefore tends to zero in probability at every fixed $s$. Symmetry gives zero sine means, and convergence of characteristic functions proves (3).

The criterion (2) asks for an absolute loss in a weighted sum of squared translation distances. Neither the Gaussian identification nor the transfer proves that its variance is positive.
