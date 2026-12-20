# One copy of the next power and the variance of the last phase

The [Gaussian law in the prime cycle](a-gaussian-law-for-the-next-power-in-a-prime-cycle.md#which-spectrum-is-being-sampled) tests translations of order $n^4$ in the new direction. We prove convergence of the second moment as well. This gives a formula using just **one** copy of the next power. The point requiring proof is that rare frequencies far from the origin cannot contribute a positive part of that moment.

## One translation

Sum over the $n$-bit primes $p$ and $x\in\mathbb F_p^\times$ of order greater than $n^3$. Let $\mu_{p,x}$ be the distribution of the sum of $L=n^8$ independent uniform binary words evaluated on $1,x,\ldots,x^{n-1}$. Write $w_{p,x}=\sum_y\mu_{p,x}(y)^2$. Put $h=\inf_\alpha\ln M(\alpha)$ over nontorsion algebraic units. Then

~~~math
 \boxed{\displaystyle
    \lim_{n\to\infty}
      \frac{n^8\sum_{p,x} w_{p,x}
            \sum_{y\in\mathbb F_p}(\mu_{p,x}(y)-\mu_{p,x}(y-x^n))^2}
           {2\sum_{p,x} w_{p,x}^2}
                            =e^{2h}-1 .}                           \tag{1}
~~~

Thus a fixed positive lower bound on this expression along any unbounded sequence would prove the gap. All probabilities here come from finite sets of ordinary binary words.

Let $\xi$ have the [weighted frequency law](a-gaussian-law-for-the-next-power-in-a-prime-cycle.md#which-spectrum-is-being-sampled) with $(p,x)$ chosen proportionally to $w_{p,x}^2$ and conditional frequency probabilities proportional to $\prod_{i<n}\cos^{2L}(\pi\xi x^i/p)$. Use centered turns $t_i=\langle\xi x^i/p\rangle$ in $[-1/2,1/2)$. By Parseval the expression on the left before taking the limit is

~~~math
                      L\,\mathbb E(1-\cos(2\pi t_n)).
~~~

We will show that $`\sqrt L\,t_n`$ has uniformly bounded fourth moment. Then the stated Gaussian convergence gives convergence of second moments, and Taylor's formula with fourth-order remainder proves (1).

## A deterministic last coordinate

We first prove a fact about all polynomial relations of moderate height. Suppose a monic irreducible unit polynomial $P$ of degree $d$ and log measure $H\le 1/3$ has $P(x)=0\bmod p$ and $d\ln n\le\delta n$, where $\delta>0$ is a sufficiently small absolute constant. Then there is a **single** real vector $u$ of length $n$ satisfying

~~~math
       \|u\|_2^2\le e^{2H+O(d\ln n/n)}-1,\qquad
       t_n=\sum_{i\lt n}u_i t_i\quad
                  \text{whenever }\max_{i\lt n}|t_i|\le n^{-3}.       \tag{2}
~~~

The equation is over the reals and holds for every such frequency. In particular the norm bound is independent of the coefficient height of $P$.

Let $m=\lfloor n/3\rfloor$. Take all nonzero integer polynomials of degree below $m$, with coefficients of absolute value at most $m$, divisible by $P$. They include a nonzero ternary polynomial. Indeed the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) at a root bounds the number of binary readings by $e^{mH}(6(1+m))^d<2^m$. Let $R$ be the monic gcd of the list. We may remove initial zero coefficients from any listed polynomial and still have a listed polynomial, since $P(0)\ne0$. Thus by the ternary word and Gauss's lemma $R$ is integral with unit ends.

On the small-turn event of (2), the ternary relation shifted to end at $n$ gives $|t_n|\le m n^{-3}$ by its leading sign. Every listed word in every fitting shift on $[0,n]$ then has real dot product zero with the turns. Indeed it is an integer of absolute value at most $m^2 n^{-3}+m^2 n^{-3}<1$ for large $n$.

These shifts span over the rationals every polynomial multiple of $R$ of degree at most $n$. To see this divide all words by $R$, leaving gcd one. Choose a quotient $A$ of maximal degree $a<m$. If $a=0$ the assertion is immediate. Otherwise in $\mathbb Q[T]/(A)$ the other quotients generate the whole ring. Every residue is therefore a linear combination of those quotients with polynomial multipliers of degrees below $a$. These products have degrees below $2m$. Subtract the corresponding representative from any desired polynomial of degree at most $n-\deg R$, leaving a multiple of $A$ in the same degree range. Here $2m\le n-\deg R$. Multiply back by $R$ to prove the span assertion.

In particular take the real monic multiple of $R$ of degree $n$ of least coefficient norm and write it as $T^n-\sum_{i<n}u_i T^i$. Its dot product vanishes. Put $`r=\frac12\ln(1+\|u\|_2^2)`$. It remains to bound $r$.

Consider a word of length $m$ with independent digits of law $`\mathop{\mathrm{Binomial}}(2m,1/2)-m`$. It vanishes modulo $P$ exactly when it vanishes modulo $R$, by construction of the list. As a difference of two independent words with digits in $[0,m]$, its vanishing probability is at least $e^{-mH}(6(1+m^2))^{-d}$ by the embedding count and Cauchy–Schwarz. On the other hand the [Gram comparison for the collision probability](the-mahler-infimum-from-two-consecutive-common-root-probabilities.md#a-single-factor-and-a-pair-of-factors) gives at most $e^{-m\Phi_{\pi^2 m}(r)}$. Indeed the Gram increments in logarithmic length after the first independent columns are the logs of the least norms of monic multiples in the successive degrees. Each is at least $r$, since shifting a shorter multiple up to degree $n$ preserves its norm.

It follows that $\Phi_{\pi^2 m}(r)\le H+O(d\ln n/n)$. By choosing $\delta$ small this is at most $1/2$ for large $n$. Since $\Phi_{\pi^2 m}(1)\to1$ and the function is increasing, $r\le1$. Now the [Gaussian tail estimate](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs) gives $r-\Phi_{\pi^2 m}(r)\ll e^{-c m}$ uniformly in this range. This proves (2).

## Bounding each linear combination before the last site

Fix any eligible $(p,x)$ for now. On uniform $\xi\bmod p$ use the density proportional to

~~~math
                  \exp\left(\tau\sum_{i\lt n}\cos(2\pi t_i)\right),
                                \qquad \tau=L/2 .
~~~

Call the resulting measure $\nu$. For every real vector $u$ and real $s$,

~~~math
           \mathbb E_\nu\exp\left(s\sum_{i\lt n}u_i\sin(2\pi t_i)\right)
                   \le \exp\left(\frac{s^2\|u\|_2^2}{2\tau}\right).  \tag{3}
~~~

Indeed the new weight at each site is the exponential of a shifted cosine of amplitude $b_i=\sqrt{\tau^2+s^2u_i^2}$. Its mean product is at most that with all shifts removed. Expand each exponential of an unshifted cosine into characters using the product of the two exponential series in opposite characters. The coefficients are nonnegative and the shifts only multiply them by phases. Apply the triangle inequality on the retained zero frequencies. Removing the extra amplitude now costs at most $\exp(\sum_i(b_i-\tau))$, giving (3).

The conditional frequency law in the statement is bounded above by twice $\nu$ for large $n$. In fact after taking out $e^{n\tau}$, the exponential weight dominates the product of cosine powers pointwise. On $\tau\sum(1-\cos(2\pi t_i))\le10n$ their ratio is $1+O(n^{-6})$ by [the Taylor comparison (9)](the-mahler-infimum-from-two-consecutive-common-root-probabilities.md#comparing-consecutive-widths-at-one-factor). The complementary contribution to the unnormalized mean is at most $e^{-10n}$ while each mean is at least $1/p$ from $\xi=0$ alone.

Under either law, the probability of $\max_{i<n}|t_i|>n^{-3}$ is at most $p e^{-4n^2}$, by $1-\cos(2\pi t_i)\ge8t_i^2$. On its complement and at a pair admitting (2),

~~~math
         \sqrt L\, t_n
             =\frac{\sqrt L}{2\pi}\sum_{i\lt n}u_i\sin(2\pi t_i)
                             +O(\sqrt L\,\sqrt n\,n^{-9}\|u\|_2).
~~~

The error tends to zero. By (3) the leading term has bounded fourth moment under $\nu$, uniformly by the absolute norm bound in (2), hence also under the conditional frequency law. On the complementary event the fourth power is at most $L^2$, which costs negligibly. This gives the desired bound for each such pair.

## Averaging over primes

With the fixed $\delta$ just chosen, the weight of pairs not admitting (2) is exponentially small. Indeed in the [factor count for the prime average](a-gaussian-law-for-the-next-power-in-a-prime-cycle.md#which-multipliers-contribute), the contribution at degree $d$ is at most $e^{-2nh-6d\ln n+O(d)}$, after division by the number of primes. The part with $d\ln n>\delta n$ is therefore exponentially smaller than the denominator $e^{-2nh+o(n)}$. For heights $H>1/3$ up to $\ln2$ use $e^{-2n/3-6d\ln n+O(d)}$ by the same estimate before replacing $H$ by $h$. Here $h<1/3$ by the cubic example. Higher measures, nonunits and accidental agreements were already bounded by $e^{-n\ln2+o(n)}$, again negligible. Thus the crude fourth-power bound $L^2$ on the excluded pairs suffices. This proves the fourth-moment assertion and (1).

## A finite comparison at an individual reduction

Keep the hypotheses on $P$ in (2), decreasing the absolute constant $\delta$ if necessary. With $w=w_{p,x}$ let $w(1)=\Pr(Y-Y'=x^n)$ for independent copies of the sum. At **each** such prime and multiplier, for sufficiently large $n$,

~~~math
 \boxed{\displaystyle
       e^{2H}-1-O(n^{-6})
         \le L(1-w(1)/w)
         \le e^{2H}-1+O(d\ln n/n).}                                  \tag{4}
~~~

For the upper bound, (3) and symmetry give a second moment at most $`\|u\|_2^2/\tau`$ for the sum of sines by comparing second derivatives at zero. The conditional frequency density relative to $\nu$ is at most $1+O(n^{-6})$, by the same normalizing calculation proving the factor two above. Therefore the small-turn formula and Cauchy–Schwarz give

~~~math
                L\,\mathbb E t_n^2
                      \le\frac{\|u\|_2^2}{2\pi^2}+O(n^{-4}).
~~~

All expectations here concern this one pair. Apply $1-\cos(2\pi t)\le2\pi^2t^2$ and (2).

For the lower bound the [exact transfer for the two harmonics zero and one](a-gaussian-law-for-the-next-power-in-a-prime-cycle.md#exact-transfer-to-the-prime) works since
$nH+d\ln(nL+1)<\ln p$ for $\delta$ small. Use the torus notation there and replace its cosine product by the Gaussian weight $\exp(-\pi^2 L\sum_{i<n}t_i^2)$. The cosine product is bounded above by that weight and bounded below by $1-O(n^{-6})$ times that weight where the exponent in absolute value is at most $10n$. The integral of the cosine product is $w\ge1/p$. Thus its normalized expectation of $L(1-\cos(2\pi t_n))$ is at least $1-O(n^{-6})$ times the normalized Gaussian expectation, less $2Lp e^{-10n}$.

By the [one-dimensional comparison](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#the-one-dimensional-comparison), the latter expectation is at least that of the same increasing function of $|t_n|$ at a normal variable of variance $(e^{2H}-1)/(2\pi^2 L)$ conditioned to $[-1/2,1/2]$. The conditioning costs $O(Le^{-cL})$ since $H\le1/3$. The unconditioned expectation is exactly $L(1-\exp(-(e^{2H}-1)/L))$, which is $e^{2H}-1+O(1/L)$. This proves (4).

In particular, letting $h_n$ be the minimum through degree $n$, the finite expression in (1) is at least $e^{2h_n}-1-O(n^{-6})$ for all sufficiently large $n$. The excluded weight is exponentially small as above and the summands are nonnegative. This lower bound still depends on degree. The missing step is a positive lower bound independent of $n$ on an unbounded sequence of these finite expressions.
