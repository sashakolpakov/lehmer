# The full exponent for opposite roots of a random polynomial

Take two independent polynomials $F,G$ with $n$ independent coefficients each, zero with probability $1/2$ and each sign with probability $1/4$. Let $u_n$ be the probability that both polynomials are nonzero and have a common root of modulus greater than one. Thus $F(T^2)+TG(T^2)$ has opposite roots outside the disk. There is **no degree cutoff** on the common root here.

Use the [single-root collision rate](opposite-roots-of-one-random-polynomial-and-a-consecutive-ratio.md#the-two-polynomial-parts)

~~~math
                   \rho=\sup_{|\beta|>1,\ j\ge1}
                               \Pr(F_j(\beta)=0)^{1/j},
~~~

where $F_j$ is the polynomial of length $j$, including the zero word. Put $u_0=1$ for the binomial averages $B_m=2^{-m}\sum_{j=0}^m\binom mj u_j$.

**Theorem.** We have

~~~math
 \boxed{\displaystyle
           \lim_{n\to\infty}u_n^{1/n}=\rho^2,\qquad
           \lim_{m\to\infty}\frac{B_{m+1}}{B_m}
                                      =\frac{1+\rho^2}{2}.}          \tag{1}
~~~

In particular, a fixed positive drop in the second ratio along any unbounded sequence suffices for uniform growth. This removes the marking of a small-degree factor in the [earlier ratio test](opposite-roots-of-one-random-polynomial-and-a-consecutive-ratio.md#a-limit-from-finite-rational-numbers). The strict bound $\rho<1$ remains open.

## Paying for all possible roots

The real root $b>1$ of $T^3-T-1$ is less than $53/40$ by substitution. The other two roots are nonreal and have modulus $b^{-1/2}$, so $M(b)=b$. By the [embedding lower bound on the collision rate](opposite-roots-of-one-random-polynomial-and-a-consecutive-ratio.md#why-the-strict-inequality-is-the-growth-question),

~~~math
                     \rho\ge 1/b,\qquad \rho^2>1/\sqrt\pi ,
~~~

using $(53/40)^4<3.1<\pi$.

For a fixed unit of log measure $H$ the [Gaussian collision bound](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber) is $\Pr(F_n(\beta)=0)\le e^{-n\Phi_{\pi^2}(H)}$. Its limiting base as $H\to\infty$ is

~~~math
           e^{-\Phi_{\pi^2}(\infty)}
                 =\int_{-1/2}^{1/2}e^{-\pi^2t^2}\,dt
                     < 1/\sqrt\pi .
~~~

Choose a fixed $H_0$ so $a=e^{-\Phi_{\pi^2}(H_0)}<\rho^2$. Conditional on nonzero $F$, every nonzero root is an algebraic unit and there are at most $n$ roots. For those of log measure above $H_0$ the conditional chance that any also vanishes in $G$ is at most $na^n$.

For the other roots, the [subexponential count at bounded measure](../2026-12-11/a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md) gives at most $e^{o(n)}$ possible minimal polynomials of degree at most $n$, and hence only $e^{o(n)}$ possible roots. Now both independent vanishing probabilities can be charged. This yields

~~~math
                        u_n\le na^n+e^{o(n)}\rho^{2n}.
~~~

The earlier [fixed-root lower bound](opposite-roots-of-one-random-polynomial-and-a-consecutive-ratio.md#the-two-polynomial-parts) applies unchanged, proving the first limit of (1). The [binomial concentration argument](opposite-roots-of-one-random-polynomial-and-a-consecutive-ratio.md#recovering-an-adjacent-ratio) then proves the second.

## A change of law

Increasing the number of independent bit differences per coefficient allows a [direct consecutive ratio without the binomial average](the-mahler-infimum-from-two-consecutive-common-root-probabilities.md#the-random-polynomial). In that experiment the limiting ratio gives the exact infimum of Mahler measures, including when the infimum is greater than one.
