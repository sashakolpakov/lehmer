# Multiplicative returns of randomly sampled ordinary endpoints

Let $p$ be prime, $n=\lfloor\log_2p\rfloor$ and $x$ a multiplier of order greater than $p^{1/3}$. Sample ordinary width-$`n`$ binary words independently with fair bits, rejecting the zero endpoint. There is an absolute $c>0$ for which the following holds at every sufficiently large prime and every such multiplier. Put
```math
     B=c n(\log\log n/\log n)^3,\qquad
     k=\left\lfloor\frac{\eta B}{\log(n/B)}\right\rfloor,
                         \qquad 0<\eta<1 .
```
With probability at least $1-\exp(-(1-\eta-o(1))B)$, the resulting $k$ multiplicative directions have exactly the same returns through time $2n$ as the signed coordinate steps of $\mathbb Z^k$. In particular the walks have identical return probabilities at every one of these times. For the symmetric uniform step law $\mu$ on the sampled tags and their inverses,
```math
                   -\log\mu^{*2n}(1)=(\eta/2+o(1))B .
```
The construction uses $O(n(\log\log n)^2/(\log n)^3)$ random endpoints and admits sampling directly from ordinary binary words. There is a complementary explicit construction on one power progression that puts all irreducible binary polynomials of a prescribed degree into the list of directions. [Polynomial tag construction](short-multiplicative-returns-at-every-high-order-prime-mark.md)

## A finite sampling bound

Let $Z$ be any random variable in $\mathbb F_p^\times$ whose largest atom is at most $e^{-h}$. For $k$ independent samples $z_i$ and an integer $t\ge1$, the probability that some nonzero integer vector $a$ with $\sum_i|a_i|\le t$ satisfies $\prod_i z_i^{a_i}=1$ is at most
```math
       t e^{-h}\min\left(2^k\binom{t+k}{k},\binom{2k+t}{t}\right).
```
Choose any nonzero coordinate of $a$, reveal all the other labels, and solve a univariate polynomial equation of degree $|a_i|$ on the remaining nonzero labels. The number of possible vectors is bounded by either their absolute values and signs or their nonnegative positive and negative parts. Taking the union bound proves the assertion. In particular, if it excludes relations through $t$, all words of at most $t$ signed steps evaluate to one precisely when all their net coordinates vanish. The same assertion holds for the choice of each step probability separately.

There is also a bound directly on the expected return, without paying the number of words. At time $2s$ let $R_k(2s)$ denote the free signed basis-walk return. Averaging first over a random path and then over its labels gives
```math
        R_k(2s)\le \mathbb E_{z}\mu^{*2s}(1)
                   \le R_k(2s)+2s e^{-h}.
```
Here if a label is repeated or of order two the step distribution counts the original signed labels with their multiplicities. The pointwise lower bound follows from the homomorphism taking each standard basis vector to its label.

At high order a fair width-$`n`$ endpoint has every atom at most $\exp(-c_0 n(\log\log n/\log n)^3)$ for an absolute $c_0>0$. Indeed that many original positions, up to an absolute constant, have distinct binary subsums. Condition on all bits outside those positions. The rank estimate uses the finite marked-source theorem and Dobrowolski's degree bound. Rejecting zero costs the factor $1/(1-\exp(-c_0 n(\log\log n/\log n)^3))$ in the largest atom. Take $c<c_0$. In the finite sampling bound with $t=2n$, the first binomial estimate costs $k\log(n/k)+O(k)=(\eta+o(1))B$ in the logarithm. This proves the asserted probability. [Uniform rank bound and its arithmetic inputs](../2026-12-09/distance-travelled-by-the-random-walk-on-the-original-power-generators.md#how-far-the-walk-already-travels-at-every-eligible-prime)

For $k=o(n)$ the free return satisfies $-\log R_k(2n)=(k/2)\log(n/k)+O(k)$. Its Fourier integral on the standard torus is the $2n$-th moment of $k^{-1}\sum_i\cos\theta_i$. Split by the sign of this average and use the symmetry interchanging its signs. The bound $1-v\le e^{-v}$ makes the positive part at most $(C\sqrt{k/n})^k$ by the one-dimensional integral of $\exp(-(2n/k)(1-\cos\theta))$. Restricting instead to all $|\theta_i|\le\sqrt{k/n}/2$ makes the integral at least $(c_1\sqrt{k/n})^k$ by its volume and the bound $\cos\theta_i\ge 1-k/(8n)$. This proves the return formula.

## Larger valency and the restricted eigenvalue

For a fixed $a>1$, take $k=\lfloor n^a\rfloor$ tags and $2s$ the largest even integer at most $\eta B/((a-1)\log n)$. The second binomial estimate in the sampling bound again excludes every relation through $2s$ with probability at least $1-\exp(-(1-\eta-o(1))B)$. Here $s=o(k)$ and the signed opposite-pair count gives $`-\log\mu^{*2s}(1)=s\log(k/s)+O(s)=(\eta/2+o(1))B`$. In particular if this graph has top eigenvalue $\rho\ge n^{-(a-1)/2+\epsilon}$ when restricted to the ordinary nonzero endpoints, for some fixed $0<\epsilon<(a-1)/2$, its finite-time certificate gives
```math
       \log P(A_n(x))\ge 2s\log\rho-\log\mu^{*2s}(1)
                       \ge (\epsilon\eta/(a-1)-o(1))B.
```
This exceeds the log cap $O(\sqrt n)$ from a single formal binary polynomial product. At $a=3/2$ the sufficient eigenvalue is $n^{-1/4+\epsilon}$. Establishing the necessary restricted eigenvalue bound at slow high-order marks remains open, and the magnitude of $B$ still falls below the scale required for the conjecture. [Finite-time criterion](how-short-random-walk-returns-detect-products-with-vanishing-eigenvalues.md) · [Formal fiber cap](how-many-ordinary-binary-factorizations-can-be-polynomial-identities.md)

Sampling uniformly from the distinct nonzero endpoints gives the same two finite inequalities with $`h=\log|A_n(x)\setminus\{0\}|`$. More generally if a fixed unit vector $f$ has mean one-step Rayleigh quotient $v$ under the symmetrization of the label law, its quotient under the sampled step law is at least $v-\delta$ except with probability $\exp(-k\delta^2/2)$, by the bounded independent summands. This can be combined with the relation guarantee by a union bound. It requires an actual overlap estimate for the chosen probability law.
