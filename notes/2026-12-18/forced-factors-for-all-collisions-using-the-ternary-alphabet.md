# Forced factors for all collisions using the ternary alphabet

Take an integer $n$ and primes $2^{n-1}<p\le2^n$. A collision polynomial is a nonzero signed word
~~~math
                     Z(T)=\sum_{i=0}^{n-1} z_iT^i,\qquad
                     z_i\in\{-1,0,1\},\qquad Z(x)=0\bmod p
~~~
at a nonzero multiplier $x\bmod p$. Such words are exactly differences between distinct binary words with equal endpoint. At least one exists by $2^n>p$.

**Theorem.** There is an absolute $\kappa>0$ with the following property. For all sufficiently large $n$, outside a set of at most $2^n e^{-\kappa n}$ primes in the interval, the conclusion below holds simultaneously for every minimal polynomial $P$ of a nontorsion algebraic unit with
~~~math
     s=\deg P,\qquad H=\ln M(P)\le\ln\sqrt2,\qquad
                       s\le\frac{n}{1000(\ln n)^2}.                     \tag{1}
~~~
At **every** root $x$ of $P$ modulo such a prime, all collision polynomials have $P$ as their unique monic irreducible integer factor vanishing at $x$. In fact $P'(x)\ne0\bmod p$, and the multiplicity of $x$ in the reduction of each collision equals the multiplicity of $P$ in it. No order cutoff on $x$ is required.

This increases the degree reached in the [first derivative crossing test](the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md) from $\lfloor n/(\ln n)^5\rfloor$ to $\lfloor n/(1000(\ln n)^2)\rfloor$, still for arbitrary choices of both the collision and its marked factor. The proof treats the signed words as a ternary alphabet. A given difference with many zeros may arise from many different pairs of binary words, but costs only once when enumerating primes.

## A count of signed words with a high power of a given factor

Let $a$ be any positive integer for which
~~~math
                     a^2 s\ge 50n\qquad\text{or}\qquad aH\ge2 .        \tag{2}
~~~
The number of signed words of length $n$ divisible over the integers by $P^a$, including the zero word, is at most
~~~math
                          (3\sqrt{0.34})^n < (1.75)^n.                 \tag{3}
~~~

Here are details. Put $Q=P^a$ and $\beta=T\bmod Q$. Let $C_t$ be the probability that two independent uniform ternary words of length $t$ agree in the algebra $\mathbb R[T]/Q$ under evaluation at $\beta$. Equality of integer polynomials modulo $Q$ in this algebra is exactly integral divisibility by monicity. We show that $C_{t+1}/C_t\le0.34$ for $0\le t<n$, starting with $C_0=1$. This gives (3), since the largest atom of any discrete law is at most the square root of its collision probability.

For $t<as$ the ratio is $1/3$ by independence of the powers over the reals. Otherwise define
~~~math
            \ell_t=\left(\min_{f(1)=1}
                       \sum_{i=1}^t f(\beta^i)^2\right)^{-1},
~~~
where $f$ ranges over real linear functionals. The minimum is positive since $\beta$ is a unit and $t\ge as$. We may reverse the polynomial $Q$ and normalize the leading sign once for all $t$. This preserves $C_t$ by reversing both words. In one of the two orientations the [repeated-zero bound (3)](../../research/lehmer-mahler-measure/how-every-root-multiplicity-affects-the-entropy-of-a-binary-word.md#prediction-on-either-orientation-of-the-same-physical-word) gives
~~~math
                   \ln(1+\ell_t)\ge\frac{a^2s}{10t}.
~~~
Indeed the sum of the squares of the root multiplicities of $P^a$ is $a^2s$. In either orientation $1+\ell_t$ is the minimum squared norm of a real multiple of $Q$ of degree at most $t$ with constant term one. To see this, the least norm squared of coefficients representing $-1$ by $\beta,\ldots,\beta^t$ equals $\ell_t$ by least squares duality. The remaining constant coefficient adds one. The multiplier of $Q$ has constant term of modulus one, so Jensen and Parseval give $\ln(1+\ell_t)\ge 2aH$. Thus (2) gives $\ell_t\ge e^4-1$.

Let $\pi$ be the law of $Y=\sum_{i=1}^t U_i\beta^i$ for independent uniform digits $`U_i\in\{-1,0,1\}`$. The sum of squares of $\pi$ is $C_t$ by invertibility of $\beta$. For every real $u$ and every admissible $f$,
~~~math
               \sum_y \pi(y)^2 e^{2u f(y)}
                        \le C_t\exp\left(2u^2\sum_{i=1}^t f(\beta^i)^2\right).
~~~
Indeed, take an independent copy with digits $V_i$ and condition on the coordinate differences $U_i-V_i$ giving equal endpoints. For any fixed such difference vector the sums $U_i+V_i$ are independent, symmetric and in $[-2,2]$. Their exponential moments are bounded using $\cosh z\le e^{z^2/2}$. On agreement the sum of the two endpoint readings is $2f(Y)$, proving the estimate.

For an integer $h$, Cauchy–Schwarz with opposite tilts on $\pi(y)$ and $\pi(y-h)$ now gives
~~~math
          \frac1{C_t}\sum_y \pi(y)\pi(y-h)
                    \le \exp(-uh+2u^2/\ell_t)
                    \qquad
                    \text{at the minimizing } f .
~~~
Taking $u=h\ell_t/4$ gives the upper bound $\exp(-h^2\ell_t/8)$. On adjoining site zero, two new independent digits agree with probability $1/3$, and otherwise their difference has modulus at least one. Hence
~~~math
           \frac{C_{t+1}}{C_t}\le\frac13+\frac23 e^{-\ell_t/8}
                                  <0.34 .
~~~
This proves (3).


## Excluding primes and allowing more degrees

For each $P$ put
~~~math
          a=\left\lceil\min\{\sqrt{50n/s},2/H\}\right\rceil,\qquad
          D=\max\{0,s\ln n-\ln|\mathrm{disc}(P)|\}.
~~~
We prove the theorem, with the same simultaneous exceptional set, for the larger range
~~~math
        s\le n,\qquad H\le\ln\sqrt2,\qquad s\ln n+(a-1)D\le n/3.        \tag{4}
~~~
Indeed $D\le s\ln n$ by integrality of the nonzero discriminant. Thus (1) implies (4) for large $n$ since
~~~math
        a s\ln n\le s\ln n+\sqrt{50ns}\ln n
                          \le \big(\sqrt{50/1000}+o(1)\big)n .
~~~
For example, (4) also includes $s\le H n/(10\ln n)$, using $a\le1+2/H$. If $s=o(n/\ln n)$ and $\ln(s/|\mathrm{disc}(P)|^{1/s})=O(\sqrt{\ln n})$, condition (4) follows since
~~~math
 \frac{\sqrt{50n/s}\,D}{n}\le
     \sqrt{50s/n}\left(\ln(n/s)+O(\sqrt{\ln n})\right)=o(1).
~~~

Exclude the primes dividing the discriminant of $P$. At most $O(\ln(2n))$ primes in the dyad are lost for this $P$ by the Vandermonde bound $|\mathrm{disc}(P)|\le s^s e^{2(s-1)H}$. For any nonzero signed word $Z$, let $b$ denote the multiplicity of $P$ in $Z$, writing $Z=P^b B$. At each root $v$ of $P$ the Hasse derivative satisfies
~~~math
       D_b Z(v)=P'(v)^b B(v),\qquad
       D_b Z(T)=\sum_{i\ge b}\binom ib z_i T^{i-b}.
~~~
This follows by taking the coefficient of $w^b$ in $Z(v+w)$. The value is nonzero. Taking absolute values and multiplying over $v$ yields
~~~math
 \begin{aligned}
       |\mathop{\mathrm{Res}}(P,D_b Z)|
            &=|\mathrm{disc}(P)|^b|\mathop{\mathrm{Res}}(P,B)|,
       \\ \ln|\mathop{\mathrm{Res}}(P,B)|
            &\le nH+s\ln n+bD .
 \end{aligned} \tag{5}
~~~
Here $|D_bZ(v)|\le n^{b+1}\max(1,|v|)^n$ by the coefficient bound. This includes $b=0$.

If $b<a$, then by (4) the right side of (5) is at most $(\ln\sqrt2+1/3)n<\ln p$ for all sufficiently large $n$. Thus no prime in the dyad can divide the nonzero integer $`\mathop{\mathrm{Res}}(P,B)`$. When $b\ge a$, (3) bounds the number of possible nonzero $Z$ by $(1.75)^n$. Each contributes at most $O(\ln(2n))$ primes in the dyad dividing this same resultant, since $bs<n$ implies that the right side of (5) is $O(n\ln(2n))$. Exclude all such primes.

At every root $x$ of $P$ at any remaining prime, $B(x)\ne0\bmod p$ for every nonzero signed $Z$, since a common root would annul the resultant. In particular a collision forces $b\ge1$, every other irreducible factor is nonvanishing there, and the multiplicity of $x$ is exactly $b$ because $P'(x)\ne0$. The number of possible $P$ is at most $\exp(O(n/\ln n))$ by the [bounded-measure count (1)](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md). Summing the exceptional sets over this entire list proves the theorem for any fixed $0<\kappa<\ln(2/1.75)$ once $n$ is sufficiently large.

## Effect on the derivative test

Use the [coefficients, derivatives and crossing index](the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md#the-finite-test) $c_j,U_k,b_n$ with arbitrary choices. Set
~~~math
       d=\left\lfloor\frac{n}{1000(\ln n)^2}\right\rfloor,\qquad
       W=2n\lceil(\ln n)^3\rceil,\qquad
       G_d=\frac1{\exp(2H_d)-1},
~~~
where $H_d$ is the least log Mahler measure of a nontorsion unit of degree at most $d$. Uniformly for $0\le j\le W$ and $1\le k\le2n$,
~~~math
 \begin{aligned}
      c_j&\ge 2^{-n}\exp(-O(n/\ln n))e^{-2jH_d},
      \\ U_k&\ge 2^{-n}\exp(-O(n/\ln n))G_d^k,
      \\ b_n&\le \frac{n\ln2+O(n/\ln n)}{\ln G_d}+1 .
 \end{aligned} \tag{6}
~~~
Indeed choose $P$ attaining $H_d$, of degree $s\le d$. Its measure is below $\sqrt2$ for large $n$. Since $s\ln(2s)=O(n/\ln n)$, the [moving degree-one prime estimate](the-size-of-the-abel-endpoint-ratio-at-growing-degree.md#one-polynomial-for-the-moving-lower-bound) gives at least $2^n\exp(-O(n/\ln n))$ primes in the interval with a reduction of order above $2n^2$. This absorbs the polynomial factor in counting primes. The exponentially smaller exceptional set just proved costs at most half these primes eventually. For each remaining such prime, one such multiplier receives probability at least $2^{-n}$, and every selection returns $P$. The [Vandermonde estimate for its shift Gram determinant](one-short-orbit-and-the-exact-exponential-threshold.md#thresholds-and-the-converse) gives
~~~math
              \Delta_j(P)\le (j+s)^s\exp(2(j+s-1)H_d).
~~~
The first inequality of (6) follows since $s\ln(W+s)=O(n/\ln n)$.

For the second, the full weights $\binom jk e^{-2jH_d}$ sum to $(1+G_d)G_d^k$. Their normalized mean of $j$ is $k+(k+1)G_d=o(W)$ by the [degree estimate used in the crossing test](the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md#location-of-the-crossing). Thus at least half the weight lies in $j\le W$. Since $G_d>2$ eventually, the second inequality gives the last by rounding up to an integer within the tested range.

The degree reach in (6) costs a larger error in the exponent than the previous shorter range. The uniform linear lower bound on $b_n$ remains open.

## A determinant filter for a larger degree range

One can also leave the choice of collision unrestricted and use one rule to select the factor. Among the monic irreducible factors $Q$ vanishing at $x$ modulo $p$, choose **any** with
~~~math
                            \Delta_n(Q)\le4^n .                          \tag{7}
~~~
When there is no such factor, allow any of the original choices. The rule uses the same factor at every shift index and still assigns zero to cyclotomic choices.

For $s\le n/(4\ln n)$ and $H\le\ln\sqrt2$, this rule forces $P$ simultaneously at every root of every such $P$ outside at most $\exp(O(n/\ln n))$ primes in the interval. Indeed the case $b=0$ of (5) gives $nH+s\ln n<\ln p$, so $P$ divides the chosen collision. Also
~~~math
        \ln\Delta_n(P)\le s\ln(n+s)+2(n+s-1)H
                          \le(1/4+\ln2+o(1))n\lt n\ln4 .
~~~
Thus (7) is attainable. Conversely a candidate in (7) has $M(Q)\le2$ because each orthogonalized shift is $Q$ times a real monic polynomial and its norm is at least $M(Q)$ by Jensen and Parseval. All candidates have degree at most $n$, so the bounded-measure count applies to the list of pairs $P,Q$. For $P\ne Q$, every prime allowing that pair to vanish at the same multiplier divides their nonzero integer resultant. Its log absolute value is $O(n^2)$, since every root of each polynomial has modulus at most two and the resultant is the product of the cross differences. Summing over the pairs gives the exceptional set just asserted.

In (6), for this rule one may therefore take any $d\to\infty$ with $d=o(n/\ln n)$ and replace the error $O(n/\ln n)$ by $O(d\ln n)$ throughout. The moving prime estimate still applies since $s\ln(2s)=o(n)$, and the cost $s\ln(W+s)$ is $O(d\ln n)$. In particular $d=\lfloor n/(\ln n\ln\ln n)\rfloor$ is admissible. This extension concerns selections satisfying (7). The unrestricted selection theorem above needs no such filter.
