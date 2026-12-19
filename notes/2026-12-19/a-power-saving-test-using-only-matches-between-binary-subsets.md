# A power saving test using only matches between binary subsets

Here is a sufficient inequality with a polynomial allowance in the length of the test block. It uses integer counts and no eigenvectors. It also allows the prime threshold to depend arbitrarily on the block length.

## The finite question

Take an odd prime $p$, bit length $n=\lceil\log_2 p\rceil$ and $y$ of multiplicative order at least $n$ in the field. For $l\ge0$ let $N_l(a)$ count the ordered pairs of subsets of $`\{0,\ldots,l-1\}`$ whose sums of the powers $y^i$ differ by $a$. Count all pairs with multiplicity, so $\sum_a N_l(a)=4^l$.

For $0\le s\le n$ put

~~~math
       F_s(x)=N_s(y^{-1}x)N_{n-s}(-y^{n-s}x),\qquad
       Z_s=\sum_x F_s(x),\qquad Z=\sum_{s=0}^n Z_s.
~~~

Thus $F_s$ counts the possible partial differences at a missing position of a pair with equal total. The number of matches available at displacement $a$ is

~~~math
                L_s(a)=\sum_x\min\{F_s(x),F_s(x+a)\}.
~~~

In each pair of bins the smaller bin can be matched completely. Define the fractions

~~~math
 \begin{aligned}
       D(m)&=\frac1Z\sum_{s=0}^n
                      \max_{0\le i\lt m}\big(Z_s-L_s(y^i)\big),
       \\ J(m)&=\frac1{4^m Z}\sum_{s=0}^n\sum_a N_m(a)L_s(a).
 \end{aligned}
~~~

The first counts losses under one power, with the choice made separately at each cut. The second counts surviving matches under a random difference of two ordinary subsets.

**Sufficient inequality.** There exists $c>0$ such that for every sufficiently large integer $m$, for every sufficiently large prime $p$ depending on $m$, and every eligible $y$,

~~~math
                   \boxed{\displaystyle J(m)+D(m)\ge c\,m^{-1/7}.}  \tag{1}
~~~

**Theorem.** Inequality (1) is equivalent to uniform exponential ordinary subset growth. In fact if growth fails, then for arbitrarily large $m$ and for each such $m$ at arbitrarily large primes there is an eligible multiplier with

~~~math
            \boxed{\displaystyle
                    J(m)+D(m)\ll \left(\frac{\ln m}{m}\right)^{3/20}.} \tag{2}
~~~

Thus any exponent strictly below $3/20$ in place of $1/7$ in (1) suffices. The elementary lower bound, valid at every prime and $m\ge2$, is

~~~math
                            J(m)+D(m)\ge 2/m .                         \tag{3}
~~~

Indeed $1-L_s(a)/Z_s$ is the total variation distance from the law $F_s/Z_s$ to its translate. This distance is subadditive in the displacement by the triangle inequality. A random difference has on average $m/2$ nonzero digits, so $1-J(m)\le mD(m)/2$. Use also $J(m)\ge0$. The stronger bound (1) is open.

## Why growth gives a fixed margin

The normalized law $F_s/Z_s$ is the [omitted-site law](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#an-ordinary-prime-cycle) $m_s$ in a word of length $n+1$. With $P_l=N_l/4^l$ we have

~~~math
                   P_{n+1}(0)\le Z_s/4^n\le2P_{n+1}(0).
~~~

This follows by conditioning the incoming digit to be zero, which has conditional probability between $1/2$ and one given a return by the [square calculation](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#a-square-of-four-weights). Hence the weights $Z_s/Z$ are between half and twice the uniform weights. The minimum of two masses is at most their geometric mean. The [finite inequality (1)](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#the-finite-inequality) at length $n+1$ therefore gives

~~~math
                 D(m)\ge D(1)\ge
                         \frac{\ln|B_n(y)|}{6912(n+1)}
~~~

where $B_n(y)$ is the ordinary subset sum set. This proves the forward implication.

## Choosing the primes after the block length

If growth fails then the [all-prime lower bound (1)](the-full-small-measure-constant-for-binary-sums-at-every-prime.md) gives nontorsion units $\beta$ with $H=\ln M(\beta)\to0$. The [reciprocity argument](asymmetric-widths-for-a-signed-ratio.md#the-entire-original-prime-width) applies for all sufficiently small $H$. For each such unit put

~~~math
               T=\ln(1/H),\qquad m=\left\lfloor\frac{7T}{20H}\right\rfloor .
~~~

Keep this unit and $m$ fixed while taking arbitrarily large primes admitting reduction $\beta\mapsto y$. To see existence directly, let $P$ be the monic minimal polynomial with $P(0)=\pm1$. Given any finite list of primes, at a sufficiently large integer multiple of their product the value of $P$ has absolute value greater than one and no prime factor on the list.

Take $p$ so large in terms of $\beta$ that $n>m$ and all the following comparisons apply. With $d=\deg P$, the log norm of a nonzero evaluation of a polynomial of degree at most $n+1$ and absolute coefficient sum at most $10(n+1)$ is at most

~~~math
           (n+1)H+d\ln(10(n+1))<\ln p.
~~~

Consequently every such zero after reduction lifts, including identities comparing partial readings displaced by signed words of length $m$. Applying this to $\beta^i-1$ for $1\le i<n$ proves eligibility. Also for $\ell=n+1$,

~~~math
     h_0=-\ell^{-1}\ln P_\ell(0)
             \le\ell^{-1}\ln|B_\ell(y)|
             \le H+H^2 .
~~~

For the last inequality the log number of native binary sums is at most $\ell H+O_\beta(\ln(\ell+1))$. Indeed at each complex or real embedding the modulus is bounded by $\ell\max(1,|\sigma\beta|)^\ell$. Take the real embeddings and one representative from each complex conjugate pair. Subdivide the real coordinates and the real and imaginary parts of the complex ones into intervals of length $1/3$. No box contains distinct algebraic integers from the field since the absolute norm of their difference would be below one. Increasing the prime threshold absorbs the error. All bounds below are absolute once this choice has been made.

Use the [stationary concatenation of independent returns](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#a-stationary-process-from-finite-words) with uniform phase $s$ and state law $\mu_s$. Its omitted-site law $m_s$ has density bounded by two relative to $\mu_s$. The estimates in (2) of that proof now hold with $\varepsilon=H^2$ by the preceding upper bound on $h_0$ and the entropy remainder. In particular the mean square of the bias error, the mean square deviation of each zero probability from $1/2$, and the fourth moment of each bias are all $O(H^2)$. This use of arbitrarily large admitting primes is why (2) need only hold for arbitrarily large primes at each chosen $m$.

## Few matches lost by each power

We give a quantitative version of [the common interval argument](the-individual-and-averaged-drops-on-the-same-ordinary-cuts.md#a-common-interval-for-all-the-individual-translations). For probabilities write $d_2$ for the Euclidean distance between their pointwise square roots. It contracts under a common probability kernel by Cauchy–Schwarz and dominates total variation. Its square is bounded above by relative entropy in either direction.

Use the true forward paths and the auxiliary transitions of [the path comparison](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#independent-digit-paths-and-the-conditional-path). At phase $s$ let $e_s$ be the sum of the two endpoint errors used in the common interval proof, including the fourth moments of the biases and the squared deviations of the zero probabilities. Let $b_s$ be the conditional divergence of the true forward transition from the auxiliary one, averaged under $\mu_s$. Uniformly in the phase we have

~~~math
 \begin{gathered}
  \mathbb E_s(e_s+b_s)\ll H^2,\qquad
       d_2(\mu_s,m_s)^2\ll e_s,
       \\ d_2(\mu_s,\mu_s(\cdot+1))^2\ll\sqrt{e_s}+e_s .
 \end{gathered}
~~~

These follow by the same good-site expansion and the bounded clipping of the transition probabilities, which use no restriction on the length of a path. Here and below $\mathbb E_s$ is the uniform average. For $i<m$ start the auxiliary process at $\mu_{s-i}$, once without and once with a unit displacement. The endpoint without displacement has squared distance at most $\sum_{l=1}^m b_{s-l}$ from $\mu_s$ by the chain rule. The two endpoints are at distance at most the distance of the initial distributions.

Comparing the same digit histories starting at the two points one unit apart, the squared distance between the second endpoint law and the translate of the first by $\beta^i$ is at most

~~~math
              C H^2\sum_{l\lt m}e^{2lH}\ll H e^{2mH}
~~~

by [the affinity estimate (6)](the-individual-and-averaged-drops-on-the-same-ordinary-cuts.md#a-common-interval-for-all-the-individual-translations). That estimate applies as stated since $7/20<1/2$. Use the triangle inequality, reduce to the field and replace $\mu_s$ by $m_s$. Averaging the maximum over $i<m$ and using $\mathbb E_s\max_{i<m} e_{s-i}\le m\mathbb E_s e_s$ gives

~~~math
 \begin{aligned}
 D(m)&\ll H+\sqrt m H+(mH^2)^{1/4}
                             +\sqrt H e^{mH}
     \\ &\ll H^{3/20}.
 \end{aligned} \tag{4}
~~~

Here the first term covers replacing $\mu_s$, the second covers the divergence comparison, and the third covers the initial unit displacement.

## Few surviving matches under the random difference

Use the lifted coordinates $X=(Z_{\rm exp},W_{\rm con})$ of a state under the stationary law with its uniform phase. We use the [vectors and matrix](transport-of-the-perron-law-through-an-inverse-decay-time.md#coordinates-for-the-two-directions-of-time)

~~~math
               d_i=(A^{-i}c,-A^i b),\qquad
               \|d_i\|\ll\sqrt H e^{iH}\quad(i\ge0).
~~~

For the random difference of two independent fair subsets of the first $m$ powers write

~~~math
      a=\sum_{i\lt m}\xi_i y^i,\qquad
      t=\sum_{i\lt m}\xi_i d_i,\qquad r=\|t\|.
~~~

Use the same letter $X$ for the coordinate function evaluated on a lift. When $x$ and $x+a$ both have positive mass under $m_s$, their coordinates differ by $t$ by the norm comparison above. Therefore at least one of these two states satisfies $`|t^* X|\ge r^2/2`$. Summing the minimum over the pairs and using $m_s\le2\mu_s$ gives

~~~math
                J(m)\le 8\Pr\left(|t^* X|\ge r^2/2\right).           \tag{5}
~~~

The probability on the right uses independent digits $\xi_i$ and stationary state, including its phase. The factor eight allows the two possible endpoints, the density and the change of weights on cuts.

### A quantitative comparison for the scalar projection

Let $\mathcal X$ be the [joint innovation sum](the-overlap-with-a-random-ordinary-subset-sum.md#one-common-sequence-of-innovations) on this stationary process. The error in that proof satisfies, for all $i\ge0$,

~~~math
                  \|d_i^*(X-\mathcal X)\|_2\ll H e^{iH}.             \tag{6}
~~~

To verify the dependence on the length, both errors at the initial row $`b^*`$ have second norm $O(H)$ by the inverse filters there and the bound on the bias error. For the forward component use the backwards iteration for $`b^*(A^*)^{-i-1}`$, with the sum of absolute coefficients bounded by
$C H\sum_{l=0}^{i+1} e^{lH}=O(e^{iH})$. For the second component iterate the backward recursion for $`b^*(A^*)^i`$, at total coefficient cost $O(iH)\ll e^{iH}$. This proves (6). Independence and centering of the word coefficients now give

~~~math
     \mathbb E|t^*(X-\mathcal X)|^2\ll H^2\sum_{i\lt m}e^{2iH}
                            \ll H e^{2mH}\ll H^{3/10}.               \tag{7}
~~~

At fixed word with $r\ge4$, set $v=t/r$. The coefficients of $`v^*\mathcal X`$ have maximum $O(\sqrt H)$ and sum of squares $\gamma^{-2}$, with $\gamma=e^{-H}$. As in [the projection proof (3)](the-overlap-with-a-random-ordinary-subset-sum.md#a-projection-with-many-coefficients), replacing innovations by independent normals of variance $1/2$ in a smooth scalar test costs $O(\sqrt H)$ for fixed bounds on derivatives through order three. The conditional variance has mean absolute deviation $O(H)$ here by $\varepsilon=H^2$ and $\mathbb E u^2=O(H)$ for the bias $u$.

Exclude the event $`|t^*(X-\mathcal X)|>1`$ at cost $O(H^{3/10})$ after averaging by (7). The event in (5) now requires $`|v^*\mathcal X|\ge r/2-1`$. Majorize the indicator by a smooth test between zero and one vanishing on $|z|\le r/2-2$, with the same derivative bounds for every $r\ge4$, using two translates of a smooth step. For the replacing normal of variance $\gamma^{-2}/2$ the expectation is at most $2e^{-\gamma^2(r/2-2)^2}$. With $\lambda=49/50$, this is bounded by $C e^{-\lambda r^2/4}$ for small enough $H$ by completing the square. Increase $C$ to cover $r<4$ trivially. Thus

~~~math
            J(m)\ll H^{3/10}+\mathbb E_\xi e^{-\lambda\|t\|^2/4}.      \tag{8}
~~~

### Fourier inversion of a Gaussian at a growing length

A termwise replacement of the digits in the last average could lose too much at this length. Instead take a standard real normal vector $G$ of the same dimension as $t$, independent of the words. The Gaussian characteristic function gives the exact identity

~~~math
      \mathbb E_\xi e^{-\lambda\|t\|^2/4}
              =\mathbb E_G\prod_{i\lt m}
                   \cos^2\left(\sqrt{\lambda/8}\,G^*d_i\right).
~~~

The largest variance of any argument is $O(H e^{2mH})=O(H^{3/10})$. By the Gaussian tail bound the probability that any argument exceeds one in absolute value is at most $2m e^{-c_0 H^{-3/10}}$ for an absolute $c_0>0$. On the complement use $\cos^2 x\le e^{-x^2}$. Integrating the resulting Gaussian gives the upper bound

~~~math
       \det\left(I+\frac{\lambda}{4}\sum_{i\lt m}d_i d_i^*\right)^{-1/2}
                                    +o(H).
~~~

By concavity of the log determinant, or eigenvalue by eigenvalue, its log determinant is at least $\lambda$ times the one at $\lambda=1$. The [two complementary matrices calculation](an-abel-variance-bounded-below-for-ordinary-subset-sums.md#the-determinant-and-two-complementary-matrices) bounds the latter below by $2mH/\sqrt5$. This part of that calculation is an exact matrix inequality for every $m$. Thus

~~~math
          J(m)\ll H^{3/10}+\exp(-\lambda mH/\sqrt5)
                                      \ll H^{3/20},                   \tag{9}
~~~

since $7\lambda>3\sqrt5$. Equations (4) and (9) prove (2) by $H\asymp(\ln m)/m$. The prime can be arbitrarily large after the choice of $m$, so a lower bound (1) indeed contradicts (2).
