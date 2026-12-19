# The angular pair probability averaged over powers

For a unit with no root of unity among quotients of distinct conjugates, taking a positive power preserves the degree. The weight of each expanding conjugate in the log Mahler measure stays the same after normalization. Its angle is multiplied by the exponent. We estimate how often this brings two angles close together at the new scale.

The estimate is sharp for arbitrary angular probabilities. We also show that if there is a sequence of such units with log measure and pair probability both tending to zero, then at every prescribed small scale one can get arbitrarily many **consecutive** powers with angular distributions close to uniform. They yield simultaneous comparisons with the same binomial target at a single prime.

## The estimate on the circle

Use turns on $\mathbb R/\mathbb Z$ and write $`\|x\|`$ for distance to zero there. For independent samples $X,Y$ from a probability measure $\mu$, let

~~~math
    P_a=\Pr(\|a(X-Y)\|\le a\epsilon),\qquad
    P=P_1,\qquad L=\ln(1/P).
~~~

**Theorem.** For every integer $A\ge1$ with $0\lt A\epsilon\le1/8$, we have $P_a\ge P$ for $1\le a\le A$ and, uniformly as $P\to0$,

~~~math
 \boxed{\displaystyle
        \frac1A\sum_{a=1}^A P_a
          \ll A\epsilon+
          P\exp\left((\ln 2+o(1))\frac{L}{\ln L}\right).}            \tag{1}
~~~

In particular, if $P\to0$ and $A\epsilon\to0$, the fraction of exponents with $P_a$ above any fixed positive threshold tends to zero. The lower bound is the triangle inequality on the circle. A partition into intervals of length at most $\epsilon$ shows $P>0$.

For the proof write $\tau(n)$ for the number of positive divisors of $n$. For any positive integer $r$ and real $T\ge1$ we use

~~~math
  \sum_{n\le T}\frac{\tau(n)^r}{n}\le (1+\ln T)^{2^r},
       \qquad
  \sum_{n\le T}\tau(n)^r\le T(1+\ln T)^{2^r}.                         \tag{2}
~~~

Indeed $\tau(n)^r$ is at most the number of ordered factorizations of $n$ into $2^r$ positive factors. At a prime of exponent $e$, encode a tuple $0\le b_1,\ldots,b_r\le e$ by assigning one copy of the prime for each $1\le j\le e$ to the factor labeled by the subset of indices $i$ with $b_i\ge j$. The exponents in the labeled factors recover every $b_i$. Sum reciprocals of products, bounding each harmonic sum by $1+\ln T$. The second estimate follows from the first.

## Small denominators and closed walks

Let $\Gamma_q$ be the probability that $X-Y$ lies within $\epsilon$ of a reduced fraction modulo one of exact denominator $q$, including $0$ when $q=1$. For each $a\le A$ the neighborhoods of the $a$ equally spaced fractions of denominator dividing $a$ are disjoint. Hence

~~~math
       P_a=\sum_{q\mid a}\Gamma_q,\qquad
       \frac1A\sum_{a=1}^A P_a\le\sum_{q\le A}\frac{\Gamma_q}q .
~~~

Two distinct reduced fractions of denominator at most $T$ have circular distance at least $T^{-2}$. Thus $\sum_{q\le T}\Gamma_q\le1+2\epsilon T^2$. Put $Q=\lceil1/P\rceil$. Summing on $2^iQ\lt q\le2^{i+1}Q$ with $2^iQ\lt A$ gives

~~~math
                 \sum_{Q\lt q\le A}\frac{\Gamma_q}{q}
                                  \ll P+A\epsilon .                  \tag{3}
~~~

Fix an even integer $r\ge4$. In this section suppose $3r\epsilon Q^r\lt 1$. Partition the circle into $\lceil1/\epsilon\rceil$ equal half-open cells with centers $x_i$ and masses $p_i$. Their lengths lie between $\epsilon/2$ and $\epsilon$, so $\sum_i p_i^2\le P$. Form the real symmetric matrix

~~~math
        K_{ij}=\sum_{q\le Q}\frac1q
                   \sum_{\substack{0\le b\lt q\\(b,q)=1}}
           \mathbf1_{\|x_i-x_j-b/q\|\le3\epsilon}.
~~~

Replacing a pair by its cell centers changes the difference by at most $\epsilon$. Thus the contribution to the average from $q\le\min(A,Q)$ is bounded by $p^t Kp$.

For any principal submatrix $K_B$ on $N$ cells, its operator norm satisfies

~~~math
      \|K_B\|^r\le\mathop{\mathrm{tr}}(K_B^r)
         \le N\,14^r\sum_{m\le Q^r}\frac{\tau(m)^r}{m}
         \le N\,14^r(1+r\ln Q)^{2^r}.                                \tag{4}
~~~

The first step uses even $r$. Expand the trace over closed walks of $r$ steps, choosing one fraction for each step. The sum of the fractions has distance at most $3r\epsilon$ from zero and denominator at most $Q^r$, hence equals zero modulo one. For denominators $q_1,\ldots,q_r$ of least common multiple $m$, even allowing all numerators gives only $\prod_i q_i/m$ tuples with this property. Indeed the addition homomorphism from the product of cyclic groups of these orders onto the subgroup of order $m$ has fibers of that size. The weights $\prod_i q_i^{-1}$ leave $1/m$. There are at most $\tau(m)^r$ denominator tuples at this $m$. For each fraction tuple the starting cell has $N$ choices and each next center has at most $14$ choices by spacing. This proves (4) using (2).

Here is the norm summation, keeping the exponent of $P$. Put $`B_s=\{i:2^{-s-1}\lt p_i\le2^{-s}\}`$ for $s\ge0$ and $u_s=\min(\sqrt P,2^{-s/2})$. We have $|B_s|\le2^{s+1}$ and $`\|p|_{B_s}\|_2\le u_s`$. Apply (4) to the union of $B_s$ and $B_t$. The block indexed by these rows and columns has operator norm at most the norm on this union, including when $s=t$. Consequently

~~~math
 \begin{aligned}
      p^t Kp
      &\ll(1+r\ln Q)^{2^r/r}
             \sum_{s,t\ge0}(2^{s/r}+2^{t/r})u_su_t
      \\ &\ll r(1+L)P^{1-1/r}(1+r\ln Q)^{2^r/r}.
 \end{aligned} \tag{5}
~~~

Indeed $\sum_s u_s\ll(1+L)\sqrt P$ by splitting at $s_0=\lfloor\log_2(1/P)\rfloor$. Through $s_0$ the weighted sum is at most $`C r\sqrt P\,2^{s_0/r}`$ by geometric summation. Above $s_0$ it is at most $C2^{-s_0(1/2-1/r)}$ since $r\ge4$. This gives $\sum_s2^{s/r}u_s\ll r P^{1/2-1/r}$ with an absolute implied constant.

## The Fourier bound and its constants

Use $`\widehat\mu(m)=\int e^{-2\pi\mathrm i mx}\,d\mu(x)`$. For integer $M\ge1$ the Fejér kernel satisfies

~~~math
 \begin{aligned}
     F_M(x)
       &=\frac1M\left|\sum_{j=0}^{M-1}e^{2\pi\mathrm i jx}\right|^2
           =\sum_{|j|\lt M}(1-|j|/M)e^{2\pi\mathrm i jx},
     \\ F_M(x)&\le\min\left(M,\frac1{4M\|x\|^2}\right),\qquad
     F_M(x)\ge\frac{4M}{\pi^2}\quad\text{if }\|x\|\le\frac1{2M}.
 \end{aligned}
~~~

At zero use the continuous value. These bounds follow from the sine quotient and $2t\le\sin(\pi t)\le\pi t$ for $0\le t\le1/2$.

We will also need a bound on an arbitrary interval of exponents. For any integers $J$, $T\ge1$ and $q\ge1$,

~~~math
      \frac1T\sum_{a=J}^{J+T-1}|\widehat\mu(qa)|^2
                     \le72P\left(q+\frac1{T\epsilon}\right).          \tag{6}
~~~

Use the same equal cells as before, now with no restriction relating $Q$ to $r$. The probability that $X-Y$ lies in any arc of length $z$ is at most $(2z/\epsilon+6)P$. Indeed the differences of cell centers must lie in an arc enlarged by $\epsilon$ on each side. There are at most $2z/\epsilon+6$ possible cyclic index offsets by the cell spacing. The probability of each offset $d$ is $\sum_i p_i p_{i+d}\le P$ by Cauchy–Schwarz.

Each of the sets $`i/M\le\|q(X-Y)\|\lt (i+1)/M`$, $i\ge0$, is covered in the difference variable by at most $2q$ arcs of length $1/(qM)$. On the first set use $F_M\le M$ and on later ones $F_M\le M/(4i^2)$. Since $1+\sum_{i\ge1}1/(4i^2)\lt 3/2$,

~~~math
            \mathbb E F_M(q(X-Y))\le (6/\epsilon+18qM)P .
~~~

Take $M=2T$. For $0\le j\lt T$ the triangular weight is at least $1/2$. All squared Fourier coefficients are nonnegative, so

~~~math
 \begin{aligned}
    \sum_{a=J}^{J+T-1}|\widehat\mu(qa)|^2
       &\le2\sum_{|j|<2T}(1-|j|/(2T))|\widehat\mu(q(J+j))|^2
       \\ &=2\mathbb E\left[e^{-2\pi\mathrm i qJ(X-Y)}F_{2T}(q(X-Y))\right]
         \le2\mathbb E F_{2T}(q(X-Y)).
 \end{aligned}
~~~

Divide by $T$ to obtain (6). In particular taking $J=0$, $q=1$ and $T=1+\lfloor1/\epsilon\rfloor$ gives

~~~math
               \epsilon\sum_{1\le m\le1/\epsilon}
                                |\widehat\mu(m)|^2\le162P.            \tag{7}
~~~

For each $a\le A$ set $M_a=\lfloor1/(2a\epsilon)\rfloor$. We have $M_a\ge1/(4a\epsilon)$ and $a\epsilon\le1/(2M_a)$. The lower Fejér bound yields

~~~math
       P_a\le\pi^2 a\epsilon
                  \left(1+2\sum_{1\le j\lt M_a}|\widehat\mu(aj)|^2\right).
~~~

A positive index $m=aj$ occurs at most $\tau(m)$ times. Average over $a$, use $a/A\le1$, and apply Hölder with (2), (7) and $|\widehat\mu|\le1$. This gives

~~~math
 \begin{aligned}
 \frac1A\sum_{a=1}^A P_a
   &\le \pi^2 A\epsilon+
       2\pi^2\epsilon\sum_{1\le m\le1/\epsilon}\tau(m)|\widehat\mu(m)|^2
   \\ &\le \pi^2 A\epsilon+
      2\pi^2(162P)^{1-1/r}(1+\ln(1/\epsilon))^{2^r/r}.
 \end{aligned} \tag{8}
~~~

Use (8) when $3r\epsilon Q^r\ge1$, so $\ln(1/\epsilon)\le\ln(3r)+r\ln Q$. For the other case use (3) and (5). Together they give

~~~math
        \frac1A\sum_{a=1}^A P_a
          \ll A\epsilon+
          r(1+L)P^{1-1/r}(1+\ln(3r)+r\ln Q)^{2^r/r}.
~~~

For large $L$ take the largest even integer $r$ at most $(\ln L-3\ln\ln L)/\ln2$. Then $r\sim\ln L/\ln2$ and $2^r\ln(1+\ln(3r)+r\ln Q)=o(L)$. After factoring out $P$, the logarithm of the remaining factor is $L/r+o(L/r)$. This proves (1).

## Sharpness for angular probability measures

Let $D$ be the product of the first $s$ primes, take $A=D$, $\epsilon=D^{-4}$ and put equal masses at $i/D$ for $0\le i\lt D$. Then $P=1/D$ and $P_a=\gcd(a,D)/D$ for $a\le D$, since the angular error allowed is below $1/D$. Using $\sum_{m\mid n}\varphi(m)=n$,

~~~math
   \frac1D\sum_{a=1}^D P_a
       =P\sum_{m\mid D}\frac{\varphi(m)}m
       =P\prod_{p\mid D}(2-1/p)
       =P\exp((\ln2+o(1))s).
~~~

Here $L=\ln D\sim s\ln s$. Indeed $D\ge s!$ and the $`s`$th prime is $O(s\ln s)$ by the elementary bound $\pi(2n)\gg n/\ln n$. For that bound use $4^n/(2n+1)\le\binom{2n}{n}\le(2n)^{\pi(2n)}$, since the exponent of each prime in the binomial coefficient gains at most one from each power of the prime through $2n$. Thus $s\sim L/\ln L$ and $A\epsilon=P^3$ is negligible. The constant $\ln2$ in (1) cannot be decreased.

One can keep the same probabilities with no rational differences between distinct points. Use instead

~~~math
         (1+\epsilon\sqrt2/100)\left(\frac{i+1/2}{D}-\frac12\right)
                               \pmod1,\qquad 0\le i\lt D .
~~~

This preserves symmetry under negation. Each multiplied difference changes from the rational grid by at most $a\epsilon/50$. Thus only the previous exact coincidences are counted. This sharpness example concerns angular measures alone. It makes no assertion about realizing them by conjugates of algebraic units.

## Application to powers preserving degree

Let $\beta$ be an algebraic unit of positive log Mahler measure $H$ such that no quotient of distinct conjugates is a root of unity. For each expanding conjugate $\lambda$ put mass $\ln|\lambda|/H$ at $\arg(\lambda)/(2\pi)$, giving $\mu$ in turns. Take $\epsilon=H/(2\pi)$. For each positive integer $a$ the powers of the conjugates remain distinct, so $\mathbb Q(\beta^a)=\mathbb Q(\beta)$ and $\ln M(\beta^a)=aH$. No two distinct conjugates acquire a root of unity as their quotient. Thus $P_a$ is exactly the probability of separation at most $aH$ **in radians** for two independent expanding conjugates of $\beta^a$ sampled with the normalized log weights.

For example, take $H\le k^{-2}$ and suppose $P\le k^{-2}$ for large $k$. Put $A=\lfloor1/(kH)\rfloor$. The average in (1) is $O(1/k)$. Some $a$ among the last $\lceil A/\sqrt k\rceil$ exponents therefore satisfies

~~~math
               aH=\frac{1+O(k^{-1/2})}k,\qquad P_a\ll k^{-1/2}.
~~~

In the opposite direction a positive lower bound at the original scale $H$ persists at every powered scale $aH$ by $P_a\ge P$.

### A window of consecutive exponents

Suppose there is a sequence of these units for which **both** $H\to0$ and $P\to0$. We can sharpen the conclusion for a prescribed scale by first fixing an integer $k$ and then going sufficiently far along the sequence. For every large $k$ and every prescribed integer $s\ge1$ there is one such $\beta$ and a run of $s$ consecutive positive integers $a$ such that, simultaneously,

~~~math
       \frac1k\le aH\le\frac1k+\frac1{k^2},\qquad
       \sup_I \big|\mu_a(I)-|I|\big|\le k^{-2},                              \tag{9}
~~~

where $\mu_a$ is the law of $aX$ in turns and $I$ ranges over all circle arcs with lengths measured in turns. In particular $P_a=aH/\pi+O(k^{-2})$ by conditioning on one of the two angles.

To see this, use (6) on the interval of all $a$ in the displayed range, of length $T\sim1/(k^2 H)$ as $H\to0$ at fixed $k$. Put $\rho=k^{-2}$ and $M=\lceil16/\rho^2\rceil$. If $|\widehat\mu(qa)|\le\rho/(8M)$ for $1\le q\lt M$, then the convolution of $\mu_a$ with $F_M$ has density differing from one by at most $\rho/4$ everywhere by its Fourier expansion. The smoothing moves a point more than $\rho/8$ with probability at most $4/(M\rho)\le\rho/4$ by integrating the upper kernel bound. Enlarge an arc at both ends by $\rho/8$ to bound its original mass above using the smoothed mass and this tail probability. Apply the same argument to its complement for the lower bound. This proves (9) at that $a$.

By (6) and a union bound the fraction failing the Fourier condition is at most

~~~math
      72(8M/\rho)^2 P\sum_{1\le q\lt M}\left(q+\frac1{T\epsilon}\right)
                        \ll k^{20}P
~~~

for $H$ sufficiently small at fixed $k$. Take $T\ge2s$ and this fraction below $1/(2s)$. Partitioning into disjoint runs of $s$ gives a complete run of good exponents. This proves (9).

## Consequence for the prime field comparisons

Under the same sequence hypothesis, take the run in (9). At arbitrarily large primes $p$ admitting reduction of $\beta$ to $x$, all $s$ multipliers $y=x^a$ in the run are distinct and have order at least the bit length $n$ of $p$. For each multiplier use the [ordinary counts and Abel parameter](a-tauberian-converse-at-one-abel-parameter.md#a-statement-in-terms-of-subset-counts) $J,b,D,h=\pi D^2/4,\mathcal A$, and put $G(v)=2\Phi(-\sqrt v)$, $F(v)=1-(1+2v)^{-1/2}$. For some absolute $\eta>0$, simultaneously throughout the run,

~~~math
 \boxed{\begin{aligned}
   |kh-1|+\left|\mathcal A(10^5 h)-F(10^5)\right|&\ll k^{-\eta},
   \\ \frac1k\sum_{j\ge1}|J(j)-b-T_k(j)|&\ll k^{-\eta},
   \\ \frac1k\sum_{j=1}^{\lfloor p/n^{\lceil\log_2 n\rceil}\rfloor}
                                 |J(j)-T_k(j)|&\ll k^{-\eta}.
 \end{aligned}}                                                       \tag{10}
~~~

The constants are absolute. The prime threshold can depend on the chosen unit and run.

Indeed fix the unit and run before choosing the [admitting primes](a-power-saving-test-using-only-matches-between-binary-subsets.md#choosing-the-primes-after-the-block-length). Two powers in the run can coincide on reduction only at primes dividing the norm of their nonzero difference, so we may exclude these finitely many primes. For each $\alpha=\beta^a$ write $H_a=aH$ and $d=\deg\alpha$. Each lift is [reciprocal](asymmetric-widths-for-a-signed-ratio.md#the-entire-original-prime-width) for large $k$. Impose $(n+1)H_a+d\ln(10(n+1))\lt \ln p$ and $d\ln(10(n+1))/(n+1)\le H_a^4$. The norm test then identifies all signed returns and matches through $n$ with those on the order. Testing $X^i-1$ gives eligibility. The embedding box count bounds the log cost per digit of the return by $H_a+H_a^4$. By the [cut state count](the-entire-match-series-in-one-prime-field.md#combining-the-estimates-at-one-fixed-prime) we may also impose $pb\le n^{\lceil\log_2 n\rceil}$, since $pb\ll_\alpha (n+2)^d$ at fixed $\alpha$.

The [exact profile](the-exact-match-profile-through-logarithmically-many-decay-times.md#statement-for-the-finite-counts) gives $h/H_a=1+O(H_a^{1/8})$. Therefore $kh=1+O(k^{-1/8})$. We can apply the [Tauberian angular comparison and power error](a-tauberian-converse-at-one-abel-parameter.md#a-power-error-and-the-angular-interpretation) to this same lift. For clarity, take $n$ so large that $d\le(\ln n)^2$. The lift extracted in that proof has degree $O((\ln n)^2)$ and log measure $O(h)$. Its minimal polynomial and that of $\alpha$ have a common root modulo $p$. If the polynomials were distinct their nonzero resultant would be divisible by $p$, whereas its log absolute value is at most

~~~math
        d d'\ln2+d'H_a+d H'=O((\ln n)^4)<\ln p
~~~

by the product over root pairs, with $d',H'$ the degree and log measure of the extracted lift. Hence the polynomials coincide.

At the radius $h$ of that comparison the pair probability is $h/\pi+O(k^{-2})$ by (9), using arcs of length $h/\pi$ in turns. Thus (7), (9)–(11) of the Tauberian proof give, for some absolute $\eta_0>0$,

~~~math
     |\mathcal A(10^5 h)-F(10^5)|
              +h\sum_{j\ge1}|J(j)-b-G(jh)|
                       \ll k^{-1}+h^{\eta_0}.
~~~

To use the original prescribed $k$, monotonicity and $\sum_{j\ge1}G(jt)=1/t+O(1)$ by integral comparison give

~~~math
   \frac1k\sum_{j\ge1}|G(jh)-G(j/k)|
             \le\left|\frac1{kh}-1\right|+O(1/k).
~~~

The [binomial approximation (2)](an-integer-test-against-one-row-of-pascals-triangle.md#from-the-binomial-row-to-the-normal-tail) costs $O(1/k)$ after normalization. Restoring $b$ through the finite cutoff costs at most $1/k$. This proves (10) with $\eta=\min(\eta_0,1/8)$.

Conversely, (9) for arbitrarily large $k$ gives such a sequence directly by taking one powered unit at each scale. The argument leaves open whether units without torsion quotients can have both vanishing log measure and vanishing pair probability. A sequence with persistent concentration, including a hypothetical sequence of Salem numbers tending to one, would require a different argument.
