# All bounded sums on every sparse mask at the critical width

Let $p$ be an odd prime and $x\in\mathbb F_p^\times$. Write $g_i=x^i$ for $0\le i<N$. Let $a\to0$ and $M=aN\to\infty$. Put

~~~math
              C_n(\xi)=\frac1n\sum_{i=0}^{n-1}
                      \cos(2\pi\xi x^i/p)
~~~

for uniform $\xi\in\mathbb F_p$. Suppose

~~~math
     \mathbb E e^{M C_N}\le e^{o(M)},\qquad
     \Pr\{C_N\ge1-o(1)\}\ge e^{-M-o(M)}.                               \tag{1}
~~~

These follow from the [small critical value and a single large coefficient](primitive-returns-or-complementary-fourier-averages.md#from-a-coefficient-to-a-positive-angular-average) at weight asymptotic to $M$. The first follows by comparison with the signed partition at $a/2$, since $Na^2=o(M)$. The second is equation (4) there with one mask. No conditions at larger widths are needed.

**Theorem.** For any fixed $B<\infty$, uniformly on **every** mask $I\subseteq[0,N)$ of size at most $BM$,

~~~math
 \boxed{\displaystyle
 \ln\#\left\{\sum_{i\in I}c_i x^i:
              c_i\in\mathbb Z,\ \sum_{i\in I}c_i^2\le BM\right\}
                                    \le M+o(M).}                       \tag{2}
~~~

In particular an arbitrary fixed finite alphabet of integer digits on $O(M)$ sites gives this bound, increasing $B$ if needed. This controls every output, including those attained by only one choice of digits. The positions can be selected after seeing $p,x$.

There is a version allowing a collection of composite steps. Let $R_1,\ldots,R_l$ be integer polynomials of degree below $N$, and write $`\|R_j\|_1`$ for the sum of the absolute values of the coefficients. If

~~~math
                        \sum_{j\le l}\|R_j\|_1^2\le BM,
~~~

then

~~~math
  \ln\#\left\{\sum_{j\le l}c_j R_j(x):
              c_j\in\mathbb Z,\ \sum_{j\le l}c_j^2\le BM\right\}
                                 \le M+o(M).                           \tag{3}
~~~

Thus one can also bound all simultaneous sums and differences of a fixed number of such sets of readings. They need not use the same masks or steps. Just concatenate the lists and add the budgets.

## Extending the frequency window by a small amount

We first give a finite-width consequence of the two bounds in (1). Fix $\delta>0$ and $T>1$ and let $h=\lceil\delta N\rceil$, $n=N+h$. With probability at least $e^{-an-o(M)}$ we have

~~~math
          \sum_{i=0}^{n-1}(1-\cos(2\pi\xi x^i/p))
                                        \le\frac{2h}{T-1}.            \tag{4}
~~~

The error in the probability may depend on the fixed parameters.

For $t\ge0$ put $F_j(t)=\mathbb E e^{tj C_j}$ and $F_0(t)=1$. Then $\ln F_j(t)$ is convex in the integer width $j$. To check this, for arbitrary finite nonnegative site couplings the tilted mean of each cosine is increasing in every coupling. The derivative is a covariance. In the two-copy covariance formula replace the two frequencies by the sum and difference of two independent uniform frequencies. This preserves their law because $p$ is odd. The two cosine differences give a product of sine factors with matching indices in each copy, and the weights become products of $\exp(2t_i\cos u_i\cos v_i)$ at the corresponding angles. Expanding in each $t_i$ leaves a sum of nonnegative constants times squares of real integrals, as in the [two-copy argument](a-contour-shift-and-a-zero-interval-for-the-sparse-pressure.md#monotonicity-of-the-local-expectations). By translation of sites, which rescales the frequency, the log increment at each step integrates the mean at site zero as its coupling goes from zero to $t$ in the presence of the later sites. Adding later sites increases this increment.

The near-one event in (1) gives $\ln F_N(Ta)\ge(T-1)M-o(M)$. By the convexity just proved and the trivial cost $a$ per added site at coupling $a$,

~~~math
          \ln F_n(Ta)\ge (T-1)an-o(M),\qquad
          \ln F_n(a)\le ah+o(M).
~~~

Outside (4), splitting $Ta=a+(T-1)a$ bounds the contribution to $F_n(Ta)$ by

~~~math
                       e^{(T-1)an-2ah} F_n(a)
                           \le e^{(T-1)an-ah+o(M)}.
~~~

Since $ah\ge\delta M$, this is negligible. Inside (4) the integrand is at most $e^{Tan}$, proving the probability bound.

## Translating any prescribed list of steps

Write $d_i=1-\cos(2\pi\xi x^i/p)$. On the event (4), for each $0\le i<N$ we have

~~~math
                    \frac1h\sum_{u=0}^{h-1} d_{i+u}
                                      \le 2/(T-1).
~~~

For $R_j(X)=\sum_i b_{ji}X^i$ telescoping a product of unit complex numbers, followed by Cauchy–Schwarz, gives

~~~math
   1-\cos(2\pi\xi x^u R_j(x)/p)
                     \le \|R_j\|_1\sum_i |b_{ji}|d_{i+u}.
~~~

This uses $|1-z|^2=2(1-\Re z)$ for $|z|=1$ and permits negative coefficients. Sum over $j$ and average over $u$. For at least half the shifts the resulting cost is at most $4BM/(T-1)$. For each shift the product $x^u\xi$ is uniform before imposing the event. Averaging thus gives

~~~math
   \Pr\left\{\sum_j (1-\cos(2\pi\xi R_j(x)/p))
                       \le\frac{4BM}{T-1}\right\}
                      \ge \tfrac12 e^{-an-o(M)}.                      \tag{5}
~~~

No exceptional list has been discarded. The bound uses the original event and uniform frequency rescaling for each list individually.

## Passing from a Gaussian peak to every individual reading

Fix $\sigma>0$ and use independent integer-valued digits $D_j$ with probabilities proportional to $\exp(-d^2/(2\sigma^2))$. For $-\pi\le\theta\le\pi$ their characteristic function satisfies

~~~math
  \mathbb E e^{i\theta D_j}
       =\frac{\sum_{m\in\mathbb Z}e^{-\sigma^2(\theta+2\pi m)^2/2}}
              {\sum_{m\in\mathbb Z}e^{-\sigma^2(2\pi m)^2/2}}
       \ge e^{-\sigma^2\theta^2/2}
       \ge e^{-(\pi^2/4)\sigma^2(1-\cos\theta)} .
~~~

The identity follows by taking Fourier coefficients of the periodized Gaussian, using the elementary Gaussian integral. For the first inequality pair $m$ with $-m$ and use $\cosh y\ge1$. For the second use $\sin(|\theta|/2)\ge|\theta|/\pi$.

Put $S(c)=\sum_j c_j R_j(x)$ and $p_0=\Pr(S(D)=0)$. The Fourier integrand for $p_0$ is nonnegative. Restricting it to (5) yields

~~~math
          p_0\ge\tfrac12\exp\left(-an-o(M)
                       -\frac{\pi^2\sigma^2 BM}{T-1}\right).
~~~

For an arbitrary vector $c\in\mathbb Z^l$, translating the zero fiber gives the exact formula

~~~math
  \Pr(S(D)=S(c))
      =p_0 e^{-\|c\|_2^2/(2\sigma^2)}
          \mathbb E\left[e^{-\langle c,D\rangle/\sigma^2}
                                      \mid S(D)=0\right]
      \ge p_0 e^{-\|c\|_2^2/(2\sigma^2)} .
~~~

The conditional digit law is symmetric, proving the inequality. Each distinct reading from the ball therefore has probability at least $p_0 e^{-BM/(2\sigma^2)}$, even if its chosen representative is exceptional. Summing over distinct readings bounds the upper limit of their log count divided by $M$ by

~~~math
                 1+\delta+\frac{\pi^2\sigma^2 B}{T-1}
                                     +\frac{B}{2\sigma^2}.
~~~

Take $T\to\infty$, then $\sigma\to\infty$, then $\delta\downarrow0$. All estimates were uniform in the list for fixed $B$, proving (3) and hence (2).

## A direct test using only subset sums

The maximum size $b_N$ of a set of positions with all binary subset sums distinct now satisfies

~~~math
                    b_N\le (1+o(1))\,M/\ln2 .                         \tag{6}
~~~

Indeed if it exceeded $(1+\epsilon)M/\ln2$ for fixed $\epsilon>0$, take just that many positions, rounded up, and use (2). The same test works for digits $0,\ldots,q-1$ at any fixed $q\ge2$, with $\ln q$ in the denominator. It also applies to a list of sparse polynomials of uniformly bounded coefficient one-norm.

There is a matching conclusion about a single sparse mask. In the [small critical value construction](a-single-weight-at-the-critical-value-or-more-primitive-returns.md) take any of the supports $E$ supplied at $k\sim M$ on the slow diagonal. Its number of distinct **ordinary** sums is at least $e^{(\ln 2-o(1))M}$. Its number of sums with coefficients $0,1,2$ is at most $e^{M+o(M)}$. Thus the mean size of a nonempty ternary fiber is at least

~~~math
                          e^{(\ln3-1-o(1))M}.
~~~

Moreover the fraction of ternary words in fibers smaller than $e^{(\ln3-1-\epsilon)M}$ is at most $e^{-\epsilon M+o(M)}$. This is true simultaneously for every support of size $k\sim M$ for the ternary assertion. The binary assertion uses the special supports.

The new restriction is strongest at widths for which there is no a priori estimate $e^{M+o(M)}$ for the entire ordinary support. The same bound on **all** binary sums on the full interval does not follow from (2) alone, since $N/M=1/a$ is unbounded. It remains open to exclude the coexistence of these sparse-mask bounds with the required large primitive families.

## Sharpness on one random binary mask

In fact (1) forces a single ordinary binary sumset realizing the exponent in (2). Take $`I_*`$ by keeping each position independently with probability $2a$. Write $D$ for its binary sumset and $`q(I_*)`$ for the collision probability of two independent fair binary sums on that mask. Then

~~~math
 \begin{aligned}
     \mathbb E_{I_*} q(I_*)
          &= \mathbb E_\xi\prod_{i\lt N}\big(1-a(1-\cos(2\pi\xi x^i/p))\big)
          \\ &\le e^{-M}\mathbb E_\xi e^{M C_N}\le e^{-M+o(M)} .
 \end{aligned}
~~~

The identity uses the one-site collision factor $(1+\cos\theta)/2$ when retained. By Markov and binomial concentration, with probability tending to one $`|I_*|=(2+o(1))M`$ and $`q(I_*)\le e^{-M+o(M)}`$, choosing the errors to decrease sufficiently slowly. Consequently $`|D|\ge 1/q(I_*)\ge e^{M-o(M)}`$. The reverse exponent follows from (2).

Fix any one such $`I_*`$. For every set $A$ of outputs in (3), the same theorem applied to concatenated lists yields

~~~math
    \ln |D|=M+o(M),\qquad \ln|D-D|=M+o(M),\qquad
                      \ln|A+D|\le M+o(M).                             \tag{7}
~~~

In particular there is a set $X_A$ with

~~~math
                |X_A|\le e^{o(M)},\qquad A\subseteq X_A+D-D .
~~~

Indeed take a maximal disjoint family of translates $x+D$ with $x\in A$. Its size is bounded by $|A+D|/|D|$, and maximality gives the covering. The same $D$ works simultaneously for every list at each fixed budget, and $D$ itself is an ordinary sumset of powers. The translating sets $X_A$ are allowed to vary.

## One difference set containing the entire power list

Augment the chosen mask by an inclusion-maximal dissociated subset of the $N$ sites, of size at most $(1+o(1))M/\ln2$ by (6). Write $D'$ for its enlarged ordinary sumset and $K=D'-D'$. Maximality means each omitted power is a signed sum of the dissociated powers, since adding it creates a relation with its coefficient equal to $1$ or $-1$. Thus

~~~math
         \{1,x,\ldots,x^{N-1}\}\subseteq K,\qquad
         \ln |K|=\ln|K+K|+o(M)=M+o(M).
~~~

The sizes follow by (2) for coefficients from $-2$ through $2$ and the inclusion of $D$. In fact, uniformly for every integer $j$,

~~~math
             \ln|K+x^jK|\le M+a\min(|j|,N)+o(M).                      \tag{8}
~~~

For $|j|\ge N$ use $|K|^2$. For the remaining shifts use the following extension of the upper bound.

For every $N\le W\le2N$ the binary and bounded-digit conclusions (2) and (3) hold with $W,aW$ replacing $N,M$ on both sides, even using only the near-one event of (1) at width $N$. Indeed fix $h'=\lceil\delta W\rceil$ and $m=W+h'$. The width convexity above gives $\ln F_m(Ta)\ge(T-1)am-o(M)$ uniformly in $W$ for fixed $T>1$. Outside $C_m\ge1-2/T$ the integrand is at most $e^{(T-2)am}$. Thus this event has probability at least $e^{-am-o(M)}$. In the averaging argument (5) use $h'$ shifts and replace $2/(T-1)$ by $2m/(Th')$ as the upper bound on each averaged deficit. This tends to zero as $T$ increases at fixed $\delta$. The Gaussian argument and the same order of limits therefore give the claimed bound. Multiplying the output by a common power of $x$ allows any interval of length $W$. Apply this to $K+x^jK$ with $W=N+|j|$, since the number of used positions is $O(M)$ with absolute coefficients at most two.

The same extension shows that the binary upper bound at width $N$ itself requires only the near-one event. The first bound in (1) provided the matching lower estimate via the random mask.

## A test at one mask size and one coefficient

Assume only the **first** bound of (1). Take any integers $s\sim2M$, and let $I$ be uniform among the $s$-subsets of $[0,N)$. Write $Y_I$ for the number of ordinary binary sums, $q(I)$ for the collision probability of two independent fair binary sums and $A_k$ for the number of signed returns of weight $k$ in the full interval. The following are equivalent.

1. The second bound of (1) holds.
2. Every mask of size $s$ has $\ln Y_I\le M+o(M)$ uniformly.
3. A fraction at least $e^{-o(M)}$ of masks of size $s$ have $\ln Y_I\le M+o(M)$.
4. The mean collision probability satisfies $\mathbb E_I q(I)\ge e^{-M-o(M)}$.
5. At one weight $k\sim M$ we have $A_k(a/2)^k\ge e^{-o(M)}$.

Under any of them, for a proportion tending to one of masks of size $s$,

~~~math
             \ln Y_I = -\ln q(I)+o(M)= M+o(M).                         \tag{9}
~~~

In particular a single test on a thin family at one size forces (2) and (3) of the theorem for **all** fixed budgets, including composite steps. Here (2) and (3) refer to the displayed bounds near the start.

The implications from 1 through 4 follow from the theorem, inclusion and $q(I)\ge1/Y_I$. For a direct proof that 4 implies 1, average the one-site collision factors over distinct sites. The mean product of $s$ nonnegative entries sampled without replacement is at most the $s$-th power of their mean. Indeed replacing two entries by their mean can only increase the elementary symmetric sum, and repeatedly averaging a largest and a smallest entry yields the constant list in the limit. Hence

~~~math
            \mathbb E_I q(I)\le
            \mathbb E_\xi \left(\frac{1+C_N(\xi)}2\right)^s .
~~~

Write $d=1-C_N\in[0,2]$. The integrand is at most $\exp(-Md-Md^2/4+o(M))$ by the quadratic upper bound for $\ln(1-d/2)$. By the first bound of (1) the contribution from $d\ge\epsilon$ is at most $e^{-(1+\epsilon^2/4)M+o(M)}$ for every fixed $\epsilon>0$. The entire mean is at most $e^{-M+o(M)}$, which gives (9) using Markov's inequality and condition 2. Under condition 4 the probability of $d<\epsilon$ is at least $e^{-M-o(M)}$. Let $\epsilon$ decrease sufficiently slowly to get 1.

For the coefficient statement, denote falling factorials by $(b)_k$. Averaging over masks gives the exact positive transform

~~~math
     \mathbb E_I q(I)=\sum_{k=0}^s A_k(a/2)^k w_k,\qquad
            w_k=2^{-s}\frac{(s)_k}{a^k(N)_k}.                         \tag{10}
~~~

Each signed difference with $k$ nonzero entries has conditional probability $2^{-s-k}$ when its support lies in $I$. The total mass $\sum_k A_k(a/2)^k$ at the critical activity is at most $\mathbb E e^{M C_N}\le e^{o(M)}$ by Fourier inversion and $1+y\le e^y$.

For $u=k/M$, uniformly in $k\le s$, Stirling's formula with $0\ln 0=0$ gives

~~~math
           \frac{\ln w_k}{M}
                = -u-(2-u)_+\ln((2-u)_+) + o(1).
~~~

Indeed $\ln (N)_k=k\ln N+O(s^2/N)$, and the two factorials of $s$ and $s-k$ give the remaining terms. The positive part handles $s$ just above $2M$. The limiting function has unique maximum $-1$ at $u=1$. Thus condition 5 implies 4. Conversely under 4 some individual term must be at least $e^{-M-o(M)}$, since $\ln(s+1)=o(M)$. The total mass bound forces its weight to satisfy $k\sim M$ and then gives 5.

There is also a conclusion **inside** the individual masks. Except for an exponentially small fraction of masks for each fixed $\epsilon>0$, the conditional probability that two colliding binary words differ at a number of sites outside $[(1-\epsilon)M,(1+\epsilon)M]$ is exponentially small in $M$. In fact the contribution to (10) outside this window is at most $e^{-(1+c_\epsilon)M}$ for some $c_\epsilon>0$ by the strict maximum. Use Markov and the uniform bound $q(I)\ge e^{-M-o(M)}$ from condition 2. Consequently for a proportion tending to one of these masks, **within the mask** at some weight $k\sim M$ there are at least

~~~math
                   \exp\big((3\ln2-1-o(1))M\big)
~~~

signed returns. Choose a slowly narrowing window, select a weight with collision contribution at least $e^{-M-o(M)}$, and multiply by $2^{s+k}$.

## Why the intermediate levels alone need care

Consider the exact reductions of a sequence of units with log measure $H\sim a$, degree $d$, and $d\ln(2N)=o(M)$. Assume $\ln Z_{[0,N)}(a/2)=o(M)$ and equality of all signed return partitions with their native counterparts. In this long-width setting **every** fixed intermediate level $0<u<1$ occurs at the optimal exponent by padding, even without first finding two large primitive parts.

Indeed write $j=\lfloor uN\rfloor$. For any fixed $\lambda>1$ the biased binary collision and embedding estimates give

~~~math
  \ln Z_{[0,j)}(\lambda a/2)\ge
       j\ln(1+\lambda a)-jH-d\ln(6j)
                    =(\lambda-1)aj-o(M).
~~~

The upper estimate follows from $Z_{[0,j)}(a/2)\le Z_{[0,N)}(a/2)$ and $\partial_z\ln Z_{[0,j)}(z)\le2j$ for $0\le z\le1/2$. Thus under the $\lambda a/2$ tilt the occupied count divided by $aj$ concentrates at $\lambda$. Use the exponential moment at a small positive and negative parameter, as in the [coefficient proof](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#pressure-and-coefficients). Undoing the tilt and taking $\lambda\downarrow1$ slowly gives a single coefficient of weight $k\sim aj$ with total weight at $a/2$ at least $e^{-o(M)}$. To select one weight we only need the $O(M)$ weights in a fixed relative window.

Pad with zeros to width $N$ and apply the [positive angular estimate (4)](primitive-returns-or-complementary-fourier-averages.md#from-a-coefficient-to-a-positive-angular-average) with the prefix and its complement as masks. This gives normalized real averages $u+o(1)$ and $o(1)$ on the two pieces, with total probability $e^{-uM+o(M)}$. The complementary construction uses the suffix. In particular a proof seeking a strict saving at the intermediate levels must use a restriction that obstructs this padding, such as extra conditions on the local profiles or a suitable choice of shorter widths.
