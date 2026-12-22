# Combining the fiber bounds on short progressions

## Deterministic and random masks at the original prime

At a [retained change of winning length](all-the-short-progressions-at-a-change-of-word-length.md#a-restriction-on-the-original-minimizing-multipliers), take any minimizing prime and multiplier $(p,x)$ at the new length $`n=n_j`$. Use the parameters of that result,

~~~math
     n_j=2^{j^2},\qquad l=\lfloor n_{j-1}/j^{10}\rfloor,\qquad
     g=\frac{\ln W_j}{n},\qquad T=10^{-6}\frac{\ln(1/g)}g .
~~~

Here $`W_j`$ is the minimum ordinary subset count. Assume $j$ sufficiently large and $g$ sufficiently small. Call a set of positions short if it is contained in an arithmetic progression of at most $l$ positions inside $[0,n)$, with any positive integral step. Our only input on the powers is the cited fiber bound. On every short set $P$ and every integer $2\le B\le e^{T/2}$, the maximum number of representations of any one residue with digits from $0$ through $B-1$ is at most

~~~math
           \exp(\delta_B |P|),\qquad \delta_B=200 B^2 T e^{-2T}.       \tag{1}
~~~

The bound holds for every subset of $P$ and for independently translated digit intervals at its positions.

Take **any** nonempty set $J$ of $M$ positions. Use a fractional cover by short subsets $P$ of $J$, with nonnegative weights $`w_P`$ adding up to at least one at each position. Write

~~~math
         Q=\sum_P w_P,\qquad q=\lceil Q\rceil,\qquad L=M/q .
~~~

We may assume equality at each position, keeping $Q$ unchanged. Indeed, delete that position from a suitable fraction of the sets containing it, splitting weights as necessary and allowing the empty set. These deletions can be made separately at each position.

Write $F(I)$ for the maximum fiber of the binary subset sums on $I$, and $`P_*(I)=2^{-|I|}F(I)`$ for the largest probability under fair bits. All logarithms are natural.

**All masks.** With $b$ the least positive even integer at least $Q$,

~~~math
      \boxed{\displaystyle
          P_*(J)\le
              \left[e^{\delta_B}\left(
                 2^{-b}\binom{b}{b/2}+B^{-1}\right)\right]^{M/b}.}   \tag{2}
~~~

The $B^{-1}$ can be dropped if $b+1\le B$. In particular, as $Q,T\to\infty$,

~~~math
      -\ln P_*(J)\ge(1/2-o(1))\frac M Q\min(\ln Q,T).
~~~

This lower bounds the log number of distinct sums as well. For the entire word one may take $Q=\lceil n/l\rceil$ by partition into intervals. Overlapping progressions and nonuniform choices of moments are allowed below.

**Uniform random masks.** Choose $I$ uniformly among the $k$-subsets of $J$. For $1\le k\le L/4$,

~~~math
       \boxed{\displaystyle
             \ln\mathbb E F(I)
                \le \frac{k^2}L+O\left(\frac{k^3}{L^2}
                                         + k T e^{-2T}\right).}       \tag{3}
~~~

Hence as $T\to\infty$ the binary sums have maximum fiber $\exp(o(k))$ with probability tending to one whenever $k=o(L)$. They are all distinct with probability tending to one if $k=o(\min(\sqrt L,e^{2T}/T))$. In particular there is no logarithmic error from conditioning on the exact sample size.

**At the scale of one progression.** Suppose $q,L,T\to\infty$ and $k/L\to\theta$ with $`0<\theta<\infty`$. With $`I_0(t)=\int_0^1\exp(t\cos(2\pi u))\,du`$, we obtain

~~~math
     \boxed{\displaystyle
          -\ln\mathbb E P_*(I)
                    \ge L\big(\theta/4-\ln I_0(\theta/4)-o(1)\big).} \tag{4}
~~~

The coefficient is strictly positive at every fixed $\theta>0$. Any strictly smaller positive coefficient holds for $`-\ln P_*(I)`$ except on a fraction $`\exp(-\Omega_\theta(L))`$ of the masks, with the implicit constant also depending on the chosen coefficient. A further bound below is better near $\theta=0$. For $k/L,T,L\to\infty$ we also get

~~~math
              -\ln\mathbb E P_*(I)
                    \ge (1/2-o(1))L\min(\ln(k/L),T).
~~~

For $J=[0,n)$ and the interval cover, $L\sim l$, so these assertions apply to masks scattered across the full word. They do not give a positive uniform rate for the whole word when $Q$ grows.

## Fourier moments with arbitrary overlaps

Let $`e_p(y)=\exp(2\pi i y/p)`$ and $`f_i(\xi)=|(1+e_p(\xi x^i))/2|`$. By Fourier inversion,

~~~math
                   P_*(J)\le\mathbb E_\xi\prod_{i\in J} f_i(\xi),
~~~

where $\xi$ is uniform in the prime field. Here is a version of (2) permitting different moment orders even within a single set. Take nonnegative $`\lambda_P`$ with $`\sum_P\lambda_P\le1`$ and nonnegative even integers $`b_{Pi}`$ for $i\in P$ subject to

~~~math
                        \sum_{P\ni i}\lambda_P b_{Pi}\le1
                                      \qquad(i\in J).
~~~

One may use any finite list of short sets with repetitions. For a positive even integer $v$, put

~~~math
    A_B(v)=2^{-v}\binom v{v/2}+
                         \frac{1_{\{v+1>B\}}}{B}.
~~~

Then, with a separate $`B_P`$ allowed at each set,

~~~math
     P_*(J)\le
        \prod_P \left[\prod_{i\in P:\, b_{Pi}>0}
                       e^{\delta_{B_P}} A_{B_P}(b_{Pi})
                    \right]^{\lambda_P}.                             \tag{5}
~~~

Indeed $`f_i\le1`$, so Hölder bounds the Fourier average by the product of the moments $`\mathbb E_\xi\prod_{i\in P}f_i^{b_{Pi}}`$ to the powers $`\lambda_P`$, padding with a constant factor if needed. For an even power $v$, $`f_i^v`$ is the characteristic function of $x^i$ times a centered $\mathrm{Bin}(v,1/2)$ digit. Thus the moment is a return probability for independent digits. Omit the zero powers.

For each digit separately partition the integers into intervals of length $`B_P`$. There is a choice with the sum of the maxima of its point masses over these intervals at most $`A_{B_P}(v)`$. If the support fits in one interval this is immediate. Otherwise average over the $`B_P`$ possible shifts of the partition. The interval containing zero contributes the peak. By unimodality, every other interval contributes the mass at its closest point to zero. Each positive integer is such a point in one partition, as is each negative integer. This gives an average at most the peak plus $`1/B_P`$. On each product of intervals the number of representations is bounded by (1) on the active positions. Sum the products of the maxima to get (5). Taking $`\lambda_P=w_P/b`$ and all $`b_{Pi}=b`$ gives (2). The asymptotic bound uses $B=\lfloor e^{T/2}\rfloor$ and the central binomial estimate.

The same proof treats independent uniform digits of different lengths $`A_i\ge2`$ in place of fair bits. In (5) replace $`A_B(v)`$ at site $i$ by

~~~math
   \Pr(D_1+\cdots+D_{v/2}=D_{v/2+1}+\cdots+D_v)
                           +\frac{1_{\{v(A_i-1)+1>B\}}}{B},
~~~

where the $`D_j`$ are independent uniform digits in $`[0,A_i)`$. The difference of two such digits has a symmetric unimodal law on the integers, and so does a sum of independent copies. This proves the partition estimate with the new peak and support length.

## A generating function for short relations

For $z\ge0$ let

~~~math
     C_J(z)=\sum_{\substack{a\in\{-1,0,1\}^J
                             \\ \sum_i a_i x^i=0}}
                              z^{|\mathrm{supp}(a)|}
            =\mathbb E_\xi\prod_{i\in J}
                    \big(1+2z\cos(2\pi\xi x^i/p)\big).
~~~

Both the expansion with nonnegative coefficients and the product will be useful. For $0\le z\le1/2$ the factors are nonnegative. Apply Hölder with weights $`w_P/Q`$ and increase the $L^Q$ norms to $L^q$ norms. Thus $`C_J(z)`$ is at most the product, with exponents $`w_P/q`$, of the averages over $\xi$ of the $`q`$th powers of the corresponding products on $P$.

Write $u=qz$ and define $`c_a`$ by

~~~math
             (1+z(t+t^{-1}))^q=\sum_{a=-q}^q c_a t^a.
~~~

These coefficients are symmetric, nonnegative and unimodal. Indeed the initial sequence is so, and convolution preserves these properties by writing each such sequence as a nonnegative combination of indicators of centered integer intervals. We have

~~~math
    c_0\le\sum_{j\ge0}\frac{u^{2j}}{(j!)^2}\le e^{u^2},\qquad
    c_1\le u c_0,\qquad
    \sum_{|a|>h}c_a\le\sum_{j>h}(2u)^j/j!.
~~~

For the second inequality compare the terms using $j+1$ forward and $j$ backward steps to those using $j$ of each. The last bound just counts all terms with more than $h$ nonconstant factors.

Choose an odd $B=2h+1$ in the range of (1). With $v=\min(1,u)$ we claim

~~~math
       C_J(z)\le
        \left[c_0\big(1+v(e^{\delta_B}-1)\big)
                          +\sum_{|a|>h} c_a\right]^{M/q}.              \tag{6}
~~~

For each $P$ the averaged product is a weighted count with weights $`c_a`$ per digit. Fix all positions with $`|a|>h`$ and their digits. At each remaining position its weight is at most $`c_0`$ times the probability that its digit is allowed by this random rule. Independently with probability $v$ allow the full interval $[-h,h]$, and otherwise allow only zero. This dominates all the weights because $`c_a\le v c_0`$ for $`0<|a|\le h`$. Conditional on the allowed positions, (1) bounds the number of assignments hitting the required residue by $`e^{\delta_B}`$ to the power of the number of allowed positions. Averaging gives the first term of the bracket per remaining position. Summing over all tail choices gives the whole bracket to the power $`|P|`$. Now $`\sum_P w_P|P|=M`$, proving (6). The factor $v$ keeps the cost of (1) proportional to the number of sampled positions in the sparse range.

## Sampling exactly k positions

Fix a reference bit assignment in a largest fiber on $I$. Subtract it from the others and from itself. This injects that fiber into the signed relations supported in $I$, so $`F(I)\le C_I(1)`$. The probability that $I$ contains a prescribed support of size $a$ is at most $(k/M)^a$. Thus

~~~math
                         \mathbb E F(I)\le C_J(k/M).
~~~

For $k\le L/4$ use (6) with $u=k/L$ and $B=5$. The log of its bracket is at most $u^2+O(u T e^{-2T}+u^3)$ by the displayed coefficient bounds. This proves (3). The asserted high probability statements follow by Markov, using $F(I)-1$ in the injective range.

For fixed $u\ge0$ and $q,T\to\infty$, let $z=u/q$. The constant term $`c_0`$ converges to $`I_0(2u)`$ by integrating the polynomial on the unit circle. This also holds if $qz\to u$. Taking odd $B\to\infty$ in (6) gives

~~~math
                  \ln C_J(z)\le L(\ln I_0(2u)+o(1)).
~~~

In particular $`-\ln\mathbb E P_*(I)\ge L(\theta\ln2-\ln I_0(2\theta)-o(1))`$ at the scale of (4).

## From the critical scale to the full word

For $k\ge3$, put $\eta=(k-\sqrt{2k})/M$ and $a=q\eta/4$. We prove the finite estimate

~~~math
       \mathbb E P_*(I)
             \le 2\left[e^{\delta_B}
                    \big(e^{-a} I_0(a)+1/B\big)\right]^L .           \tag{7}
~~~

Form a mask $U$ by selecting each position of $J$ independently with probability $\eta$. Its size has mean $k-\sqrt{2k}$ and variance at most $k$, so $`\Pr(|U|\le k)\ge1/2`$ by Chebyshev. The maximum atom decreases weakly on adding a site by convolution. Conditional on size, $U$ is uniform among masks of that size. Coupling sizes by a random ordering therefore gives $`\mathbb E P_*(I)\le2\mathbb E P_*(U)`$.

Use $`|\cos t|\le(3+\cos(2t))/4`$, which follows by squaring $`1-|\cos t|`$. By Fourier inversion and independence of the mask,

~~~math
        \mathbb E P_*(U)\le
           \mathbb E_\xi\prod_{i\in J}
                 \left(1-\frac\eta4+\frac\eta4\cos(2\pi\xi x^i/p)\right).
~~~

Apply the same fractional Hölder bound as in (6). For each position the $`q`$th power is the characteristic function of $x^i$ times a sum of $q$ independent digits of law $(\eta/8,1-\eta/4,\eta/8)$ on $-1,0,1$. This sum has a symmetric unimodal law with peak

~~~math
      \int_0^1\left(1-\frac\eta4(1-\cos(2\pi u))\right)^qdu
              \le e^{-a} I_0(a).
~~~

The partition argument in (5) proves (7).

As $k/L\to\theta>0$ and $L,T\to\infty$, $a\to\theta/4$. Taking $B=\lfloor e^{T/2}\rfloor$ proves (4), even without requiring $q\to\infty$. The strict positivity follows by integrating $`e^{-a(1-\cos(2\pi u))}<1`$ away from the endpoints. For $k/L\to\infty$, use $`e^{-a}I_0(a)\ll1/\sqrt a`$ by the Gaussian integral and $1-\cos(2\pi u)\gg\min(u,1-u)^2$. This yields the stated bound above the critical scale. All estimates use only the original prime field after the short-progression bound (1).
