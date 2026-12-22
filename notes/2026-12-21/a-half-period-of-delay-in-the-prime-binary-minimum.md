# A half period of delay in the prime binary minimum

Use the [original binary counts and the odd frequency test](a-tauberian-test-at-one-odd-frequency-for-the-original-binary-counts.md#one-integer-per-length). We increase the range of frequencies by keeping each decrease of the minimum separate. Even a completely irregular delay in a decrease makes a nonnegative contribution if it lasts at most half a period.

## Range at the original prime size

At $n=2^j$, $j\ge2$, use primes of bit length $`b_j\ge n`$ and multipliers of order at least $`b_j`$. Let $`W_j`$ be the least number of distinct subset sums on the first $n$ powers. In this note $`b_j`$ is the prime bit length. Put

~~~math
 \rho=\frac{\ln2}{300},\qquad
 u_j=\ln\frac{2^j}{\min(2^j,300\lceil\log_2 W_j\rceil)},
 \qquad u_0=u_1=0,\qquad
 V=\ln\frac{\rho}{\min(\rho,h)}
~~~

where $h$ is the infimum of positive log Mahler measures of algebraic units. Allow $V=+\infty$.

**Theorem 1.** Take $`b_j=2^j`$, or any larger bit lengths. For every fixed real $C$, uniformly over the odd integers $q$ in the indicated range, with $z=\exp(\pi i q/(N+1))$,

~~~math
 \boxed{\displaystyle
 A_N(q):=\frac12\Re\left[(1-z)\sum_{j=1}^N u_j z^j\right]
     \longrightarrow V,\qquad
   1\le q\le \frac{N+1}{\log_2 N-C}.}                                \tag{1}
~~~

Likewise if $N=rL$ for positive integers $r,L$ with $r$ odd, then

~~~math
 \boxed{\displaystyle
   \frac1L\sum_{j=1}^N(-1)^{\lfloor(j-1)/L\rfloor}u_j
            \longrightarrow V,\qquad L\ge \log_2 N-C .}             \tag{2}
~~~

In (1) the previous range ended at $(N+1)/\ln^2(2N)$. In (2) the alternating blocks may now have length just $`\lceil\log_2 N\rceil`$. A bound independent of $N$ for either test along one subsequence would suffice for the gap. At the end we prove an exact comparison of the minimizing partitions using bit lengths as small as $c n\ln n$ for every fixed $c\gt0$ in the low range.

## An inequality for delayed increases

Let $`v_0=0`$ and $`d_i=v_i-v_{i-1}\ge0`$. Extend $v$ by zero to negative indices. Suppose that for $1\le j\le N$ and an integer $l\ge0$,

~~~math
                  v_{j-l}\le a_j\le v_j .
~~~

Take weights $`w_j=P_j-P_{j+1}`$ with $`P_{N+1}=0`$. We can express $`a_j`$ as a sum of portions of the $`d_i`$, $1\le i\le j$, using the full $`d_i`$ when $i\le j-l$. For example intersect the interval $`[0,a_j]`$ with $`[v_{i-1},v_i]`$ and use its length. Thus each $`d_i`$ enters $`\sum_{j\le N} w_j a_j`$ with a coefficient between

~~~math
       P_i-\sum_{j=i}^{\min(N,i+l-1)}(w_j)_+
       \quad\text{and}\quad
       P_i+\sum_{j=i}^{\min(N,i+l-1)}(-w_j)_+.                      \tag{3}
~~~

Take $`P_j=(1+\cos(j\theta))/2`$, with $\theta=\pi q/(N+1)$ as in (1). Then $`w_j`$ are the weights of $`A_N`$. If $l\theta\le\pi$, both endpoints in (3) lie in $[0,1]$. Indeed the sum of the positive drops is bounded by the total downward variation of $P(x)=(1+\cos x)/2$ on the continuous arc starting at $i\theta$ of length $l\theta$. It is at most $P(i\theta)$. This is immediate on a monotone arc or one passing through a minimum. On an arc containing a maximum, let $a,b$ be the distances from that maximum to the two endpoints. Then

~~~math
        \cos a+\cos b=2\cos((a+b)/2)\cos((a-b)/2)\ge0 ,
~~~

so the sum of the two endpoint values is at least one. This proves the claim for the downward variation, and applying it to $1-P$ handles the upward variation.

For (2), $`P_j`$ is the suffix sum of the alternating weights, decreasing linearly from one to zero and then increasing back to one in blocks of $L$ steps. The same assertion holds for $l\le L$. On an interval passing through a maximum the endpoint values now sum to $2-(a+b)/L\ge1$ in units of steps. These arguments apply also for a delay truncated by the final endpoint.

We will use $`a_j`$ obtained by clipping $`u_j`$ to the allowed interval. If $`\sum_j|u_j-a_j|=O(1)`$, the resulting error is $O(\theta)$ or $O(1/L)$ respectively. For convergence to infinity it suffices that the coefficients in (3) are nonnegative and the actual coefficient of each fixed $`d_i`$ tends to one. For the latter it is enough that each fixed increase is fully included from some fixed index onwards, even when $l$ grows with $N$.

## From native minima to smaller primes

Write $`s_j`$ for the minimum of the log number of ordinary binary readings divided by $n=2^j$ over nontorsion algebraic units. It agrees eventually with the minimum using $n^2$-bit primes by the [partition comparison](../2026-12-19/a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). Put

~~~math
 v_j=\ln\frac{\rho}{\min(\rho,s_j)},\qquad
 t_j=2^{-j}\ln W_j .
~~~

Take $`v_0=v_1=0`$. Concatenation makes $`s_j`$ nonincreasing, and inclusion of the shorter word gives $`s_{j+1}\ge s_j/2`$. We have $`v_j\uparrow V`$. In fact, if $`s_j\lt\rho`$, the [small count converse and volume bound](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) give $`s_j\ge H\ge h`$ at a minimizing unit of log measure $H$. Conversely every fixed unit of degree $d$ gives $`s_j\le H+(d/n)\ln(8n)`$ by norm packing.

Here is the delay bound using the actual degree. If $`s_i\lt\rho`$, let $d$ be the degree of a native minimizer at width $2^i$. Then

~~~math
       d\le 2^i,\qquad d=o(2^i)\quad(i\to\infty,\ s_i\lt\rho).
                                                                         \tag{4}
~~~

The first bound follows from a collision. By [joining overlapping windows](../2026-12-19/bounded-expansion-or-exponential-growth-at-the-original-bit-length.md#recovering-more-than-the-projection-error-by-overlap) in the order of this unit, with $d$ shared positions,

~~~math
              2^i s_i\ge (2^i-d)H+d\ln(3/2).
~~~

Indeed the shared positions are a basis, and the log count at every longer width $w$ is at least $wH$ by the same volume bound. Thus $`d/2^i\le(s_i-h)/(\ln(3/2)-\rho)\to0`$ whenever the low range occurs.

There is an absolute $`c_0\gt0`$ such that at every sufficiently large $j\ge i$ with $`d\ln(2d)\le c_0 b_j`$ we have

~~~math
                              t_j\le s_i .                            \tag{5}
~~~

Use the [small constant prime estimate](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#exact-comparison-and-the-exceptional-set) for the field of the minimizing unit. The discriminant has logarithm at most $d\ln d+2dH$ by Hadamard. At a degree-one prime in the dyad the order is at least $`b_j`$ since the norm of each of the first $`b_j-1`$ powers minus one has log absolute value at most $`d\ln2+b_j H\lt(b_j-1)\ln2`$. Reduction can only decrease support. Concatenate $2^{j-i}$ blocks at that reduction to obtain (5).

In the case $h=0$ the [modular improvement bound (3)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments) gives

~~~math
    (s_j-t_j)_+\ll\exp(-c\ln(1/s_j)/(s_j-s_{j+A})),
             \qquad \sum_{j\ge2}(u_j-v_j)_+\lt\infty .              \tag{6}
~~~

Here $A$ is fixed, with zero error for zero decrease. For large $j$ the exponential is $`O((s_j-s_{j+A})^2)`$, so after division by $`s_j`$ the errors are summable. Rounding only decreases the positive part in (6). In the other direction rounding increases the rate inside the cap by at most $2^{-j}\ln2$. Its effect on the capped logarithm is summable since the [degree bound and finite inverse estimate](a-tauberian-test-at-one-odd-frequency-for-the-original-binary-counts.md#comparison-with-a-monotone-sequence) give $`\min(\rho,t_j)\gg (\ln(2j)/j)^3`$ also when $`b_j\ge2^j`$.

## Proof of Theorem 1

First take $h=0$. Set $`l=\lfloor\log_2 N-C\rfloor`$. For $1\le i=j-l\le j\le N$ with $`s_i\lt\rho`$, the ratio $`d\ln(2d)/b_j`$ in (5) tends uniformly to zero. Indeed it is bounded by $`O_C((d/2^i)(i+1)/N)`$, which tends to zero by (4) for growing $i$ and directly for bounded $i$. Therefore $`u_j\ge v_{j-l}`$ up to the summable rounding error. This also holds when $j-l\le0$ or $`s_{j-l}\ge\rho`$. By (6) clipping to $`[v_{j-l},v_j]`$ has bounded total cost. Applying the same lower estimate at $N=j$ gives $`u_j\to\infty`$, so each fixed increase is fully included eventually, uniformly over all the clipping intervals. Now (3) proves (1) and (2) by retaining any fixed initial segment of the increases.

For $0\lt h\lt\rho$ use the degree sequence $`v'_j=\ln(\rho/g_j)`$ from the [earlier comparison (4)](a-tauberian-test-at-one-odd-frequency-for-the-original-binary-counts.md#comparison-with-a-monotone-sequence), where $`g_j`$ is the smaller of $\rho$ and the least positive log measure through degree $2^j$. With the same zero convention,

~~~math
             v'_{j-\lceil8\log_2 j\rceil}-O(j^{-4})\le u_j\le v'_j .
~~~

The proof for larger bit lengths is identical. The degree through which one needs a reduction is at most $2^j/j^8$, and the order is at least $`b_j`$ by the norm bound in (5). Thus $`u_j\to V`$. Clip using the common delay $`\lceil8\log_2 N\rceil`$. Both endpoints in (3) are bounded in absolute value by an absolute constant for large $N$, since $`|w_j|\le\theta/2`$ or $1/L$. The increases of $v'$ are summable. For each positive increase the portion included at position $j$ tends to the full increase as $j\to\infty$, but the delay can grow, so we detail the limit. At any fixed tolerance, beyond some fixed index the missing portion is at most that tolerance, since $`u_j\to V`$ and clipping cannot increase the missing portion for $j\ge i$. The total absolute weight within the delay is bounded and every fixed prefix of weights tends to zero. Hence the coefficient of each positive increase tends to one. Dominated convergence proves both limits. When $h\ge\rho$, the finite inverse bound gives $`u_j=0`$ at all large $j$.

## A shorter delay using the actual decreases

Suppose $h=0$. For large $i$ put $`\delta_i=s_i-s_{i+1}`$ and

~~~math
       B_N=\max_{i_0\le i\le N}
              \frac{i\,\delta_i\,s_i^{1/3}}{\ln(1/s_i)}
~~~

with $`i_0`$ sufficiently large. Let $`l_N`$ be any positive integers tending to infinity with $`2^{l_N}\ge C_1 B_N`$ for a sufficiently large absolute $`C_1`$. Then (1) and (2) still tend to infinity with $`l_N`$ in place of $`\log_2 N-C`$.

Indeed at an attaining native unit of width $2^i$, the [degree estimate (8)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime) gives

~~~math
         d\ll 2^i\delta_i\,s_i^{1/3}/\ln(1/s_i).
~~~

Here its excess $X$ is $`O(2^i\delta_i)`$ by the first line of (4) there, since its log count at twice the length is at least $`2^{i+1}s_{i+1}`$. Thus $`d\ln(2d)\ll 2^i B_N`$ and (5) applies for $`j=i+l_N\le N`$. Any bounded initial $i$ is covered eventually too. The same clipping argument proves the assertion, using $`u_j\to\infty`$ from the proof of (1) to control the fixed increases.

For example if $`s_i=O(i^{-a})`$ with $0\lt a\lt3/4$, one may take $`l_N=\lceil(1-4a/3)\log_2 N\rceil`$ since $`\delta_i\le s_i`$. If $`B_N`$ stays bounded then every $q=o(N)$ in (1) and every $L\to\infty$ in (2) work.

In fact if $`\sup_N B_N\lt\infty`$ there is a **fixed angle at the original bit length** giving divergence. Fix $l$ with $`2^l\ge C_1\sup_N B_N`$. Now (5) and (6) give bounded total clipping cost for this fixed delay, ignoring finitely many initial terms. For any fixed integer $k\gt l$ take $N+1=qk$ with $q$ odd, so $\theta=\pi/k$. At each $i$ divisible by $2k$ the lower endpoint of (3) is at least $(1+\cos(l\pi/k))/2\gt0$. All other coefficients are nonnegative. The [two-block inequality (2)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) gives $`s_{i-1}-s_i\ll s_i-s_{i+1}`$, hence $`d_i\ll d_{i+1}`$ for all large $i$. Thus the sum of $`d_i`$ over multiples of $2k$ diverges, by bounding each block of $2k$ consecutive increases by a fixed multiple of its last increase. The clipping error stays bounded, proving divergence. The same proof for (2) with fixed $L=k$ uses $i\equiv1\pmod{2k}$ and lower endpoint at least $1-l/k$.

## Exact attainment at a logarithmic increase in bit length

**Theorem 2.** Suppose $h\lt\rho$ and $n=2^j$. For every fixed $c\gt0$, at all sufficiently large $j$ we have

~~~math
        b_j\ge c n\ln n\quad\Longrightarrow\quad t_j=s_j .           \tag{7}
~~~

The sets of labeled minimizing partitions agree, including all ties. In (7) we may use any order threshold between $n$ and $`b_j`$. The result also holds along arbitrary lengths $n\to\infty$, using the native and modular minima at those lengths.

Indeed the native rates still converge to $h$ by the fixed unit upper bound and the small count converse. Hence (4) applies at any length and gives $`d\ln(2n)=o(b_j)`$. Every native minimizer has a reducing root of order at least $`b_j`$ by the same argument as (5). The log absolute norm of a nonzero difference of length $n$ is at most

~~~math
               d\ln(2n)+nH\lt(b_j-1)\ln2 ,
~~~

so the whole partition transfers. This gives $`t_j\le s_j\lt\rho`$.

In the reverse direction the [finite inverse with degree term (1)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) at any minimizing modular input gives a nontorsion unit reducing to the multiplier, with log measure $H'$ and degree $d'$ satisfying

~~~math
                  n h+0.38d'\le n H'+0.38d'\le n t_j .
~~~

This step needs only order at least $n$. Thus $d'=o(n)$ since $`s_j\to h`$. The same norm bound with $d',H'$ preserves the entire partition in this direction too, proving (7).

Consequently at these bit lengths one can use a [fixed frequency by the adjacent decrease bound](the-adjacent-drops-of-ordinary-subset-sums-at-one-prime.md) for the native minima, with only the summable rounding error for the $`u_j`$. In particular at $q=N+1$ for even $N$ the sum in (1) is $`\sum_{i\le N/2}(u_{2i}-u_{2i-1})`$. When $h=0$ the [two-block inequality (2)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) gives $`s_{j-1}-s_j\ll s_j-s_{j+1}`$, so $`v_j-v_{j-1}\ll v_{j+1}-v_j`$. The even increases therefore have divergent sum. When $0\lt h\lt\rho$ the sum of all increases is finite, and for $h\ge\rho$ the cap suffices.

At the original $`b_j=n`$ the same divergence conclusion for $h=0$ holds, for instance, under the additional hypothesis

~~~math
                    s_j=o((\ln j/j)^{3/4}).
~~~

Indeed $`j s_j^{4/3}/\ln(1/s_j)\to0`$, so no large band is exceptional in the [original width comparison (1)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments). This hypothesis is not needed for (1) or (2) here. The argument does not settle the fixed frequency question at the original bit length for arbitrary rates.
