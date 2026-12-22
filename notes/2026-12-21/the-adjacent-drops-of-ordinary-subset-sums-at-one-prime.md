# The adjacent drops of ordinary subset sums at one prime

Let $p$ be an odd prime, $n$ its bit length and $x$ a multiplier of order at least $n$. Write

```math
    A_m=\sum_{i=0}^{m-1}\{0,x^i\},\qquad S_m=\ln |A_m|,
                   \qquad Q_m=2S_m-S_{2m}.
```

Positions are numbered from zero. All logs are natural. For $2^J\le n$ set

```math
         s_j=2^{-j}S_{2^j},\quad
         d_j=\ln(s_{j-1}/s_j),\quad
         T_j=\sum_{i=1}^j d_i=\ln((\ln 2)/s_j).
```

Here $`s_0=\ln 2`$, $`T_0=0`$. We can also take the **minimum** defining $`S_m`$ separately at each length over any one fixed nonempty collection of pairs, with each bit length and order at least $2^J$. In this version $`Q_m`$ is formed after taking the minima. Minimizers may change at every step. In both versions $`0\le d_j\le\ln 2`$ by concatenation and inclusion.

## A bound on the Fourier sum at every fixed angle

Uniformly in all these choices, as $`T_J\to\infty`$,

```math
 \boxed{\displaystyle
  \left|\sum_{j=1}^J d_j e^{ij\theta}\right|
     \le
     \frac{T_J-\tfrac3{16}(1-|\cos(\theta/2)|)\sum_{j=1}^J d_j^2}
          {\sqrt{5-4\cos\theta}}
       +O\!\left(\ln^2(2+T_J)\right)
              \qquad(\theta\in\mathbb R).}                            \tag{1}
```

In particular each of the two parities $a=0,1$ satisfies

```math
       \sum_{\substack{1\le j\le J\\ j\equiv a\bmod 2}}d_j
             \ge \frac{T_J}3+\frac1{32}\sum_{j=1}^Jd_j^2
                             -O\!\left(\ln^2(2+T_J)\right).           \tag{2}
```

We prove the factor in (1) using a bound at **every earlier length**, for $`S_m`$ at an individual pair. As $`S_m/m\to0`$ with $m\le n$,

```math
     \boxed{\displaystyle
      \max_{1\le l\le m} Q_l\le
           \left(1+O\left(\frac{\ln T}{T}\right)\right)Q_m,
                      \qquad T=\ln(m/S_m).}                         \tag{3}
```

The center of the argument is an increasing family of intersections of two difference sets. All widths in each instance of (3) use the same prime and multiplier. We allow the last reading $`S_{2m}`$ beyond the bit length.

### What would suffice for uniform growth

At every $n$-bit prime and eligible multiplier use $`J=\lfloor\log_2 n\rfloor`$. It suffices to prove a uniform upper bound on

```math
          \min_{a=0,1}\sum_{\substack{1\le j\le J\\j\equiv a\bmod2}}
                            \ln\frac{2S_{2^{j-1}}}{S_{2^j}} .        \tag{4}
```

Equivalently it suffices to bound the smaller of two products of ratios of log counts. One may instead bound

```math
      \min_{\theta,\phi}\sum_{j=1}^J
                    (1+\cos(j\theta+\phi))d_j ,
          \quad \mathop{\mathrm{dist}}(\theta,2\pi\mathbb Z)\ge\epsilon
```

for one fixed $`0<\epsilon\le\pi`$, allowing the angles to depend on the input. Indeed (1) makes this last expression at least $`(1-1/\sqrt{5-4\cos\epsilon}-o(1))T_J`$ when $`T_J\to\infty`$. Bounded $`T_J`$ gives $`S_n\ge S_{2^J}\gg n`$. Conversely $`S_n\gg n`$ implies bounded $`T_J`$ by $`S_n\le2 S_{2^J}`$.

The same equivalence holds using one collection consisting of all eligible pairs of the given bit length, with $`s_j`$ minimized anew at each prefix. One can also use the global minimum over nontorsion algebraic units. For that minimum it suffices to have the bound along any subsequence $J\to\infty$ by monotonicity of $`T_J`$. Its entries at large indices are exactly the minima on $2^j$ positions at primes of bit length $2^{2j}$ by the [partition comparison](../2026-12-19/a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). This explains the distinction from the [odd-frequency test with a changing prime range](a-tauberian-test-at-one-odd-frequency-for-the-original-binary-counts.md). Here we use a fixed collection at all prefix lengths within the test. None of these upper bounds has been proved.

## The increasing intersections

For an individual multiplier write

```math
      R_l=(A_l-A_l)\cap x^{-l}(A_l-A_l).
```

The two sets use positions $[0,l)$ and $[-l,0)$, so $`R_l\subseteq R_m`$ for $l\le m$. We have the elementary inequalities

```math
              |A_l|^2\le |R_l|\, |A_{2l}|
                     \le |A_l-A_l+A_l|^2 .                            \tag{5}
```

For the first inequality, in a fiber of $a+x^l b$ subtract a fixed pair. The differences in $b$ are distinct and lie in $`R_l`$. For the second, retain one pair for each total, then for each $`y\in R_l`$ add $(-x^l y,y)$ to this pair. The resulting two entries determine the total and then $y$. This is the [common return injection](../2026-12-19/common-signed-returns-after-splitting-every-group-of-sites.md#shared-returns-at-a-cut) with the cut held fixed.

Consequently even before making any smallness assumption,

```math
          \max_{1\le l\le m}Q_l
              \le \ln |R_m|\le Q_m+2\ln\frac{|3A_m|}{|A_m|}.         \tag{6}
```

Here $`3A_m`$ is the sum of three copies and complementation makes $`A_m-A_m+A_m`$ a translate of it.

### The triple sum at the original prime

We detail the transfer because a bound of order $`o(S_m)`$ in (6) would lose the smaller drops. Write $`s=S_m/m`$, take $k=\lceil(\ln2)/s\rceil-1$ and apply the [weighted lift (1)](../2026-12-19/lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) at length $m$. Its assumptions hold since $`s<(\ln2)/k`$, the prime has at least $m$ bits and the order is at least $m$. Use the monic gcd $G$ of the greatest-rank minimizing rows at threshold $\ln\sqrt2$, its degree $f$, and set $`X=S_m-m\ln M(G)`$.

This gives $X\gg fT$ and a nontorsion unit $\beta$ reducing to $x$ with the same minimizing lattice at that threshold. Use a superscript $`*`$ for counts at $\beta$. With $U=kX/(4f)\gg k\ln k$ we have

```math
        0\le S_m^*-S_m\ll f U e^{-2U}=o(X/T),
                   \qquad X^*=S_m^*-m\ln M(G)\sim X.
```

In particular $`\ln(m/S_m^*)\sim T`$. Reduction gives $`S_{2m}^*\ge S_{2m}`$, so $`Q_m^*\le Q_m+o(X/T)`$. The [two-block bound (21)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) implies $`Q_m^*\ge(1-o(1))X^*`$. Thus $`X\ll Q_m`$.

Apply the [quantitative sumset estimate (13)](../2026-12-19/common-signed-returns-after-splitting-every-group-of-sites.md#shared-returns-at-a-cut) at $\beta$. Its native argument uses arbitrary nontorsion units and arbitrary widths, as specified [before (3)](../2026-12-19/common-signed-returns-after-splitting-every-group-of-sites.md#notation-and-the-two-widths). Since reduction can only decrease the triple sum count,

```math
        \ln |3A_m|\le\ln |3A_m^*|
            \le S_m^*+O(X^*\ln T/T)+f\ln4
            \le S_m+O(Q_m\ln T/T).
```

This proves (3) by (6). It also proves (3) directly at arbitrary nontorsion units by omitting the transfer.

## Passing from doubling to a fixed frequency

Take $m=2^j$, $`1\le j<J`$. For minima choose a pair attaining the middle value $`S_m`$ and mark its individual counts by primes. At this pair $`Q'_{m/2}\ge Q_{m/2}`$ and $`Q'_m\le Q_m`$, since the counts at both neighboring lengths can only go up. The same holds for minima over units, which exist since the counts are positive integers. Thus (3) gives, whenever $`T_j`$ is large,

```math
       s_{j-1}-s_j
                \le (2+O(\ln T_j/T_j))(s_j-s_{j+1}).
```

For $b\ge0$ put $w(b)=\ln(e+b)/(1+b)$. Dividing by $`s_j`$ and writing $`a=d_j`$ gives

```math
      1-e^{-d_{j+1}}\ge \tfrac12(e^a-1)-O(a w(T_j)).
```

The left side and the first term on the right are in $[0,1/2]$, where $-\ln(1-y)$ has derivative at most two. Using $-\ln(1-y)\ge y+y^2/2$ and $e^a-1\ge a+a^2/2$ proves

```math
       \boxed{\displaystyle
          d_{j+1}\ge \tfrac12 d_j+\tfrac38 d_j^2-E_j,\qquad
          E_j=C d_j w(T_j).}                                          \tag{7}
```

The absolute $C$ can be enlarged to cover all bounded $`T_j`$. Since $w$ is decreasing,

```math
              \sum_{j=1}^J E_j\le C\int_0^{T_J} w(b)\,db
                                      \ll \ln^2(2+T_J).
```

Set $`d_0=0`$, $`b_j=(d_j-d_{j-1}/2)_+`$ for $1\le j\le J$ and zero outside this range. Write $`B(z)=\sum_j b_jz^j`$ and $`D(z)=\sum_{j=1}^Jd_j z^j`$. For $`|z|=1`$ we have

```math
  \left|(1-z/2)D(z)-B(z)\right|\le d_J/2+\sum_{j\lt J}E_j .
```

In particular $`B(1)=T_J/2+O(\ln^2(2+T_J))`$. To retain a quadratic saving use $`b_j\le d_j\le\ln 2`$ and (7), giving

```math
   \sum_{j=1}^{J-1}\min(b_j,b_{j+1})
      \ge \frac38\sum_{j=1}^J b_j^2 -O(\ln^2(2+T_J))
      \ge \frac3{32}\sum_{j=1}^J d_j^2 -O(\ln^2(2+T_J)).
```

Indeed $`b_{j+1}\ge 3b_j^2/8-E_j`$ and $`b_j\ge3b_j^2/8`$. Also $`d_j\le\sum_{l\ge0}2^{-l}b_{j-l}`$ for $1\le j\le J$, so the Euclidean norm of the $`d_j`$ is at most twice that of the $`b_j`$ by the triangle inequality.

For $z=e^{i\theta}$ average the bounds on all adjacent pairs, including both end pairs with a zero entry. The triangle inequality after separating the common mass of each pair gives

```math
 \begin{aligned}
      |B(z)|&\le \tfrac12\sum_{j=0}^J|b_j+zb_{j+1}|
       \\ &\le B(1)-(1-|\cos(\theta/2)|)
                                  \sum_{j=1}^{J-1}\min(b_j,b_{j+1}).
 \end{aligned}
```

Since $`2|1-z/2|=\sqrt{5-4\cos\theta}`$, this proves (1). Taking $\theta=\pi$ proves (2).

## Choosing the indices after seeing all the counts

For every fixed positive integer $b$, choose any set $`I\subseteq\{1,\ldots,J\}`$ meeting each interval of $b$ consecutive indices. The set may depend on all the drops. Then

```math
     \boxed{\displaystyle
           \sum_{j\in I}d_j
               \ge\frac{T_J}{2^b-1}-O_b(\ln^2(2+T_J)).}              \tag{8}
```

Indeed assign each index to the next member of $I$, including itself if present. At most $b-1$ trailing terms have no assignment. Each term assigned to $j$ is at $j-r$ for $`0\le r<b`$. Iterating (7) backwards bounds it by $`2^r d_j`$ plus $`O_b(1)`$ times the sum of the errors along this interval. The total error is $`O_b(\ln^2(2+T_J))`$ by the bounded multiplicity of the intervals. Summing the geometric progression proves (8).

In particular, for consecutive disjoint blocks of $b$ indices one can keep **only the smallest drop in each block**. These choices meet every interval of $2b-1$ indices if the last incomplete block is omitted. Thus their sum still detects the full divergence. The unconditional upper bound from the [one-in-sixty-eight estimate (2)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) and the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md) is $`T_J\le 3\ln(2+J)+O(1)`$. It leaves (4) open.
