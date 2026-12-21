# A logarithmic number of extra derivatives from scalar observations

## The prime cycle and the change of coordinates

We improve the upper bound in the [finite derivative comparison](the-middle-sum-and-two-series-of-trajectory-counts.md#how-many-extra-differentiations-suffice) to $O(\ln j)$ for a different choice of digit coordinates. The degree cutoff, prime size, number of digits and observation times stay the same. The new box records $m$ consecutive observations of **one** coordinate. The relation between the observations is itself read in the prime cycle.

At each integer $k\ge2$ take $B=2^k$, $1\le m\le k$, a prime $p$ of bit length $k^4$ and $x$ of order at least $k^3$ modulo $p$. Require distinct readings of $1,x,\ldots,x^{m-1}$ with digits $0,\ldots,4B^2-1$. Keep inputs with a relation

~~~math
       Q(x)=0\bmod p,\quad Q(X)=\sum_{i=0}^m q_i X^i,\qquad
       q_m=1,\quad |q_0|=1,\quad q_i\in\mathbb Z,\quad |q_i|<2B .
~~~

There is at most one, by subtracting two relations. Set

~~~math
 \begin{aligned}
      u_i&=\sum_{a=i+1}^m q_a x^{a-i-1}\quad (0\le i\lt m),
      \\ E&=\left\{\sum_{i=0}^{m-1} z_i u_i:\ z_i\in\mathbb Z,\ |z_i|\lt B\right\},
      & Y_t&=\bigcap_{a=0}^t x^{-a}E .
 \end{aligned}
~~~

All readings are modulo $p$. For $i=1,2$ define

~~~math
          a_i(k)=\max_{m,p,x}\left\lceil |Y_{imk}|^{1/m}\right\rceil,
               \qquad b_k=2^{-k}a_1(k),\quad d_k=2^{-k}a_2(k),
~~~

using one for the empty maximum. These are new coefficients throughout this note.

For $j\ge2$ consider the two polynomials $\sum_{k=2}^{j^2} b_k^2 z^k$ and $\sum_{k=2}^{j^2} d_k z^k$. Take the following derivatives at one, divided by the factorial of their order,

~~~math
      A_{j,l}=\sum_{k=2}^{j^2}\binom{k}{j+l}b_k^2,\qquad
      B_j=\sum_{k=2}^{j^2}\binom{k}{j}d_k,\qquad
      l_j=\min\{l\in\mathbb Z_{\ge0}: A_{j,l}\ge B_j\}.
~~~

**Theorem.** Let $h_j$ be the minimum positive log Mahler measure of an algebraic unit through degree $j$. There are absolute constants $c,C>0$ such that for every sufficiently large $j$ the minimum exists and

~~~math
      \boxed{\displaystyle
            c h_j^{-1/3}\ \le\ 1+l_j
                  \ \le\ C\frac{\ln j}{\ln(1/h_j)} .}                \tag{1}
~~~

The quantities defining $l_j$ require only finite arithmetic. In particular the upper bound is $O(\ln j)$ unconditionally. If the gap fails, $l_j\to\infty$ and $l_j=o(\ln j)$. Proving that $l_j$ is bounded along one unbounded subsequence would settle the gap.

## Exact scalar observations

The following arguments apply for all sufficiently large $k$. The relation is irreducible. Indeed $M(Q)\le2B\sqrt{m+1}$ by Jensen and Parseval. A proper irreducible factor vanishing at $x$ of degree $d\le m-1$ would have coefficients bounded by

~~~math
    2B\sqrt{m+1}\binom{d}{\lfloor d/2\rfloor}
      \le2B\sqrt{m+1}\frac{2^{m-1}}{\sqrt m}<4B^2,
~~~

contradicting distinct readings, as in the [factor argument](the-finite-degree-gap-inside-the-abel-coefficients.md#the-local-estimates). The order excludes a cyclotomic polynomial of degree at most $m$. Thus $H=\ln M(Q)\ge h_k$.

Let $U$ be the integer matrix taking a column $z$ to
$(z_1,\ldots,z_{m-1},-\sum_{i<m}q_i z_i)^{\mathsf T}$. The identities $xu_0=-q_0$ and $xu_i=u_{i-1}-q_i$ for $i\ge1$ give

~~~math
                    x\sum_i z_i u_i=\sum_i (Uz)_i u_i .
~~~

The $u_i$ are reversals in order of a monic triangular basis in the powers. They give distinct readings even on digit vectors of magnitude at most $4m B^2$. Indeed a nonzero difference becomes a nonzero polynomial $g$ of degree below $m$ with coefficients bounded by $16m^2 B^3$. At a root $\alpha$ of $Q$ its absolute norm satisfies

~~~math
           0<|N(g(\alpha))|\le (16m^3B^3)^m e^{mH}\lt p
~~~

since the logarithm is $O(k^2)$, and the norm is divisible by $p$ if the reading vanishes. Thus every move inside $E$ agrees exactly with $U$, since $Uz$ has coordinates of magnitude at most $2mB^2$ when $|z_i|<B$.

It follows that $|Y_t|$ counts the integer lists $(z_0,\ldots,z_{m+t-1})$ with $|z_i|<B$ satisfying

~~~math
                 \sum_{i=0}^m q_i z_{i+a}=0\qquad(0\le a\lt t).         \tag{2}
~~~

Every consecutive window of $m$ entries is the next state under $U$. Equivalently, for multiplication by $X$ modulo $Q$ in the power basis, one observes just the last coordinate at each time. Its first $m$ values give a unimodular triangular change from the reversed initial coordinates, and all subsequent values follow (2).

## The cost of the finite window is logarithmic per position

Write $f(t)$ for the log volume of the first $t$ coefficient shifts of $Q$. The integer solutions of (2) form a lattice $L$ of rank $m$ and determinant $\exp f(t)$ in its span. Indeed the relation rows are an integral basis of the orthogonal integer lattice by monic division, or one can use [complementary minors](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md). For $N=m+t$,

~~~math
            tH\le f(t)\le (N-1)H+\tfrac m2\ln N .                    \tag{3}
~~~

The lower bound follows by successive orthogonalization and Jensen on monic multiples of $Q$. For the upper bound use the $N$ by $m$ matrix with columns $(\alpha_i^a)_{0\le a<N}$ at the roots $\alpha_i$ of $Q$. In the basis of solutions parametrized by the first $m$ entries its change of basis is a Vandermonde matrix of determinant of modulus at least one, since its square up to sign is the nonzero integer discriminant. Hadamard on the columns proves (3).

The ball of radius $B/3$ in the span of $L$ has volume at least $(2B/(3\sqrt m))^m$ by an inscribed cube. Some translate contains at least its volume divided by $\det L$ lattice points, by averaging over a fundamental region. Differences from one fixed point give distinct lists counted by $Y_t$. Therefore

~~~math
       \frac1m\ln |Y_t|
           \ge\ln B-\frac{N-1}{m}H-\tfrac12\ln N-\ln(3\sqrt m/2).     \tag{4}
~~~

There is no need to bound all the other power coordinates at all times. This removes the larger interpolation cost in the original box.

For the upper estimate take $t=imk$, $i=1,2$. Use the lattice of first $m$ entries and, for $m\le a\le N$, the metric whose squared norm is $m/(NB^2)$ times the sum of the squares of the first $a$ entries of the recurrence. The identity and $U$ both contract on shortening by one. Every counted point has radius at most $\sqrt m$ at $N$. By the [shortening and counting argument (6)–(8)](short-trajectories-at-small-measure.md#varying-the-scale-of-the-counting-metric), the log count is at most $O(m)$ minus the log of the minimum sublattice determinant at $N$, including the rank-zero determinant one. If this minimum is below one, then at $a=N-m+1$ the minimizing lattice is the full lattice by irreducibility, and its determinant is no larger than the original minimum. At this $a$ the full log determinant is

~~~math
                    f(t-m+1)-m\ln B-\tfrac m2\ln(N/m).
~~~

By (3) this proves

~~~math
           m^{-1}\ln|Y_{imk}|
              \le (k\ln 2-(ik-1)H)_++O(\ln k).                       \tag{5}
~~~

For the lower bound at the minimum, take a unit realizing $h_k$ and its reduction supplied by the [prime and norm argument](the-finite-degree-gap-inside-the-abel-coefficients.md#the-local-estimates). This input is retained. Indeed the coefficients of the minimal polynomial have magnitude at most $2^m e^{h_k}<2B$ and the two end coefficients have magnitude one. Since $2h_k<\ln2$ with a fixed margin, (4) and (5) give

~~~math
       \boxed{\displaystyle
       \ln b_k=-k h_k+O(\ln k),\qquad
       \ln d_k=-2k h_k+O(\ln k).}                                    \tag{6}
~~~

In particular $d_k/b_k^2\le k^{C_1}$ for an absolute $C_1$. At any input maximizing the first count, $H=h_k+O((\ln k)/k)$ by (5).

## The loss that survives doubling the time

For $h_k$ sufficiently small the same coefficients satisfy

~~~math
         \boxed{\displaystyle
           b_k^2/d_k\le\exp(-c_1 h_k^{-1/3}\ln(1/h_k)).}               \tag{7}
~~~

To see this, use a maximizing input for the first count, put $r=mk$ and $F(t)=m^{-1}\ln(|E|/|Y_t|)$. Since $U$ is integral and the box in the new coordinates has distinct readings even for doubled digits, the [joining inequality (5)](the-middle-sum-and-two-series-of-trajectory-counts.md#bringing-an-early-loss-to-the-middle) gives, for $s\le r$,

~~~math
                  2F(r)-F(2r)\ge F(s)-(s/r)F(r)-O(1).               \tag{8}
~~~

Here $F(r)=kh_k+O(\ln k)$. By the [degree bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights), $H\sim h_k$ and $s=m\lfloor1/h_k\rfloor\le r$ for large $k$. Repeat the proof of (5) with $t=s$, keeping the full $f(s-m+1)$ in place of its lower bound by $(s-m+1)H$. The [angular contribution (5)](short-trajectories-at-small-measure.md#the-angular-contribution-at-every-width) gives

~~~math
 \begin{aligned}
 F(s)&\ge
    \min\{\ln B,f(s-m+1)/m-\tfrac12\ln(1+s/m)\}-O(1)
     \\ &\gg h_k^{-1/3}\ln(1/h_k).
 \end{aligned}
~~~

In fact the log normalization is only $O(\ln(1/h_k))$ and $k\gg h_k^{-1/3}\ln(1/h_k)$ by the same degree bound. Now $(s/r)F(r)=O(1)$. Use (8), then increase the second count to its maximum and allow bounded factors for ceilings and for $|E|^{1/m}/B$. This proves (7).

## Proving the two bounds on the number of differentiations

For the lower bound suppose $h_j$ is sufficiently small and $0\le l\le c_3 h_j^{-1/3}$ with $c_3\le c_1/4$. We show

~~~math
               A_{j,l}/B_j\le
                       \exp(-c_2 h_j^{-1/3}\ln(1/h_j)).
~~~

For $j\le k\le j^2$ put $y=k/j$. If $y\le h_k^{-2}$, then by (7) and $h_k\le h_j$,

~~~math
     \frac{\binom{k}{j+l}b_k^2}{\binom{k}{j}d_k}
         \le y^l\exp(-c_1 h_k^{-1/3}\ln(1/h_k))
         \le\exp(-(c_1/2)h_j^{-1/3}\ln(1/h_j)).
~~~

If $y>h_k^{-2}$, then $y h_k>\sqrt y$. Since $l\le j$ eventually by the degree bound, (6) gives

~~~math
         \binom{k}{j+l} b_k^2
           \le j^{O(1)} (ey)^{2j}\exp(-2j\sqrt y)
           \le j^{O(1)}\exp(-j/h_j)
~~~

for sufficiently small $h_j$. Here $y>h_j^{-2}$ and $\sqrt y\ge2\ln(ey)$ for large $y$. Even after summation this is negligible compared with the claimed bound, since $B_j\ge1$ for small $h_j$ by the single term below. This proves the estimate after reducing $c_2$. When $h_j$ is bounded below by the fixed small threshold, the lower bound in (1) follows by decreasing $c$.

For the upper bound it suffices to show that at least half the mass of $B_j$ occurs where

~~~math
                 \ln\frac{\binom{k}{j+l}}{\binom{k}{j}}
                      \ge c_4 l\ln(1/h_j)
                  \qquad(0\le l\le\sqrt j).                         \tag{9}
~~~

Indeed take $l=\lceil C_2\ln j/\ln(1/h_j)\rceil$. For large $C_2$ and $j$ this lies in the range and the binomial gain is at least $2j^{2C_1}\ge 2d_k/b_k^2$ on the indicated half. Thus $A_{j,l}\ge B_j$.

First, for a fixed small $\delta>0$, at least half the mass lies at $k\ge(2+\delta)j$. The [lower tail proof for (12)](the-middle-sum-and-two-series-of-trajectory-counts.md#the-unconditional-upper-bound-on-the-order) uses only the coefficient comparison (6), monotonicity of $h_k$ and $e^{-2h_k}$ bounded above $1/2$ by a fixed margin. The smallest of the $l$ successive binomial ratios is then at least $1+\delta/2$ for large $j$ when $1\le l\le\sqrt j$. This proves (9) when $h_j$ is bounded below by a sufficiently small fixed constant.

When $h_j$ is smaller, use the single term $k=\lceil j/h_j\rceil\le j^2$ in $B_j$. Since $k h_k\le j+h_j$ and $\binom{k}{j}\ge(k/j)^j$, it gives

~~~math
             B_j\ge h_j^{-j}\exp(-2j-O(\ln j)).
~~~

For $k\le j/\sqrt{h_j}$ we have $d_k\le j^{O(1)}$ by (6) and $\binom{k}{j}\le(e/\sqrt{h_j})^j$ for $k\ge j$. Thus this entire part costs less than half of $B_j$ once $h_j$ is sufficiently small and $j$ sufficiently large. On the rest the smallest successive binomial ratio is at least $1/(3\sqrt{h_j})$, proving (9) with a fixed positive $c_4$. This finishes (1).

If there is no gap, a bounded number of extra orders cannot compensate the loss (7). The polynomial comparison (6) pays for that loss in at most logarithmically many orders. The estimates leave room between these two conclusions.

## When the infimum is attained

Write $h=\inf_j h_j$. If a fixed unit of degree $m_0$ attains $h$, then $l_j=O(1)$. Indeed its reductions on our list give $b_k\gg e^{-kh}$ by the [fixed unit construction (9)](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#lower-bounds-and-the-fixed-dimension-alternative) at time $mk+m-1$ and $m=m_0$. Each of those full trajectories supplies a list (2) by taking the last coordinate at each time. Distinct starts remain distinct since the first $m$ observations determine the start.

For an upper bound on $d_k$, let $N=m+2mk$ and $t=2mk$. In a counted list restrict attention to its first and last $m$ entries. The full list is determined by its initial vector $z$, and the last vector is $U^t z$. To keep the determinant estimate uniform in $m$, use instead the first and last $2m$ entries, at separation $t-m$. In the shortening proof of (5) use the sum of squares of the first $a$ entries in each of these two blocks divided by $4B^2$, decreasing $a$ from $2m$ to $m+1$. The initial radius is at most $\sqrt m$. At $m+1$ the first block alone before scaling has determinant at least one by the integer coordinates. Adjoining the second multiplies that volume by at least $e^{(t-m)H}$ by the [singular value argument](short-trajectories-at-small-measure.md#two-scalar-intervals-retain-the-angular-and-radial-terms-together). Thus

~~~math
             m^{-1}\ln |Y_{2mk}|
                        \le (k\ln2-(2k-1)H)_++O(1).
~~~

Since $2h<\ln2$ this gives $d_k\ll e^{-2kh}$, and hence $d_k/b_k^2=O(1)$ in the attained case. Applying the fixed positive binomial gain above $(2+\delta)j$ from the proof of (9), a sufficiently large fixed $l$ now suffices. This argument uses attainment. The bounds (1) do not require it.
