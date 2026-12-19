# The same Abel slope at all intermediate scales

The [divisor law](a-uniform-divisor-law-for-growing-lists-of-powers.md#statement-at-the-original-prime) describes cumulative counts. Taking differences in its error term directly would lose a factor of the cutoff. We show that the individual increments converge **in mean absolute error**, even along any chosen ordering of the readings. This permits testing the original finite counts at roots of unity with the radius tending to one at the same time.

## A statement in the prime field

Minimize the log count of ordinary subsets of $1,x,\ldots,x^{n-1}$ over primes of bit length $n=2^j$ and multipliers of order at least $n$. Denote the minimum by $`S_*`$. At a multiplier $y$ in the minimizing field let $V_w(I)$ be the log number of distinct tuples obtained by evaluating one binary polynomial of length $w$ at all the $y^i$ for $i\in I$. Put

~~~math
 \begin{aligned}
    B(I)&=2V_n(I)-V_{2n}(I), & B_k&=B([1,k]), & B_0&=0,
    \\ S_y&=V_n(\{1\}), & Q_y&=B_1, &\rho_y&=S_y/n,\qquad T_y=\ln(1/\rho_y).
 \end{aligned}
~~~

**Theorem.** If uniform exponential growth fails, there are infinitely many $j$ with multipliers $y$ of order at least $n$ at the original minimizing primes, such that $\rho_y\to0$ and

~~~math
         0\le S_y-S_*=o(Q_y),\qquad
         \frac{S_y}{j(\ln j)^3}\le Q_y\le\frac{S_y\ln j}j .
~~~

On one such sequence there are **fixed** nonnegative numbers $c_a$, $a\ge2$, with $\sum_a c_a\le1$, such that for every integer sequence $m\ge1$ with $\ln(2m)=o(T_y)$,

~~~math
 \boxed{\displaystyle
    \frac1m\sum_{k=1}^m
        \left|\frac{B_k-B_{k-1}}{Q_y}-h_k\right|\longrightarrow0,
       \qquad h_k=1-\sum_{a\mid k,\ a\ge2}c_a .}                        \tag{1}
~~~

The same conclusion holds if one replaces $B_k$ throughout the numerator by $V_w([1,k])-(w/n)L_y k(k+1)/2$ for $w=n,2n$, where $`L_y=V_n(\{v\})/v`$ and $v=\lfloor\rho_y^{-1/2}\rfloor$. Each $h_k$ belongs to $[0,1]$. No pointwise bound of this form for every moving index is assumed.

## Controlling increments by a bounded set of predecessors

Use the subsequence of [Theorem 1](a-uniform-divisor-law-for-growing-lists-of-powers.md#statement-at-the-original-prime) of the divisor law. We use its notation $Q,\rho,T,H$ from the original minimum and the lift. The [selection](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) gives the displayed bounds on $S_y,Q_y$, with $Q_y/Q\to1$, $\rho_y/\rho\to1$. In particular the two ranges for $m$ coincide. The short-stride bound gives $|L_y-nH|\ll Q/v$ just as in (5) of the divisor law.

Write $g(I)=|I|-\sum_{a,b}\lambda_{ab}N_{ab}(I)$ for the model from that theorem, with $g(\varnothing)=0$. This main term is a sum of vertex weights minus nonnegative pair weights,

~~~math
    g(I)=\sum_{i\in I}(1-d_i)-\sum_{\substack{i,j\in I\\i>j}}e_{ij},
    \qquad
    d_i=\sum_{a\mid i,\ a>1}\lambda_{aa},\qquad
    e_{ij}=\sum_{t\mid\gcd(i,j)}\lambda_{i/t,j/t}
                    \quad(i>j).
~~~

Extend $e$ by symmetry off the diagonal. Define

~~~math
              R_w(I)=\frac{V_w(I)-wH\sum_{i\in I} i}{Q}.
~~~

We use two consequences of the proof of the divisor law.

**Bounded multiplicity.** For either cap in [the bounds (9)](a-uniform-divisor-law-for-growing-lists-of-powers.md#two-caps-for-the-same-list) there is a quadratic expression $g_\pm$ as above, replacing each $\lambda_{ab}$ for $a\le m$ by the corresponding $B^+_{ab}$ at that cap. Uniformly in $I\subseteq[1,m]$,

~~~math
             g_-(I)-o(|I|)\le R_w(I)\le g_+(I)+o(|I|).
                                                                         \tag{2}
~~~

Indeed use (6), (9) and (11) there. The diagonal coefficient $F_b/(2Q)+U/Q$ is $1+o(1)$, and the error from $\Delta$ is $o(|I|)$ by the operator estimate in (12). Moreover, summing the absolute differences of the vertex and pair coefficients of $g_\pm$ from those of $g$ costs $o(m)$. In fact the sum is at most

~~~math
          m\sum_{a=2}^m\sum_{b=1}^a
                          |B^+_{ab}-\lambda_{ab}|/a=o(m)
~~~

by convergence on fixed rows and [the tail bound (14)](a-uniform-divisor-law-for-growing-lists-of-powers.md#a-weight-that-controls-all-large-pairs). Consequently for any family of sets $J_\ell$ in which each index occurs at most a fixed number of times,

~~~math
                 \sum_\ell |R_w(J_\ell)-g(J_\ell)|=o(m).             \tag{3}
~~~

**A largest fiber.** For $i\notin A$ and $J\subseteq A\subseteq[1,m]$ with $i\le m$,

~~~math
 R_w(A\cup\{i\})-R_w(A)
      \le R_w(J\cup\{i\})-R_w(J)+o(1+|J|).                            \tag{4}
~~~

To prove this, let $M$ be the maximum number of distinct $`i`$th readings possible at any one fixed tuple on $J$. The count at $`A\cup\{i\}`$ is at most $M$ times the count at $A$. For each distinct tuple on $J$ choose one representative word, and add each of $M$ representatives of the fixed fiber. These sums give $M\exp V_w(J)$ distinct tuples on $`J\cup\{i\}`$ with digits $0,1,2$. Indeed the $J$ coordinates distinguish the first choice and the $i$ coordinate then distinguishes the second.

The log count with these three digits is at most $`V_w(J\cup\{i\})+o((1+|J|)Q)`$. For clarity, lifting is valid also for ternary differences, by the same norm test with $d\ln(4n)$ in place of $d\ln(2n)$. At the lifted reading use the [projected cube bounds (4)–(5)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) with the full gcd $F$ for the binary word, exactly as in [the joint count (6)](a-uniform-divisor-law-for-growing-lists-of-powers.md#the-extra-factors-at-the-joint-reading). The cells for the larger alphabet fit in the projection of a cube of side three. The added term in the upper bound is at most $(\deg F)\ln 3$ over the log determinant plus the log volume for side one. Both this cost and the error in the binary formula are $o((1+|J|)Q)$. This proves (4) after subtracting the same linear term on each side. No entropy inequality for arbitrary support sizes is needed.

## Mean absolute error along every ordering

Order an arbitrary subset of $[1,m]$ in any way. Let $A_i$ be the set of predecessors of $i$ and write $`\partial_i f=f(A_i\cup\{i\})-f(A_i)`$. We claim, uniformly over these choices,

~~~math
                    \sum_i|\partial_i R_w-\partial_i g|=o(m).        \tag{5}
~~~

Fix $D\ge2$. In $A_i$ retain as $J_i$ just those $j$ for which the unordered pair $i,j$ equals $ta,tb$ in some order, for positive integers $t$ and $b<a\le D$. Each vertex has at most $D^2$ such neighbors, so both families $J_i$ and $`J_i\cup\{i\}`$ satisfy (3). Apply (4) and sum the positive parts of the errors. We get

~~~math
 \begin{aligned}
  \sum_i(\partial_i R_w-\partial_i g)_+
    &\le o_D(m)+\sum_i\sum_{j\in A_i\setminus J_i}e_{ij}
    \\ &\le o_D(m)+m\sum_{a>D,\ b\lt a}\lambda_{ab}/a
     \le o_D(m)+m/(D+1).
 \end{aligned}
~~~

Here $o_D(m)/m\to0$ for each fixed $D$. Every omitted pair is charged only when the later endpoint enters, and a given pattern has at most $m/a$ copies. Let $D$ grow after taking the limit. The signed sum of the errors is $o(m)$ by telescoping and (3) for the single final set. This controls the negative parts as well and proves (5).

For the increasing order on $[1,m]$,

~~~math
       \partial_k g=1-\sum_{a\mid k,\ a\ge2}c_a,\qquad
                        c_a=\sum_{b=1}^a\lambda_{ab}.
~~~

This follows since the pattern $ta,tb$ first appears at $k=ta$, including for $a=b$. Now $2R_n-R_{2n}=B/Q$, so (5) proves (1) after the change of denominator, since $\sum_{k\le m}|h_k|\le m$. Changing $nH$ to $L_y$ in the one-width version costs $O(m/v)=o(1)$ in the mean.

## The sharp cutoff and the generating function

Define $F_m=\sum_{k=1}^m h_k$ and $\theta=1-\sum_{a\ge2}c_a/a$. Then

~~~math
   \tfrac12\le\theta\le1,\qquad
   F_m=m-\sum_{a\ge2}c_a\lfloor m/a\rfloor,\qquad
   0\le F_m-\theta m=\sum_{a\ge2}c_a\{m/a\}\le1 .                     \tag{6}
~~~

The last bound by one applies to the limiting coefficients. The finite count satisfies $B_m/Q_y=F_m+o(m)$ throughout the range of (1). Thus for every $m\to\infty$ in that range the sharp cutoff $B_m/(mQ_y)$ tends to $\theta$.

For $|z|<1$ we obtain a Lambert series,

~~~math
        G(z)=\sum_{k\ge1}h_k z^k
             =(1-z)\sum_{m\ge1}F_m z^m
             =\frac{z}{1-z}-\sum_{a\ge2}c_a\frac{z^a}{1-z^a}.        \tag{7}
~~~

All series converge absolutely. At a primitive $`q`$th root of unity $\zeta$,

~~~math
 \lim_{r\uparrow1}(1-r)G(r\zeta)
       =\mathbf1_{q=1}-\sum_{\substack{a\ge2\\q\mid a}}c_a/a
       =:\gamma_q .                                                   \tag{8}
~~~

Indeed $(1-r)r^a/(1-r^a)\le1/a$. At the positive real point $\gamma_1=\theta$ and the next term of the limiting series is also determined,

~~~math
             \lim_{r\uparrow1}\left(G(r)-\theta\frac{r}{1-r}\right)
                               =\frac12\sum_{a\ge2}c_a(1-1/a).
~~~

Use (6) and the geometrically weighted average of each periodic sequence of fractional parts, which tends to its mean over one period. The weights are summable. If only finitely many $c_a$ are positive then $G$ is rational. Otherwise the unit circle is a natural boundary, since (8) forces singularities at every nontrivial $`a`$th root for arbitrarily large $a$ and these points are dense.

## Abel limits for the actual finite counts

There is no need to pass to the coefficient limits before testing the angles. Put

~~~math
    N=\lfloor\rho_y^{-1/3}\rfloor,\qquad
    b_k=(B_k-B_{k-1})/Q_y,\qquad G_y(z)=\sum_{k=1}^{N} b_k z^k .
~~~

If $M\to\infty$, $\ln M=o(T_y)$ and $r=e^{-1/M}$, then

~~~math
 \boxed{\displaystyle
    (1-r)\sum_{k=1}^N r^k |b_k-h_k|\longrightarrow0,\qquad
    \sup_{|u|=1}(1-r)|G_y(ru)-G(ru)|\longrightarrow0 .}               \tag{9}
~~~

First, $0\le B_k\ll kQ_y$ through $N$. The first bound follows by splitting a word in two. For the other, $V_n([1,k])\le nH k(k+1)/2+O(kQ)$ by the [joint reading bound](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-same-bits-at-every-stride). The lower bound $V_{2n}([1,k])\ge2nH k(k+1)/2$ follows by the same projection argument at twice the width. The norm test still applies since $d\ln(2n)+2nNH=o(n)$, the log rate is at most the width-$`n`$ rate by concatenation, and $\rho N^2=o(1)$ makes the common rounding threshold sufficiently small. Thus $|b_k|\ll k$, also giving local uniform convergence on the open disk by (1) at fixed indices.

Up to $K=\lfloor M^2\rfloor\le N$, (1) bounds all partial sums of $|b_k-h_k|$ by $o(1)$ times their length, uniformly by selecting a worst prefix. Partial summation against the decreasing geometric weights gives $o(1)$ after multiplication by $1-r$. Beyond $K$ use the linear bound, costing $O((K+M+1)r^K)=o(1)$. This proves the first part of (9). The omitted geometric tail of $h_k$ is at most $r^N$ after normalization, proving the second part.

In particular at all fixed roots of unity,

~~~math
   \lim (1-r)G_y(r\zeta)=\gamma_q
       =\lim \frac1m\sum_{k\le m} b_k\zeta^k                         \tag{10}
~~~

for any growing $m$ in (1). The sharp sum follows by averaging each divisibility indicator in $h_k$ using a finite geometric series, then using $\sum c_a\le1$. Both cutoffs give the **same** number. Every nontrivial root gives a real, nonpositive limit. Formula (9) also handles varying angles, without asserting that (8) is uniform in the order of the root.

## Two finite tests without unknown coefficients

For the first test take $M=\exp(\sqrt{T_y})$, $r=e^{-1/M}$ and form a polynomial

~~~math
          D_y(u)=(1-r)\sum_{k=1}^N (1-b_k)r^k u^k .
~~~

Along the sequence of the theorem its values on the unit circle satisfy

~~~math
 \boxed{\displaystyle
     D_y(1)=1-\theta+o(1),\qquad
     \max_{|u|=1}\left|D_y(u)-\tfrac12 D_y(1)\right|
                          =\tfrac12 D_y(1)+o(1).}                     \tag{11}
~~~

In particular a large positive real part of the normalized increment sum at a nontrivial fixed root would violate the constraint. The entire disk in (11) is useful also for angles that depend on the prime.

Indeed by (9), uniformly on the unit circle, $D_y(u)$ differs by $o(1)$ from

~~~math
      \sum_{a\ge2}\alpha_a
                     \frac{(1-r^a)u^a}{1-r^a u^a},
       \qquad \alpha_a=c_a\frac{(1-r)r^a}{1-r^a}.
~~~

The last fraction runs on the circle with real diameter from $-(1-r^a)/(1+r^a)$ to $1$, by solving for $u^a$ and taking absolute values. Its distance from $1/2$ is at most $1/2+(1-r^a)/(1+r^a)$. The extra radii sum with the weights to at most $(1-r)\sum_a c_a\le1-r$. Also $\sum_a\alpha_a\to1-\theta$. This gives the upper bound in (11), and $u=1$ gives the matching lower bound.

The second test uses only the first $m=\lfloor M\rfloor$ prefixes and real coefficients. With $|v_k|\le1$ form

~~~math
  \mathcal E_y(m)=\frac1m\max_v
    \left[
      \sum_{k=1}^m v_k(1-b_k)
       -\max\left(0,\max_{2\le a\le m}
                         \sum_{1\le t\le m/a}v_{ta}\right)
    \right].
                                                                         \tag{12}
~~~

This is a finite linear program by introducing one variable bounding zero and every sum in the inner maximum from above. The theorem implies $\mathcal E_y(m)\to0$. Indeed, replacing $1-b_k$ by $\sum_{a\mid k,\ a\ge2}c_a$ uniformly costs $o(m)$ in the objective before normalization, and the resulting first sum is bounded by the inner maximum. The zero vector gives the reverse bound. Conversely (12) is exactly the normalized sum of absolute errors of the best fit by nonnegative divisor weights of total mass at most one at this cutoff. This follows by duality for distance in the sum norm to the convex hull of zero and the vectors $(1_{a\mid k})_{k=1}^m$ for $2\le a\le m$. The theorem uses a single set of weights for all cutoffs on the subsequence.

For a sufficient estimate for uniform growth, take all pairs at all large $n=2^j$ with order at least $n$ and

~~~math
       0\le S_y-S_*\le Q_y/10,\qquad
       \frac{S_y}{j(\ln j)^3}\le Q_y\le\frac{S_y\ln j}j,\qquad
                                  \rho_y\le\eta .
~~~

It would suffice to find absolute $\eta,\delta>0$ such that at each such pair either the left side of the second identity in (11) exceeds $D_y(1)/2$ by at least $\delta$, or $\mathcal E_y(m)\ge\delta$. One can choose a different angle or a different vector of real weights for each pair. Any failure of uniform growth would give the sequence above on which both excesses vanish. The required separation remains open.
