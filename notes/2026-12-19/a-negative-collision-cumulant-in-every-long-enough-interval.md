# A negative collision cumulant in every long enough interval

We recover the transition of the binary collision series from its negative cumulants **at the same list of powers**. This works even when the rate tends to zero. We use a single complex zero to cancel the contribution of the early coefficients in an exact recurrence.

Use an odd prime $p$, $n=\lceil\log_2 p\rceil$, a multiplier $x$ of order at least $n$ and a mask $`I\subseteq\{0,\ldots,w-1\}`$ of $m\ge w^\delta$ positions, where $w\le n$ and $0<\delta\le1$ is fixed. Take $m\to\infty$. Let $W$ be the sum modulo $p$ on a uniformly chosen subset of the indicated powers. As in the [first sign theorem](the-first-negative-cumulant-and-the-zeros-of-the-binary-collision-series.md#one-binary-distribution), put

~~~math
 \begin{aligned}
     \mu_j&=\Pr(W_1+\cdots+W_j=W'_1+\cdots+W'_j),\qquad \mu_0=1,
     \\ G(z)&=\sum_{j\ge0}\mu_j z^j/j!,\qquad
                   \kappa_j=j![z^j]\log G(z),\qquad G(\beta)=2,\quad\beta>0,
     \\ D&=\ln\frac p{\#\{\xi\bmod p:
          |\sum_{i\in I}\exp(2\pi i\xi x^i/p)|\ge m-1\}},
                 \qquad \eta=\frac{\ln\ln m}{\ln m}.
 \end{aligned}
~~~

All copies are independent. The earlier theorem gives $\beta=D(1+O_\delta(\eta))$ with $m/(\ln m)^3\ll_\delta\beta\le(1+o(1))m\ln(m)/2$.

**Theorem.** Let $R$ be the distance from zero to the nearest zero of $G$. For every integer $M\ge3\beta$, with no upper restriction,

~~~math
 \boxed{\displaystyle
    \max_{M-12\beta/5\le j\le M}
            \frac{(-\kappa_j)_+^{1/j}}{j}
       =\frac{1+O((\ln M)/M)}{eR}.}               \tag{1}
~~~

Here $u_+=\max(u,0)$ and $R=\beta+O_\delta(\eta)$. In particular, take $L=\lceil m\ln m\rceil$. At **every** such mask,

~~~math
      \boxed{\displaystyle
          \max_{L\le j\le3L}\frac m j(-\kappa_j)_+^{1/j}
            =\frac m{e\beta}\left(1+
                      O_\delta\left(\frac{(\ln m)^3}{m}\right)\right)
            =\frac m{eD}(1+O_\delta(\eta)).}                          \tag{2}
~~~

This follows at $M=3L$ using the upper bound below over the whole interval. Thus any constant bound for the left side at the original short width $w=m=\lfloor\log_2 n\rfloor$ proves the uniform frequency exponent, even if imposed only on the square-root order interval on a density-one set of primes, by the [order interval theorem](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md). With the full initial interval one can keep the orders $j$ linear in $m$, as shown below.

## Normalization at a positive real argument

Set

~~~math
      P(z)=G(\beta z)-1=\sum_{j\ge1}p_jz^j,\qquad
      d_j=j[z^j]\log(1+P(z))=\kappa_j\frac{\beta^j}{(j-1)!}.
~~~

The $p_j$ form a probability distribution on positive integers. We have

~~~math
       |d_j|\le j,\qquad
                d_j+\sum_{k=1}^{j-1}p_k d_{j-k}=j p_j.                \tag{3}
~~~

In fact $[z^j]P(z)^l$ is the probability that a walk with independent steps of this distribution visits $j$ after $l$ steps. The sum over $l$ is at most one by strict increase. Expand the logarithm for the inequality. The identity is obtained by differentiating the series.

Let $\zeta$ be a zero of smallest modulus. The [local zero estimate (2)](the-first-negative-cumulant-and-the-zeros-of-the-binary-collision-series.md#additive-location-of-the-first-zeros) supplies a zero at $\beta+i\pi+O_\delta(\eta)$ and excludes zeros on the closed disk of radius $\beta$. Thus $|\zeta|=R=\beta+O_\delta(\eta)$. We will show $G'(\zeta)=-1+O_\delta(\eta)$, without needing to identify which zero is closest. Write $a=\zeta/\beta$, $r=|a|$. Thus

~~~math
         1+P(a)=0,\qquad |aP'(a)|\ge\beta/2,\qquad
                  1\le r\le1+O_\delta(\eta/\beta).                    \tag{4}
~~~

We have $G(t)=\mathbb E e^{tX}$ for $0\le X\le1$, by Fourier inversion with $X$ the squared modulus of the Fourier transform of the law of $W$ at a uniform character. Hence $G(\beta v)\le2\exp(\beta(v-1))$ for $v\ge1$. It follows that

~~~math
       \sum_{k\ge1}p_k r^k\ll1,\qquad
       \sum_{k>6\beta/5} k p_k r^k\ll e^{-c\beta}                      \tag{5}
~~~

for some absolute $c>0$ and large $m$. Indeed the tail is at most $e^{-6b\beta/5}vP'(v)$ at $v=r e^b$ for a small fixed $b>0$. Use $P'(v)\le\beta G(\beta v)$ and $e^b-1<6b/5$.


To verify the derivative assertion in (4), split the expectation at $q=m^{-1000}$. The [tilted mass estimates](the-first-negative-cumulant-and-the-zeros-of-the-binary-collision-series.md#additive-location-of-the-first-zeros) give, for a suitable constant $C_\delta$,

~~~math
 \Pr(X>q)=o(\eta),\qquad
 \mathbb E[e^{\beta X}\mathbf1_{\{q\lt X<1-C_\delta\eta\}}]=o(\eta).
~~~

The second estimate persists with $\beta$ replaced by $R$ since $R-\beta=o(1)$. The part of $G(\zeta)$ from $X\le q$ is $1+o(\eta)$ since $Rq=o(\eta)$. Thus the part from $X>q$ is $-1+o(\eta)$. Inserting the factor $X$ in this last expectation changes it by at most $o(\eta)+C_\delta\eta G(R)=O_\delta(\eta)$, and the derivative contribution from $X\le q$ is negligible. This proves (4).

## Uniform control at the actual radius

For the absence of an upper cutoff on $M$ we use

~~~math
                           |d_j|r^j\ll\beta\qquad(j\ge1).              \tag{6}
~~~

Here is a disk factorization proof. Set $g(z)=1+P(z)=G(\beta z)$. Since $g(0)=1$ and $|g(z)|\le e^{\beta|z|}$, Jensen's formula at radius six gives $O(\beta)$ zeros in the disk of radius three, counted with multiplicity. Choose $2<b<3$ with no zero on the circle of radius $b$. For every zero $\alpha$ inside it, divide $g$ by the factor

~~~math
                 B_\alpha(z)=\frac{b(z-\alpha)}{b^2-\bar\alpha z},
~~~

using each multiplicity. These factors have boundary modulus one. The quotient has an analytic logarithm $f$ on a neighborhood of the closed disk. On the boundary $\Re f\le3\beta$ and $\Re f(0)\ge0$. By integrating the nonnegative function $3\beta-\Re f$ on that circle against each character,

~~~math
                     |[z^j]f|\le6\beta b^{-j}\qquad(j\ge1).
~~~

Each removed factor contributes $-\alpha^{-j}+(\bar\alpha/b^2)^j$ to $d_j$, of modulus at most $2r^{-j}$. Also $j(r/b)^j$ is uniformly bounded since $r=1+o(1)$. This proves (6).

## Cancellation at the zero

Multiply the recurrence (3) by $a^j$ and sum through $M$. Using $1+P(a)=0$ gives the exact identity

~~~math
       \sum_{j=1}^M j p_j a^j
                =-\sum_{j=1}^M d_j a^j
                         \sum_{k>M-j}p_k a^k .                        \tag{7}
~~~

In particular we never evaluate the infinite series of the logarithmic derivative at its pole. By (4) and (5) the left side has absolute value at least $\beta/3$. Put $L_0=6\beta/5$. On the right the part with $j<M-L_0$ costs at most

~~~math
                O(\beta)\sum_{k>L_0}k p_k r^k=o(1)
~~~

by (6), since each $k$ appears for at most $k$ indices. Each inner tail is bounded by an absolute constant by (5). There must be an index $M-L_0\le j\le M$ with $|d_j|r^j\gg1$.

If $d_j$ is negative we already have the desired sign. If positive, use (3) at that same index, multiplying by $r^j$. Since $j\ge 9\beta/5$, the right side is exponentially small by (5), and the part of the convolution with $k>L_0$ is negligible by (5) and (6). The remaining weights $p_k r^k$ are nonnegative and have bounded sum. Thus some $\ell=j-k\ge M-2L_0$ has $-d_\ell r^\ell\gg1$.

Since $M-2L_0\ge M/5$, we have proved both an absolute lower bound and the upper bound $O(\beta)$ for

~~~math
                \max_{M-2L_0\le j\le M}
                     \frac{(-\kappa_j)_+ R^j}{(j-1)!}.
~~~

Taking the appropriate roots and applying Stirling's formula gives (1). For the upper bound this uses (6) throughout the interval and in fact for every $M/5\le j\le M$.


## How many indices carry the sign

In fact at least $c\sqrt\beta$ distinct indices in the interval of (1) satisfy

~~~math
                       \frac{-\kappa_j R^j}{(j-1)!}\ge c               \tag{8}
~~~

for some absolute $c>0$. First improve (6) to $|d_j|r^j\ll\sqrt\beta$ for $j\ge3\beta/5$. Every zero $z$ of $G$ in $|z|\le3\beta$ satisfies $\Re z>\beta-1$. Indeed the contribution from $X\le q$ is $1+o(1)$ there, while for $\Re z\le\beta-1$ the other part has magnitude at most

~~~math
             \mathbb E[e^{(\beta-1)X}\mathbf1_{\{X>q\}}]
                                      = e^{-1}+o(1)
~~~

by the tilted estimates in (4). Consequently every zero in the disk $|z|\le\min(3\beta,R+h)$, for $h\ge0$ up to $3\beta$, lies within $O(\sqrt{\beta(1+h)})$ of $\beta$, by expanding $|z-\beta|^2$. Jensen's formula centered at $\beta$ on a disk of twice this last radius bounds their number by $O(\sqrt{\beta(1+h)})$, using $|G(\beta+z)|\le2e^{|z|}$ and $G(\beta)=2$.

In the proof of (6) multiply each zero's contribution by $r^j$. Those with $R+l\le|\zeta'|<R+l+1$ for integers $l\ge0$ then cost at most $2(R/(R+l))^j\ll e^{-c_1 l}$ each, since only $|\zeta'|\le3\beta$ occurs. Summing the shell bounds proves the improvement, since the analytic remainder is exponentially small.

By (7) the sum of $|d_j|r^j$ over $M-L_0\le j\le M$ is at least a constant times $\beta$. If at least half comes from negative terms we have the same lower bound for negative mass. Otherwise sum the estimates from (3) over the positive terms in this interval. Each negative term in the enlarged interval is charged with total weight at most $\sum_k p_k r^k=O(1)$, and the errors from (5) remain negligible. Thus the negative mass on $M-2L_0\le j\le M$ is always $\gg\beta$. Discarding terms with $|d_j|r^j<c$ for sufficiently small $c$ leaves mass $\gg\beta$. The improved pointwise bound gives (8).


## Linear orders and the original prime cycle

When $w=m=n$ the trivial character gives $G(\beta)\ge e^\beta/p$, hence $\beta\le\ln(2p)\le(m+1)\ln2$. Take $M=3m$. Then $M-12\beta/5\ge m$ for all large $m$. Thus at every eligible pair

~~~math
       \boxed{\displaystyle
          \max_{m\le j\le3m}\frac m j(-\kappa_j)_+^{1/j}
                     =\frac m{e R}\left(1+O\left(\frac{\ln m}{m}\right)\right).}
                                                                         \tag{9}
~~~

This is a finite estimate for the **actual convergence radius** of $\log G$, with no assumption on the size of the gap. The maximum is determined by rational comparisons after raising to a common power.

For any width or mask, if $\beta\le 2m/5$ the same conclusion holds with upper endpoint $2m$ by (1) with $M=2m$. If $\beta>2m/5$, the quantity on this shorter interval is at most $(1+o(1))5/(2e)$ by (3). In particular one obtains the following refinement of the [exact limit (12)](the-first-negative-cumulant-and-the-zeros-of-the-binary-collision-series.md#recovering-the-exact-gap-from-negative-coefficients-alone).

At bit length $n$ use the entire word of length $n$ and take the minimum $R_n$ of $R$ over allowed pairs. Use either all orders at least $n$ or just the interval $(\sqrt p,(p-1)/2]$. In either case use the same pairs for the maximum $T_n$ in that limit. Then

~~~math
                  \boxed{T_n=\frac n{e R_n}
                           \left(1+O\left(\frac{\ln n}{n}\right)\right).} \tag{10}
~~~

Indeed the fixed-unit construction in the proof of (12) with $h<\ln(6/5)$ gives $R_n<n/5$ eventually. Apply the shorter-interval result at a minimizing pair. The remaining pairs with large $\beta$ cannot affect the maximum. This proves (10).

Finally take $s>0$ in the [Abelian and Tauberian comparison](an-abelian-and-tauberian-comparison-for-the-first-negative-cumulant-and-ordinary-subsets.md#the-comparison). At dyadic lengths $n=2^j$ one may also use the finite coefficients

~~~math
                      \max\{1,\delta_0 e T_{2^j}\}^{s},
                            \qquad\delta_0=10^{-18}
~~~

for $F_s$, using all orders at least $n$. Indeed by (10) and $R=D(1+O(\eta))$, these are within a factor $1+O_s((\ln j)/j)$ of the coefficients from the capped minimum frequency rate in that comparison. Thus they satisfy the very same two-sided bounds (6) there. The same Abel estimate and Tauberian inversion follow. Establishing boundedness of the normalized Abel mean remains open.


## A median test for the uniform gap

For the uniform problem one can allow far more exceptions than (8) alone suggests. At bit length $n$ use the full word $m=n$ and only orders in $(\sqrt p,(p-1)/2]$.

**The following are equivalent.**

1. $`H_*>0`$, where $`H_*`$ is the infimum of log Mahler measure over nontorsion algebraic units.
2. There is a finite $C\ge1$ such that at infinitely many bit lengths $n$, **at every allowed pair**, at least half of the $n$ integers $n\le j<2n$ satisfy

~~~math
                            \kappa_j\ge -C^j .                          \tag{11}
~~~

The set of successful indices can depend on the pair. In fact (11) with these quantifiers implies $`H_*\ge 1/(10000 C^2)`$. A density-zero set of primes can again be deleted.

For the forward implication the [exact limit (12)](the-first-negative-cumulant-and-the-zeros-of-the-binary-collision-series.md#recovering-the-exact-gap-from-negative-coefficients-alone) gives a bound for all indices by taking $C$ sufficiently large. For the converse assume a unit of log measure $h_0<1/(10000 C^2)$ exists. First use the [class product construction](the-first-negative-cumulant-and-the-zeros-of-the-binary-collision-series.md#from-failure-to-a-unit-of-prescribed-measure) to preserve $h_0$ and ensure every positive integer power multiplies the log measure by that integer.

Let $k=\lceil2C\rceil$, $N_0=2k+3/2$. Choose the power with log measure $h$ nearest to $1/N_0$. Then

~~~math
            N=1/h,\qquad |N-N_0|<1/100,
                 \qquad 0\lt h<1/2 .
~~~

Indeed $N_0\le7.5 C$ and $|h-1/N_0|\le h_0/2$. This is one fixed unit. At a positive proportion of primes in each sufficiently large bit interval it has a marked root of the required order. By the argument for (12) there we have $B/n\to h$ for the lattice cost $B$ in that proof. For clarity, the argument uses just $h<1/2$ for the order and $h<\ln 2$ for preserving the larger digits by the norm.

For $j/n\to c\in[1,2]$ put $s=c/h$. Whenever the maximum of $s\ln a-a$ on positive integers is unique, say at $a$, the [dominant-term estimate (11)](the-first-negative-cumulant-and-the-zeros-of-the-binary-collision-series.md#an-estimate-for-the-individual-terms-of-the-logarithm) gives

~~~math
        \mathop{\mathrm{sign}}\kappa_j=(-1)^{a-1}\quad\text{eventually},
                        \qquad |\kappa_j|^{1/j}\to a e^{-a/s}.
~~~

That proof holds along any such sequence, since $j/n$ enters only in the exponential rates and in estimates uniform for $n\le j\le2n$. Consequently the conclusion is uniform on closed subintervals away from ties, by subsequence compactness.

It remains to count even winners. The transition from $a$ to $a+1$ occurs at

~~~math
            x_a=\frac1{\ln(1+1/a)},\qquad
         a+\tfrac12-\frac1{4a+2}\le x_a\le a+\tfrac12 .
~~~

The inequalities use the trapezoid and midpoint bounds for the integral of $1/t$ on $[a,a+1]$. For each even $a=2k+2,2k+4,\ldots,4k+2$, the interval

~~~math
                      \left(a-\tfrac12,\ a+\tfrac12-\frac1{4a+2}\right)
~~~

has unique winner $a$ and lies inside $[N_0,2N_0]$. Their combined length is at least $k+1-(k+1)/(8k+10)>k+7/8$. Replacing the containing interval by $[N,2N]$ loses at most $3/100$, so the remaining length is strictly greater than $N/2$. We can trim to finitely many closed subintervals still of total length greater than $N/2$. Throughout, $a\ge 4C$ and $a/s\le a/(a-1/2)\le 12/11$ since $a\ge6$. In particular $a e^{-a/s}>C$.

The grid $s=j/(nh)$ for $n\le j<2n$ puts more than half its points in these subintervals for all sufficiently large $n$. At the marked root each of these indices violates (11). This rules out the assumed unit and proves the quantitative converse. Establishing the median bound itself remains open.
