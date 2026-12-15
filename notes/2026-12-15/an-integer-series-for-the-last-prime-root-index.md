# An integer series for the last prime root index

Fix a nonintegral rational number $1<\lambda<\sqrt2$. The rightmost index at which the prime-root subset-sum test can pass is either zero or transcendental. The distinction is equivalent to boundedness of the alternating partial sums of an explicit binary sequence. Its first $N$ digits are finite computations using words of width at most $N$.

## The boundary and its arithmetic

For a nontorsion algebraic unit $\alpha$, let $K_h(\alpha)$ count the distinct binary subset sums on $1,\alpha,\ldots,\alpha^{h-1}$. On $1/(h+1)\le t\le1/h$ define

~~~math
 f_\alpha(t)=((h+1)t-1)\log K_h(\alpha)+(1-ht)\log K_{h+1}(\alpha).
~~~

Let $\theta$ be the supremum of those $0<t\le1$ at which some $f_\alpha(t)<\log\lambda$, taking zero for the empty set. In the exact splitting test at a prime $p$, the exponent classes modulo a prime root index $q$ have lengths $h$ and $h+1$, where $h=\lfloor n/q\rfloor$ and $n=\lceil\log_2p\rceil$. The corresponding normalized log count is $f_\alpha(q/n)$ when the shorter partitions agree with those of $\alpha$. Thus $\theta$ is also the upper limit, over primes, of the largest passing fraction $q/n$. Indeed the finite-list transfer on each truncated interval $[a,1]$ gives the upper bound. Every open subinterval where one fixed source passes supplies passing prime indices on a positive proportion of large primes by the same norm sieve and prime number theorem. The uniform gap is equivalent to $\theta=0$ at some rational base in the specified range, since $\theta>0$ exactly when one unit has a width with $K_h(\alpha)<\lambda^h$. [Definitions of the finite-field tests, transfer and gap equivalence](a-finite-degree-calculation-for-the-density-of-prime-root-indices.md)

For the test using only raw subset counts, take the second largest qualifying prime index at the same anchor, normalized by $n$. Outside a density-zero set of primes its upper limit is the same $\theta$. [Two prime powers at one anchor](when-two-prime-powers-of-slow-multipliers-have-the-same-value.md)

To decide whether $\theta>u/v$ for integers $0<u<v$, set $L=\lceil v/u\rceil$. Enumerate the monic noncyclotomic irreducible factors of all nonzero signed polynomials of degree at most $L-1$ with constant term $\pm1$. This list contains any source passing somewhere on $[u/v,1]$. Indeed some shorter width with nonzero weight must have $K_j<2^j$ there, and the difference of two equal binary sums gives the signed relation. Compute $K_j$ by counting remainders modulo each factor for $j\le L$. Test the endpoints $u/v,1$ and the knots $1/j$ between them. At any rational endpoint $a/b$ the strict test, writing $h=\lfloor b/a\rfloor$, is

~~~math
                 K_h^{(h+1)a-b}K_{h+1}^{b-ha}<\lambda^b .
~~~

Omit factors with exponent zero. This is an integer comparison after clearing the denominator of $\lambda^b$. An affine function takes its minimum on a closed interval at an endpoint. A strict inequality at $u/v$ persists to its right. This decides the test even when the global sublevel set has several components.

Suppose $\theta>0$. Choose $1/L<\theta$ for an integer $L$. On $[1/L,1]$ the rightmost boundary is a crossing for a member of the finite list. It is strictly below one since all profiles equal $\log2$ on $[1/2,1]$ for nontorsion units. It cannot be a knot $1/h$ since $K_h=\lambda^h$ is impossible. Put $h=\lfloor1/\theta\rfloor$, $A=K_h(\alpha)$ and $B=K_{h+1}(\alpha)$ for a source giving the crossing. The slope at the crossing is positive and

~~~math
                  \lambda=\frac BA\left(\frac{A^{h+1}}{B^h}\right)^\theta .
~~~

If $\theta=a/b$ were rational, this would make $\lambda^b=A^{(h+1)a-b} B^{b-ha}$ a positive integer, impossible for a nonintegral rational $\lambda$. The base $A^{h+1}/B^h$ is a positive rational different from one. Gelfond–Schneider excludes algebraic irrational $\theta$, since $\lambda A/B$ is rational. Thus **every positive $\theta$ is transcendental**. [Baker on the Gelfond–Schneider theorem for logarithms](https://www.cambridge.org/core/journals/mathematika/article/linear-forms-in-the-logarithms-of-algebraic-numbers/55674A9E93007ADD34DCEDC12EA4FB4D)

## One fixed angle and a finite computation for every summand

Define $a_0=0$. For $n\ge1$ let $a_n$ count the integers $1\le k<n$ passing the finite test $\theta>k/n$. The preceding dichotomy gives $a_n=\lfloor n\theta\rfloor$ in both cases. Set $`b_n=a_{n+1}-a_n\in\{0,1\}`$ for $n\ge0$. The first $N$ digits use widths at most $N$. At $\lambda=2049/2048$, all $b_0,\ldots,b_{L_0-1}$ vanish for $L_0=4.65\cdot10^{24}$. The native bound $\log K_j>\min(j,4.55\cdot10^{24})/2002$ and $465\cdot2002<455\cdot2048$ exclude every crossing on $[1/L_0,1]$, and $\theta$ cannot equal $1/L_0$. [Width bound and its application to the root indices](a-finite-degree-calculation-for-the-density-of-prime-root-indices.md#finite-computation-at-any-positive-resolution)

The following equivalence uses only the single angle $\pi$.

~~~math
           \theta=0\quad\Longleftrightarrow\quad
           \sup_{N\ge1}\left|\sum_{n=0}^{2N-1}(-1)^n b_n\right|<\infty .
~~~

If $\theta=0$ all digits vanish. Otherwise $\theta$ is irrational. With $I=[1-\theta,1)$ the digits are $`b_n=\mathbf1_I(\{n\theta\})`$. Bounded alternating sums would give bounded sums of $\mathbf1_I-\theta$ along the rotation $R(x)=x+2\theta\bmod1$, starting at zero. Indeed the alternating sum is twice the number of even-index hits minus $\lfloor2N\theta\rfloor$. Kesten's interval criterion excludes this because $\theta\notin\mathbb Z+2\theta\mathbb Z$. [Kesten's criterion, stated as Theorem 5](https://www.numdam.org/item/10.5802/aif.2079.pdf#page=9)

Here is the argument directly. Put $f=\mathbf1_I-\theta$ and $S_m f=\sum_{i<m}f\circ R^i$, with $i$ starting at zero. If $|S_m f(0)|\le C$ for all $m$, differencing gives $|S_m f(R^j0)|\le2C$ for all $j,m$. Orbit density and the finite number of discontinuities for each $m$ give the same bound almost everywhere. The averages $g_N=N^{-1}\sum_{m=1}^NS_m f$ have a weakly convergent subsequence in real $L^2$, with limit $g$. Subtracting $g_N\circ R$ gives $f-N^{-1}\sum_{m=1}^N f\circ R^m$, which tends to $f$ in $L^2$ by the Fourier series of the mean-zero function $f$. Consequently $g-g\circ R=f$. The function $e^{2\pi i g}$ would be an eigenfunction of rotation by $2\theta$ with eigenvalue $e^{2\pi i\theta}$. Its nonzero Fourier coefficients could only occur at integers $k$ satisfying $(2k-1)\theta\in\mathbb Z$. There are none, a contradiction.

The binary generating function $F(z)=\sum_{n\ge0}b_nz^n$ also has explicit radial limits in the positive case. For each nonzero integer $k$, equidistribution of $`\{n\theta\}`$ and Abel summation give

~~~math
 \lim_{r\uparrow1}(1-r)F(re^{-2\pi i k\theta})
 =\int_{1-\theta}^1 e^{-2\pi i kx}\,dx
 =\frac{e^{2\pi i k\theta}-1}{2\pi i k}\ne0 .
~~~

These angles are dense, so $F$ has the unit circle as a natural boundary if $\theta>0$. Boundedness of its alternating partial sums would already prove the specified gap without an analytic continuation. The finite prefix estimate above leaves this boundedness open.
