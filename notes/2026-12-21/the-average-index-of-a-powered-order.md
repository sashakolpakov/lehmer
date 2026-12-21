# The average index of a powered order

## A growing range of powers

Take a nontorsion algebraic unit $\alpha$ such that no quotient of distinct conjugates is a root of unity. Let $P_k$ be the minimal polynomial of $\alpha^k$, $P=P_1$ and $d=\deg P$. All $P_k$ have degree $d$. Write

~~~math
 H=\ln M(P),\qquad
 D=\ln d-\frac1d\ln|\mathop{\mathrm{disc}}P|,\qquad
 Z=\frac{D}{\ln D},\qquad h=HZ^3,\qquad
 I_k=\ln[\mathbb Z[\alpha]:\mathbb Z[\alpha^k]].
~~~

Suppose $H\to0$ and $h=O(1)$. Then $D\to\infty$ and $h\ge9/4-o(1)$ by the [discriminant bound](a-radial-saving-in-the-powered-discriminant-bound.md). For every fixed $\gamma>0$ and every positive integer $J\le Z^{1+o(1)}$,

~~~math
 \boxed{\displaystyle
   \frac{1}{JdD}\sum_{k\le J} I_k
      \ll_\gamma \left(1-\frac{3}{2\sqrt h}\right)_+^{1/(2+\gamma)}
                     +o(1).}                                         \tag{1}
~~~

In particular if $h\to9/4$, the mean log index is $o(dD)$ throughout this range, which includes $J=H^{-1/3+o(1)}$. The case $\gamma=1$ uses just the three-factor Hölder inequality with equal exponents.

If $H(\ln d/\ln\ln d)^3\to9/4$, then $D\sim\ln d$ and $h\to9/4$ by $D\le\ln d$ and the lower bound on $h$. Consequently

~~~math
               \frac{1}{J}\sum_{k\le J}\ln|\mathop{\mathrm{disc}}P_k|
                             =o(d\ln d).
~~~

This follows since the log discriminant increases by $2I_k$. The same consequence applies to the [class product obtained from ordinary sums in a prime cycle](a-simultaneous-inequality-for-all-rational-power-ratios-and-rotations.md#transfer-to-the-original-prime-and-to-fixed-powers) when the normalized growth of those sums approaches $9/4$. The class product need not reduce to the original multiplier. The mean bound allows exceptional growing powers.

## Two estimates on the same divisor coefficients

Use $a_1=0$ and $a_j=\Omega_{1,1,j}/D$ for $j>1$ in the [simultaneous inequality (1)](a-simultaneous-inequality-for-all-rational-power-ratios-and-rotations.md#the-gain-over-the-degree-bound). Thus $a_j\ge0$ and, writing $\alpha_i$ for the conjugates,

~~~math
     a_j=\frac1{dD}\ln\left|\prod_{\mathop{\mathrm{ord}}\zeta=j}
                                \prod_{i,l}(\alpha_i-\zeta\alpha_l)\right|.
~~~

For every $Q=o(Z)$ the simultaneous inequality gives

~~~math
          \sum_{j\le Q}\frac{a_j^2}{j}
              \le\sum_{j\le Q}\frac{a_j^2}{\phi(j)}
              \le 1-\frac{3}{2\sqrt h}+o(1),                          \tag{2}
~~~

since the two sums in its hypotheses are both $O(Q^2)$. Here $\phi$ is Euler's totient. The [discriminant identity for powers](a-simultaneous-inequality-for-all-rational-power-ratios-and-rotations.md#transfer-to-the-original-prime-and-to-fixed-powers) gives

~~~math
            \sum_{j\mid k}a_j=\frac{2 I_k}{dD}+\frac{\ln k}{D}.      \tag{3}
~~~

Indeed factoring the differences of $`k`$th powers gives the ratio of the absolute discriminants, and the diagonal factors at nonidentity rotations together contribute $k^d$ in absolute value.

For every $k\le J^3$, the left hand side of (3) is at most two for sufficiently large $D$. Hadamard on the Vandermonde rows gives

~~~math
  \ln|\mathop{\mathrm{disc}}P_k|\le d\ln d+2(d-1)kH,\qquad
  \sum_{j\mid k}a_j\le 1+\frac{2kH+\ln k}{D}=1+o(1),
~~~

uniformly since $J^3H\le Z^{o(1)}$. We will combine this bound on every divisor sum with (2). Direct Cauchy–Schwarz in (2) would lose a factor of order $\sqrt{\ln Q}$.

## A law on integers that favors small prime divisors

Assume $J$ exceeds a sufficiently large constant depending only on $\gamma$. For smaller $J$ use (2)–(3) and Cauchy–Schwarz, since $1/(2+\gamma)<1/2$. Define a completely multiplicative weight on the integers supported on primes $p\le J$ by

~~~math
            r_p=\min\left(p^{-1/2},
                         \frac1{16p}\sqrt{\frac{\ln J}{\ln p}}\right).
~~~

Take independent nonnegative integer variables $V_p$ with $\Pr(V_p\ge b)=r_p^b$ for integers $b\ge0$ and put $W=\prod_{p\le J}p^{V_p}$. Then

~~~math
   \mathbb E\ln W
       =\sum_{p\le J}\frac{r_p\ln p}{1-r_p}
       \le\frac{\sqrt{\ln J}}4\sum_{p\le J}\frac{\sqrt{\ln p}}p
       \le(1/2+o(1))\ln J
~~~

by the prime number theorem and partial summation. For $j\le J$, divisibility by $j$ has probability $r_j$, and conditional on divisibility the law of $W$ is that of $jW$ under the original law. Markov's inequality gives

~~~math
    \Pr(j\mid W,\ W\le J^3)\ge r_j\Pr(W\le J^2)\ge r_j/2 .
~~~

On $W\le J^3$ the divisor sum in (3) is at most two. Averaging and using nonnegativity yields

~~~math
                         \sum_{j\le J}a_j r_j\le4.                    \tag{4}
~~~

For any fixed $\gamma>0$, put $m_j=1/(j^{1+\gamma}r_j^\gamma)$ on the same integers. We have

~~~math
    \sum_{\substack{j\ge1\\ p\mid j\Rightarrow p\le J}} m_j
       =\prod_{p\le J}(1-m_p)^{-1}\ll_\gamma 1.                      \tag{5}
~~~

In this sum $j$ ranges over all positive integers with the indicated prime restriction. Indeed

~~~math
       m_p\le p^{-1-\gamma/2}
                  +\frac{16^\gamma}{p}
                             \left(\frac{\ln p}{\ln J}\right)^{\gamma/2}.
~~~

The prime sum of this upper bound is $O_\gamma(1)$ by partial summation. The $m_p$ are uniformly bounded away from one for large $J$, since at every fixed prime we eventually have $m_p=p^{-1-\gamma/2}$ and $m_p\le(1+16^\gamma)/p$.

## Hölder and the largest divisors

Take $Q=\min(J,\lfloor Z/\ln Z\rfloor)$. By Hölder,

~~~math
  \left(\sum_{j\le Q}\frac{a_j}{j}\right)^{2+\gamma}
       \le\left(\sum_{j\le Q}\frac{a_j^2}{j}\right)
          \left(\sum_{j\le Q}a_j r_j\right)^\gamma
          \left(\sum_{j\le Q}m_j\right).
~~~

Thus (2), (4) and (5) give the bound in (1) for this sum. For $J>Q$ we have $\ln(J/Q)=o(\ln J)$. We claim

~~~math
                           \sum_{Q\lt j\le J} m_j=o(1).                 \tag{6}
~~~

Fix $0<\epsilon<1$. The terms supported on primes $p\le J^\epsilon$ contribute at most

~~~math
   \frac{1}{\ln Q}\prod_{p\le J^\epsilon}(1-m_p)^{-1}
                  \sum_{p\le J^\epsilon}\frac{m_p\ln p}{1-m_p}
             \ll_\gamma \epsilon^{1+\gamma/2}+o(1).
~~~

Here we majorized by inserting $\ln j/\ln Q$ and summed the geometric series. The estimate follows from the displayed prime bound and partial summation. For the other terms write $j=pk$ with $p>J^\epsilon$. For each $k$ the sum of $m_p$ over such primes with $Q/k<p\le J/k$ is $o_{\epsilon,\gamma}(1)$ uniformly. Indeed $m_p\ll_\gamma 1/p$, and the sum of $1/p$ on that interval is bounded by

~~~math
                 O\left(\frac{1+\ln(J/Q)}{\epsilon\ln J}\right)
~~~

by the prime counting upper bound and partial summation above $J^\epsilon$. Sum against $m_k$ using (5), and then let $\epsilon$ tend to zero. This proves (6).

Since $a_j\le2$ for $j\le J$, Cauchy–Schwarz with (4) and (6) at $\gamma=1$ gives

~~~math
    \left(\sum_{Q\lt j\le J}\frac{a_j}{j}\right)^2
                \le \left(\sum_{j\le J}a_jr_j\right)
                    \sum_{Q\lt j\le J}\frac{a_j}{j^2r_j}=o(1).
~~~

Finally

~~~math
       \frac{2}{JdD}\sum_{k\le J}I_k
          \le \frac1J\sum_{k\le J}\sum_{j\mid k}a_j
          \le\sum_{j\le J}\frac{a_j}{j}.
~~~

This proves (1).
