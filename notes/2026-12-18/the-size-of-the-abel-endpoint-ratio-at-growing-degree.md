# The size of the Abel endpoint ratio at growing degree

Let $H_j$ be the least log Mahler measure of a nontorsion unit of degree at most $j$ for $j\ge2$. Set
~~~math
              G_j=\frac1{\exp(2H_j)-1}.
~~~
We estimate the speed at which the derivative ratio from the [prime mean by rank](abel-derivative-ratios-of-the-prime-average-by-rank.md) can grow. Recall its definition. For $2^{n-1}<p\le2^n$ and $h\le n/2$, take the least squared covolume of a rank-$`h`$ lattice of integer relations on the first $n$ powers of any $x\bmod p$ with $`\varphi(\mathop{\mathrm{ord}}_p x)\ge n`$, using $2^h$ as an additional candidate. Let $c_h$ be the mean over these primes of the reciprocal of this minimum. Define
~~~math
    U_{n,k}=\sum_{h=k}^{\lfloor n/2\rfloor}\binom hk c_h,\qquad
    Y_{n,k}=\frac{U_{n,k+1}}{U_{n,k}} .
~~~
These are the normalized derivatives and their ratio at $z=1$.

**Theorem.** Uniformly for $n\ge6k$ and large $k$, for some absolute $c>0$,
~~~math
                 Y_{n,k}\le\frac1{Q_n-1}+e^{-ck}\le G_n+e^{-ck},       \tag{1}
~~~
where $Q_n$ is the [least last squared Gram ratio at width $n$, capped at two](a-gram-bound-for-the-abel-derivative-ratio-without-an-additive-error.md).

In particular take
~~~math
          n=n(k)=\lceil k(\ln k)^3\rceil,\qquad
          d=d(k)=\lfloor k/(\ln k)^4\rfloor .
~~~
Then
~~~math
    (1/\mathrm e-o(1))G_d \le Y_{n,k}
           \le (2/9+o(1))\left(\frac{\ln k}{\ln\ln k}\right)^3 .       \tag{2}
~~~
There is a set $E$ of positive integers with $\sum_{j\in E}1/j<\infty$ such that for $k=2^j$, $j\notin E$,
~~~math
                  Y_{n,k}=G_k
                          \left(1+O\left(\frac{(\ln j)^2}{\sqrt j}
                                   \right)\right).                    \tag{3}
~~~
Thus a rational statistic on one prime interval recovers the finite-degree quantity to relative error tending to zero on these scales, even if the infimum of the measures is one.

The earlier [limit at the endpoint](abel-derivative-ratios-of-the-prime-average-by-rank.md#locating-the-mass) identifies a positive gap with boundedness of $Y_{n,k}$ along any one unbounded subsequence with $n/k\to\infty$. Estimate (2) still allows divergence.

## Paying for the extra ranks at the endpoint

Repeat the [row removal and projection argument, (4)–(7)](a-gram-bound-for-the-abel-derivative-ratio-without-an-additive-error.md#removing-rows) with cap $m=\lfloor n/2\rfloor$ in place of $2k$. In particular put $q=1/Q_n$. We have $18/25\le q<1$ for large $n$. There exist numbers $b_h$ with $b_0=1$, $b_{m+1}=0$ such that
~~~math
 \begin{aligned}
     \delta_i &=q b_{i-1}-b_i\ge0 \quad (1\le i\le m+1),
      \\ 0&\le c_h-b_h\le (2q)^{-1}\sum_{i=1}^h 2^{i-h}\delta_i
                       \quad (1\le h\le m).
 \end{aligned}                                                         \tag{4}
~~~
Also $c_h\le q^h$ directly by (4)–(5) of that argument, including the fallback. The proof uses only the width $n$ to define the auxiliary minimizing lattice, and applies to any rank cap through $n$.

Now put $W_h=\binom h{k+1}$ and $L_h=W_h-qW_{h+1}$. The binomial identity gives
~~~math
  (1-q) U_{n,k+1}-q U_{n,k}
     =-\sum_{i=1}^{m+1}W_i\delta_i+\sum_{h=k}^m L_h(c_h-b_h).
~~~
The nonnegative part of $L_h$ for $h\ge k$ starts at
$S=\lceil(k+1)/(1-q)\rceil-1$, since $W_{h+1}/W_h=(h+1)/(h-k)$ for $h>k$. For $a\ge S$ we have $\sum_{h=a}^m2^{a-h}L_h\le W_a$ by telescoping, also for an empty sum. By (4) the second sum is therefore at most
~~~math
            (2q)^{-1}\sum_{i=1}^{m+1}
                   2^{i-\max(i,S)}W_{\max(i,S)}\delta_i .
~~~
For $i\ge J=2k+2$ the coefficient is at most $W_i$ since $2^{-i}W_i$ decreases in this range. The remaining terms have $\delta_i\le q^i$ and $J<S$. Consequently
~~~math
      (1-q) U_{n,k+1}-q U_{n,k}\le C W_S 2^{-S}(2q)^J .                  \tag{5}
~~~
Here $C$ is an absolute constant.

For clarity put $s=1/(1-q)$. We have
~~~math
       W_S q^S\le\sum_h W_h q^h
              =s(qs)^{k+1},\qquad
       S-J\ge(s-2)(k+1)-1.
~~~
After dividing the error in (5) by $1-q$, it is at most a constant times
~~~math
       s^2\exp\big((k+1)f(s)\big),\qquad
       f(s)=\ln(s-1)-(s-2)\ln(2-2/s).
~~~
For $s\ge25/7$ this function decreases, since
$f'(s)=2/(s(s-1))-\ln(2-2/s)<0$. Its maximum is less than $0.4$, and $s^2 e^{f(s)}$ is bounded since $f(s)/s\to-\ln 2$. Meanwhile $n\ge6k$ allows the term $h=3k$. By the [uniform coefficient rate](abel-derivative-ratios-of-the-prime-average-by-rank.md#the-uniform-exponential-rate-of-the-coefficients) and the degree-ten benchmark, for all large $k$,
~~~math
        U_{n,k}\ge\binom{3k}k(18/25)^{3k}\ge\exp(0.9k).
~~~
This proves (1). Since $Q_n\ge\exp(2H_n)$, the upper bound in (2) follows by [Louboutin's asymptotic estimate as recorded by Voutier](https://arxiv.org/pdf/1211.3110#page=2), as $\ln n\sim\ln k$.

## One polynomial for the moving lower bound

Use the stated $n(k),d(k)$ for the remainder. Let $P$ attain $H_d$, of degree $r\le d$. We claim uniformly for $k\le h\le m$ that
~~~math
      e^{-2hH_d-C k/(\ln k)^3}\le c_h\le e^{-2hH_n}.                    \tag{6}
~~~
The upper bound was shown above. For the other direction, a proportion at least $\exp(-O(r\ln(2r)))$ of the primes in the interval have a root of $P$ of order at least $2n^2$. Indeed use the [uniform degree-one prime count and order exclusions (5)–(6)](../2026-12-11/at-what-prime-size-a-small-mahler-measure-is-visible-in-ordinary-binary-sums.md#count-reductions-in-the-field-generated-by-the-multiplier) with $X=2^{n-1}$. The hypotheses there hold because $r\ln(2r)=o(n)$ and $H_d\le1$. In detail, the total log prime weight is at least $X\exp(-O(r\ln(2r)))$ even in the exceptional-zero case by [Thorner and Zaman, Theorem 1.1 and (1.4)](https://arxiv.org/pdf/1803.02823#page=2). Removing ideals where the order is below $2n^2$ costs only $O(rn^2+n^4)$ by the norms of $\alpha^i-1$ for $P(\alpha)=0$. Each rational prime contributes at most $r\ln(2X)$ weight, giving the asserted proportion by the prime number theorem. These roots meet the totient threshold by $\varphi(l)\ge\sqrt{l/2}$.

The first $h$ shifts of $P$ fit and have squared volume at most
~~~math
                      (h+r)^r e^{2(h+r-1)H_d}.
~~~
Indeed the complementary minors are the minors of the $r$-row Vandermonde evaluation matrix on degrees below $h+r$, divided up to sign by the first Vandermonde determinant. The rows of the shift matrix and the evaluation matrix annihilate one another. The scalar for their complementary minors is fixed by the unit triangular minor on the last $h$ positions. Apply Cauchy–Binet and Hadamard, using that the absolute discriminant is at least one. Since $d\ln n=O(k/(\ln k)^3)$, taking reciprocals and averaging proves (6).

Put $a=G_n$, $b=G_d$ and $u=b/(1+b)=e^{-2H_d}$. The full weights $\binom hk u^h$ sum to $b^k(1+b)$ for $h\ge k$. Under their normalized law the mean of $h$ is $k+(k+1)b$. This is $o(m)$ by the same degree bound as in (2). At least half the mass is retained by Markov's inequality. Hence
~~~math
          U_{n,k}\ge b^k\exp(-O(k/(\ln k)^3)).                          \tag{7}
~~~
For the actual weights $\binom hk c_h/U_{n,k}$ denote expectation by $\mathbb E$. Then
~~~math
             Y_{n,k}=\frac{\mathbb E(h-k)}{k+1}.
~~~
Because $U_{n,k}$ is a sum of nonnegative terms, one can obtain the lower bound in (2) directly from (7) and a factorial moment inequality. Indeed tilt the normalized weights by $e^{-t(h-k)}$ for $t>0$. By $c_h\le1$ and Jensen,
~~~math
       e^{-t\mathbb E(h-k)}
          \le\mathbb E e^{-t(h-k)}
          \le \frac{(1-e^{-t})^{-k-1}}{U_{n,k}} .
~~~

If $b\to\infty$, take $t=\mathrm e/b$. Equations (7) and the last display give $t\mathbb E(h-k)\ge k(1-o(1))$. If $b$ stays bounded then it converges by monotonicity and $Y_{n,k}/b\to1$ by the earlier [endpoint limit](abel-derivative-ratios-of-the-prime-average-by-rank.md#locating-the-mass). This finishes (2).

## Relative accuracy on dyadic scales

Use now the sharper upper bound in (6). For the weights proportional to $\binom hk (a/(1+a))^h$ over all $h\ge k$, the Laplace transform at $t$ of $h-k$ is
~~~math
                   (1+a(1-e^{-t}))^{-k-1}.
~~~
As in the previous argument, (6)–(7) and Jensen imply
~~~math
   tY_{n,k}\ge \ln(1+a(1-e^{-t}))-\ln(a/b)
                    -O\left(\frac1{(\ln k)^3}+\frac{\ln(1+a)}{k}\right).
~~~
Here the full sum of the upper weights is $a^k(1+a)$. For $t=\eta/a$ with $0<\eta\le1$ the first term is at least $\eta-O(\eta^2)$ uniformly since $a\ge1$ for large $k$. Choose $\eta=\sqrt{\ln(a/b)+(\ln k)^{-3}}$ when this is below one. Combining with (1) gives
~~~math
     \left|\frac{Y_{n,k}}{a}-1\right|
              \ll \sqrt{\ln(a/b)+(\ln k)^{-3}} .                       \tag{8}
~~~
When the right side is at least one, positivity and (1) suffice.

Set $k=2^j$ and $g_j=\ln G_{2^j}$. The sequence is nondecreasing and $g_j=O(\ln(2j))$ by the bound on $G_n$. For $J\le j<2J$ we have $\ln(a/b)\le g_{j+l}-g_{j-l}$ with $l=\lceil C\ln J\rceil$ for a suitable absolute $C$ and $J$ large. By telescoping,
~~~math
                  \sum_{J\le j<2J}\ln(a/b)\ll (\ln J)^2 .
~~~
Exclude indices with $\ln(a/b)>(\ln j)^4/j$. The sum of their reciprocals over the block is $O((\ln J)^{-2})$, summable over $J=2^i$. On all other indices, (8) and $b\le G_k\le a$ prove (3).

The estimate tracks the rate of a possible divergence. Proving that $Y_{n,k}$ stays bounded on some unbounded sequence would still require additional information.
