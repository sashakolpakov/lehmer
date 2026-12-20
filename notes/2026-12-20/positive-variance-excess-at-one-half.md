# Positive variance excess at one half

The [binary derivative test](the-mahler-infimum-in-a-matrix-of-ordinary-binary-collisions.md#a-tauberian-test-at-one) asks for a linear bound on the mean length at argument one. At the fixed argument $1/2$ the mean is always linear. We give a sufficient criterion for a positive gap using the variance at this one argument. It allows jumps in either the minimizing degree or its log measure.

## A finite test at one rational argument

For each $n\ge2$ let $b_n$ be the [ordinary binary collision moment](the-mahler-infimum-in-a-matrix-of-ordinary-binary-collisions.md#a-rational-finite-experiment) $S_n(n)$ divided by the number of $n$-bit primes. For sufficiently large $k$ give the integers $k\le n\le3k$ probabilities proportional to

~~~math
                         \binom nk 2^{-n} b_n .
~~~

Here the factor $2^{-n}$ gives the derivative weights at $1/2$ after removing a factor common to every length. Form the rational numbers

~~~math
      m_k=\mathbb E(n-k),\qquad V_k=\mathop{\rm Var}(n),\qquad
      D_k=V_k-m_k\left(1+\frac{m_k}{k+1}\right).
~~~

The subtracted term is the variance of a sum of $k+1$ independent identically distributed geometric variables having total mean $m_k$, each supported on the nonnegative integers. Put $D_k^+=\max(D_k,0)$ and

~~~math
                g(K)=\frac{(\ln\ln K)^3}{(\ln K)^4}.
~~~

**Theorem.** If the infimum $h$ of log Mahler measures of nontorsion units is zero, then

~~~math
        \boxed{\displaystyle
          \limsup_{K=2^j\to\infty}
             \frac{\sum_{k=K}^{2K-1}D_k^+}{K^2 g(K)}>0 .}             \tag{1}
~~~

Thus it suffices to prove that the mean positive variance excess on these blocks is $o(Kg(K))$. In particular any upper bound $O(K^{1-\delta})$ for that mean with fixed $\delta>0$ would prove uniform exponential growth of [ordinary binary subset sums](opposite-roots-of-one-random-polynomial-and-a-consecutive-ratio.md#why-the-strict-inequality-is-the-growth-question). These sufficient bounds remain open. We do not assert their necessity.

There is also a signed version permitting cancellations. Write

~~~math
 \begin{aligned}
     c_k&=\frac{k+1}{k+2}\frac{D_k}{m_k^2},
   \\ C_K&=\frac1K\sum_{j=K}^{2K-1}
                   \left(\sum_{k=j}^{2j-1} c_k+\frac12 c_{2j}\right).
 \end{aligned}
~~~

If $h=0$ then $\limsup_{K=2^j\to\infty} C_K/g(K)>0$. In particular a one-sided bound $C_K\le C K^{-\delta}$ suffices for a positive gap.

## The change of the mean under one differentiation

Initially allow all $n\ge k$ and use a hat on the corresponding statistics. Write

~~~math
       A_k=\sum_{n\ge k}\binom nk 2^{-n} b_n,\qquad
       r_k=\frac{A_{k+1}}{A_k}=\frac{\widehat m_k}{k+1}.
~~~

The last identity follows from the ratio of consecutive binomial coefficients. The law at order $k+1$ is the law at $k$ multiplied by $(n-k)/\widehat m_k$. Thus

~~~math
 \begin{aligned}
    \widehat m_{k+1}
         &=\widehat m_k-1+\frac{\widehat V_k}{\widehat m_k},
   \\ (k+2)\widehat m_k(r_{k+1}-r_k)
         &=\widehat V_k-\widehat m_k(1+r_k)=\widehat D_k ,
   \\ \frac{r_{k+1}}{r_k}-1
         &=\frac{k+1}{k+2}\frac{\widehat D_k}{\widehat m_k^2}
           =\widehat c_k .
 \end{aligned} \tag{2}
~~~

In particular the signed excess records the relative change of the derivative ratio exactly.

## Concentration and truncation

Put $v=e^{-2h}/2\le1/2$. Then

~~~math
    \lim_{k\to\infty}r_k=\frac{v}{1-v},
          \qquad |c_k-\widehat c_k|+|D_k-\widehat D_k|
                        \le e^{-c k}                                   \tag{3}
~~~

for some $c>0$ at all sufficiently large $k$.

Indeed the [root limit (15)](the-mahler-infimum-in-a-matrix-of-ordinary-binary-collisions.md#a-tauberian-test-at-one) gives

~~~math
             (v-\delta)^n\le 2^{-n} b_n\le(v+\delta)^n
~~~

for every fixed sufficiently small $\delta>0$ and all large $n$. The comparison sums for $s=v\pm\delta$ are $Z_k(s)=s^k/(1-s)^{k+1}$. Under the corresponding normalized law, $n-k$ is a sum of $k+1$ independent geometric variables with probabilities $(1-s)s^l$ at $l\ge0$. The moment generating function of one variable is $(1-s)/(1-se^t)$. For any fixed tolerance around $v/(1-v)$, the upper comparison law gives exponentially small probability to $(n-k)/(k+1)$ outside that tolerance, with a common exponential rate for all sufficiently small $\delta$. This follows by centering the variables, using the uniform quadratic bound on the log moment generating function near zero and applying the exponential Markov inequality to both tails.

The same exponential bound, possibly with a smaller rate, holds with a factor $n^2$ inserted by Cauchy–Schwarz and the fourth moment bound $O(k^4)$. Choose $\delta$ small enough that $Z_k(v+\delta)/Z_k(v-\delta)=e^{O_v(\delta k)}$ is absorbed. This proves convergence of the mean and an exponentially small contribution to both moments from $n>3k$, since $v/(1-v)\le1$. As $\widehat m_k\asymp k$, renormalizing after truncation proves (3).

## Why small excess is impossible at zero gap

The decisive extra input beyond $r_k\to1$ under $h=0$ is the [unconditional coefficient bound following (15)](the-mahler-infimum-in-a-matrix-of-ordinary-binary-collisions.md#a-tauberian-test-at-one). With $q(t)=(\ln\ln t/\ln t)^3$ it gives

~~~math
                  A_k\ll e^{-c k q(k)} .                              \tag{4}
~~~

Indeed $b_n\ll e^{-c n q(n)}$, the product $nq(n)$ is eventually increasing, and $\sum_{n\ge k}\binom nk2^{-n}=2$.

Define the mean log ratio over one block by

~~~math
         B_K=\frac1K\sum_{j=K}^{2K-1}\ln r_j
                         =\frac{\ln A_{2K}-\ln A_K}K .
~~~

By splitting the next block into pairs and using $\ln(1+y)\le y$ for $y>-1$, we have from (2) and (3)

~~~math
 \begin{aligned}
         B_{2K}-B_K
          &=\frac1K\sum_{j=K}^{2K-1}
             \left(\frac{\ln r_{2j}+\ln r_{2j+1}}2-\ln r_j\right)
           \\ &\le \widehat C_K\le C_K+O(e^{-cK}).
 \end{aligned}                                                        \tag{5}
~~~

Suppose $h=0$ and the signed assertion fails. Then $B_K\to0$ and $B_{2K}-B_K\le o(g(K))$ along dyadic $K$. Telescoping to infinity gives

~~~math
                  -B_K\le o(q(K)),
~~~

since $\sum_{i\ge0}g(2^i K)\ll q(K)$ by integral comparison. Summing $-K B_K$ over the earlier dyadic blocks now gives $-\ln A_K\le o(Kq(K))$. Indeed the blocks below $\sqrt K$ cost $O(\sqrt K)$ since the log ratios are eventually bounded, and $q(t)\ll q(K)$ on $[\sqrt K,K]$. This contradicts (4), proving the signed assertion.

Finally $m_k\asymp k$ by (3) and its proof. Each $c_k$ occurs in $C_K$ with coefficient between zero and one. Therefore

~~~math
             C_K\le \frac{C}{K^2}\sum_{k=K}^{4K-1}D_k^+ .
~~~

Splitting this range at $2K$ proves (1).

## A summability test at one

For a second sufficient condition use the weights $\binom nk b_n$ without the factor $2^{-n}$ and truncate at $N_k=k\lceil\log_2 k\rceil^3$. Denote the resulting mean excess length and signed variance excess by $m_k^{(1)}$ and $D_k^{(1)}$. Then a positive gap follows if for some $k_0$ we have

~~~math
                  \sum_{k\ge k_0}
                \frac{\max(D_k^{(1)},0)}{(m_k^{(1)})^2}<\infty.        \tag{6}
~~~

Indeed the exact identities (2) apply to the full sums with this new choice of weights. The [tail estimate in the derivative test](the-mahler-infimum-in-a-matrix-of-ordinary-binary-collisions.md#a-tauberian-test-at-one) is still $e^{-\omega(k)}$ after inserting $n^2$, since $2\ln n$ is absorbed by the decay exponent uniformly above $N_k$. The full normalizer is at least $b_k\ge e^{-O(k)}$ by the root limit. Its normalized mean excess is at least a constant times $k$ eventually by (14)–(16) of that test, and its second moment is $O(N_k^2)$ by truncation. Thus replacing the full statistics by these finite ones changes the summands of (6) by a summable error. If (6) holds, the positive increments of the log derivative ratio $\ln r_k$ at one are summable by (2). This bounds $r_k$ above, contradicting its divergence at zero gap. Establishing (6) remains open.
