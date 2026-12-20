# Individual even coefficients of the signed return polynomial

The [two-probability test](two-adjacent-return-probabilities-in-the-original-prime-cycle.md#the-test) concerns a signed walk that can repeat a position. Here we remove all repetitions. Both the logarithmic asymptotic and the ratio of neighboring even probabilities survive, including at a corner of the limiting pressure. Well above the critical weight, the log probability is pinned down up to the two-block loss and an exponentially decreasing error.

## Counts at the original prime

Take the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform growth. Use their $n$-bit prime $p$ and multiplier $x$ (called $y$ there). Let $Y_w$ count all distinct binary sums of $1,x,\ldots,x^{w-1}$. Put

~~~math
    M=\ln Y_n,\quad h=M/n,\quad Q=2M-\ln Y_{2n},\qquad
    Z_n(z)=\sum_{k=0}^n 2^k\binom nk b_k z^k,
~~~

where $b_k$ is the probability that a uniform $k$-subset of the positions, with independent fair signs, sums to zero. Write $a_k$ for the corresponding return probability with replacement. We have $h\to0$, $M\to\infty$, $Q=o(M)$.

For a uniform frequency $\xi\in\mathbb F_p$ put $c_j=\cos(2\pi\xi x^j/p)$, $X=n^{-1}\sum_{j<n}c_j$ and pass to any subsequence on which

~~~math
               P(\lambda)=\lim\frac1M\ln\mathbb E e^{\lambda M X}
                        \qquad(\lambda\ge0)
~~~

exists locally uniformly. Such subsequences exist. Recall the function and unique minimizing parameter

~~~math
       q(c)=\min_{\lambda>0}\{P(\lambda)-c+c\ln(c/\lambda)\},
                  \qquad\lambda_c=\mathop{\rm argmin}_{\lambda>0}
                           \{P(\lambda)-c+c\ln(c/\lambda)\}.
~~~

**Theorem 1.** For every $c>0$ and every sequence of even integers $k$ with $k/M\to c$,

~~~math
     \boxed{\displaystyle
       \frac{\ln b_k}{M}\to q(c),\qquad
       \frac{b_{k+2}}{b_k}\to (c/\lambda_c)^2.}                        \tag{1}
~~~

In particular $b_k>0$ eventually. At $k=2\lfloor M/2\rfloor$, the ratio tends to one on the full sequence if and only if the [single Abel average](one-abel-average-for-the-critical-return-and-a-central-frequency.md#the-prime-calculation) tends to zero. In terms of the **integer coefficients** $N_k=[z^k]Z_n(z)$, the same condition is

~~~math
               \frac{(k+1)(k+2)N_{k+2}}
                    {4(n-k)(n-k-1)N_k}\longrightarrow1 .
~~~

If it holds, then for every fixed $c>0$ and every even $k\sim cM$,

~~~math
        \frac1M\ln\big(N_k(h/2)^k\big)\to
        \begin{cases}0 & 0\lt c\le1,
               \\ -(c\ln c-c+1) & c>1 .
        \end{cases}                                                   \tag{2}
~~~

This follows from (1), the with-replacement test and Stirling's formula. It gives a limit at each even weight, without summing over any band of weights.

**Theorem 2.** Fix $0<\theta<1/2$. For sufficiently large $A_\theta$, uniformly at all even $A_\theta M\le k\le\theta n$,

~~~math
 \boxed{\begin{aligned}
       \ln b_k&=-M+O_\theta(Q+M e^{-c_0 k/M}+1),
       \\ \left|1-\frac{b_{k+2}}{b_k}\right|
            &\ll_\theta \frac{Q+M e^{-c_0 k/M}+1}{k}.
 \end{aligned}}                                                       \tag{3}
~~~

Here $c_0>0$ is absolute. These estimates require no hypothesis on the critical Abel average. In particular $b_k=Y_n^{-1+o(1)}$ at every even weight with $k/M\to\infty$ and $k\le\theta n$.

## An auxiliary sum of signs

Conditional on $\xi$, take independent auxiliary signs with means $c_j$. Write $J$ for their sum, $U=J/n$ and $s=|U|$. For $0\le l\le n$ let

~~~math
       K_l(J)=\binom nl^{-1}[z^l]
                     (1+z)^{(n+J)/2}(1-z)^{(n-J)/2}.
~~~

By character orthogonality, $b_l=\mathbb E K_l(J)$. For even $2\le l\le\theta n$ and large $n$, set $B_l=4\max_{1\le i<l}i(n-i+1)/n^2$. The [tridiagonal polynomial and pairing argument](when-all-the-positions-of-a-return-are-distinct.md#keeping-the-cost-of-sampling-without-replacement) gives

~~~math
           K_l(J)=\prod_{i=1}^{l/2}\frac{s^2-\beta_i}{1-\beta_i},
                       \qquad 0\le\beta_i\le B_l .
~~~

Thus $0\le K_l(J)\le s^l$ for $s^2\ge B_l$. For $s^2\le B_l$ we get $|K_l(J)|\le(B_l/(1-B_l))^{l/2}$. Also $|K_l(J)|\le e^{-c_{\theta,s_0}l}$ on **any** range $s\le s_0<1$. The pairing proof uses at most $l$ disjoint pairs and a positive fraction of each sign.


Now fix $2\sqrt{\theta(1-\theta)}<s_0<1$. On $s\ge s_0$ we have $0\le1-K_{l+2}(J)/K_l(J)\le C_{\theta,s_0}(1-s)$. Indeed take $U=s$ by parity. Write $r_i=K_i(ns)/K_{i-1}(ns)$, starting with $r_1=s$. The recurrence gives

~~~math
          r_{i+1}=\frac{s-(i/n)/r_i}{1-i/n},\qquad
          1-r_{i+1}=\frac{1-s}{1-i/n}
                        +\frac{i/n}{(1-i/n)r_i}(1-r_i).             \tag{4}
~~~

Take $\theta<\theta'<1/2$ with $s_0>2\sqrt{\theta'(1-\theta')}$. Through $i=l+2$ these ratios stay in $`[r_*,1]`$, where $`r_*=\sqrt{\theta'/(1-\theta')}`$. Indeed $`s_0>(1-\theta')r_*+\theta'/r_*`$, and the expression on the right increases with $\theta'$ when $`r_*`$ is held fixed. The coefficient of $1-r_i$ in (4) is at most $`r_*<1`$. Iteration gives the assertion for $r_{l+1}r_{l+2}$. Two further consequences when $l=o(n)$, on any fixed $s\ge s_0>0$, are

~~~math
 \begin{aligned}
        K_{l+2}(J)/K_l(J)&=s^2+O_{s_0}(l/n),
        \\ e^{-C_{s_0}l^2/n}s^l&\le K_l(J)\le s^l .
 \end{aligned}                                                        \tag{5}
~~~

The first uses (4) with small fixed $\theta'$, and the second uses the root product since $B_l\le4l/n$.

## Recovering the critical coefficients

For every even $k\sim cM$, we first have

~~~math
                       \frac1M\ln\mathbb E s^k\to q(c).              \tag{6}
~~~

Indeed Jensen's inequality conditional on $\xi$ gives $\mathbb E s^k\ge a_k$, whose rate is $q(c)$ by the [individual even moment theorem](two-adjacent-return-probabilities-in-the-original-prime-cycle.md#taking-an-individual-even-moment). For the upper bound observe that uniformly in the frequency at each fixed $\lambda>0$,

~~~math
     \mathbb E(e^{\lambda h J}\mid\xi)
        =\prod_{j\lt n}\big(\cosh(\lambda h)+c_j\sinh(\lambda h)\big)
        =\exp\big(\lambda M X+O_\lambda(nh^2)\big).
~~~

Every moment of $J$ is nonnegative. In each monomial with repeated indices, cancel the even sign powers and average the remaining product of cosines by orthogonality. Thus the exponential series bounds its term of order $k$ from above. Stirling's formula followed by minimization over $\lambda$ proves (6).

Under weighting by $s^k$ the variable $s$ concentrates exponentially on scale $M$ at $s_c=c/\lambda_c>0$. For every fixed neighborhood this follows by the two exponential Markov bounds for $\ln s$ under this law with moment orders nearest $(c\pm\epsilon)M$ rounded to even integers. Indeed (6) gives their exponents and [differentiability of the moment rate](two-adjacent-return-probabilities-in-the-original-prime-cycle.md#from-a-moment-to-a-ratio) gives $q'(c)=\ln s_c$.

Choose $0<s_0<s_c$ so small that $c\ln s_0<q(c)-1$. Below $s_0$ the contributions to either coefficient $b_k,b_{k+2}$ are negligible, using the two bounds from the root product and $B_{k+2}=o(1)$. On the rest of the range (5) changes $s^k$ by a factor between $e^{-o(M)}$ and one. Thus the exponent in (6) and the concentration at $s_c$ persist for the nonnegative weight $`K_k(J)\mathbf1_{\{s\ge s_0\}}`$. Averaging the first line of (5) under that weight proves (1).

## A finite upper bound from the collision probability

Let $C(v)=\mathbb E\prod_{j<n}(1-v+v c_j)$ for $0\le v\le1/2$. This is a binary collision probability at bias $t$ with $2t(1-t)=v$. In particular $C(1/2)\ge e^{-M}$. The auxiliary signs give two exact identities,

~~~math
        \Pr(J=n)=C(1/2),\qquad
        \mathbb E e^{-u(n-J)}
                  = C\big((1-e^{-2u})/2\big).
~~~

By the nonnegative moments the exponential average with $-J$ is at most that with $J$. On fixing $s_0$ as for (4), the root and pairing bounds now give

~~~math
  C(1/2)-e^{-c_\theta k}\le b_k
       \le 2C\big((1-e^{-2k/n})/2\big)+e^{-c_\theta k}.              \tag{7}
~~~

Indeed $K_k(n)=1$, and for $s\ge s_0$ the polynomial is between zero and $e^{-k(1-s)}$. Equation (7) works on any list in a finite abelian group. There is no factor for the probability of choosing distinct sites in this comparison.


For the selected inputs the [exact lift](one-abel-average-for-the-critical-return-and-a-central-frequency.md#the-abel-comparison) identifies $C(v)$ with the native integral at a unit of log measure $H\sim h$ with $nH=M+O(Q)$. There $1-v+v c_j\le e^{-v(1-c_j)}$. The [Gaussian comparison (4)](two-adjacent-return-probabilities-in-the-original-prime-cycle.md#large-activity) bounds the product integral already at finite width, before the last limit in that proof. It gives

~~~math
                C(v)\le\exp(-nH+C nH e^{-c v/H})                    \tag{8}
~~~

when $v/H$ exceeds an absolute constant. Indeed with $r$ nearest $1/(2H)$ and $\sigma^2=4rv/\pi^2$, the log loss per position is at least $r^{-1}\ln(D_\sigma/D_{\sigma e^{-rH}})=H+O(H e^{-cv/H})$ in the notation there. Substitution in (7) proves the first line of (3) by choosing $A_\theta$ sufficiently large.

For the second line use the probability proportional to $`K_k(J)\mathbf1_{\{s\ge s_0\}}`$. Its normalizer is at least $C(1/2)\ge e^{-M}$. Under this probability,

~~~math
         \mathbb E_{\rm new}e^{k(1-s)/2}
              \le 2e^M C\big((1-e^{-k/n})/2\big)
              \le\exp\big(O(Q+M e^{-c_0 k/M}+1)\big)
~~~

by (8), decreasing $c_0$ if needed. Jensen bounds the mean of $1-s$ by $O((Q+M e^{-c_0 k/M}+1)/k)$. Average the ratio bound following the root product. Both discarded pieces have modulus at most $e^{-c_\theta k}$ by pairing, so after normalization their contribution is $O_\theta(1/k)$. This proves (3).
