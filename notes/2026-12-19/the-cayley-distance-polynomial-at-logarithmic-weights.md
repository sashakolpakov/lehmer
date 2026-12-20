# The Cayley distance polynomial at logarithmic weights

The [spread projection estimate](the-distance-law-from-a-spread-contracting-projection.md#statement) gives a lower bound for sparse Bernoulli entropy. For common bias $q$ below the transition, the digit entropy lost in the sum is $o(nq)$. With a further condition on the positive projection coefficients the same holds for signed digits. This determines the distance polynomial through a transition in which the mean distance decreases from $K$ to a fixed fraction of $K$.

## Statement

Use nontorsion algebraic units $\alpha$ with $H=\ln M(\alpha)\to0$ and degree $d$. Put $L=\ln(1/H)$. In real $\ell^2(\mathbb N_0)$ project onto the span of the real and imaginary parts of $`(z^k)_{k\ge0}`$ for all contracting conjugates $z$. Set

~~~math
    c_k=(\Pi e_0)_k,\qquad u_k=\max(c_k,0)/H,\qquad
    v_k=\max(-c_k,0)/H .
~~~

Consider the two assumptions

~~~math
     L^2 H\sum_{k\ge1} u_k^3 e^{L u_k}=o(1),                         \tag{1}
~~~

~~~math
                      \sup_{k\ge1}u_k=o(1).                         \tag{2}
~~~

Both follow if $\sup_{k\ge1}u_k=o(L^{-2})$ by the square sum identity below. There is no additional assumption on the negative entries.

**Digit entropy.** Fix $0<\lambda<1$ and $q=\lambda H/L$. For independent binary digits $B_i$ with $\Pr(B_i\ne0)\le q$, assumption (1) gives, uniformly over all widths,

~~~math
    \boxed{\displaystyle
      0\le\sum_{i\lt n}\mathsf H(B_i)-
              \mathsf H\left(\sum_{i\lt n}B_i\alpha^i\right)
                       \le O_\lambda(n L H^{1+\delta})=o(nq)}         \tag{3}
~~~

for some $\delta=\delta(\lambda)>0$. With (1) and (2) this holds for arbitrary independent digits in $`\{-1,0,1\}`$ under the same bound on the probabilities of a nonzero digit.

**Graph law.** Assume (1) and (2), $n\to\infty$ and $d\ln n=o(M)$, where $M=nH$, $K=M/L$. Use the signed generators $\pm\alpha^i$ for $0\le i<n$, allowing repetitions. Write $D(v)$ for the shortest distance from zero in their additive group, and $F(t)=\ln\sum_v e^{-tD(v)}$. For a fixed real $c$ put $T=L+\ln L+c$ and $b=2e^{-c}$. Then

~~~math
 \boxed{\begin{aligned}
     \lim \frac{F(T)}K
        &=\max_{0\lt x\le1} x(1+\ln(b/x))
          =\begin{cases}
               b,& b\le1,
               \\ 1+\ln b,& b>1 ,
            \end{cases}
     \\ \lim \frac{-F'(T)}K&=\min(1,b).
 \end{aligned}}                                                     \tag{4}
~~~

In particular $e^{-T}=e^{-c}H/L$ in the [Cayley distance polynomial](one-abel-derivative-of-the-cayley-distance-polynomial.md#the-graph-question). With probabilities proportional to $e^{-T D(v)}$, deviations of $D(v)/K$ from $\min(1,b)$ by any fixed positive amount have probability exponentially small in $K$.

For an image under reduction to a prime field the digit estimate transfers if the reduction preserves all equalities in both directions on the alphabet used. The same holds for (4) with the signed alphabet. At the [selected prime inputs](one-abel-derivative-of-the-cayley-distance-polynomial.md#locating-the-distance-with-a-dominant-conjugate) the signed condition is automatic. Indeed any nonzero difference of signed readings at the lifting unit has nonzero integer norm of absolute value at most $(2n)^d e^{nH}<p$ eventually, since $d\ln n=o(nH)$, $nH=o(n)$ and $n=\lceil\log_2p\rceil$. A zero reduction would force divisibility by $p$. The spread assumptions are additional.

## The negative coefficients

We use the identities

~~~math
                  a=c_0=\sum_{k\ge0} c_k^2=1-e^{-2H}.
~~~

Extend $c_k$ evenly to the integers. This sequence is positive definite. Indeed the [spectral measure of the projection](avoiding-resonances-on-the-remaining-conjugates.md#the-spectral-measure-of-the-discrete-projection) is given on the circle by $|1-e^{-H}B|^2$ against probability measure, where $B$ is the finite Blaschke product of the contracting roots with $B(0)=e^{-H}$. Its Fourier coefficients are $c_k$ by expanding the square, since $\sum_{k\ge0}c_k z^k=1-e^{-H}B(z)$ and $|B|=1$ on the circle.

Every positive integer power of the sequence is positive definite by convolution of the measure. For odd $j\ge3$ test on a string of $N$ consecutive ones, divide by $N$ and let $N$ tend to infinity. Absolute summability of the $`j`$th powers follows from square summability. We obtain

~~~math
          \sum_{k\ge1}v_k^j
               \le\sum_{k\ge1}u_k^j+\tfrac12(a/H)^j
               \le\sum_{k\ge1}u_k^j+2^{j-1}.                        \tag{5}
~~~

Under (1) this gives

~~~math
                 L^2 H\sum_{k\ge1} v_k^3 e^{s L v_k}=o(1)
                   \qquad (0\lt s<1/2\text{ fixed}).                   \tag{6}
~~~

Indeed bound the exponential by twice the hyperbolic cosine and use (5) term by term. The positive contributions are covered by (1), and the diagonal costs $O(L^2 H e^{2sL})=o(1)$.

With (2) as well, (6) holds for **every fixed $0<s<1$**. First $\sup_{k\ge1}v_k\le1+o(1)$. To see this, test the original sequence on the $N$ sites $0,k,\ldots,(N-1)k$ for fixed $N\ge2$. We have

~~~math
       0\le a/H+2(1-1/N)c_k/H+N\sup_{j\ge1}u_j .
~~~

Take the limit superior of the resulting upper bound on $v_k$, uniformly in $k$, and send $N\to\infty$.

Fix $\epsilon=1/100$. For $v_k\le\epsilon$ the series of $v_k^3\cosh(sLv_k)$ may be stopped at even powers of $sLv_k$ of order at most $4\epsilon L$, up to an absolute factor. In fact the omitted exponential series relative to the full exponential is a Poisson tail of probability at most $1/4$ by Markov's inequality. Apply (5) to this truncation. The positive terms still satisfy (1). The diagonal contribution before multiplying by $L^2 H$ is bounded by a constant times

~~~math
      \sum_{j\le4\epsilon L}\frac{(2L)^j}{j!}
       \le(1+4\epsilon L)
           \exp\left(4\epsilon L\ln\frac{e}{2\epsilon}\right)
       \le e^{L/2}
~~~

eventually, by $j!\ge(j/e)^j$.

For the remaining indices use a Gram realization of $c_{i-j}/H$. If $v_k>\epsilon$ at $N$ positive indices, sum the corresponding vectors and take their inner product with the vector at zero. Cauchy–Schwarz gives

~~~math
       N^2\epsilon^2\le 2(2N+N(N-1)\sup_{j\ge1}u_j).
~~~

By (2) we have $N\le8/\epsilon^2$ eventually. Since $\sup v_k\le1+o(1)$, these exceptional indices contribute at most $\exp(-(1-s+o(1))L)$ to (6). This proves the extension.

## Decoding one digit given the previous digits

Choose $0<\theta<1$ close enough to one that $2\theta>1+\lambda\theta^2$. Fix a constant $\tau$ strictly between $1+\lambda\theta^2$ and $2\theta$. Write $\mu_i=\mathbb E B_i$. Given the reading and the digits before position $i$, we can compute

~~~math
        T_i=\frac{\theta L}{H}\sum_{k=0}^{n-1-i}
                   c_k(B_{i+k}-\mu_{i+k}).
~~~

Indeed subtract the prefix, divide by $\alpha^i$ and evaluate at the contracting conjugates as in the [single digit test](the-distance-law-from-a-spread-contracting-projection.md#a-capped-test-for-one-digit). Let $R$ consist of the terms $k\ge1$. It is independent of $B_i$.

For the binary law under (1) alone, we have

~~~math
   \ln\mathbb E e^{R}\le\lambda\theta^2 L+o(1),\qquad
   \ln\mathbb E e^{-sR}\le s^2\lambda\theta^2 L+o(1)
                                  \quad(0\lt s<1/2\text{ fixed}).        \tag{7}
~~~

In the signed case with (1) and (2), these bounds also hold with $R$ replaced by $-R$. To verify this, the log moment of a centered digit at $w$ is bounded by

~~~math
      \sum_{\sigma=\pm1}\Pr(B_i=\sigma)
                         (e^{\sigma w}-1-\sigma w).
~~~

The quadratic term summed over the tail at parameter $r$ is at most $q(r\theta L/H)^2 a/2\le r^2\lambda\theta^2 L$. Only positive $\sigma w$ require a remainder, bounded before the probability factor by $|\sigma w|^3 e^{\sigma w}/6$. Thus the sum of remainders at $r=1$ for binary digits is $o(1)$ by (1), and at $r=-s$ by (6). For signed digits both coefficient signs are covered at $|r|\le1$ since $\theta<1$ and (6) has the extended range.

For binary digits predict one when $T_i>\tau L$ and zero otherwise. Allow the prediction $-1$ when $T_i<-\tau L$ for the signed law. The diagonal contribution to $T_i$ is $2\theta L B_i+o(1)$ uniformly, since $a=2H+O(H^2)$ and $|\mu_i|\le q$. Given $B_i=0$, the error probability is at most

~~~math
          2\exp\big(-(\tau-\lambda\theta^2)L+o(1)\big)
~~~

by (7). For either possible nonzero digit the conditional error probability is bounded by

~~~math
          \exp\big(-(s(2\theta-\tau)-s^2\lambda\theta^2)L+o(1)\big).
~~~

Choose $s>0$ sufficiently small. Since nonzero digits occur with probability at most $q$, the overall error probability is $O_\lambda(H^{1+\delta})$ for some fixed $\delta>0$. To specify the true digit given the prediction one needs the error indicator and at most one extra bit on error. This gives conditional entropy $O_\lambda(L H^{1+\delta})$ per digit. The entropy chain rule given the reading proves (3).

## The two sides of the graph transition

Here $K\to\infty$ because $\ln n=o(M)$ and $L\le\ln n$ eventually. For the lower bound choose fixed $0<x<1$ and take independent signed digits with probabilities $xH/(2L)$ for each of $1,-1$. The mean distance of the reading is at most $xK$. By comparison of its law with the probabilities proportional to $e^{-T D(v)}$, (3) gives

~~~math
 \begin{aligned}
   F(T)&\ge n\big(h_{\rm bin}(xH/L)+(xH/L)\ln2\big)-o(K)-TxK
       \\ &=K x(1+\ln(b/x))-o(K)
 \end{aligned}
~~~

where $h_{\rm bin}$ is binary entropy in nats. Take the supremum over $0<x<1$.

For the upper bound fix $\epsilon>0$. The sphere of radius $k$ has at most $\binom{2n+k-1}k$ vertices, by counting multisets of signed labels. For $1\le k\le(1+\epsilon)K$, the logarithm of its weighted contribution is at most

~~~math
      k\ln\frac{e(2n+k)}k-Tk
           =K x(1+\ln(b/x))+o(K),\qquad x=k/K,
~~~

uniformly. There are only $O_\epsilon(K)$ such radii and the origin contributes one. For the part $(1+\epsilon)K<k\le n$, the [embedding count](sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) for all integer coefficient vectors of one-norm at most $n$ bounds the log count by $M+d\ln(6(n+1))=M+o(M)$, also after reduction. Subtracting $T(1+\epsilon)K$ bounds the weighted contribution by $\exp(-\epsilon M+o(M))$. For the part beyond $n$, summing all signed coefficient vectors bounds the contribution by

~~~math
             e^{-Tn/2}
                \left(\frac{1+e^{-T/2}}{1-e^{-T/2}}\right)^n=o(1).
~~~

Let $\epsilon\downarrow0$. This gives the first formula of (4) and the elementary maximization displayed there. The limit as a function of $c$ is differentiable, including at $b=1$. By convexity of $F$, the secants to $T\pm a'$ with fixed $a'>0$ bound its derivative. Pass to the limit and then send $a'\downarrow0$ to obtain the second formula. For either fixed deviation use the exponential Markov inequality with the ratio of the series at $T\pm a'$ and $T$, choosing $a'$ small enough by the same differentiability.

## Shortest representatives

Choose one integer coefficient vector of minimum one-norm for each vertex, breaking ties arbitrarily. Under the product law on $\mathbb Z^n$ proportional to $`e^{-T\|v\|_1}`$ the probability of landing on a chosen vector is exactly

~~~math
           \exp\left(F(T)-n\ln\frac{1+e^{-T}}{1-e^{-T}}\right).
~~~

The subtracted term equals $bK+o(K)$. Hence the log probability divided by $K$ tends to zero for $b\le1$ and to $1+\ln b-b<0$ for $b>1$. This records the loss from insisting on one shortest representation at this scale. The [uniform graph inequality](one-abel-derivative-of-the-cayley-distance-polynomial.md#the-graph-question) at a fixed weight remains open.
