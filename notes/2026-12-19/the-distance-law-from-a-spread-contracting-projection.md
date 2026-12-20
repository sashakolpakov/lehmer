# The distance law from a spread contracting projection

The logarithmic scale for the [Cayley distance polynomial](one-abel-derivative-of-the-cayley-distance-polynomial.md#locating-the-distance-with-a-dominant-conjugate) also arises when the first column of the contracting projection is sufficiently spread out. The main estimate uses a Bernoulli digit of mean comparable to $H/\ln(1/H)$. A cap on the test function lets us exclude the diagonal from the exponential moment bound.

## Statement

Take nontorsion algebraic units $\alpha$ with $H=\ln M(\alpha)\to0$ and degree $d$. Write $L=\ln(1/H)$. In real $\ell^2(\mathbb N_0)$ project onto the span of the real and imaginary parts of $`(z^k)_{k\ge0}`$ over **all** contracting conjugates $z$. Put

~~~math
       c_k=(\Pi e_0)_k,\qquad u_k=\max(c_k,0)/H .
~~~

Assume

~~~math
       \boxed{\displaystyle L^2 H\sum_{k\ge1}u_k^3 e^{L u_k}=o(1).}    \tag{1}
~~~

It suffices that $\sup_{k\ge1}u_k=o(L^{-2})$. Indeed the [projection identity](entropy-of-a-sparse-walk-with-predictable-signs.md#application-to-contracting-powers) gives

~~~math
                a=c_0=\sum_{k\ge0}c_k^2=1-e^{-2H}\le2H.
~~~

For any fixed $\lambda>0$ take independent Bernoulli digits $B_i$ of mean $q=\lambda H/L$. At **every** width $n\ge1$ the entropy in nats satisfies

~~~math
  \boxed{\displaystyle
     \frac1n\mathsf H\left(\sum_{i=0}^{n-1}B_i\alpha^i\right)
        \ge
         \begin{cases}
             H-o(H/L),&\lambda>1,
             \\ \lambda H-O_\lambda(H/\sqrt L),&0<\lambda\le1.
         \end{cases}}                                                  \tag{2}
~~~

Let $M=nH$, $K=M/L$, and let $N_k$ count the distinct sums on exactly $k$ sites. If $n\to\infty$ and $d\ln n=o(M)$, then uniformly for $0\le k\le n$,

~~~math
         \ln N_k=\min(kL,(n-k)L,M)+o(M).                              \tag{3}
~~~

For either the additive group of $\mathbb Z[\alpha]$ or a reduction modulo a prime preserving all binary equalities in both directions, use the signed generators $\pm\alpha^i$, $0\le i<n$, allowing repetitions. Write $D(v)$ for the shortest distance from zero and $F(t)=\ln\sum_v e^{-tD(v)}$. If $d\ln n=o(K)$ and $n\to\infty$, then for every fixed $t>0$,

~~~math
       \boxed{\displaystyle
              F(t)=M-tK+o(K),\qquad -F'(t)=K+o(K).}                   \tag{4}
~~~

The binary equality condition also transfers (2) and (3). The [selected prime inputs](one-abel-derivative-of-the-cayley-distance-polynomial.md#locating-the-distance-with-a-dominant-conjugate) under failure of uniform growth have the width and lifting conditions of (4). Condition (1) is additional.

## A capped test for one digit

Condition on the digits before position $i$. Denote the laws of the final reading given $B_i=b$ by $P_b$, and their mixture by $P=(1-q)P_0+qP_1$. The statistic

~~~math
           T=\sum_{k=0}^{n-1-i}\frac{\theta c_k}{q}(B_{i+k}-q),
           \qquad \theta=\min(1,\lambda),
~~~

is determined by the reading and past. Indeed subtract the known prefix, divide by $\alpha^i$ and evaluate at the contracting conjugates. The linear functional giving $c_k$ on their $`k`$th powers exists by definition of the projection. The centering is deterministic.

Write $R$ for the sum over $k\ge1$ in $T$. It has the same law under both conditionings, with mean zero and variance at most $\theta^2 a/q$. For $0\le s\le1$,

~~~math
          \ln\mathbb E e^{sR}\le s^2 C+o(1),\qquad
          C=\theta^2a/(2q).                                          \tag{5}
~~~

Indeed for a single centered digit the log moment at $w$ is at most $q(e^w-1-w)$. For $w\le0$ this is at most $qw^2/2$. For positive $w=s\theta c_k/q$ the error beyond that quadratic is at most $qw^3e^w/6$. Since $s\theta/\lambda\le1$, the sum of errors is bounded by a constant depending only on $\lambda$ times the left side of (1).

Set $G=\min(T-C,L)$. Under $P_0$ the diagonal term of $T$ is nonpositive, so (5) gives $\mathbb E_0 e^G\le e^{o(1)}$. Under $P_1$ the cap gives $q\mathbb E_1 e^G\le q e^L=\lambda/L$. The variational bound on relative entropy therefore gives

~~~math
        D_{\rm KL}(P_1\Vert P)
            \ge\mathbb E_1 G-\ln\mathbb E_P e^G
            \ge\mathbb E_1 G-o(1).                                  \tag{6}
~~~

Under $P_1$ the uncapped score $T-C$ is $R+\mu$, where

~~~math
         \mu=\theta a(1-q)/q-C
             =\frac{2\theta-\theta^2}{\lambda}L+o(1).
~~~

For $\lambda>1$ the gap $L-\mu$ is at least $c_\lambda L$ for a constant $c_\lambda>0$ eventually. By (5), for sufficiently small fixed $s>0$,

~~~math
  \mathbb E_1(T-C-L)_+
      \le s^{-1}\exp(s^2 C-sc_\lambda L+o(1))=o(1).
~~~

Thus $\mathbb E_1 G=L/\lambda-o(1)$. For $\lambda\le1$ we have $\mu=(2-\lambda)L+o(1)$, so $\mathbb E_1 G\ge L-\mathbb E|R|-o(1)\ge L-O_\lambda(\sqrt L)$. The information about digit $i$ conditional on the past is at least $qD_{\rm KL}(P_1\Vert P)$ after averaging over that past. Sum (6) by the chain rule to obtain (2).

## Passing to a fixed size

By the [embedding bound](sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget), the log support over all binary words is at most $M+d\ln(6(n+1))=M+o(M)$. Also $M\gg\ln n$ and $K\to\infty$ since $L\le\ln n$ eventually. Write $W=\sum_i B_i$. Conditioning on $W$ costs at most $\ln(n+1)=o(M)$, so

~~~math
            \mathbb E\ln N_W\ge \min(1,\lambda)M-o(M).
~~~

For any fixed $\delta>0$ there is an integer $r\le(\lambda+\delta)K$ with $\ln N_r\ge\min(1,\lambda)M-o(M)$, since $W/K\to\lambda$ in probability and all log counts are $O(M)$.

For $r\le k\le n/2$ fix one $r$-set per reading. A random $(k-r)$-set avoids any given representative with probability

~~~math
       \frac{\binom{n-r}{k-r}}{\binom n{k-r}}
           =\prod_{j=0}^{r-1}\frac{n-k+r-j}{n-j}\ge 2^{-r}.
~~~

Some fixed padding therefore retains at least $2^{-r}N_r$ distinct sums, since it translates all retained readings equally. With $r=O(K)$ the log loss is $o(M)$. Along any sequence with $k\le n/2$ and $k/K\to x\in(0,\infty]$, take $0<\lambda<\min(1,x)$ and $\delta$ small enough to fit, then let $\lambda$ increase to $\min(1,x)$. At $x=0$ the lower bound is trivial. For $k=O(K)$ the binomial upper bound gives $\ln N_k\le kL+o(M)$ since $n/K=L/H$. The full support bound handles larger $k$. Complementation gives $N_{n-k}=N_k$, proving (3) by subsequences.

## The distance and its derivative

For the lower bound use the reading law in (2) at fixed $\lambda>1$. Its expected distance is at most $nq=\lambda K$. Comparing it to the probability proportional to $e^{-tD(v)}$ yields

~~~math
                    F(t)\ge M-o(K)-t\lambda K .
~~~

Let $\lambda\downarrow1$. For the upper bound, the number of points at distance at most $b=\lfloor(1-\epsilon)K\rfloor$ for fixed $0<\epsilon<1$ is at most $\binom{2n+b}b$, whose logarithm is at most $(1-\epsilon/2)M$ eventually. Up to distance $An$ for fixed $A>0$, the embedding count for all integer words with coefficient one-norm at most $An$ is at most $\exp(M+d\ln(6(An+1)))=\exp(M+o(K))$. Reduction cannot increase the count. Distances between $b+1$ and $An$ thus contribute at most $\exp(M+o(K)-tb)$.

For either group the tail beyond $An$ is bounded by

~~~math
       e^{-tAn/2}\left(\frac{1+e^{-t/2}}{1-e^{-t/2}}\right)^n
~~~

by counting all signed integer coefficient vectors. This also gives absolute convergence with all derivatives for $t>0$. Take $A$ sufficiently large in terms of $t$, then let $\epsilon\downarrow0$. This proves the first formula in (4). Convexity and the secants to $t\pm t/2$ give the second. Under the normalized weights each relative tail of size $\epsilon K$ around $K$ has probability at most $\exp(-t\epsilon K/2+o(K))$ by the same two changes of parameter.
