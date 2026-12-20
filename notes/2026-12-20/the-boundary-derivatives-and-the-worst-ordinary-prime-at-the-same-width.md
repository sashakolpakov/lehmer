# The boundary derivatives and the worst ordinary prime at the same width

Use the [Abelian limit of ordinary overlaps](an-abelian-limit-with-a-smaller-power-of-the-doubling-constant.md#the-limit-and-its-logarithmic-size), with its fixed sufficiently small cutoff $u$. Write

~~~math
       D_k=\frac{F^{(k)}(1)}{k!},\qquad
       R_k=\frac{D_{k+1}}{D_k},\qquad
       \widehat h_k=\ln(1+1/R_k).
~~~

Here $F$ is obtained by averaging over bit lengths first. We compare its derivative of order $k$ with the worst binary support **at bit length $k$ itself**. For an odd $k$-bit prime $p$ let

~~~math
 \begin{aligned}
       v_p&=\min\left(u,\ \min_{\mathop{\rm ord}_p(x)\ge k}
                   \frac{\ln|S_k(x)|}{k}\right),
   \\ b_k&=\min_{p\text{ of }k\text{ bits}}v_p,\qquad
       S_k(x)=\left\{\sum_{j=0}^{k-1} a_j x^j:a_j\in\{0,1\}\right\}.
 \end{aligned}
~~~

One can also discard the lowest $\lfloor\pi_k/k\rfloor$ entries before taking the minimum, where $\pi_k$ counts the primes of this bit length. Denote this trimmed minimum by $b_k'$. Use $k\ge3$.

## The comparison

Let $h_k$ be the minimum of $u$ and all positive log Mahler measures of algebraic units of degree at most $k$. For **each** of $c_k=b_k,b_k',h_k$,

~~~math
       \boxed{\displaystyle
          \sum_{k=3}^N\frac1k
                 \left|\ln\frac{\widehat h_k}{c_k}\right|
                     \ll_u (1+\ln\ln N)^2 .}                         \tag{1}
~~~

For instance the sum of $1/k$ over indices through $N$ where either estimate of the ordinary rate misses $\widehat h_k$ by a factor greater than $1+\epsilon$ in either direction is $O_{u,\epsilon}((1+\ln\ln N)^2)$. The total weight through $N$ is asymptotic to $\ln N$. The estimate is relative even when all the rates tend to zero. No regular variation of the record sequence is assumed.

There is also a pointwise statement at two widths. With $f(t)=1/(e^t-1)$, $k$ large, and $K=\lceil k(\ln k)^{11}\rceil$,

~~~math
 \boxed{\displaystyle
     \left(1-O_u\left(\frac{\ln\ln k}{\ln k}\right)\right) f(b_k)
          \ \le\ R_k\ \le
                 \ (1+O_u(1/\ln^2 k)) f(b_K').}                        \tag{2}
~~~

In particular, if $\widehat h_k$ is small then even after trimming, the ordinary supports at bit length $K$ attain that rate up to vanishing relative error or a smaller rate. Conversely a small rate at **one** prime of length $k$ forces a correspondingly small $\widehat h_k$.

## Locating the degrees relevant to a derivative

Write $A(t)=f(h_{\lfloor t\rfloor})$ for $t\ge1$. It is nondecreasing and $A(t)\ll_u\ln^3(2t)$ by Dobrowolski. The series of the Abelian limit gives

~~~math
       D_k=\frac{f(u)^k}{1-e^{-u}}+
            \sum_{P:H_P\lt u}\frac{e^{-H_Pg(d_P)} f(H_P)^k}{1-e^{-H_P}},
         \qquad g(d)=\frac{d\ln\ln(16+d)}{\ln(2+d)}.                 \tag{3}
~~~

As there, $P$ runs over minimal polynomials of nontorsion units, $H_P=\ln M(P)$, and $d_P=\deg P$. The ratios are nondecreasing by Cauchy–Schwarz. Thus $R_k\ge(D_k/D_0)^{1/k}$. Retain a term realizing $h_k$ or the baseline. Since $g$ is increasing and $D_0$ finite,

~~~math
             R_k\ge A(k)\exp\left(-\frac{u g(k)+\ln D_0}{k}\right).
                                                                        \tag{4}
~~~

In the other direction put $U_k=k(\ln k)^4$. Uniformly for $d>U_k$, [Dobrowolski–Louboutin](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=1) gives

~~~math
        H_Pg(d)\gg\frac{d(\ln\ln d)^4}{\ln^4 d}
                         \gg k(\ln\ln d)^4
                  \qquad(d_P=d).
~~~

For the second bound use eventual increase of $t/\ln^4 t$ at $t\ge U_k$. Meanwhile $\ln f(H_P)$ and $\ln(1/(1-e^{-H_P}))$ are $O_u(\ln\ln d)$. Hence on this tail

~~~math
        \frac{e^{-H_Pg(d)} f(H_P)^{k+1}}{1-e^{-H_P}}
                         \le e^{-k}e^{-H_Pg(d)/2}
~~~

for large $k$. The last exponential in $d$ is summable over the entire list by the [linear height count and partial summation (5)](an-abelian-limit-with-a-smaller-power-of-the-doubling-constant.md#a-bound-for-all-derivatives-at-every-prime). In the remaining terms of $D_{k+1}$ compare term by term with $D_k$. Including the baseline, and using $D_k\ge1$, we obtain

~~~math
                          R_k\le A(U_k)+O_u(e^{-k}).                  \tag{5}
~~~

## Passing to every bit length

For all sufficiently large $k$ set $V_k=k/(\ln k)^6$. Then

~~~math
       (1-O_u(1/\ln^2 k)) A(V_k)
                        \le f(b_k')\le f(b_k)\le A(k).                \tag{6}
~~~

Indeed the [all-prime lift](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives $h_k\le b_k$ and trimming increases the minimum.

If $h_{\lfloor V_k\rfloor}=u$ the leftmost inequality is immediate. Otherwise take a minimizing unit $\beta$ of degree $d\le V_k$. The logarithm of its polynomial discriminant is $O(d\ln(2d))$ in absolute value by the Vandermonde bound. The [prime ideal estimate](prime-ideal-counts-at-exponential-degrees.md) gives $(1+o(1))\pi_k$ degree-one prime ideals in its field over the bit interval, uniformly. Each rational prime has at most $d$ ideals over it. All but polynomially many primes retain order at least $k$ for every reduction, by excluding divisors of the nonzero norms of $\beta^j-1$ for $1\le j<k$, whose log absolute values are at most $d\ln 2+ju$. This leaves at least $(1-o(1))\pi_k/d>\pi_k/k$ primes with an eligible scalar reduction.

The [native packing bound](a-harmonic-sum-over-multipliers-in-one-rate-interval.md#the-interval-traversed-by-one-polynomial) gives at most $(3k)^d e^{kH(\beta)}$ subset sums there. Indeed normalize the embedding coordinates by $k\max(1,|\sigma\beta|)^k$. Nonzero integral norms separate the normalized sums by at least $k^{-1}e^{-kH(\beta)/d}$ in the maximum of the real and complex moduli. Packing balls gives the stated bound, and reduction can only identify more sums. Thus

~~~math
           b_k'\le h_{\lfloor V_k\rfloor}+\frac{d\ln(3k)}k
                   \le h_{\lfloor V_k\rfloor}(1+O_u(1/\ln^2 k)),
~~~

using $h_{\lfloor V_k\rfloor}\gg_u1/\ln^3 k$. On $(0,u]$ the absolute logarithmic derivative $|t f'(t)/f(t)|=t/(1-e^{-t})$ is bounded above and at least one. This proves (6). Combining (4)–(6) and $V_K\ge U_k$ eventually proves (2).

## How often a drop can separate the two rates

Put $a(t)=\ln A(t)$, a nondecreasing step function. Equations (4)–(6) and the lower bound one on the absolute logarithmic derivative give for each choice of $c_k$ in (1),

~~~math
      \left|\ln\frac{\widehat h_k}{c_k}\right|
         \le |\ln R_k-\ln f(c_k)|
         \le a(U_k)-a(V_k)+O_u(\ln\ln k/\ln k) .
~~~

Each jump at $j$ contributes only for $V_k<j\le U_k$. For $k\le N$ these $k$ lie in

~~~math
                j/(\ln N)^4\le k\lt j(\ln N)^6 .
~~~

Their harmonic weight is at most $1+10\ln\ln N$ for large $N$. All jumps under consideration together have size at most $a(U_N)-a(1)\ll_u 1+\ln\ln N$ by Dobrowolski. The summed error contributes $O_u((1+\ln\ln N)^2)$ by integration. This proves (1).

## Sharp transfer on the logarithmic scale

For any positive nondecreasing $G(t)$ with $G(t(\ln t)^s)/G(t)\to1$ for every fixed real $s$, each of

~~~math
                  R_k,\qquad f(b_k),\qquad f(b_k'),\qquad f(h_k)
~~~

has the same upper limit after division by $G(k)$, and likewise the same lower limit. Indeed (4)–(6) give the two bounds with $A(V_k)$ and $A(U_k)$ up to factors tending to one. Both shifted sequences have the same normalized upper and lower limits as $A(k)$ by monotonicity. Explicitly, compare at $\lfloor k/(\ln k)^5\rfloor$ for the upper shift and at $\lceil k(\ln k)^7\rceil$ for the lower shift to obtain the reverse inequalities. The assumption on $G$ handles these rounded arguments by squeezing.

For example, with $G(k)=(\ln k/\ln\ln k)^3$ at large $k$,

~~~math
   \limsup_{k\to\infty}\frac{R_k}{G(k)}
        =\limsup_{k\to\infty}\frac1{b_k G(k)}
        =\limsup_{k\to\infty}\frac1{b_k' G(k)}
        =\left(\liminf_{k\to\infty}h_k G(k)\right)^{-1}
        \le \frac49 .
~~~

Use $f(t)=1/t+O(1)$ and the Dobrowolski–Louboutin constant, with reciprocal infinity interpreted as zero. Taking $G=1$ in the general comparison recovers the positive-gap criterion. The logarithmic comparison quantifies the recovery of individual rates, leaving the boundedness of $R_k$ open.
