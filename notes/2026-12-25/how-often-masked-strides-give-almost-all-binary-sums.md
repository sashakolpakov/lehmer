# How often masked strides give almost all binary sums

## The proportion of strides

Let $p$ be an odd prime, $N=\lceil\log_2 p\rceil$ and $x$ of order at least $N$ modulo $p$. Put

~~~math
    S=\ln\left|\sum_{i=0}^{N-1}\{0,x^i\}\right|,\qquad s=S/N .
~~~

Take $1\le m\le N$ such that the first $m$ powers give distinct sums with digits $0,\ldots,m^4$. Let $t=N/m\to\infty$. We consider the range

~~~math
                S\le K m t^{1/4}\ln^{3/4}(2t)                         \tag{1}
~~~

for fixed $K$. This is within a constant factor of the [fourth root lower bound](../2026-12-24/a-power-gain-for-dense-blocks-and-a-spacing-law-for-sparse-ones.md#power-growth-at-one-width). Whether inputs satisfying (1) exist for unbounded $t$ is open.

Use natural logarithms, and put $L=\ln(1/s)$, $W=\ln L$. For independent uniform random variables $U_i$ on $[0,1]$ define

~~~math
       D=\sum_{j\ge1} U_1 U_2\cdots U_j,\qquad F(A)=\Pr(D\le A).
~~~

The series has mean one. In particular it is finite almost surely. We will use $F(A)\ge\frac12\min(A,1)$ for $A>0$, and $F(A)\to1$ as $A\to\infty$.

**Theorem.** There is a single integer $1\le a\ll_K m$ such that the following holds for every fixed $A>0$. Take $Q=L^A/s$. At least a proportion

~~~math
                       \boxed{F(A)-o(1)}                              \tag{2}
~~~

of all **integers** $q\in[Q,2Q]$ satisfy the following simultaneous assertion. In each class $i\bmod a$ choose one residue $u_i\bmod q$, independently and arbitrarily. Take any nonempty subset $I$ of the positions $i+a j$ in $[0,N)$ with $0\le i<a$ and $j\equiv u_i\bmod q$. Then

~~~math
  \boxed{\displaystyle
     \ln\max_{z\bmod p}\#\left\{B\subseteq I:\sum_{i\in B}x^i=z\right\}
                      \le |I|e^{-W^2}.}                              \tag{3}
~~~

Thus every such $I$ gives at least $\exp((\ln2-e^{-W^2})|I|)$ distinct sums. In fact all sums are distinct if $|I|<\exp(W^2)$. The estimates hold for sufficiently large $t$ depending only on $A,K$.

Taking a largest class in each row gives at least $N/q$ positions. When $a=1$ the choices include every subset of any ordinary progression of step $q$. For general $a$ they still include each ordinary progression of step $q$ if $\gcd(a,q)=1$. The same $a$ works throughout. It is needed in the argument to account for possible independence between residue classes of the lifted powers.

At the smaller scale $1/s\le q\le 2/s$ we obtain a different assertion. Apart from $O_K(1)$ **prime** strides there, every such $I$ gives at least $\exp(c_K|I|)$ distinct sums, with $c_K>0$. This last rate need not be close to $\ln2$ in the estimate.

## Reducing the count to small prime factors

The digit condition gives $m\ln(1+m^4)\le\ln p\le N\ln 2$, so $\ln N=\ln m+\ln t\ll t$. The lower bound and (1) give

~~~math
              s\asymp_K(\ln(2t)/t)^{3/4},\qquad
              L\asymp\ln t,\qquad \ln\ln(10N)\ll L .
~~~

The lower bound for $m=1$ uses the same proof with marked degree at least one. Apply the [masked stride theorem (1)–(3)](binary-growth-on-masked-strides-with-one-exceptional-integer.md#a-bound-in-the-original-prime-field). Its parameter $b$ is $O_K(1)$, so $V=L s^{-1/3}$. For prime strides use $k=1$. Since $\ln E_1\ll_K L$, only $O_K(1)$ primes at least $1/s$ divide $E_1$. This proves the last assertion.

For integer strides take

~~~math
              k=\lceil3W\rceil+2,\qquad y=L W^6 ,
              \qquad \ln E_k\ll_K L W^4 .
~~~

Choose an integer $q$ uniformly in $[Q,2Q]$. Except with probability $o(1)$ it has at most $k$ distinct prime divisors. Indeed $2^{\omega(q)}$ counts squarefree divisors and has expectation $O(\ln(2Q))=O_A(L)$ by summing divisibility probabilities. Apply Markov's inequality. Also the probability that $q$ has any prime factor above $y$ dividing $E_k$ is $O(\ln E_k/y)=o(1)$ by the union bound.

Write

~~~math
                   D_y(q)=\prod_{l\le y,\ l\ {\rm prime}}l^{v_l(q)} .
~~~

Off these two exceptional events the integer $r=q/D_y(q)$ is coprime to $E_k$ and has $\omega(r)\le k$. If

~~~math
                           D_y(q)\le L^A/W^6,                         \tag{4}
~~~

then $r s\ge W^6$. Each selected class modulo $q$ is contained in one modulo $r$. The masked stride theorem at $r$ therefore applies with $h\gg_K W^3$, which proves (3) and the distinctness assertion for these $q$. It remains to compute the limiting probability of (4).

## Distribution of the removed part

We show that $\ln D_y(q)/\ln y$ converges in distribution to $D$. We include the calculation because it uses integer strides in the specified interval and counts repeated prime factors.

We use the elementary estimate $\sum_{l\le z}\ln l/l=\ln z+O(1)$ over primes. Indeed the sum of $\ln l$ over prime powers $l^j\le z$ is $O(z)$ by bounding the contribution from $(u,2u]$ by $\ln\binom{2u}u$ for positive integer $u$, then summing at dyadic endpoints. Expanding $\ln(\lfloor z\rfloor!)$ by prime powers and replacing the floors in the multiplicities by $z/l^j$ now costs $O(z)$. The terms $j\ge2$ are $O(z)$ as well, giving the estimate.

For fixed $\tau\ge0$ put $v=\tau/\ln y$. Expand $D_y(q)^{-v}=\sum_{d\mid q}c_d$ with multiplicative coefficients supported on integers composed of primes at most $y$ and

~~~math
              c_1=1,\qquad c_{l^j}=l^{-jv}-l^{-(j-1)v}
                               \qquad(l\le y,\ j\ge1).
~~~

For $\theta=1/\ln y$ we have

~~~math
     \sum_{d\ge1}\frac{|c_d|}{d^{1-\theta}}
       =\prod_{l\le y}\left(1+
           \frac{(1-l^{-v})l^{-1+\theta}}{1-l^{-1+\theta-v}}\right)
       \ll_\tau 1 .
~~~

Indeed the log of the product is $O(v\sum_{l\le y}(\ln l)/l)$. Thus terms with $d>\sqrt Q$ contribute $o(1)$ both in the interval average and in the series with weight $1/d$, since $\ln Q/\ln y\to\infty$ and $\Pr(d\mid q)\ll 1/d$ for $d\le2Q$. Up to $\sqrt Q$ this probability is $1/d+O(1/Q)$, giving total error $O_\tau(Q^{-1/2})$. Hence

~~~math
         \mathbb E D_y(q)^{-v}
           =\prod_{l\le y}\frac{1-1/l}{1-l^{-1-v}}+o(1).
~~~

The log of the product is

~~~math
          \sum_{l\le y}\frac{e^{-\tau\ln l/\ln y}-1}{l}+o(1)
                 \ \longrightarrow
                   \ \int_0^1 \frac{e^{-\tau u}-1}{u}\,du .
~~~

Higher powers in the log expansion contribute $o(1)$ by dominated convergence with the sum of $O(l^{-2})$. For the limit use the prime estimate above with the continuous test function $(e^{-\tau u}-1)/u$ extended to zero. The measures with masses $\ln l/(l\ln y)$ at $\ln l/\ln y$ converge to uniform measure on $[0,1]$ by that estimate.

Finally $D$ has the law of $U_1(1+D')$ with $D'$ an independent copy. This gives a continuous distribution and $`F(A)=A\,\mathbb E[1/(1+D)]\ge A/2`$ for $0<A\le1$ by Jensen. Its Laplace transform $\phi$ satisfies $`\tau\phi(\tau)=\int_0^\tau e^{-u}\phi(u)\,du`$. Differentiating and using $\phi(0)=1$ gives exactly the exponential of the displayed integral. Convergence follows already from integer $\tau$ by polynomial approximation on $[0,1]$ applied to $\exp(-\ln D_y(q)/\ln y)$. Since $(A\ln L-6\ln W)/\ln y\to A$, continuity gives limiting probability $F(A)$ in (4). This proves (2).

The density is a lower bound. Some removed primes may in fact be harmless. The selected positions can have size of order $S/L^A$, which is still a vanishing fraction of $N$ under (1). The argument leaves uniform exponential growth of the whole list open.
