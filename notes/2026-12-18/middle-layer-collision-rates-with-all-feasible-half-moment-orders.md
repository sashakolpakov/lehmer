# Middle-layer collision rates with all feasible half-moment orders

Let $d\ge0$ and $n\ge 2^{d+1}$ be integers. Put
~~~math
 N=2^{d+1}\left\lfloor n/2^{d+1}\right\rfloor,\qquad
 L=2^{d+1-\lfloor(d+1)/52\rfloor},\qquad t=N/L.
~~~
Take all binary masks of length $n$ satisfying the integer equalities
~~~math
 \mathcal F=\left\{\epsilon\in\{0,1\}^n:
   \sum_{i=0}^{n-1}\epsilon_i i^j=\frac12\sum_{i=0}^{N-1}i^j
                   \quad(0\le j\le d)\right\},\qquad i^0=1.
~~~
The target is half the moment of the first $N$ positions. The last $n-N$ bits are free subject to these equations. For $d=0$ this is the usual middle layer.

For a multiplier $y$ in a prime field or in its native number field, write $W_y(\epsilon)=\sum_i\epsilon_i y^i$. Let $Q_{n,R}(y)$ denote the probability that the sum of $R$ such values equals the sum of a second group of $R$ values, with all $2R$ masks sampled independently and uniformly from $\mathcal F$. Write $q_{s,R}(y)$ for the same probability using unrestricted independent fair bits on $s$ sites. For every integer $R\ge1$,
~~~math
 e^{-2RE}q_{t,R}(y)^L\ \le\ Q_{n,R}(y)\ \le
                       e^{2RE}q_{N,R}(y),                                  \tag{1}
~~~
where
~~~math
 M_t=\prod_{j=0}^d(1+t^{j+1}),\qquad
 B=\sum_{k=0}^{\min(n-N,\lfloor N/(2(d+1))\rfloor)}\binom{n-N}{k},
 \qquad E=\ln B+L\ln M_t.
~~~
Uniformly over the entire indicated range of $d$, we have $t\to\infty$ and $E=o(N)$. The normalization by $N$ matters when $n-N$ is comparable to $n$.

## A sign pattern that leaves long blocks

We use a sequence of signs $\sigma_b$ for $0\le b<L$ with $\sum_b\sigma_b b^j=0$ for every $0\le j\le d$. By [Stong's construction in Buhler, Golan, Pratt and Wagon, Theorem 7.1](https://arxiv.org/pdf/1912.03491#page=14), a polynomial of length $2^{51}$ with every coefficient equal to $1$ or $-1$ vanishes to order at least 52 at 1. For two such sign polynomials $A,C$ with $A$ of length $a$, the polynomial $A(z)C(z^a)$ has length the product of the lengths, every coefficient is again a sign, and the vanishing orders add. Writing $d+1=52m+r$ with $0\le r<52$, combine $m$ copies of Stong's polynomial and $r$ copies of $1-z$. This gives length $L$ and order at least $d+1$. Applying the operators $`(z\,d/dz)^j`$ at 1 proves the sign identities.

Split the first $N$ positions into $L$ consecutive blocks of length $t$. Choose a local word $v_b$ on each block with the same vector of moments through degree $d$ in local positions $0,\ldots,t-1$. Keep it if $\sigma_b=1$ and complement it if $\sigma_b=-1$. Setting the tail to zero gives a mask in $\mathcal F$. Indeed the difference from the target at degree $j$ is
~~~math
 \sum_{b=0}^{L-1}\sigma_b
    \sum_{i=0}^{t-1}(v_{b,i}-1/2)(bt+i)^j .
~~~
By the common moment condition the inner sum is a single polynomial in $b$ of degree at most $j$. Hence this difference vanishes.

There are at most $M_t$ local moment vectors, since coordinate $j$ is an integer between 0 and $t^{j+1}$. Choosing the most frequent vector gives at least $(2^t/M_t)^L$ distinct masks. Conversely every permissible tail contains at most $N/(2(d+1))$ ones. Each tail one contributes at least $N^d$ to the last moment, and $`\sum_{i<N} i^d\le\int_0^N u^d\,du`$. Thus
~~~math
                     2^N M_t^{-L}\le |\mathcal F|\le 2^N B.                \tag{2}
~~~

## Counting the collisions

Among the $2^{2Rt}q_{t,R}(y)$ ordered colliding tuples on a single block, fix the most frequent joint list of $2R$ moment vectors. At least a fraction $M_t^{-2R}$ of the tuples remain. Choose any such tuple independently on each block. For each of the $2R$ masks its own local vector is constant across the blocks, so the sign construction applies to every mask. Simultaneously complementing all $2R$ words negates the difference of the two sums because the two groups have equal size. The block collision therefore survives, and multiplying by $y^{bt}$ and summing gives the full collision. The construction is injective. Dividing the resulting count by the upper bound for $|\mathcal F|^{2R}$ from (2) proves the lower bound in (1).

For the opposite bound fix the $2R$ tails in at most $B^{2R}$ ways and allow unrestricted prefixes of length $N$. The difference of the two prefix sums must equal a fixed field element $z$. If $\mu$ is the distribution of one group's unrestricted sum, this has probability
~~~math
             \sum_u \mu(u)\mu(u-z)\le\sum_u\mu(u)^2=q_{N,R}(y)
~~~
by Cauchy–Schwarz. Multiply by $2^{2RN}B^{2R}$ and divide by the lower bound for $|\mathcal F|^{2R}$ in (2). This proves (1).

## Uniform error and the native rate

We have $N>n/2$ and $L\le2n^{51/52}$. Thus $t\ge n^{1/52}/4$ and
~~~math
 \frac{L\ln M_t}{N}=O\left(\frac{(d+1)^2\ln(2t)}t\right)=o(1).
~~~
For bounded $d$, $n-N<2^{d+1}$ bounds the tail length. For $d\to\infty$, the binomial sum defining $B$ is at most $\exp(n H(1/(2(d+1))))$, where $H(u)=-u\ln u-(1-u)\ln(1-u)$. This follows by enlarging to $n$ sites and summing Bernoulli probabilities with parameter $u$ over masks of weight at most $nu$. Each such mask has probability at least $\exp(-nH(u))$. Together the two bounds give $\ln B=o(N)$ uniformly.

For fixed $y$ and $R$, the ordinary rate exists by subadditivity of $-\ln q_{s,R}(y)$, since agreement on consecutive blocks implies agreement on their union. By (1),
~~~math
 \lim_{n\to\infty}-\frac1N\ln Q_{n,R}(y)
    =\lim_{s\to\infty}-\frac1s\ln q_{s,R}(y)
~~~
for any allowed sequence $d=d(n)$. For varying multipliers the finite comparison (1) still applies. It requires no uniform convergence of the ordinary rates.
