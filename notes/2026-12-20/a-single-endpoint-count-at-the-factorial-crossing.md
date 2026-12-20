# A single endpoint count at the factorial crossing

## A finite question on ordered tuples

Let $p$ be an $n$-bit prime and $x$ have multiplicative order at least $n$ modulo $p$. For $m,h\ge1$ let $A(m,h)$ count the ordered tuples of $2h$ indices in $[0,m)$ satisfying

~~~math
                 x^{i_1}+\cdots+x^{i_h}
                   =x^{j_1}+\cdots+x^{j_h}\pmod p .
~~~

Repetitions are allowed. Take the first positive integer $q$ for which

~~~math
              \boxed{\displaystyle (2q)^{2q}A(n,q)\ge(2q)!\,n^{2q}.}   \tag{1}
~~~

It is enough to check through $q=n$ for all sufficiently large primes. Indeed $A(n,n)/n^{2n}\ge1/p$ by Cauchy–Schwarz, and $(2n)!/(2n)^{2n}<2^{-n}$.

**The remaining assertion.** There exists an absolute $\epsilon>0$ such that for every sufficiently large eligible input,

~~~math
              \boxed{\displaystyle A(n-1,q)\le(1-\epsilon)A(n,q).}     \tag{2}
~~~

In words, a positive fraction of the tuples counted at this one integer must use the **last** position. Translation gives the same question for the first position. There is no parameter for choosing the walk time or for cutting the primes into order ranges.

This assertion is equivalent to uniform exponential growth of ordinary binary sums. The unconditional bound below gives a fraction $\gg(q/n)^2$. If growth fails there is a sequence with $q\to\infty$, $q/n\to0$ on which the fraction is even $o(q/n)$. In particular it suffices to obtain an absolute constant times $q/n$ in (2) in place of $\epsilon$. This remains open.

## Why this particular crossing

Write $M_h=A(n,h)/n^{2h}$ and $S$ for the log number of ordinary binary sums. Suppose first that $S\ge c n$. Then the [exponential tail (4)](the-first-crossing-of-a-positive-cayley-walk-and-disjoint-equal-sums.md#a-lower-bound-on-the-increase-of-the-normalized-moments) gives $M_h\le16^{-h}+e^{-c'n}$ with $c'>0$ depending only on $c$. Since $(2h)!/(2h)^{2h}\ge e^{-2h}$ and $\ln16>2$, this forces $q\gg_c n$.

At every crossing we have the following elementary bound. Condition the two independent lists of length $q$ on having equal sums. Let $N_+,N_-$ be the numbers of occurrences of the last site on the two sides and put $B=N_+N_-$. We have $q\to\infty$ since $M_h\le1/n$ for $h\ge1$. With $u=q/n\le1$,

~~~math
       \mathbb E B=u^2 M_{q-1}/M_q\ge u^2,\qquad
       \mathbb E B^2
          \le u^2 M_{q-1}/M_q+ (2u^3+u^4) M_{q-2}/M_q .
~~~

Indeed after specifying $b$ slots at this site the remaining absolute Fourier integral is bounded by the mean of $R^{2q-b}$, where $R$ is the modulus of the normalized exponential sum. Use $b=2,3,4$ in the expansion of $B^2$. The moments $M_j=\mathbb E R^{2j}$ are log convex, so $M_{q-i}/M_q\le M_q^{-i/q}\le e^{2i}$ for $i=1,2$. Consequently

~~~math
            1-\frac{A(n-1,q)}{A(n,q)}
                 \ge\Pr(B>0)\ge\frac{u^2}{4e^4}.                    \tag{3}
~~~

This proves (2) under uniform growth. It also proves the assertion for every fixed positive lower bound on $q/n$, without assuming uniform growth.

Now suppose growth fails and use the [sequence for the exact endpoint law](the-endpoint-law-at-the-first-cayley-return-crossing.md#a-test-at-the-specified-integer). On it $S\to\infty$, $s=S/n\to0$. We claim

~~~math
                               2q/S\longrightarrow1 .                 \tag{4}
~~~

For $2h/S\to v>0$ the [walk limit (3), (6)](halving-a-cayley-return-by-exchanging-two-prefixes.md#the-first-crossing-at-all-lengths) gives $\ln M_h/S\to v\ln a-a$ with $a=\min(v,1)$. Indeed we have the same lift with $H\sim s$ and $d\ln(2n)=o(S)$, so the norm bound there transfers the walk at these times. For $v<1$ this limit is strictly below $-v$, and for $v>1$ it is strictly above $-v$. Log convexity and $M_0=1$ imply that if $M_h<e^{-2h}$, all smaller positive times also fail the factorial test. At $v>1$ Stirling's formula gives a crossing by that time. This proves (4).

## Comparing a critical moment with a later moment

Here is the estimate needed at the boundary of the [order comparison](an-order-comparison-for-exact-cayley-return-times.md#a-finite-inequality). Retain its notation $X,Z(S),m_j,b_j(C)$ on any compact abelian group with surjective doubling. Suppose $S\to\infty$, $\ln Z(S)=o(S)$, $l,k$ are even integers and

~~~math
            l/S\to1,\qquad k/S\to1+\eta,\qquad
            \max_{j\in\{l,k\}}|\ln m_j+S|=o(S)
~~~

for some fixed $\eta>0$. Then for every character cosine $C$, uniformly,

~~~math
                         b_l(C)\le b_k(C)+e^{-c_\eta S}.              \tag{5}
~~~

The point is that $l$ may approach $S$ from **below**. We give the change in the proof. Use the [positive terms at both ends](an-order-comparison-for-exact-cayley-return-times.md#positive-terms-at-both-ends-of-a-polynomial), with $N=l+k$, $D=k-l$, $\alpha=\max(|A|,|B|)$, $\beta=\min(|A|,|B|)$ and $\alpha+\beta\le1$. We need the middle odd sum $R$ bounded by $\exp(-2S(1-\alpha)-c_\eta' S)$.

Choose $\delta>0$ small enough that $2\delta/(1-\delta)<D/N$ eventually and $\delta<1/4$. Choose fixed $\rho>0$ sufficiently small depending on $\eta,\delta$, with $\rho<D^2/(8N^2)$ and $\rho<\delta$. On $\alpha\le1-\delta$ the complete odd sum has absolute value at most $\alpha^{2l}$. This has the required strict exponential margin since $-\ln\alpha/(1-\alpha)$ is bounded away from one there and $l/S\to1$. The two ends together are bounded by $2\exp(N\mathcal H(\rho))\alpha^N$ where $\mathcal H$ is binary entropy in nats. This also has a strict margin for small enough $\rho$ since $N/S\to2+\eta$.

On $1-\delta\le\alpha\le1-\rho/(8e)$ use a different coefficient bound. Every absolute term $|c_j|\alpha^{N-j}\beta^j$ is at most the maximum on $|z|=1$ of

~~~math
                         |(\alpha+\beta z)^k(\alpha-\beta z)^l| .
~~~

The same holds with the two bases interchanged by reversing indices. This maximum occurs at $z=1$. Indeed if $\beta>0$ the log modulus is concave in $v=\mathop{\mathrm{Re}} z$, with derivative of the sign of $D(\alpha^2+\beta^2)-2N\alpha\beta v$, nonnegative by the choice of $\delta$. The case $\beta=0$ is immediate. Hence the maximum is

~~~math
                (\alpha+\beta)^D(\alpha^2-\beta^2)^l\le\alpha^{2l}.
~~~

As before this has a strict exponential margin, even after multiplying by $N+1$, because $\alpha\le1-\rho/(8e)$. On the last range $\alpha>1-\rho/(8e)$ the [binomial estimate for the middle](an-order-comparison-for-exact-cayley-return-times.md#bounding-the-middle-terms) gives $2e^{-(\ln8)\rho N}$. This completes the bound for $R$. Integrate using $\mathbb E e^{2S\alpha}=Z(S)^2$, divide by $m_lm_k$ and use the positive end terms to get (5).

## Avoidance of both ends

At every time $h$ such that $2h/S\to1$ on the sequence in (4), we have

~~~math
      \frac{M_h(x^i-x^j)}{M_h}=o(1)
       \quad\text{when }s\min(i,n-1-i)=o(1),
                        \ \min(j,n-1-j)\ge\delta n                      \tag{6}
~~~

for every fixed $\delta>0$. Indeed take $X$ to be the [cosine mean with a free angle](an-order-comparison-for-exact-cayley-return-times.md#applying-the-comparison-at-the-prime), $l=2h$ and $k$ the nearest even integer to $(1+\eta)S$. The log moments required in (5) follow from the same walk limit used in (4), since the cost of the central binomial factor is $O(\ln h)$. Thus the ratio in (6) is bounded above by $1-1/(1+\eta)+o(1)$ from the [exact time result (2)](the-endpoint-law-at-the-first-cayley-return-crossing.md#a-test-at-the-specified-integer). Nonnegativity and $\eta\downarrow0$ prove (6).

Also $M_{h-1}/M_h\to1$. For example, convexity bounds the log increment below by a secant from $2h'/S\to1-\eta$ and above by zero, and the limiting function in (4) has derivative zero at one. The same arguments hold when $n$ is replaced by any $m\sim n$ in the list of positions, keeping $S$ in the estimates. Indeed $mH\sim S$, and the pressure bound and the norm comparison apply unchanged to each shorter interval.

As in the [slot identity](the-endpoint-law-at-the-first-cayley-return-crossing.md#a-specified-slot-and-the-gaps-at-both-ends), the conditional probability that a fixed slot takes the last position, multiplied by $n$, is $M_{h-1}/M_h$ times the mean of the ratios in (6) at time $h-1$ over the other position. This mean tends to zero by letting $\delta\downarrow0$, since all ratios are at most one. Thus the chance the last position occurs anywhere is $o(h/n)$. At $h=q$ this proves the claimed failure of (2).

In fact if $U$ and $V$ denote the numbers of unused positions at the two ends in a uniform returning tuple at time $q$, then

~~~math
       \boxed{\displaystyle
           s\min(U,V)\longrightarrow\infty,\qquad
                        (U+V)/n\longrightarrow0}                     \tag{7}
~~~

in probability on the same sequence. For the first statement, successively remove $\lfloor K/s\rfloor$ sites from each end for fixed $K$. Conditional on avoidance, each shorter experiment has the same form. Each removal costs $o(s)$ uniformly by the preceding result, so the probability of avoiding every removed site tends to one.

For the second statement fix $0<\delta<1$. Avoiding the first $\lceil\delta n\rceil$ sites has probability

~~~math
       (m/n)^{2q}\frac{M(m,q)}{M_q},
       \qquad m=n-\lceil\delta n\rceil ,
~~~

where $M(m,q)$ uses $m$ positions. Its log divided by $S$ tends to $\ln(1-\delta)+\delta<0$ by the walk limit since $2q/(mH)\to1/(1-\delta)$. The same estimate holds at the other end. This proves (7).

The transition in (7) distinguishes this integer time from the [first crossing of the earlier geometric threshold](the-endpoint-law-at-the-first-cayley-return-crossing.md#a-specified-slot-and-the-gaps-at-both-ends), where $sU,sV$ have finite exponential limits. Both times are defined directly by counts in the prime cycle.
