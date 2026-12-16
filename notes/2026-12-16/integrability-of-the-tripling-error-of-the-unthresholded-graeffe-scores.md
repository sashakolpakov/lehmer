# Integrability of the tripling error of the unthresholded Graeffe scores

Let $G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1$ over minimal polynomials of nontorsion algebraic units, where the roots of $P^{[m]}$ are the $m$th powers of the roots of $P$ with multiplicity. Define $a_m=(\log G_m)/m$ and $h=\inf_P\log M(P)$. The nonnegative series
~~~math
 V=\sum_{m\ge1,\,m\ {\rm odd}}\frac1m\log\frac{a_m}{a_{3m}}
~~~
is finite **if and only if $h>0$**. More precisely, in the extended nonnegative reals,
~~~math
 \frac1{10}\log\frac{a_1}{h}\ \le\ V\ \le\ 3\log\frac{a_1}{h}.          \tag{1}
~~~
In particular any proved upper bound $V\le B<\infty$ gives the explicit gap $h\ge a_1 e^{-10B}$. This criterion requires no equality to a benchmark and uses only the actual scores at odd widths.

## The logarithm of an Euler product at three

For $|q|<1$ define the holomorphic function
~~~math
 L(q)=\sum_{m\ge1,\,m\ {\rm odd}}\sum_{j\ge0}
                (\log a_m)\log(1-q^{2^jm}),
~~~
with each logarithm of an Euler factor zero at the origin. The series converges locally uniformly since $(\log 4)/m\le a_m\le a_1$. If the weights were constant, $L$ would be a constant multiple of the logarithm of Euler's eta product. For the actual weights set $q=e^{-t}$, $\omega=e^{2\pi i/3}$ and form its error in the eta product's multiplicative Hecke identity,
~~~math
 H(t)=L(q^9)+\sum_{b=0}^{2}L(\omega^b q)-4L(q^3).
~~~
Then $H(t)\ge0$ at every $t>0$, and
~~~math
 \int_0^\infty H(t)\,dt=\frac{16}{9}\zeta(2)\,V .                       \tag{2}
~~~
Thus ordinary absolute integrability of this **single** error is enough. A nonzero integrable error is allowed.

Indeed put $b_m=\log(a_m/a_{3m})$. Multiplying the three rotations of a winning polynomial at width $m$ gives $G_{3m}\le G_m^3$, so $b_m\ge0$. The product over the three rotations of an Euler factor $1-q^k$ is $1-q^{3k}$ if $3\nmid k$ and $(1-q^k)^3$ if $3\mid k$. Matching logarithms at zero, then expanding, gives
~~~math
 H(t)=3\sum_{m\ {\rm odd}} b_m\sum_{j\ge0}
       \sum_{k\ge1,\,3\nmid k}\frac{e^{-3\cdot2^jmkt}}k .
~~~
Integrate the positive terms. The factors $\sum_j2^{-j}=2$ and $\sum_{3\nmid k}k^{-2}=(8/9)\zeta(2)$ give (2). The all-width bound $a_m\le a_1$ follows by the same rotation argument at width one. [Multiplicative norm at a fixed threshold](signed-partition-cancellation-at-odd-primes-for-the-first-drop.md#a-fixed-odd-hecke-norm-with-a-uniform-integral-gap)

## The two-sided estimate

For $0<\lambda\le a_1$ let $S_\lambda$ consist of the odd $m$ with $a_m\ge\lambda$, and let $D_\lambda=\{m\in S_\lambda:3m\notin S_\lambda\}$. Since $a_{3m}\le a_m$, integration of each indicator gives the identity
~~~math
 V=\int_0^{a_1}\left(\sum_{m\in D_\lambda}\frac1m\right)
                         \frac{d\lambda}{\lambda}.
~~~
For $\lambda\le h$ the integrand is zero. For $h<\lambda\le a_1$, the set $S_\lambda$ contains one and is finite, since $a_m\to h$. If $M$ is its first missing odd index, a winner at width $M$ of degree $d$ and log measure $J$ satisfies $d\log2<M(\lambda-J)$. Testing it again yields $a_m\le J+2d(\log2)/m<\lambda$ for all $m\ge2M$. Thus $D_\lambda\subset[M/3,2M)$ has at most $M$ elements, giving $\sum_{D_\lambda}1/m\le3$. Every odd $v<M$ coprime to three starts a distinct $3$-power chain with a last selected member. There are at least $M/5$ such starts for odd $M\ge3$, as in the fixed-threshold norm estimate. Their last members lie below $2M$, so the reciprocal sum exceeds $1/10$. This proves (1), also when $h=0$. [Score bounds and convergence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md) · [Chain count](signed-partition-cancellation-at-odd-primes-for-the-first-drop.md#a-fixed-odd-hecke-norm-with-a-uniform-integral-gap)

## The known endpoint estimate

Without a gap assumption the truncated integral satisfies
~~~math
                  \int_{1/X}^\infty H(t)\,dt=O(\log\log X)
                     \qquad (X\ge3).                                    \tag{3}
~~~
In particular, for every $\epsilon>0$ one has the unconditional weighted estimate
~~~math
 \int_0^{e^{-e}}\frac{H(t)}{(\log\log(1/t))^{1+\epsilon}}\,dt<\infty.
~~~
Removing this weight is open.

To prove (3), write $v(X)=\min_{1\le m\le 3X,\,m\ {\rm odd}}a_m$. An index $m\le X$ contributes to the indicator integral only at $\lambda>a_{3m}\ge v(X)$. The same upper bound of three inside that integral gives
~~~math
                \sum_{m\le X,\,m\ {\rm odd}} b_m/m
                         \le3\log(a_1/v(X)).
~~~
At each width $j\le3X$ a winner has degree $d\le ja_1/\log2$. The effective degree bound for the Mahler measure of a nontorsion unit then gives $v(X)\gg(\log(2X))^{-3}$, with bounded degrees absorbed by finiteness. Consequently the partial sum is $O(\log\log X)$. For the tail, testing the winner at $3m$ also at $m$ gives $a_m\le6a_{3m}$, so $b_m\le\log6$. Integrating each exponential from $1/X$ gives at most $e^{-3m/X}$ times its integral from zero. The terms with $m>X$ therefore contribute $O(\sum_{m>X}e^{-3m/X}/m)=O(1)$. This gives (3). In the variable $u=\log\log(1/t)$ the accumulated mass through $u$ is $O(1+u)$, so integration by parts proves the weighted estimate. [Voutier's effective lower bound](https://arxiv.org/abs/1211.3110)

The cutoff integral also measures the size of the individual score at width $X$. For integers $X\ge8$ one has
~~~math
 \int_{1/X}^\infty H(t)\,dt
   =\frac{16}{9}\zeta(2)\sum_{m\le X,\,m\ {\rm odd}}\frac{b_m}{m}+O(1),
 \qquad
 \frac1{10}\log^+\frac{a_1}{8a_X}
 \le\sum_{m\le X,\,m\ {\rm odd}}\frac{b_m}{m}
 \le3\log\frac{6a_1}{a_X},
~~~
where $\log^+ x=\max(0,\log x)$. For the first assertion, the tail above $X$ was just bounded. Below $X$ the integral loses a factor $1-e^{-3\cdot 2^jkm/X}$ from each full summand. With $b_m\le\log6$ and $A=3\cdot2^jk$, splitting at $m=X/A$ gives $\sum_{m\le X}(1-e^{-Am/X})/m\ll1+\log A$. Its sum against $2^{-j}k^{-2}$ converges. For the lower bound choose an odd $j\in[X/4,X/2]$. Testing the winner at $X$ gives $a_j\le8a_X$. At every $a_j<\lambda\le a_1$ the first omission is at most $j$, so all terminal indices are below $2j\le X$ and contribute to the partial sum. For the upper bound, testing a winner at each $m\le3X$ gives $a_X\le6a_m$. Thus $v(X)\ge a_X/6$ in the preceding estimate. All error constants are absolute.

## The critical weight on prime widths

The part of $V$ supported on odd primes converges unconditionally, even though the primes have divergent reciprocal sum. More precisely, with $b_m=\log(a_m/a_{3m})$ as above,

~~~math
 \sum_{p>2\ {\rm prime}}\frac{(\log p)^\theta}{p}\,b_p<\infty
 \quad\text{for every fixed }\theta<1,\qquad
 \sum_{p>2\ {\rm prime}}\frac{\log p}{p}\,b_p<\infty
 \quad\Longleftrightarrow\quad h>0.
~~~

In a finite threshold set, every odd integer in $[2M/3,M)$ is terminal. It is selected and its triple is at least $2M$. Every terminal lies in $[M/3,2M)$. The layer integral for the prime sum therefore has integrand at most $O_\theta((\log M)^{\theta-1})$ by the prime number theorem. For $\theta=1$ and $M\to\infty$ its lower and upper bounds sharpen to $\log(3/2)+o(1)$ and $\log6+o(1)$, respectively, by partial summation of $\sum_{p\le x}\log p\sim x$. If $h>0$ the bounded integrand is integrated over a finite logarithmic interval. If $h=0$, small positive $\lambda$ give $M\to\infty$ and the lower bound at $\theta=1$ forces divergence. For $\theta<1$, the winner at $M$ has log measure $J<\lambda$ and degree $d<M\lambda/\log2$. Voutier's bound $J\gg(\log(2d))^{-3}$ yields $\log M\gg\lambda^{-1/3}$ at small $\lambda$. The upper bound is then $O_\theta(\lambda^{(1-\theta)/3})$, integrable against $d\lambda/\lambda$. [Prime number theorem](https://dlmf.nist.gov/25.16) · [Voutier's bound](https://arxiv.org/abs/1211.3110)

In fact the unweighted subseries $\sum b_m/m$ is finite over odd $m$ having at most $K$ distinct prime factors for every fixed $K$. The Hardy–Ramanujan inequality bounds their number in $[M/3,2M)$ by $O_K(M(1+\log\log M)^{K-1}/\log M)$ for $K\ge1$ and large $M$. Thus the layer integrand is $O_K((\log M)^{-1/2})$, again integrable down to zero. This includes prime powers of arbitrary exponent. [Hardy and Ramanujan, Lemma B](https://ramanujan.sirinudi.org/Volumes/published/ram35.html)

## One specified prime per geometric interval

Let $p_j$ be the least odd prime at least $(4/3)^j$, $j\ge1$. Then

~~~math
       \sum_{j\ge1}\log\frac{a_{p_j}}{a_{3p_j}}<\infty
       \quad\Longleftrightarrow\quad h>0 .
~~~

The prime number theorem gives $p_j/(4/3)^j\to1$. Successive ratios eventually lie strictly between a fixed number greater than one and $3/2$. For every sufficiently large first omission $M$, the last sampled prime below $M$ therefore belongs to $[2M/3,M)$. At least one sampled prime contributes to the layer integral, and the number in the entire possible interval $[M/3,2M)$ is bounded by an absolute constant. Finite initial repetitions have no effect on convergence. The same integration in $\lambda$ proves the assertion. Thus convergence on this fixed prime sequence alone would give a positive gap.

For a dyadic sequence, take instead $q_j$ to be the least odd prime at least $2^j$ and use the errors $\log(a_{q_j}/a_{5q_j})$. Their sum is finite exactly when $h>0$. Indeed $a_{5m}\le a_m$ by root rotation, and the mandatory and possible intervals for the last selected odd terms under multiplication by five are $[2M/5,M)$ and $[M/5,2M)$. The limiting successive ratio of the $q_j$ is $2<5/2$, so the same argument applies.
