# Packing balanced collisions of one prescribed sparse arity

Let $p$ be prime, $x\in\mathbb F_p^\times$, $n=\lceil\log_2p\rceil$, and $Y$ the number of ordinary subset sums of $1,x,\ldots,x^{n-1}$. Within any specified set of $m$ original positions, let $D_h$ be the fraction of ordered disjoint pairs of $h$-element subsets having the same sum. Here $1\le 2h\le m$. Set $b_{2j}=4^{-j}\binom{2j}{j}$ and $C=8e^{9/4}<76$. Then

~~~math
 b_{2h}D_h+\left(\frac{Ch}{m}\right)^h
 \ \ge\ \frac{1}{Y}\max\left\{ b_{2m},\frac1{2h+1}\right\}.               \tag{1}
~~~

In particular, suppose $s=\ln Y\to\infty$ and $s=o(n)$. For every fixed $\epsilon>0$ prescribe

~~~math
 h=\left\lceil\frac{(1+\epsilon)s}{\ln(n/s)}\right\rceil .
~~~

**Every maximal collection of support-disjoint balanced collisions of exactly this arity covers $n-o(n)$ positions.** Every step before the uncovered set falls below the explicit cutoff (2) has a matching fraction at least $1/[2(2h+1)b_{2h}Y]$. This holds for every prime and for every order of $x$. The proof applies to any indexed list in any abelian group.

The earlier first-failing-arity bound guarantees some collision by this scale. The compact-range fixed-distance bound counts exact arities proportional to the width. Formula (1) reaches a prescribed arity whose ratio to the width tends to zero and permits repeated adversarial deletion. [First failing arity](../2026-12-15/how-far-distinct-multiset-sums-can-persist-in-a-slow-prime-cycle.md#where-a-slow-input-must-first-lose-uniqueness) · [Fixed positive distance fraction](../2026-12-12/a-fixed-distance-cube-bound-for-balanced-subset-sums-at-each-prime.md#the-graph-on-binary-words-at-fixed-distance)

## The negative spectrum at sparse even distances

On $m$ fair bits flip exactly $k=2h$ uniformly selected positions. The averaging operator acts on each Walsh character of weight $j$ by the scalar

~~~math
 \lambda_j=\binom{m}{k}^{-1}[z^k](1-z)^j(1+z)^{m-j}.
~~~

Indeed each selected position in the Walsh support changes the sign once. We claim that $\lambda_j\ge -(Ch/m)^h$ for all $j$. The coefficients in this formula are the binary Krawtchouk polynomials. [Krawtchouk generating function](https://dlmf.nist.gov/18.23.E3)

Write $y=m-2j$ and let $P_a(y)$ be $a!$ times the coefficient of $z^a$ in the numerator. Its generating function $F$ satisfies $(1-z^2)F'=(y-mz)F$, so $P_0=1$, $P_1=y$ and

~~~math
 P_{a+1}=yP_a-a(m-a+1)P_{a-1}.
~~~

Thus $P_k$ is the characteristic polynomial of the real symmetric $k$ by $k$ tridiagonal matrix with zero diagonal and adjacent entries $\sqrt{a(m-a+1)}$ for $1\le a<k$. Expansion of the tridiagonal determinant gives the displayed recurrence. The operator norm is at most $2\sqrt{km}$ by the maximum absolute row sum. As $k$ is even, $P_k(y)$ is nonnegative outside $[-2\sqrt{km},2\sqrt{km}]$.

It remains to bound the coefficient when $|y|\le 2\sqrt{km}$. Pair equal numbers of factors $1-z$ and $1+z$ in $F$, leaving $|y|$ unpaired factors. On the circle $|z|=r=\frac12\sqrt{k/m}$,

~~~math
 |F(z)|\le (1+r^2)^{m/2}(1+r)^{|y|}
       \le \exp(mr^2/2+2\sqrt{km}\,r)=e^{9k/8}.
~~~

Cauchy's coefficient formula and $\binom{m}{k}\ge(m/k)^k$ give $|\lambda_j|\le[2e^{9/8}\sqrt{k/m}]^k=(Ch/m)^h$. This proves the claim. The power $h$ has the right logarithmic order for this spectral estimate. For even $m$ and odd $h$ the middle character has eigenvalue $-\binom{m/2}{h}/\binom{m}{2h}$, whose absolute value is at least $(h/(e^2m))^h$ by the elementary binomial bounds.

## Coloring the cube at a single modulus

Color the words on the $m$ sites by their subset sum together with their weight modulo $2h+1$. Let $\rho$ be the probability of matching colors for two independent fair words. Since the sum takes at most $Y$ values, Cauchy–Schwarz gives $\rho\ge 1/[(2h+1)Y]$. For each exact weight $w$, its total mass is $2^{-m}\binom mw$. Splitting it among at most $Y$ sums and summing the squared masses over $w$ gives $\rho\ge 4^{-m}\binom{2m}m/Y=b_{2m}/Y$, since merging the weights by congruence can only increase the collision probability.

For the fixed-distance pair, expand each color indicator as its constant and its mean-zero part. The spectral estimate shows that its probability of equal colors, summed over all colors, is at least $\rho-(Ch/m)^h(1-\rho)$. The total squared norm of the mean-zero parts is $1-\rho$. In this experiment the weight changes by at most $2h$, so equality modulo $2h+1$ is exactly equality of weights. It happens with probability $b_{2h}$. Conditional on it, the removed and added sites are uniform ordered disjoint $h$-sets by permutation symmetry. The probability of equal colors is therefore $b_{2h}D_h$, proving (1).

## The uncovered positions in any maximal packing

For any chosen $h$ put

~~~math
 m_0=\left\lceil Ch\,[2(2h+1)Y]^{1/h}\right\rceil .                    \tag{2}
~~~

Each pool of at least $m_0$ sites has $D_h\ge 1/[2(2h+1)b_{2h}Y]>0$ by (1). The complement of a maximal packing has fewer than $m_0$ sites. At the prescribed $h$ above, $h=o(n)$ and $s/h\le \ln(n/s)/(1+\epsilon)$. The factor $[2(2h+1)]^{1/h}$ is absolutely bounded, hence

~~~math
 \frac{m_0}{n}\ll\frac1n+\frac{h}{s}
           \left(\frac{s}{n}\right)^{\epsilon/(1+\epsilon)}
           =o(1).
~~~

Here $h/s$ is bounded since $s\to\infty$. Each relation uses $2h$ sites, so every maximal packing contains $(1-o(1))n/(2h)$ relations. Their signed coefficient vectors are linearly independent over every field by disjointness.

Conversely, any pool with a measured deficit in $D_h$ gives the original support lower bound obtained by dividing the right-hand maximum in (1) by $b_{2h}D_h+(Ch/m)^h$. For example, a fixed positive fraction of untouched sites with no balanced relation of an exact sufficiently small fixed linear arity yields a positive exponential support bound. Establishing such a deficit for slow geometric lists at a uniform rate is open.
