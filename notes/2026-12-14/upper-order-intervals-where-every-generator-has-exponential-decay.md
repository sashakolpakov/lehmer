# Upper order intervals where every generator has exponential decay

For an odd prime $p$, put $n=\lceil\log_2 p\rceil$ and $a=\lfloor\log_2 n\rfloor$. Let $N(p,x)$ count all $\xi\in\mathbb F_p$ for which the modulus of $\sum_{j=0}^{a-1}\exp(2\pi i\xi x^j/p)$ is at least $a-1$. Call an order $r\mid(p-1)$ exceptional if **some** element of order $r$ has $N(p,x)>p(5/6)^a$. Only $r\ge n$ are tested.

Fix any $0<\epsilon<1$. On a set of primes of relative density one, there are pairwise disjoint closed real intervals in $(\sqrt p,(p-1)/2]$ with the following properties.

* Every interval has both endpoints $p^{1-o(1)}$ and contains at least $(\ln p)^{\ln 2-o(1)}$ distinct orders dividing $p-1$.
* On a proportion tending to one of these intervals, every generator of every order in the interval satisfies $N(p,x)\le p(5/6)^a$ and gives at least $2^{(1-\epsilon)a}$ distinct ordinary binary subset sums of its first $a$ powers.
* The candidate intervals themselves can be chosen from the prime divisors of $p-1$, before testing any exponential sums.

This gives a uniform positive exponent on nonempty intervals in the upper range. The number of candidate intervals grows, and the estimate leaves room for exceptional orders. In particular it does not establish the bound at the exact order $(p-1)/2$.

## A finite interval already follows from an elementary count

Write $B$ for any upper bound on the total number of exceptional orders at this prime. If $D$ is a product of $k$ distinct odd prime divisors of $p-1$ and $(p-1)/(2D)>\sqrt p$, then there is a real interval inside $[(p-1)/(2D),(p-1)/2]$ containing at least

~~~math
                         \left\lceil\frac{2^k-B}{B+1}\right\rceil
~~~

orders, throughout which every generator passes the bound, whenever the numerator is positive. Indeed the $2^k$ integers $(p-1)/(2d)$, $d\mid D$, are all attained orders. Removing all exceptional orders from the real interval leaves at most $B+1$ connected components and removes at most $B$ of those integers. Take the hull of the surviving integers in a component of largest occupancy. This removes exceptional orders regardless of whether or not they belonged to the original list of $2^k$.

Even $B=O(a(6/5)^a)$ suffices to give a growing occupancy for typical primes. This elementary choice follows from (A5) of the supplied manuscript *Near-maximal exponential sums modulo a prime*. For the stronger simultaneous statement we use the smaller bound

~~~math
                        B\le \exp\big(O(a/(\ln a)^2)\big).            \tag{1}
~~~

At any violating generator the polynomial obstruction (B2) has $M(P)<6/5$. The Euclidean ball estimate for its first $d$ powers gives $d=\deg P=O(a/\ln a)$. The bounded-measure polynomial count gives $\exp(O(d/\ln(2d)))$ polynomials through that degree. Each has at most $d$ roots at the input prime. Summing and absorbing the degree factor proves (1). [Degree estimate](the-degree-and-measure-cost-of-a-near-maximal-frequency-count.md) · [Bounded-measure polynomial count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

For the claim about ordinary binary sums, the number of additional exceptional orders is at most $\exp(O_\epsilon(a/\ln a))$. If the $a$-site support falls below $2^{(1-\epsilon)a}$, choose a signed collision, remove an initial monomial and factor it over the integers. A monic irreducible factor $P$ of degree $d<a$ with constant coefficient $\pm1$ vanishes at the marked multiplier. Its measure is at most $\sqrt a$. For every other signed word difference $W$ one has $`|\mathop{\mathrm{Res}}(P,W)|\le a^d M(P)^{a-1}<p`$. Thus all binary collisions agree exactly with those at a complex root of $P$. If $H=\ln M(P)$, the largest binary atom there is at most $\exp(-a I(H))$, where $I(s)$ increases to $\ln2$ as $s\to\infty$. Failure therefore bounds $H$ by a constant depending only on $\epsilon$. Applying the same polynomial count at degree $a$ gives the assertion. The order $r\ge n$ also excludes cyclotomic marks since a root of unity of order $j$ with $\varphi(j)<a$ has $j<2a^2<n$ for large $a$. [Binary atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Finding divisors in separated size ranges

Use dyads $X<p\le2X$ and put $L=\ln\ln X$, $h=\ln L$, $v=h^{1/4}$ and $U=L-L/v$. For large $X$ take the odd primes $\ell$ with $\ln\ln\ell\le U$ as the first set. For each integer $i\ge1$ with $U+2h+(3i+1)v\le L-5h$, take a further set

~~~math
             U+2h+3iv < \ln\ln\ell \le U+2h+(3i+1)v .
~~~

There are $(1+o(1))L/(3\sqrt h)$ further sets. For all but $o(X/\ln X)$ primes in the dyad, the first set supplies at least $k_0=\lfloor L-2L/v\rfloor$ distinct factors of $p-1$, and at least half of the further sets supply a factor each.

Here are details of the prime count. For a set of primes $\mathcal S$ in these ranges, let $V(p)=\sum_{\ell\in\mathcal S}\mathbf1_{\ell\mid p-1}$ and $\mu=\sum_{\ell\in\mathcal S}1/(\ell-1)$. The prime dyad mean of $(V-\mu)^2$ is at most $\mu+o(1)$ uniformly for these choices. Expand the first two moments and apply Bombieri–Vinogradov to the moduli $\ell$ and $\ell\ell'$ at the reduced class one. Products of two distinct primes have at most two ordered representations, and all the moduli are at most $X^{2/L^5}$, below the level of distribution. The sum of progression count errors is $O_A(X/(\ln X)^A)$ for any fixed $A$; the same estimates on both endpoints give the dyadic counts. The first moment is $\mu+O((\ln X)^{-3})$ on choosing $A$ sufficiently large. The diagonal terms contribute $\sum_{\ell\in\mathcal S}(1/(\ell-1)-1/(\ell-1)^2)\le\mu$ to the variance, by multiplicativity of the totient in the off-diagonal terms. Mertens' reciprocal-prime estimate gives $\mu=U+O(1)$ in the first set and $\mu=v+O(1)$ in each of the others. Chebyshev's inequality gives failure probability $O(v^2/L)$ for the first count. The expected fraction of the other sets that are empty is $O(1/v)$. Markov's inequality proves the assertion without assuming independence among sets. Taking successive dyads gives relative density one.

## Intervals with actual orders

Let $D$ be the product of the least $k_0$ factors in the first set. In each nonempty further set choose the least factor of $p-1$ and call the resulting list $\ell_1<\dots<\ell_k$. Every one of these primes exceeds $D$ times the product of its predecessors. In fact $\ln D\le L e^U$. For a factor in set $i$, the sum of the logs of all preceding further factors is at most $2\exp(U+2h+(3i-2)v)$ by the geometric series, whereas its own log exceeds $\exp(U+2h+3iv)$. These bounds give the strict inequality for large $L$.

Let $b$ run over the $2^k$ products of subsets of the further list. Distinct $b$ are separated by a multiplicative factor greater than $D$, by looking at the largest factor on which the subsets differ. Consequently the intervals

~~~math
                \left[\frac{p-1}{2bD},\frac{p-1}{2b}\right]             \tag{2}
~~~

are pairwise disjoint. Each contains the $2^{k_0}$ realized orders $(p-1)/(2bd)$ for $d\mid D$, since $D$ and $b$ are coprime odd divisors with disjoint prime support. Moreover $\ln(bD)\le L\exp(L-5h)+L\exp U=o(\ln X)$ uniformly. Thus (2) lies strictly above $\sqrt p$ at large $p$. Its upper-to-lower endpoint ratio is $D$, which grows without bound.

At most one interval contains each exceptional order, including exceptions to either estimate. The parameter $a$ is asymptotic to $L/\ln 2$. The logarithm of the combined exceptional-order count is $O_\epsilon(L/h)$, while $k\gg L/\sqrt h$. The proportion of intervals containing an exception therefore tends to zero. Finally $2^{k_0}=(\ln p)^{\ln2-o(1)}$. This proves the simultaneous frequency and subset-sum estimates on each remaining interval.
