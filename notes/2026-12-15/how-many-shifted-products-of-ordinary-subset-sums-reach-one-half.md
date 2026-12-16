# How many shifted products of ordinary subset sums reach one half?

Let $p$ be an odd prime, $x\in\mathbb F_p^\times$, $n=\lceil\log_2 p\rceil$, and put
~~~math
 A_0=\left\{\sum_{i=0}^{n-1}\epsilon_i x^i:\epsilon_i\in\{0,1\}\right\},
 \qquad A_{j+1}=A_j(1+A_j)=\{u(1+v):u,v\in A_j\}.
~~~
Both inputs are chosen independently from the same set. Write $Y=|A_0|$, let $h$ be the first round containing $2^{-1}\bmod p$, and let $d$ be the first round containing the whole field. The sets are nested since they contain zero.

There are absolute positive constants such that, on a set of primes of relative natural density one, simultaneously for every nonzero multiplier,
~~~math
       1+h\ \asymp\ 1+d\ \asymp\ 1+\log\!\left(\frac{\log p}{\log Y}\right).
                                                                    \tag{1}
~~~
The upper bound for $d$ holds at every sufficiently large prime. In the density-one assertion, along any sequence with $\log Y=o(\log p)$ one has the sharper lower bound
~~~math
                   2^h\log Y\ \ge\ (1-o(1))\log p.                   \tag{2}
~~~
Thus the uniform exponential subset-sum assertion for eligible multipliers is equivalent to the following question entirely in prime fields. **Is there an absolute integer $J$ such that, on a density-one set of primes, every $x$ of order at least $\lceil\log_2p\rceil$ has $2^{-1}\in A_J$?** The target is one specified residue, and the expression uses only one two-variable operation. Each bounded $J$ gives a positive lower exponent by (1). The missing statement is an absolute bound for $J$. [Order cutoff and the ordinary subset-sum formulation](the-typical-binary-collision-exponent-at-every-exact-order.md)

## An order-four permutation with a positive spectral measure

The same bounds (1), (2), (3) hold for the time to the negative half. The integrality argument below applies to $2z+1$ exactly as to $2z-1$. For this target the next round admits an additional test involving only four spectral weights. On the projective line over $\mathbb F_p$ put
~~~math
             R(u)=-1-\frac1{2u},\qquad
             R^2(u)=-\frac{u+1}{2u+1},\qquad R^4=1 .
~~~
The displayed second iterate is a nonscalar involution at every odd prime, so $R$ has order four. Its permutation operator $U$ on $\ell^2(\mathbb P^1(\mathbb F_p))$ is unitary. Extend the indicator of $A_j$ by zero at infinity and normalize it to a unit vector $v_j$. For $\zeta\in\{1,i,-1,-i\}$ let $w_j(\zeta)$ be the squared norm of its projection onto the $\zeta$-eigenspace of $U$. These four numbers are nonnegative and sum to one. Reality gives $w_j(i)=w_j(-i)$, so
~~~math
   w_j(1)-w_j(-1)
     =\langle v_j,Uv_j\rangle
     =\frac{\#\{u\in A_j:R(u)\in A_j\}}{|A_j|}\ \ge\ 0 .
~~~
Since $R(0)=\infty$, each counted point is nonzero and has $u(1+R(u))=-1/2$. Conversely every representation of the negative half at the next round gives one counted point. The finite-field question can therefore be stated as follows. **Does a fixed $j$ give $w_j(1)>w_j(-1)$ at every eligible multiplier on a density-one set of primes?** One edge suffices, even a loop. Nesting of the sets makes any earlier hit a hit at round $j+1$ as well. Attributing a positive measure to this permutation is unconditional. The strict inequality at a fixed depth is the outstanding assertion.

## From a large starting set to coverage at every prime

For all sufficiently large $N=|B|\le p^{4/5}$ one has $|B(1+B)|\ge N^{1+c}$ with an absolute $c>0$. For example take $c=1/2000$. Below $\sqrt p$ this follows from Garaev and Shen's first theorem. Up to $p^{1/2+1/1000}$ one can apply it to a subset of size $\lfloor\sqrt p/2\rfloor$, using exponent $1+1/210$ there. Above this range their second theorem gives $\gg\min(\sqrt{pN},N^2/\sqrt p)$ after omitting $0,-1$. Each factor gives the stated power gain for $N\le p^{4/5}$. Since $Y\ge n+1$ eventually (adding each nonzero step enlarges the partial sumset until it is full), iteration attains $|B|>p^{4/5}$ in $O(1+\log(\log p/\log Y))$ rounds. [Garaev and Shen, Theorems 1 and 2](https://arxiv.org/pdf/0811.4206#page=2)

In fact two further rounds cover the field as soon as $(|B|-1)^4>p^3$, provided $0\in B$. For $t\ne0$, it suffices to solve
~~~math
       a(1+b)\big(1+c(1+e)\big)=t,\qquad a,b,c,e\in B.
~~~
Exclude $a=0$ and $b=-1$. The equation becomes the point-line incidence $[t/(1+b)]a^{-1}-c(1+e)=1$. There are at least $|B|(|B|-1)$ distinct points $(a^{-1},1+e)$ and as many distinct lines with coefficient pairs $(t/(1+b),-c)$. The latter determine distinct lines since their right-hand side is one. For $P$ points and $L$ lines the incidence count differs from $PL/p$ by at most $\sqrt{pPL}$. Indeed the sum over all affine lines of the squared deviations of their point counts from $P/p$ is $pP-P^2/p$, by counting pairs of points. The displayed size condition implies a positive incidence count. Zero is already present. [Finite-field incidence estimate, Vinh](https://arxiv.org/pdf/0711.4427#page=2)

There is an explicit leading constant in the slow regime. If $\log Y=o(\log p)$, Warren's estimate $|B(1+B)|\gg |B|^{11/9}/(\log |B|)^{7/6}$ for $|B|<p^{1/4}$ multiplies the logarithmic size by at least $11/9-o(1)$ at each such round. The error is uniform since $|B|\ge Y\ge n+1$. Above $p^{1/4}$ only a bounded number of rounds remain by the preceding arguments. Thus at every such sequence of primes and marks
~~~math
                 d\le \left(\frac1{\log(11/9)}+o(1)\right)
                           \log\left(\frac{\log p}{\log Y}\right).
~~~
The counting lower bound (2) has leading constant $1/\log2$ for the single target on the density-one set. [Warren, Corollary 4](https://msp.org/cnt/2019/8-3/moscow-v8-n3-p04-p.pdf#page=4)

## How many generators can still miss the target after five rounds?

On a density-one set of primes, for every fixed $\lambda>0$, eventually **fewer than $\varphi(r)^\lambda$ generators** of each exact order $r\ge n$ can fail to cover the entire field in five rounds. Also, at each eligible order all but an $O(1/\log p)$ fraction already cover in three rounds, or in two if $r>\sqrt p$.

For the five-round assertion it suffices to start with $Y\ge\sqrt p$. For any $B$ with $N=|B|\le p^{5/8}$ one has $|B(1+B)|\gg N^{6/5}$. To verify this application of the Cartesian incidence theorem, write $D=B(1+B)$, $M=|D|$. In $D\times D$ the lines $y=(1+b)x/a-(1+b)$ with $a,b\in B$, $a\ne0$, $b\ne-1$, each contain the $N$ points $(a(1+c),(1+b)c)$ for $c\in B$. There are $\asymp N^2$ distinct lines. The Stevens–de Zeeuw bound gives $N^3\ll M^{5/4}N^{3/2}+N^2$ when $M N^2\ll p^2$. One may include the term $M^2$ of the general incidence estimate, which itself gives $M\gg N^{3/2}$ if dominant. Equivalently the Cartesian size condition $M\le|\mathcal L|$ holds up to a constant since $M\le N^2$; if it fails with strict inequality then already $M\gg N^2$. If $MN^2>p^2$ the required conclusion follows from $N\le p^{5/8}$. Taking subsets if needed, the first two rounds therefore give at least constant multiples of $p^{3/5}$ and $p^{18/25}$. The large-set estimate of Garaev and Shen then gives $|A_3|\gg p^{43/50}$, so the two-round incidence argument finishes. [Stevens and de Zeeuw, Theorem 4](https://arxiv.org/pdf/1609.06284#page=4)

For each fixed $0<\lambda\le1$ the exact-order estimate implies that every subset of at least $\varphi(r)^\lambda$ generators contains a multiplier with $Y\ge p^{2/(4-\lambda)}>\sqrt p$, simultaneously over $r\ge n$ on a density-one set of primes. Applying it to the failures proves the claim. One common density-one set works for all fixed $\lambda$: intersect finitely many density-one conditions for $\lambda=1,1/2,\ldots,1/j$ at each stage, increasing $j$ sufficiently slowly that their union of exceptional primes up to the current bound has proportion tending to zero. More explicitly, include a prime outside the initial finitely many stages if it lies in the first $j(p)$ good sets, choosing $j(p)$ nondecreasing so slowly that the count of primes up to $X$ failing any of the first $j(X)$ conditions is $o(\pi(X))$. The three- and two-round assertions follow from the same exact-order theorem: outside the stated fraction, $Y\ge p^{2/3+\eta(p)}$, or $Y\ge p^{3/4+\eta(p)}$ above square-root order, with $\eta(p)=\log\log p/\log p$. One application of the large-set estimate suffices in the first case. [Exact-order estimates, including arbitrary subsets of generators](the-typical-binary-collision-exponent-at-every-exact-order.md)

Four-round failures satisfy a stronger numerical estimate. The two growth bounds give four-round coverage already from $Y\ge p^{25/48}\log p$: take a subset of that size, use the $6/5$ estimate to pass $p^{5/8}$ by a logarithmic factor, then Garaev and Shen to pass $p^{3/4}$ by a logarithmic factor, followed by two incidence rounds. Consequently fewer than $\varphi(r)^{4/25}$ generators of each eligible order can fail in four rounds on density-one primes. Indeed $2/(4-4/25)=25/48$, and the exact-order estimate permits the additional factor $\log p$ at this fixed exponent. For $r>\sqrt p$ the same reasoning gives fewer than $\varphi(r)^{1/12}$ failures by $1/2+(1/12)/4=25/48$.

## Why even the one target takes time

All logarithms here are natural except where a base is specified. Work on $X<p<2X$, with $X$ a power of two, so that $n$ is fixed. It suffices to handle $Y\le X^{1/12}$. Divide these sizes into bands $T/(1+1/n)<Y\le T$ using powers of $1+1/n$. There are $O(n^2)$ bands. Some two binary words on the first $l=\lceil\log_2(2T)\rceil\le n$ bits agree at $x$. Removing a monomial and choosing the leading sign gives a monic integral polynomial with constant coefficient $\pm1$. One monic irreducible factor $P$ vanishes at $x$. There are $O(n T^\gamma)$ candidate factors in this band, where $\gamma=\log_2 3$, by counting signed words. Each has degree at most $n$ and Mahler measure at most $\sqrt n$ by Jensen and Parseval.

For each candidate take a root $\alpha$ in characteristic zero. If its width-$n$ binary support has more than $T$ elements, choose $\lfloor T\rfloor+1$ different native values. If it reduces to a mark of this band some pair agrees there. A nonzero difference has nonzero integral norm with logarithm at most $n\log(2n)+n\log M(P)$. Thus these candidates cause only $n^{O(1)}T^{\gamma+2}$ exceptional primes in this band. Summing over bands costs $O(X^{1/2})$ for large $X$. This leaves a native lift with at most $T$ distinct leaves for every retained mark in the band. [The same catalogue for matrix entries](../2026-12-13/the-distance-to-one-fixed-matrix-in-the-unshifted-binary-sum-graph.md)

At depth $j$ there are at most $T^{2^j}$ different evaluations in this lift. For each native output $z$, the integer norm of $2z-1$ is nonzero, because an algebraic integer cannot be $1/2$. If its reduction hits the target, $p$ divides that norm. At an embedding $\sigma$, the absolute value of a leaf is at most $n\max(1,|\sigma\alpha|)^{n-1}$. The bound $1+|u(1+v)|\le (1+|u|)(1+|v|)$ therefore gives
~~~math
       \log|N(2z-1)|\le n\log2+
             2^j\big(n\log(1+n)+(n-1)\log M(P)\big).
~~~
For $2^j\le n$ each norm accounts for $n^{O(1)}$ primes. Exclude all target hits from this enumeration whenever $(2^j+\gamma)\log T\le\log X-C\log n$. The total over bands, depths, candidates and outputs is $O(X/n^3)$ for a sufficiently large absolute $C$. This is $o(X/\log X)$, giving relative density one after summation over dyads.

At all remaining small marks either $2^h>n$, which already implies (2) in the slow regime, or $(2^h+\gamma)\log T>\log X-C\log n$. Since $\log T\le\log Y+1/n$, this yields $2^h\log Y\ge\log p-\gamma\log Y-O(\log n)$ in the latter case. It gives (2) and the lower comparison in (1). For $Y>X^{1/12}$ the lower comparison follows from $1+h\ge1$.

## The explicit gap that a uniform hitting time would prove

If either target has a uniform hitting time at most $J$ on a density-one prime set for all orders at least $n$, then every nontorsion algebraic unit satisfies

~~~math
                        M(\alpha)\ge 2^{1/2^J}.
~~~

Indeed fix a unit of degree $D$ with $H=\log M(\alpha)<2^{-J}\log2$. At all sufficiently large primes splitting its normal closure, each scalar reduction has order at least $n$. A smaller order $l$ would make $p$ divide the nonzero norm of $\alpha^l-1$, of size at most $2^D e^{lH}<p$. Likewise every native output $z$ of round $J$ has $0<|N(2z\pm1)|\le 2^D(1+n)^{D2^J}e^{2^J(n-1)H}<p$. Both targets are impossible at every such prime. These splitting primes have positive relative density by the Chebotarev density theorem and therefore meet any prescribed density-one set at arbitrarily large primes.

Conversely a positive uniform gap implies a bounded number of rounds for all the eligible multipliers here. In the small bands above, a retained mark lifts to a unit with at most $T$ native endpoints at width $n$. On a density-one prime set each eligible order $r$ has $\varphi(r)>n$. A root of unity of complex order $l$ reducing to this mark would have $r\mid l$ and degree $\varphi(l)\ge\varphi(r)>n$. Thus the lift is nontorsion. The native finite-width bound $\log T\ge n(1-e^{-2H})/2$ and the gap then force a positive uniform exponent for $Y$. The large bands already have such an exponent. The coverage estimate proves bounded depth. The order cutoff $r\ge n$ here uses the shifted-prime divisor estimate. The published finite-field reformulation uses a cutoff $\log p\log\log\log p$ for its ordinary binary sums and a power bound for the number of exceptional primes in Theorem 4(c). [Native finite-width bound](an-explicit-all-prime-bound-for-ordinary-binary-words.md#transfer-from-a-short-collision) · [Order cutoff on density-one primes](the-typical-binary-collision-exponent-at-every-exact-order.md#the-first-moment-within-one-order) · [Published quantifiers, Breuillard and Varjú](https://arxiv.org/pdf/1810.13363#page=3)

## Three possible depths at any fixed small-measure unit

Fix a nontorsion algebraic unit $\alpha$ with $0<H=\log M(\alpha)\le1/4$. At every sufficiently large prime admitting a scalar reduction $x$ of $\alpha$, with
$J=\lceil\log_2(\log2/H)\rceil$, one has
~~~math
                       J\le h\le d\le J+2.                              \tag{3}
~~~
For the lower bound, the preceding norm bound with the fixed degree in place of $n$ shows that $2^jH<\log2$ prevents any hit at depth $j$.

For the upper bound, let $s$ be the limiting native ordinary support rate per position in natural logarithms. The native support estimate gives $s/H\ge(1-e^{-2H})/(2H)>3/4$ in the stated interval. At fixed depth $i$ and width $m$ the native set produced by the iteration has size $\exp(2^i m s+o(m))$. Indeed all inputs and their translates by one have conjugate absolute values at most $\exp(O_{\alpha,i}(m))$. Each nonzero output $u(1+v)$ has at most $\exp(O_{\alpha,i}(m/\log(2m)))$ such representations. The ideal $(u)$ divides the output ideal, giving subexponentially many choices by the ordinary divisor bound on its norm in a fixed field. For each principal ideal the generating inputs differ by units with archimedean logarithms in a box of side $O_{\alpha,i}(m)$, giving polynomially many choices by the unit lattice. Nonzero $u$ determines $v$. At most twice the input set size in pairs produce zero. This proves the asserted rate by induction. [Native support bound and divisor argument](the-product-degree-for-eight-sums-of-products-of-ordinary-endpoints.md)

Take $i=J$. Choose $0<t<1$ so that $(3/4)\log2<2^Jts$ and $2^JtH<\log2$. Such $t$ exists by $2^J H\ge\log2$ and $s/H>3/4$. At width $m=\lfloor tn\rfloor$ the difference of distinct native outputs has nonzero norm at most $2^{\deg P}(1+m)^{2^J\deg P}e^{2^J(m-1)H}<p$ eventually, by the embedding bound. Reduction is therefore injective on that set. Its cardinality exceeds $p^{3/4+\epsilon_\alpha}$ for some fixed $\epsilon_\alpha>0$. Its image belongs to $A_J$ at full width, and the two-round incidence argument proves (3).

For Lehmer’s degree-ten Salem number $\tau$, the only possibilities in (3) narrow to **three or four rounds**, for both the one-target time and the full covering time. Here $4\log\tau<\log2$, while $4\log\tau>(3/4)\log2$. To see the strict inequalities without a decimal approximation, use $7/6<\tau<19/16$, $(19/16)^4<2$ and $(7/6)^{16}>8$. Hence depth two at full width injects under reduction, and its size is $\exp(4n\log\tau+o(n))>p^{3/4+\epsilon}$ because $s=H$ at this source. Two further rounds finish. [Salem support rate and rational bounds](the-product-degree-for-eight-sums-of-products-of-ordinary-endpoints.md#covering-by-eight-summands)
