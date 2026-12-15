# Ordinary subset-sum growth through orders above the square root

Let $n=\lceil\log_2p\rceil$ and let $K_n(p,x)$ count the distinct sums of subsets of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. For **every** nonnegative function $\eta(p)\to0$, there is a set of primes of natural density one on which

~~~math
 K_n(p,x)\ge e^{n/16}
 \qquad\text{for every }x\text{ with }n\le\mathop{\mathrm{ord}}_p(x)\le p^{1/2+\eta(p)}.
~~~

The density-one set can depend on $\eta$. At the explicit endpoint $\sqrt p\exp(A\log p/\log\log p)$ with fixed $A\ge0$, the proportion of primes in $(X,2X]$ admitting even one exception is

~~~math
 O_A\!\left((\log\log X)^{-\theta}(\log\log\log X)^{-3/2}\right),
 \qquad \theta=1-\frac{1+\log\log 2}{\log 2}>0 .
~~~

The exceptional primes up to any fixed smaller order $p^\sigma$ with $0<\sigma<1/2$ number at most $X^{2\sigma+o(1)}$ in the same interval. In particular for every prescribed order cutoff $p^{o(1)}$ their number is $X^{o(1)}$, at this same growth exponent. These conclusions combine the ordinary subset-sum determinant at rate $1/16$ with the shifted-prime divisor estimate. [All-prime determinant and polynomial catalogue](the-ordinary-subset-sum-determinant-at-a-reducing-prime.md#an-exponential-count-outside-a-short-list-at-every-prime) · [Order intervals and complementary divisors](../../research/lehmer-mahler-measure/the-density-of-slow-multipliers-at-orders-near-the-square-root.md#orders-on-either-side-of-the-square-root)

## A single list for the entire interval of primes

Put $Q=\log X$ and $L=\log Q$. At every sufficiently large prime, a multiplier of order at least $n$ with $K_n(p,x)<e^{n/16}$ satisfies $P(x)=0\pmod p$ for a monic irreducible nontorsion integer polynomial $P$ of degree below $n$ and log Mahler measure below $7/25$. Taking the full list of such polynomials up to degree $\lceil\log_2(2X)\rceil$ covers the entire dyad. Its size is at most $\exp(C_0 Q/L)$ for an absolute $C_0$. [Bounded-measure polynomial census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

For any listed $P$ and positive integer $k$, the resultant with $T^k-1$ is a nonzero integer, since $P$ has no root of unity. Bounding each factor $|\alpha^k-1|$ by $2\max(1,|\alpha|)^k$ gives

~~~math
 \log|\mathop{\mathrm{Res}}(P,T^k-1)|\le (\deg P)\log2 + k\log M(P)\ll Q+k.
~~~

An exceptional prime carrying an order $q\le Y$ divides the product of these resultants over the full list and $1\le k\le Y$. Thus at most $O(\exp(C_0Q/L)(YQ+Y^2)/Q)$ such primes occur. Taking $Y=(2X)^\sigma$ gives the stated smaller-order estimate. For $Y=\sqrt X\exp(-C Q/L)$ with a fixed $C>C_0+1$, the prime number theorem gives an exceptional proportion $O(\exp(-Q/L))$.

The same bound counts all exceptional pairs $(p,x)$ of order at most $Y$, even with weight $`\lfloor Y/\mathop{\mathrm{ord}}_p(x)\rfloor`$. Indeed, multiplication by $T^k-1$ on $\mathbb Z[T]/(P)$ has determinant $`\mathop{\mathrm{Res}}(P,T^k-1)`$. Modulo $p$ its cokernel surjects by evaluation onto one copy of $\mathbb F_p$ for each distinct common root. Smith normal form therefore bounds the number of these roots by the $p$-adic valuation of the resultant. Each exceptional pair supplies a common root for every multiple of its order through $Y$.

## Removing the remaining narrow interval of divisors

Write $E=\sup_{X<p\le 2X}\eta(p)$, $z=\sqrt{2X}$ and

~~~math
 y=\tfrac14\sqrt X\exp(-C Q/L-E\log(2X)).
~~~

If $Y<q\le p^{1/2+\eta(p)}$, then both $q$ and $(p-1)/q$ exceed $y$ for large $X$. Their minimum is a divisor of $p-1$ at most $z$. Thus one interval $(y,z]$ suffices for all such orders. Since $E=o(1)$, we have $100\le y\le\sqrt{2X}$ and $2y\le z\le y^2$ for large $X$.

Ford's Theorem 6 at shift $-1$ bounds the number of shifted primes up to $2X$ with a divisor in $(y,z]$ by $O(H(2X,y,z)/\log X)$, since $z\ge y+(\log y)^{2/3}$. Here $H$ counts ordinary integers with such a divisor. His Theorem 1(v) bounds $H(2X,y,z)/(2X)$ by $O(u^\theta/(\log(2/u))^{3/2})$, where $u=\log(z/y)/\log y$. Both constants are uniform in these endpoints. We have $u\ll 1/L+E=o(1)$, giving a vanishing proportion. For $\eta(p)=A/\log\log p$ we have $u\ll_A 1/L$, giving the claimed rate. Dyadic relative proportions tending to zero imply natural relative density zero by summation. [Ford, Theorem 6](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf#page=12) · [Ford, Theorem 1(v)](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf#page=5)

## Deleting positions and varying the bit probabilities

The same estimates for the exceptional primes hold for a stronger simultaneous assertion. Put $w=\lfloor(25/14)\log p\rfloor$. Consider any geometric progression $a,ay,\ldots,ay^{m-1}$ with $a,y\ne0$, $m\le w$, and distinct sites. Suppose $`\mathop{\mathrm{ord}}_p(y)\le p^{1/2+\eta(p)}`$. On a set of primes of density one, **every subset of $k$ sites from every such progression has at least $e^{k/16}$ different subset sums**. The natural width $\lceil\log_2p\rceil$ is covered for large primes. Arbitrary starting exponents and strides are allowed as long as the resulting progression meets these conditions.

Indeed, write $`q=\mathop{\mathrm{ord}}_p(y)`$. For $2\le q<w$, the full-orbit relation lattice has minimum normalized log determinant $\min(\mu(C_q),(\log p)/q)>7/25$, where $\mu(C_q)>7/25$ is the proved cyclotomic minimum. Order one gives at most one site and satisfies the assertion directly. For $q\ge w$, work on the first $w$ positions. If their minimum normalized log determinant is less than $7/25$, choose $t$ strictly between the two. A minimizing sublattice for the normalized determinant makes $J_{e^t}<wt\le(\log p)/2$. The common-factor theorem supplies a marked polynomial of degree below $w$ and log measure below $t$. A cyclotomic factor would force the optimizing lattice, padded with zeros up to its conductor (at least $q$), to have normalized log determinant above $7/25$, whereas its objective is strictly below $wt$. All remaining factors belong to a list of size $\exp(O(Q/L))$ for the entire prime interval because $w=O(Q)$. The preceding resultant and divisor estimates apply to that list with the same orders of error. At each surviving progression, scaling by $a$ preserves relations, and extension by zero sends the relation lattice of any selected sites isometrically into the original one. The Gaussian bound at $7/25$ therefore gives the asserted count simultaneously for all subsets. [Common-factor theorem](when-the-optimal-prime-determinant-has-a-common-polynomial-factor.md) · [Full-orbit determinant](the-exact-minimum-determinant-of-cyclotomic-relations.md) · [Binary estimate at every width](ordinary-subset-counts-from-the-minimum-determinant-of-relations.md)

This also controls the largest probability of an individual sum. Give site $i$ an independent bit $\epsilon_i$ with arbitrary probability $v_i$ of being one. At every surviving progression, write $g_i=ay^{i-1}$. Then

~~~math
 \max_z\Pr\!\left(\sum_{i=1}^{m}\epsilon_i g_i=z\right)
 \le \prod_{i=1}^{m}\left(1-2(1-2^{-1/90})\min(v_i,1-v_i)\right).
~~~

To see this, in any $k>0$ sites choose the lexicographically first binary representative for each sum. Every set of coordinates shattered by these representatives has distinct subset sums. If two patterns there had the same sum, a representative realizing the larger pattern could replace it by the smaller. If the largest shattered set has size $r\le k/90$, the Sauer–Shelah bound gives at most $\sum_{i\le r}\binom{k}{i}\le\exp(k h(1/90))$ representatives, where $h(u)=-u\log u-(1-u)\log(1-u)$. The binomial sum bound follows from the binomial theorem with parameter $1/90$. Since $h(1/90)<(1+\log90)/90<1/16$, this contradicts the subset count. Conditioning on all bits outside the shattered set therefore bounds each atom for fair bits by $2^{-k/90}$. Finally realize each biased bit as a fair bit with probability $2\min(v_i,1-v_i)$ and as its more probable value otherwise, using independent choices. Conditional on the chosen fair sites, apply the fair bound there. Averaging gives the product, including the case of no fair sites. [Sauer–Shelah bound for binary representatives](../../research/lehmer-mahler-measure/which-graph-measures-growth-of-binary-sums-in-a-prime-cycle.md)

## Which orders remain for a positive gap

For any prescribed $\eta(p)\ge0$ tending to zero, it now suffices to show that for some fixed $0<c\le1/16$, on a density-one set of primes, every multiplier in

~~~math
              p^{1/2+\eta(p)}<\mathop{\mathrm{ord}}_p(x)\le (p-1)/2
~~~

satisfies $K_n(p,x)\ge e^{cn}$. This would imply $M(\alpha)\ge e^c$ for every nontorsion algebraic unit $\alpha$.

Indeed, if $\log M(\alpha)<c$, the ordinary embedding-box bound gives $K_n(\alpha)\le C_\alpha n^{\deg\alpha}M(\alpha)^n<e^{cn}$ for all sufficiently large $n$. Completely split primes in the splitting field of the minimal polynomial of a square root of $\alpha$ have positive dyadic relative density by Chebotarev. Away from finitely many primes they supply a square $x$ reducing $\alpha$, so $K_n(p,x)\le K_n(\alpha)$ and its order divides $(p-1)/2$. The primes where such a reduction has order below $n$ have density zero by the same resultant product through $\lceil\log_2(2X)\rceil$. The theorem above then puts its order above $p^{1/2+\eta(p)}$ on a positive proportion in every large dyad, contradicting the proposed upper-order statement. The bound on this remaining interval is open. [Embedding-box bound and reduction](https://arxiv.org/pdf/1810.13363#page=4)

## A fixed power gain for each algebraic source

There is an absolute $a>0$ such that every fixed nontorsion algebraic unit $\alpha$ of degree $d$ has square reductions of order greater than $p^{1/2+b_d}$ on a set of primes of lower dyadic relative density at least $1/(4d)$, where

~~~math
      b_d=a\,d^{-1/\theta}(\log(2d))^{3/(2\theta)} .
~~~

Take $a$ sufficiently small throughout so $b_d\le1/16$. The assertion concerns a fixed degree-dependent exponent. In particular, a fixed unit with $M(\alpha)<e^c$ gives counterexamples to the ordinary $e^{cn}$ subset-sum bound at orders in $(p^{1/2+b_d},(p-1)/2]$ on at least this proportion of primes.

To see the density of square reductions, take a square root $\beta$ of $\alpha$. The Galois action on the $m\le2d$ conjugates of $\beta$ is transitive, so the mean fixed-point count is one. The proportion of group elements with at least one fixed point is therefore at least $1/m$. Chebotarev applied in this fixed splitting field gives the same lower bound for the limiting dyadic proportion of primes with a scalar reduction of $\beta$. Its square reduces $\alpha$. [Chebotarev and linear factors](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf#page=3)

For the minimal polynomial of $\alpha$ alone, the resultant product through $Y=\sqrt X\exp(-\sqrt{\log X})$ excludes proportion $o_\alpha(1)$ of primes. For fixed $0<b\le1/16$, any order between $Y$ and $p^{1/2+b}$ gives a divisor in $(y,z]$ as above upon taking $y=\tfrac14\sqrt X\exp(-\sqrt{\log X}-b\log(2X))$. Now $u\to b/(1/2-b)$, so Ford bounds the upper dyadic relative proportion by $C b^\theta/(\log(2/b))^{3/2}$ for an absolute $C$. With the displayed $b_d$, we have $\log(2/b_d)\gg\log(2d)$ uniformly after decreasing $a$. Thus the last upper bound is at most $1/(4d)$ by choosing $a$ absolutely small. Subtracting from $1/(2d)$ proves the assertion.
