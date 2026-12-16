# Cosets of signed shifts of cyclic powers

For a prime $p$ put $n=\lceil\log_2p\rceil$, take $x\in\mathbb F_p^\times$ of order $r\ge n$, and put $H=\langle x\rangle$. Write $Y$ for the number of distinct sums of subsets of $1,x,\ldots,x^{n-1}$ and $s_{\rm nr}$ for the nonreciprocal binary exponent in base two, with $0.40361289\le s_{\rm nr}<0.405686$.

On a set of primes of relative density one, at all sufficiently large primes, fix any two different signed indices $(i,\epsilon),(j,\eta)$ with $i,j\ge1$ and $\epsilon,\eta\in\{1,-1\}$. Require $1+\epsilon x^i$ and $1+\eta x^j$ nonzero. Put

~~~math
 w=\frac{1+\epsilon x^i}{1+\eta x^j},\qquad
 L=|\langle x,w\rangle|=r\operatorname{ord}_{\mathbb F_p^\times/H}(wH).
~~~

There is an absolute $A>0$ for which the following implication holds simultaneously in all these choices:

~~~math
 ij(1+i+j)L^{3/2}\le
       p\exp\!\left(-A\frac{\log p}{\log\log p}\right)
               \quad\Longrightarrow\quad Y\ge2^{s_{\rm nr}n}.             \tag{1}
~~~

In particular, if $r\le p^\rho$ and $3\rho/2+3\lambda<1$, **two different signed shifts at spacings $i,j\le p^\lambda$ in any one coset of $H$** give that lower bound. This includes opposite signs at the same spacing. The previous subgroup-membership test allowed each individual shift to be compared with the identity. Here the two shifts can both avoid $H$, and their common coset may be chosen after seeing the field values. For example, at $r\le p^{3/5}$ one such collision with $i,j\le p^{0.033}$ suffices. [Individual shift test](long-dilations-of-differences-of-symmetric-binary-blocks.md#all-lags-at-orders-below-the-two-thirds-power)

Several coincidences in different cosets also give a test at orders closer to $p$. Fix $m\ge1$ and $\rho<(m+1)/(m+2)$. On a density-one set of primes, if $r\le p^\rho$, compare the cosets of $1,1+x,\ldots,1+x^K$ for any $m\le K\le n-1$ with $2K<r$. If they occupy at most $K+1-m$ cosets, then for an absolute $c>0$,

~~~math
             \frac{\log Y}{n}\ge c\left(
                 \frac{\log\log(5+K)}{\log(3+K)}\right)^3 .            \tag{3}
~~~

For example, at $r\le p^{0.9}$ nine lost cosets among any fixed prefix give a uniform positive exponent, whether the coincidences are in one coset or scattered among nine pairs.

The individual hit cannot be forced for every generator in the range above the square root. At every prime and every $\sqrt p\le r\le p^{2/3}$ dividing $p-1$, the fraction of generators having even one $1\pm x^k\in H$ at $1\le k\le K$ is

~~~math
                 \ll K r^{-1/3+o(1)}.                                  \tag{2}
~~~

In particular it is at most $p^{-1/24+o(1)}$ throughout $K\le p^{1/2}r^{-3/4}$, the full power range of the individual test. The uniform positive growth problem remains open for the avoiding generators.

## Native independence of a ratio of any two signed binomials

Let $\alpha$ be a nontorsion algebraic unit with $|S_n(\alpha)|<2^{s_{\rm nr}n}$ and let $\gamma^2=\alpha$, where $S_m$ denotes the binary subset-sum set at width $m$. Sorting the even and odd indices gives $|S_{2n}(\gamma)|\le|S_n(\alpha)|^2$. Thus $\gamma$ is reciprocal, since any nonreciprocal unit has at least $2^{s_{\rm nr}2n}$ sums at that width. Also $M(\gamma)<3/2$. Indeed the finite native atom estimate at measure $3/2$ gives more than $(4/3)^{2n}$ distinct sums, and $2^{s_{\rm nr}}\le\theta<4/3$, where $\theta^3=1+\theta$. [Nonreciprocal exponent](../2026-12-13/when-an-arithmetic-expression-separates-a-power-from-its-inverse.md) · [Measure and finite native atom estimate](../2026-12-11/the-plastic-lower-bound-at-every-signed-two-site-multiplicative-relation.md#reduction-to-a-signed-trinomial-in-the-remaining-case)

The automorphism $\sigma(\gamma)=\gamma^{-1}$ fixes no nonreal root of unity in $\mathbb Q(\gamma)$. Here is the field criterion used for this conclusion. If such a root $\zeta$ were fixed, take $E=\mathbb Q(\zeta)$ and the monic minimal polynomial $P$ of $\gamma$ over $E$. The cyclotomic coefficient bound gives $M(\gamma)>3/2$ unless the constant coefficient $c$ is torsion and $P=cT^{\deg P}\overline P(1/T)$. In the remaining alternative both $P$ and $\overline P$ vanish at $\gamma^{-1}$, the former because $\sigma$ fixes $E$. They are monic and irreducible over $E$, hence equal. This puts $P$ over the real subfield $E^+$ despite $[\mathbb Q(\gamma):E^+]=2\deg P$ and $\mathbb Q(\gamma)=E^+(\gamma)$. [Coefficient bound, including constants](../2026-12-11/the-plastic-lower-bound-at-every-signed-two-site-multiplicative-relation.md#a-coefficient-bound-over-a-cyclotomic-subfield)

Put $B_i^\epsilon=\gamma^{-i}+\epsilon\gamma^i$, so $\sigma(B_i^\epsilon)=\epsilon B_i^\epsilon$. None of these elements vanishes. Suppose $\alpha$ and $(1+\epsilon\alpha^i)/(1+\eta\alpha^j)$ are multiplicatively dependent. After centering, this is a relation $\gamma^a(B_i^\epsilon/B_j^\eta)^b=1$ with integers $a,b$ and $b\ne0$. Divide by its image under $\sigma$: $\gamma^{2a}$ is a sign, forcing $a=0$. Thus $z=B_i^\epsilon/B_j^\eta$ is a root of unity.

When the signs agree, $z$ is fixed, so $z=\pm1$. The equation $u+u^{-1}=v+v^{-1}$ gives $u=v$ or $uv=1$, and $u-u^{-1}=v-v^{-1}$ gives $u=v$ or $uv=-1$. Apply these identities with $u=\gamma^i$ and $v=\pm\gamma^j$. Since $\gamma$ is nontorsion and the indices are positive, only equal signed indices are possible. When the signs differ, $\sigma(z)=-z$ and $z^2$, being fixed torsion, is $\pm1$. The case $z^2=1$ would make $z=\pm1$, contrary to $\sigma(z)=-z$. The case $z^2=-1$ gives

~~~math
    \gamma^{2i}+\gamma^{-2i}+\gamma^{2j}+\gamma^{-2j}=0.
~~~

This factors as $(\gamma^{2i}+\gamma^{2j})(1+\gamma^{-2i-2j})=0$, again impossible. This proves independence, with arbitrary spacings and both signs.

## Passing from group size to a binary growth bound

On a prime dyad $X<p<2X$, the square-root catalogue and the binary stopping argument at threshold $2^{s_{\rm nr}n}$ give a nontorsion native source with exactly $Y$ binary endpoints at every surviving mark with $Y<2^{s_{\rm nr}n}$. There are $\exp(O(\log X/\log\log X))$ possible sources of degree at most $n$ and uniformly bounded logarithmic Mahler measure. [Source, exceptions and partition comparison](long-dilations-of-differences-of-symmetric-binary-blocks.md#source-and-size-of-a-difference-set)

In a subgroup of size $L$, the products $x^a w^b$ with $0\le a,b\le\lceil\sqrt L\rceil$ cannot all be distinct. Subtract the two pairs of exponents to get a nonzero relation vector of sup norm at most $\lceil\sqrt L\rceil$. Native independence shows that after clearing the binomial and monomial denominators this gives a nonzero algebraic integer. Its norm is divisible by the reducing prime. The defining polynomial has degree $O((1+i+j)\sqrt L)$ and log coefficient one-norm $O(\sqrt L)$. Consequently the log norm is $O((n+i+j)\sqrt L)$.

Sort $i,j,L$ into dyadic bins of upper ends $I,J,U$. There are $O(IJ)$ ordered pairs of indices and $O(U)$ integer relation vectors to test. For each admissible bin the log cost of the tests per source is $O(n IJ(1+I+J)U^{3/2})$. A dyadic bin meeting the cost threshold in (1) has its upper-end cost within an absolute factor of the threshold. The at most $O((\log X)^3)$ bins, the factor $n$ and the catalogue are absorbed by the exponential saving when $A$ is sufficiently large. The exceptional log weight is $o(X)$, proving (1).

## Counting independent coset coincidences in a prefix

Use a graph on the $K+1$ labels of (3). Within each occupied coset join its labels by a tree. The number of edges is $K+1$ minus the number of occupied cosets, hence one may select $m$ edges. Write $A_0=1$ and $A_i=1+\alpha^i$ at the native source. Orient the selected edges arbitrarily; their ratios $A_i/A_j$ all reduce to elements of $H$.

Take $Y<2^{s_{\rm nr}n}$ or the conclusion already holds after making $c$ smaller. The source is reciprocal with bounded measure and exactly $Y$ native endpoints. If its degree $d$ is sufficiently large compared with $K^4\log(2K)$, then $\alpha,A_1,\ldots,A_K$ are multiplicatively independent. Thus $\alpha$ and the $m$ selected edge ratios are independent: the incidence columns of a forest are independent, also after deleting the row of the anchor zero. This follows by cancelling the coefficient at a leaf other than the anchor and continuing. In the other case, $d\ll K^4\log(2K)$ and Dobrowolski's bound gives $\log M(\alpha)\gg(\log\log(5+K)/\log(3+K))^3$, including bounded degrees by finiteness. This gives (3), since the first term in the native atom estimate above gives $(\log Y)/n\ge(1-M(\alpha)^{-2})/2$. [Independence of the full prefix at large degree and the degree-dependent lower bound](../2026-12-11/short-multiplicative-relations-between-two-bit-sums-force-ordinary-binary-growth.md#multiplicative-independence-at-bounded-mahler-measure)

In the independent case the products of the $m+1$ generators with exponents between zero and $\lceil r^{1/(m+1)}\rceil$ cannot all be distinct modulo $p$. At the source a nonzero relation vector gives a nonzero algebraic integer after clearing denominators. On the prime dyad its log norm is $O_m(n^2 X^{\rho/(m+1)})$, by expanding the binomials, and there are $O_m(X^\rho)$ vectors to test. The choices of indices and oriented edges number at most $O_m(n^{2m+1})$, uniformly over $K\le n-1$. Summing across the catalogue gives exceptional log weight $X^{\rho(1+1/(m+1))+o(1)}=o(X)$. This eliminates the independent case at the retained primes and proves (3).

## How many generators can satisfy the individual test?

Enlarge $H$ to $G=\langle H,-1\rangle$, of order at most $2r<p^{3/4}$ for sufficiently large $p$. The shifted-subgroup estimate gives $|G\cap(G-1)|+|G\cap(G+1)|\ll r^{2/3}$. Both signs in the individual test require $x^k$ to lie in this union. The power map on the cyclic group $H$ has fibers of size at most $\gcd(k,r)$. Thus the number of marked generators is at most a constant times $r^{2/3}\sum_{k\le K}\gcd(k,r)\le r^{2/3}K\tau(r)$ up to the same constant. For the last inequality sum $\sum_{d\mid\gcd(k,r)}\varphi(d)$ first over $k$ and use $\varphi(d)/d\le1$. Divide by $\varphi(r)=r^{1-o(1)}$ to get (2). Substituting $K\le p^{1/2}r^{-3/4}$ gives $p^{1/2}r^{-13/12+o(1)}\le p^{-1/24+o(1)}$. [Shifted-subgroup bound](https://msp.org/cnt/2019/8-1/moscow-v8-n1-s.pdf#page=32)

The indicated orders occur at a positive proportion of primes. More precisely, fix $1/2<a<b<2/3$. Choose constants $1-b<c<d<1-a$. On $X<p<2X$, sum the prime-counting form of Bombieri–Vinogradov over prime moduli $X^c<\ell<X^d$ with residue class one. Since $d<1/2$, the total is $(\log(d/c)+o(1))X/\log X$, by the sum of reciprocal primes. Each prime $p$ occurs at most $O_c(1)$ times, and each such $p$ has the divisor $r=(p-1)/\ell$ strictly between $p^a$ and $p^b$ for all large $X$. Thus even a density-one prime restriction cannot make the individual shifted hit universal over the generators in any such order interval. [Bombieri–Vinogradov theorem](https://warwick.ac.uk/fac/sci/maths/people/staff/harper/elementarymethodsnotes2.pdf#page=11)
