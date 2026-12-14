# Recovering the degree-weighted Mahler count from one prime cycle

Fix a rational $1<T\le6/5$. There is a nonnegative statistic $W_T(p)$ of one prime field whose dyadic prime mean converges, with infinity allowed, to
```math
          \Sigma_T=\sum_P\deg P.                                         \tag{1}
```
Here $P$ ranges over the distinct monic irreducible integer polynomials of nontorsion units with $M(P)<T$, degree greater than 55, and no root-of-unity ratio between distinct conjugates. Equivalently, every positive power of a root has degree $\deg P$. These are the high-degree inputs counted by the degree-weighted Abel limit. Smyth's bound makes them reciprocal, and their coefficients are bounded by $T\binom di$ at index $i$ in degree $d$. Both signs of the argument count. [Degree-weighted Abel limit](reading-the-degree-cutoff-from-a-determinant-count.md) · [Degree list and signed templates through 55](the-rational-degree-series-at-bounded-stable-degree.md)

An explicit upper bound $K$ for the lower limit of these means, even along one unbounded sequence of dyads after deleting a set of primes of relative density zero, gives a **last degree to check**. Each exceptional $P(X)$ comes with a distinct $P(-X)$ of the same even degree. Equality would force a torsion ratio of $-1$. Thus every residual degree satisfies $2d\le K$, and it suffices to check through $\max(55,2\lfloor K/4\rfloor)$. In particular a strict upper bound below 112 excludes every residual input at that $T$. The argument requires no rate of convergence. No finite bound for the unrestricted mean is proved here.

## The statistic in the finite field

Put $n=\lceil\log_2p\rceil$ and $a=\lfloor\log_2n\rfloor$. Start with the multipliers counted by $E_T(p)$ in the 19-position test. Namely, $x$ has order at least $n$ and an ordinary binary collision at width $a$. Write $q+2$ for the minimum number of nonzero coefficients in a signed difference giving such a collision. Require $|qS_a(x)|<T^a$, where $S_a$ denotes the ordinary subset sums. Also require all 19-position subset sums to be distinct at each $x^j$, $1\le j\le\lfloor(a-1)/10\rfloor$. [Exact definition and lifting proof](a-19-position-test-for-the-high-degree-mahler-count.md)

At each such $x$ take a monic polynomial $A$ of **least degree** with $A(x)=0$ and coefficients represented by integers of magnitude at most $3^a$. A trimmed signed collision is a candidate of degree below $a$. For a tie use the least coefficient tuple in lexicographic order. Put $d=\deg A$. In $\mathbb F_p$ form the characteristic polynomial $F_m$ of the $`m`$th power of the companion matrix of $A$, for $1\le m\le2a^4$. Keep $x$ when every $F_m$ is squarefree. The statistic $W_T(p)$ is the sum of $d$ over the kept multipliers. Only the large primes affect (1); set the statistic to zero when $a<3$.

To verify the test, a multiplier in $E_T(p)$ has a unique irreducible unit polynomial $P$ from its binary collisions, of degree below $a$ and measure strictly below $T$. This follows from the sharp $q$-digit alphabet bound at the minimal signed collision, with every equality transferred by an integer resultant. The stride screen selects precisely the stable degrees greater than 55 among the retained marks. Every coefficient of $P$ has magnitude at most $2^a T<3^a$ for large $a$. Any bounded candidate $A$ of degree at most $\deg P$ with $P\nmid A$ would have nonzero resultant divisible by $p$, but
```math
            |\mathop{\mathrm{Res}}(P,A)|\le ((a+1)3^a)^{\deg P}T^a\lt p
```
for all sufficiently large $p$, since $\log p\gg2^a$. Thus the least degree is $\deg P$ and its unique monic candidate is $P$ itself.

The characteristic polynomial in characteristic zero has roots $\alpha_1^m,\ldots,\alpha_d^m$ for the conjugates of a root of $P$. It reduces to the computed $F_m$. Whenever it has distinct roots, its nonzero integral discriminant satisfies
```math
           |\mathop{\mathrm{disc}} F_m^{\rm char\,0}|
           \le d^d M(P)^{2m(d-1)}\lt p
```
uniformly in the tested range, by Hadamard on the Vandermonde matrix. The logarithm of the upper bound is $O(a^5)$. Repeated roots in characteristic zero always give a zero discriminant after reduction. Finally, a quotient of two conjugates has degree at most $d^2$. If that quotient is a root of unity, its order is at most $2d^4$ by $\varphi(b)\ge\sqrt{b/2}$. Hence the squarefreeness tests select exactly the inputs of (1). This last filter removes irreducible substitutions that can otherwise give many marks for the same source.

## Averaging the scalar roots

Fix one $P$ in (1). Since $M(P)<2$, a fixed nonzero signed word $U$ vanishes at its root $\alpha$. Indeed binary sums at width $b$ have cardinality at most $(5b)^d M(P)^{b-1}<2^b$ for sufficiently large $b$, by boxing conjugates and using the integral norm. Put $`q_0=\|U\|_1-2`$. At every residue root $x$, this word gives $q\le q_0$ once the width contains it. The same box argument bounds $|qS_a(x)|$ above by $(5q_0a)^d M(P)^{a-1}<T^a$ for all sufficiently large $a$. No positive power of $\alpha$ has a signed relation on 19 sites, by the degree condition. For $j\le a$, the nonzero norm of such a putative relation has magnitude at most $19^dT^{18j}<p$, so the finite 19-position test passes too. [Box estimates and transfer through the stride screen](a-19-position-test-for-the-high-degree-mahler-count.md#how-a-single-exception-forces-linearly-many-multipliers)

Every scalar root of such a $P$ is eligible at all sufficiently large primes. Indeed an order $h<n$ gives a nonzero integer divisible by $p$ of magnitude
```math
       |\mathop{\mathrm{Res}}(P,X^h-1)|\le 2^d T^h
                     \le 2^a p^{\log_2T}\lt p
```
as soon as $d<a$ and $p$ is sufficiently large. Thus the additive tests count **all** its scalar roots eventually.

Write $r_p(P)$ for the number of distinct scalar roots of $P$ in $\mathbb F_p$. Its dyadic prime mean tends to one: away from the discriminant it counts the fixed points of Frobenius, Chebotarev gives the distribution of the conjugacy classes, and Burnside's lemma gives one fixed point on average for a transitive action. This remains true after deleting a fixed set of primes of density zero because $r_p(P)\le d$. [Frobenius and the fixed-point mean](../../research/lehmer-mahler-measure/counting-multiplicatively-unrelated-exceptions-in-a-prime-cycle.md#roots-visible-at-a-prime)

If the list in (1) is finite, then at every sufficiently large prime $`W_T(p)=\sum_P d\,r_p(P)`$. The different root sets are disjoint away from the finitely many pairwise resultants, and the finite-field filter precludes other contributions. If the list is infinite, every finite subcollection gives the same inequality with $\ge$ at every sufficiently large prime. Taking its dyadic mean and then increasing the finite subcollection proves (1), also after the stated deletions. For comparison, the same weighted statistic restricted to *power-stable ordinary degree at most 55*, with the 19-position rejection removed, has mean exactly $56$ at $T=6/5$. The four polynomials are the two signs each of degrees 10 and 18. [Complete bounded-degree calculation](the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

## Recording only the largest degree

Let $Z_T(p)$ be the largest surviving degree, with value zero if every multiplier is rejected. Each fixed polynomial $P$ in (1), of degree $d$ and height $H=\log M(P)$, forces the single bit $Z_T(p)\ge d$ to occur with lower dyadic prime density at least
```math
     \liminf_{X\to\infty}\Pr_{X\lt p\le2X}(Z_T(p)\ge d)
       \ \ge\ \frac1{2+H^2(\log(3d^2))^{26}/(4\cdot10^{-42})}.          \tag{2}
```
The probability is uniform on the primes in the dyad. Removing a fixed set of relative prime density zero gives the same inequality.

To prove (2), let $R$ count the conjugates of a root $\alpha$ fixed by a uniformly sampled element of its Galois closure group. Burnside's lemma gives $\mathbb E R=1$, while $\mathbb E R^2$ counts the orbits of the stabilizer of $\alpha$ on the conjugates. Two singleton orbits are $\alpha$ and $\alpha^{-1}$. Every other conjugate $\beta$ is multiplicatively independent of $\alpha$. Indeed, a dependence would give exponents of equal absolute magnitude by equality of their positive absolute logarithmic heights. Then $\beta/\alpha$ or $\beta/\alpha^{-1}$ would be a root of unity, contradicting power stability.

For such a $\beta$ in an orbit of size $s$, the field of the pair has degree $ds$. Pontreau's two-coordinate height bound gives
```math
             (H/d)^2\ge\frac{4\cdot10^{-42}}{ds(\log(3ds))^{26}}.
```
Thus each remaining orbit has size at least $4\cdot10^{-42}d/(H^2(\log(3d^2))^{26})$. Counting these orbits bounds $\mathbb E R^2$ by the denominator in (2). Cauchy–Schwarz gives $\Pr(R>0)\ge1/\mathbb E R^2$. Chebotarev and the eventual survival of every scalar root of this fixed $P$ give (2). [Pontreau, Corollary I.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=3) · [Related root-incidence estimates](../2026-12-09/which-smaller-fields-control-the-prime-incidence-of-small-units.md)

Put $\ell(z)=\log(3\max(1,z)^2)$ and $C_T=2+(\log T)^2/(4\cdot10^{-42})$. If the lower limit of the dyadic means of $\ell(Z_T(p))^{27}$ is bounded above by a finite $K$, then every degree in (1) satisfies
```math
 K\ \ge\ \frac{\ell(d)^{27}}{2+H^2\ell(d)^{26}/(4\cdot10^{-42})}
   \ \ge\ \frac{\ell(d)}{C_T},
 \qquad d\le 3^{-1/2}\exp(C_TK/2).
```
The same cutoff holds along any prescribed unbounded sequence of dyads and after the stated deletions. Conversely a finite catalogue bounds $Z_T(p)$ for every sufficiently large prime. Thus even for a statistic recording just one degree per prime, boundedness of this logarithmic moment is equivalent to finiteness of the catalogue.

## Computing the sum without scanning the field

There is a deterministic algorithm polynomial in the bit length of $p$ for fixed rational $T$. Enumerate the at most $3^a$ signed differences, trim the ends, and factor the monic results over the rationals. Record the minimum signed weight at each irreducible factor, and deduplicate. These enumerations are polynomial in $n$, since $3^a\le n^{\log_2 3}$. Distinct factors in the list have degrees below $a$, measures at most $\sqrt a$, and pairwise resultants at most $2^{a^2}a^a<p$ for large $p$. Their scalar roots are disjoint. At a scalar root of such a factor, all $q$-digit equalities agree with characteristic zero for $q\le a$, by the same signed-word lifting estimate with coefficient bound $a$. [Polynomial-time factorization over the rationals](https://doi.org/10.1007/BF01457454) · [The digit-resultant bound](a-19-position-test-for-the-high-degree-mahler-count.md#what-one-prime-certifies)

Discard degrees at most 55 and cyclotomic factors. For each remaining $P$, compute its observed $q$ from the stored minimum. Form the consecutive $q$-digit sums in $\mathbb Z[X]/P$, stopping as soon as their number reaches $T^a$; adjoining a position includes every earlier sum. The cap $\lceil T^a\rceil$ is polynomial in $n$, and the coefficients of the reduced words have polynomial bit length by monic division. For a passing $P$, the sharp alphabet bound gives $M(P)<T$. Perform the companion-matrix tests over $\mathbb F_p$ and discard any failure. The surviving degrees and the norm estimates above imply both eligibility and the 19-position condition. Finally add $d\deg\gcd(P,X^p-X)$, using modular powering to calculate the gcd. All steps have polynomial bit complexity, and no polynomial over $\mathbb F_p$ needs to be split. The argument applies above an absolute threshold; direct finite-field enumeration handles the smaller primes.
