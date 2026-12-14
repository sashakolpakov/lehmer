# Counting common refinements of binary sums at prime roots

For an odd prime $p$, put $n=\lceil\log_2p\rceil$ and $a=\lfloor\log_2 n\rfloor$. Choose a center $z\in\mathbb F_p^\times$ of order at least $n$. The words are the $2^a$ subsets of positions $0,\ldots,a-1$. Partition them by their ordinary sums at $y$, giving a partition $\Pi(y)$. For each $1\le j\le a$ coprime to $p-1$, let $y_j$ be the unique root of $y_j^j=z$. For any collection $J$ of these indices, two words are in the same block of $\Pi_J$ if their sums agree at every $y_j$ for $j\in J$. The empty collection gives one block.

Fix $0<u<1/2$. Let $C_u(p,z)$ count **distinct partitions** $\Pi_J$ with at most $\exp(ua)$ blocks. Coincident partitions count once, regardless of how many collections give them. For $u=(\log2)/4$ the cutoff is the integer comparison $`(\#\text{blocks})^4\le2^a`$.

Write $H_0$ for the infimum of logarithmic Mahler measures of nontorsion algebraic units. For a monic minimal polynomial $P$ of such a unit, write $s(P)=\lim_{b\to\infty}b^{-1}\log Y_b(P)$ for its ordinary binary support rate. Here $Y_b(P)$ counts the distinct remainders of binary words of length $b$ modulo $P$. Let $`s_*`$ be the infimum of these rates. There is an equivalence with a polynomial bound on a finite count:

* If $H_0>0$, put $K=\lfloor-\log(1-2u)/(2H_0)\rfloor$. At every sufficiently large prime and every eligible center, $C_u(p,z)\le\sum_{i=0}^K\binom ai$.
* Suppose that for some $B\ge0$, $C_u(p,z)=O(a^B)$ uniformly over all eligible centers on a density-one set of primes. Then $`H_0\ge s_*\ge u/(\lfloor B\rfloor+1)`$. More precisely, if $k\ge1$ and $k s(P)<u$, a positive proportion of primes in every sufficiently large dyad satisfy $C_u(p,z)\gg_{P,u,k}a^k$ at every residue root $z$ of $P$. Every such root is eligible at the retained primes.

There is a version that works at **every** sufficiently large prime with an eligible marked root of $P$, regardless of which root indices exist in the field. It reads the original word separately on the residue classes of its positions and gives the same $a^k$ lower bound. Both statements count partitions of the same ordinary binary words. [Degree-count criterion for products of substitutions](reading-the-degree-cutoff-from-a-determinant-count.md) · [Individual prime-root partitions](the-exact-binary-count-at-all-but-one-prime-root-of-a-residue.md)

## Passing from a joined reading to a product polynomial

For a monic integral polynomial $G$ with constant coefficient $\pm1$, let $Y_b(G)$ count the distinct remainders modulo $G$ of ordinary binary words of length $b$. Write $H(G)=\log M(G)$. The finite Gram estimate yields
```math
              \frac{\log Y_b(G)}b\ge \frac{1-e^{-2H(G)}}2.             \tag{1}
```
This holds for reducible $G$ and every $b\ge1$. Indeed the coefficient-shift Gram theorem bounds the rate below by $\psi(\sqrt{1-1/R_b(G)})$, where $\psi(t)=((1+t)\log(1+t)+(1-t)\log(1-t))/2$. The minimum coefficient norm of a monic multiple gives $R_b(G)\ge M(G)^2$ by Jensen's inequality. Since $`\psi'(t)=\mathop{\mathrm{arctanh}}t\ge t`$, (1) follows. The Gram theorem uses the integral power basis of $\mathbb Z[X]/G$, requiring no irreducibility. [Gram theorem and power-basis proof](how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md)

In a passing nonempty $J$, every individual reading has fewer than $2^a$ blocks. A colliding difference gives a signed monic polynomial of degree below $a$ and constant term $\pm1$ after trimming and changing sign. Choose an irreducible integral factor $P_j$ vanishing at $y_j$ modulo $p$. Its degree is below $a$ and $M(P_j)\le\sqrt a$ by Jensen and Parseval. Its roots are nontorsion: a cyclotomic factor of degree below $a$ has order at most $2a^2<n$ for large $p$, while the order of $y_j$ is at least that of $z$. For any nonzero signed difference $W$ of width $a$, if $P_j\nmid W$ its nonzero resultant satisfies
```math
       |\mathop{\mathrm{Res}}(P_j,W)|\le a^{\deg P_j}M(P_j)^{a-1}\lt p.
```
Thus $W(y_j)=0$ precisely when $P_j\mid W$. The full simultaneous partition is equality of remainders modulo $G_J$, the product of the **distinct** chosen $P_j$. This uses the individual resultants even when the degree of the product is large. By (1), $H(G_J)\le-\tfrac12\log(1-2u)$ whenever the partition passes. Each distinct factor contributes at least $H_0$. There are at most $a$ available indices, and retaining one index per distinct factor preserves the partition. This proves the upper bound, including the empty collection. [Lifting at the natural prime width](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

Both conclusions, including the separate-class version, extend to every $0<u<\log2$. Use the full lower bound $g(H)=\psi(\sqrt{1-e^{-2H}})$ in place of (1). This continuous function increases strictly from zero to $\log2$ as $H$ runs from zero to infinity. Throughout the proof the same comparison gives the finite bound $H(G)\le g^{-1}(u)$ for every passing partition. Thus one can replace $-\tfrac12\log(1-2u)$ by $g^{-1}(u)$ in every factor count; the lower conclusion $`s_*\ge u/(\lfloor B\rfloor+1)`$ is unchanged.

## Bounding the number of collections that can give the same partition

Fix $P$, put $d=\deg P$, $H=H(P)>0$, and take any integer $k\ge1$ with $ks(P)<u$. The limit defining $s(P)$ exists by subadditivity from word concatenation. Choose $\eta>0$ with $k(s(P)+\eta)<u$, and an integer $L\ge1$ such that $\log Y_b(P)\le(s(P)+\eta)b$ for every $b\ge L$. Use indices $j\le T=\lfloor a/(L+1)\rfloor$. The complete remainder modulo $P(X^j)$ is determined bijectively by the $j$ ordinary remainders at $P$ on the index classes modulo $j$: the powers $1,X,\ldots,X^{j-1}$ form a free basis over $\mathbb Z[X^j]$, and the bits on the classes are independent choices. Each class has length at least $L$. Consequently
```math
 Y_a(P(X^j))=\prod_{r=0}^{j-1}Y_{\lceil(a-r)/j\rceil}(P)
              \le e^{(s(P)+\eta)a}.                                  \tag{2}
```
The joint support of any $k$ such readings is bounded by the product of the individual supports, so it has fewer than $e^{ua}$ blocks.

For different $j$ the polynomials $P(X^j)$ are squarefree and pairwise coprime. Indeed the house, or maximum conjugate modulus, of any common root would have two different positive powers equal to the house of a root of $P$. The latter exceeds one. Every substitution has logarithmic measure $H$. Suppose a pool of $R$ such indices realizes their exact native remainder partitions at the prime. If several $k$-element sets of indices give one partition, let $U$ be their union. The common refinement over $U$ is still that same partition: all the equivalence relations being intersected contain it, and any constituent $k$-set already gives it. Its block count is $Y_a(\prod_{j\in U}P(X^j))$, with no upper bound on the degree of this product required. By (1),
```math
                |U|H\le-\tfrac12\log(1-2u),\qquad
                K_P=\left\lfloor\frac{-\log(1-2u)}{2H}\right\rfloor .
```
Thus a partition comes from at most $\binom{K_P}k$ of the $k$-element sets. Whenever $R\ge k$, the construction itself gives $K_P\ge k$, and the number of distinct passing partitions is at least
```math
                          \binom Rk\big/\binom{K_P}k.                  \tag{3}
```
This multiplicity bound distinguishes the actual finite partitions even when many potential readings are available.

For completeness $s(P)\le H$. Record all real conjugates of a binary sum and the real and imaginary parts at one root of each complex pair. At a conjugate $\alpha$ each real coordinate lies in an interval of length at most $2b\max(1,|\alpha|^{b-1})$. Subdivide into intervals of length $1/2$, using at most $5b\max(1,|\alpha|^{b-1})$ per coordinate. Two sums in the same box have difference of modulus less than one at every conjugate. A nonzero difference would have nonzero integral norm of magnitude less than one. Thus $Y_b(P)\le(5b)^d e^{(b-1)H}$, proving the inequality in the limit.

## Realizing a positive fraction of the indices at genuine scalar roots

Write $K'=\mathbb Q(\alpha)$ at a root of $P$. The class of $\alpha$ in the free unit group modulo torsion is nonzero. Let $m_0$ be the gcd of its coordinates in a basis. For **every** $j\ge1$ coprime to $m_0$, $P(X^j)$ is irreducible. Indeed a root $\beta^j=\alpha$ generates an extension of $K'$ of degree $e\le j$, and $N_{K'(\beta)/K'}(\beta)^j=\alpha^e$ gives $j\mid em_0$. Hence $e=j$ and the degree over $\mathbb Q$ is $jd$.

At any sufficiently large prime with $P(z)=0$ and $z$ eligible, take every $j\le T$ coprime to $m_0(p-1)$. A signed difference $W$ of width $a$ not divisible by $P(X^j)$ has nonzero resultant of magnitude at most $a^{dj}e^{(a-1)H}<p$ uniformly in this range, as $dj=O_P(a)$ and $\log p\gg2^a$. Hence $W(y_j)=0$ exactly when $P(X^j)\mid W$. Formula (3) holds at each such prime with its actual number $R$ of eligible indices.

In a dyad $X<p\le2X$ take a common cutoff $T=\lfloor a(X)/(L+1)\rfloor$ with $a(X)=\lfloor\log_2\lceil\log_2X\rceil\rfloor$, so $T\asymp_{P,u,k}a$. A positive proportion of primes split completely in the fixed splitting field of $P$, by Chebotarev. Write $\delta>0$ for this splitting density. Outside finitely many discriminant primes the residue roots there are simple. Among all dyadic primes only $O_P(\log X)$ can have a residue root of order below $\lceil\log_2(2X)\rceil$: they divide the product of the nonzero $`\mathop{\mathrm{Res}}(P,X^i-1)`$ through that index, whose logarithmic magnitude is $O_P((\log X)^2)$, and each such prime contributes at least $\log X$. [Chebotarev for a fixed splitting field](quadratically-many-slow-multipliers-at-the-natural-prime-width.md#splitting-simultaneously-for-all-the-powers)

Fix a large integer $Q$ and start with those $j\le T$ coprime to $m_0$ and to all primes up to $Q$. There are $B_Q T+O_{P,Q}(1)$ of them, where $B_Q=\prod_{q\mid m_0\ \mathrm{or}\ q\le Q}(1-1/q)$ with the product over primes. Mertens' prime product theorem gives $B_Q\gg_P1/\log Q$. A prime $q>Q$ dividing $p-1$ can remove at most $T/q$ indices. For $Q<q\le T$, Brun–Titchmarsh bounds the number of dyadic primes $p\equiv1\pmod q$ by $O(X/((q-1)\log X))$. The sum of the numbers lost across the dyad is at most
```math
            O\!\left(\frac{TX}{\log X}\sum_{q>Q}\frac1{q(q-1)}\right)
                    =O\!\left(\frac{TX}{Q\log X}\right).
```
Hence all but $O(X/(Q B_Q\log X))$ primes lose fewer than $B_Q T/4$ indices. Choose the fixed $Q$ so large that the implied fraction of primes is less than $\delta/2$, and then take $X$ large. A positive proportion split, have all roots eligible, and have $R\ge B_QT/2\gg_{P,u,k}a$. Now (3) gives the asserted $a^k$ lower bound. Taking $k=\lfloor B\rfloor+1$ rules out $ks(P)<u$ on the hypothesis of the polynomial upper bound, since a density-one set cannot discard this positive fraction of a dyad. [Brun–Titchmarsh inequality](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem) · [Mertens' product theorem](https://mathworld.wolfram.com/MertensTheorem.html)

## Every marked prime by reading the residue classes separately

For each $1\le j\le a$ and word $W(X)=\sum_{i<a}e_iX^i$, write
```math
                  W(X)=\sum_{r=0}^{j-1}X^r W_r(X^j).
```
The new reading at $j$ records all ordinary sums $W_r(z)$ in $\mathbb F_p$. Count distinct common refinements with at most $e^{ua}$ blocks as before, and call their number $C_{u,\rm lanes}(p,z)$. At any eligible residue root of the fixed $P$ above, for all sufficiently large $p$ every signed $W_r$ of width at most $a$ satisfies $W_r(z)=0$ exactly when $P\mid W_r$, by the same individual resultant bound. Divisibility in every class is equivalent to $P(X^j)\mid W$, by monic division in the free basis $1,X,\ldots,X^{j-1}$ over $\mathbb Z[X^j]$. This proof works for every $j$, including reducible substitutions. Taking all integers through $T$ as the pool in (3) yields
```math
 C_{u,\rm lanes}(p,z)\gg_{P,u,k}a^k
```
at **every** such marked prime. In each dyad only the $O_P(\log X)$ small-order primes and finitely many discriminant primes need be excluded from the primes with a scalar root.

Conversely, a passing nonempty selection of these readings forces an ordinary signed collision at $z$: a nonzero colliding difference has some nonzero $W_r$, and all $W_r(z)$ vanish. Lift this ordinary collision at $z$ to a nontorsion irreducible $P$ using the preceding natural-width argument. Then every class and every index has exactly the divisibilities just proved. Distinct substitutions are coprime, so (1) implies $|J|H(P)\le-\tfrac12\log(1-2u)$. This gives the very same polynomial upper bound when $H_0>0$.

The separate-class reading itself fits in one copy of the cyclic group. For each $p,z$, choose the smallest nonnegative $b\in\mathbb F_p$, in the usual residue representatives, such that for every $j\le a$ the single scalar $\sum_{r<j}b^rW_r(z)$ vanishes for a signed difference precisely when all $W_r(z)$ vanish. Such a $b$ exists for all sufficiently large $p$. Each nonzero vector forbids at most $j-1$ roots of a nonzero polynomial in $b$, and there are fewer than $a^2 3^a<p$ forbidden choices altogether. Thus ordinary scalar subset sums with weights $b^{i\bmod j}z^{\lfloor i/j\rfloor}$ realize the partitions exactly. The genuine-root test in the first theorem uses the geometric weights $y_j^i$. [Encoding several readings in one prime cycle](../../research/lehmer-mahler-measure/encoding-several-power-sums-in-one-prime-cycle-at-optimal-width.md)

## An exact join at one prime

Take $p=2^{520}+4075$, whose primality is verified by PARI/GP with `isprime(2^520+4075)`. Here $n=521$, $a=9$. Let $z$ be the indicated root of $P=X^2-X-1$, and let $y$ be its unique cube root. There are $143$ blocks at $z$, $343$ at $y$, and $511$ in the common refinement. Indeed $P(X)P(X^3)=X^8-X^7-X^6-X^5+X^4+X^3-X^2+X+1$ is itself a full-width signed difference. Its positive and negative supports are the unique pair identified jointly. The following computation also compares the actual partition at $y$ with the three-class reading at $z$.

```python
from itertools import product

p = 2**520 + 4075
n = (p - 1).bit_length()
a = n.bit_length() - 1
s = pow(5, (p + 1) // 4, p)
z = (1 + s) * pow(2, -1, p) % p
y = pow(z, pow(3, -1, p - 1), p)
assert s*s % p == 5 and pow(y, 3, p) == z and (n, a) == (521, 9)
assert all(pow(z, j, p) != 1 for j in range(1, n))

words = list(product(range(2), repeat=a))

def reading(root):
    return [sum(e * pow(root, i, p) for i, e in enumerate(w)) % p
            for w in words]

def partition(values):
    ids = {}
    return [ids.setdefault(v, len(ids)) for v in values]

first, third = reading(z), reading(y)
lanes = [tuple(sum(w[i] * pow(z, i // 3, p) for i in range(r, a, 3)) % p
               for r in range(3)) for w in words]
assert partition(third) == partition(lanes)
assert (len(set(first)), len(set(third)), len(set(zip(first, third)))) == (143, 343, 511)
```

The polynomial bound on these counts for all centers on a density-one set of primes is open. The counts and the comparisons of their partitions are finite at each specified prime.
