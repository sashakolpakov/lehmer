# High-order prime multipliers with many disjoint positive zero sums

Fix $K>1$ and $0<\eta<1/2$. There are arbitrarily large widths $n$, with parameters $b\to\infty$, $t=b^2$ and $q/t^2\to\infty$, for which $X^{1-o(1)}$ primes in $X=2^{n-1}<p<2X$ have the following property. Some $x\in\mathbb F_p^\times$ of order greater than $p^\eta$ satisfies both assertions on the original sites $0,\ldots,n-1$.

* Every residue has at most $K^t$ representations as a sum of exactly $t$ distinct powers of $x$.
* There are $q$ pairwise disjoint $b$-element sets of sites on each of which the sum of all the powers is zero.

Consequently at least $q$ sites must be erased if the empty subset is to be the only representation of zero on every surviving $b$-site set. On the other hand, erasing exactly one specified site per packet suffices to make every $t$-subset sum distinct. Here $q/n\to0$. This separates an erasure estimate polynomial in $t$ from a loss of positive density. The prime count is on the constructed dyads and gives no positive lower relative density across all primes. [The local weighted subset test and the role of the empty word](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md)

## A nontorsion unit with disjoint positive relations

Take $d\to\infty$ through odd multiples of three. Among the monic primitive polynomials of degree $d$ over $\mathbb F_2$ choose one with at least $d/3$ nonzero coefficients. Indeed, their number is $\varphi(2^d-1)/d=2^{d-o(d)}$, by counting generators of the multiplicative group and taking Frobenius orbits. The elementary estimate $\varphi(m)\ge m^{1-o(1)}$ follows by bounding $\ell/(\ell-1)\le\ell^\epsilon$ for sufficiently large primes $\ell$. The number of binary polynomials with at most $d/3$ ones has exponential rate strictly below $\ln 2$ by the binomial entropy bound.

Lift the coefficients to $0,1$ in $F\in\mathbb Z[T]$ and write $b$ for the number of ones. Its constant and leading coefficients are one. Fix $0<c<\ln K$, put $q=7^{\lfloor cb/\ln7\rfloor}$, and set $n=(d+1)q$. The polynomial $F(T^q)$ is irreducible. To see this in characteristic two, write $N=2^d-1$ and take a root $z$ of the chosen primitive polynomial. Its order is $N$ and $7\mid N$. Any $q$-th root $v$ of $z$ has order $qN$, since raising to $q$ only reduces the 7-part and $7\mid N$. The order of $2$ modulo $N$ is $d$. For any $k\ge1$, the lifting-the-exponent identity gives
```math
             v_7(2^{dk}-1)=v_7(2^d-1)+v_7(k).
```
Hence the order of $2$ modulo $qN$ is exactly $dq$. The Frobenius orbit of $v$ already has degree $dq=\deg F(T^q)$, proving irreducibility over both fields. A root $\alpha$ of $F(T^q)$ is a nontorsion algebraic unit, since its degree is odd and greater than one and every nonreal root of unity has even degree.

A polynomial $W$ of degree less than $n$ vanishes at $\alpha$ precisely when it equals $F(T^q)B(T)$ with $\deg B<q$, including the zero polynomial. The coefficient on site $r+jq$, $0\le r<q$ and $0\le j\le d$, is then $B_r F_j$. In particular the $b$ sites with $F_j=1$ in each column $r$ form a zero sum. Differences between binary words can change a column only by toggling all these $b$ bits from zero to one or all from one to zero. Every other bit is fixed. Within a fiber, partially occupied packets are frozen, and exactly a fixed number $s\le t/b=b$ of the remaining packets are full at cardinality $t$. Thus every $t$-subset fiber has size at most
```math
      \max_{0\le s\le b}\binom qs=\binom qb
          \le (eq/b)^b=\exp((c+o(1))b^2)\lt K^t .
```
The equality of the maximum holds for large $b$. Since $q=\exp(cb+O(1))$, it exceeds every fixed power of $t$. Removing any one supported site from each packet forces $B_r=0$ in each column for every difference of surviving words.

## Prime ideals in the prescribed dyad

Choose a real root $v$ of $F$, which exists because $d$ is odd. Put $J=\mathbb Q(v)\subset\mathbb R$ and $E=J(\zeta_7)$. The extension $E/J$ is Galois and abelian of degree at most six. Complex conjugation $\tau$ fixes $J$ and sends $\zeta_7$ to its inverse. We use its singleton conjugacy class. A degree-one prime ideal of $J$ with this Frobenius gives a rational prime $p\equiv-1\pmod7$ and a root $y=v\bmod\mathfrak p$ of $F$ in $\mathbb F_p$.

Write $D_E$ for the absolute field discriminant and $m=[E:\mathbb Q]$. Then $m\le6d$ and $\ln D_E=O(d\ln d)$. Indeed $M(F)\le b$ from the unit-circle bound on $F$. The product of the derivative bounds $|F'(z)|\le d^2\max(1,|z|)^{d-1}$ over its roots gives $`\ln |\mathop{\mathrm{disc}} F|=O(d\ln d)`$, and the field discriminant of $J$ divides this integer. For the relative power basis of $\zeta_7$ over $J$, each conjugate of its discriminant is bounded in absolute value by $2^{30}$ using the differences of at most six roots of unity. The relative field discriminant divides that of the power basis. The tower formula gives the claim.

Use the unconditional Chebotarev estimate (1-2) and the exceptional-zero bound (1-4) in Thorner and Zaman. Here $\ln X\asymp n$ and $\ln\ln X=cb+O(\ln b)$, so $\ln X\gg (\ln D_E)^2/m+m(\ln m)^2$. The error at each dyadic endpoint $u=X,2X$ is $O(X\exp(-c_1\sqrt{\ln X/m}))$ for an absolute $c_1>0$. If an exceptional zero $\gamma$ occurs, the cited bound gives $1-\gamma\ge\exp(-O(d\ln d))$. Even for the adverse sign, the difference of main terms on the dyad is bounded below, up to an absolute constant, by
```math
 \int_X^{2X}\frac{1-u^{\gamma-1}}{\ln u}\,du
  \gg \frac X{\ln X}\min\{1,(1-\gamma)\ln X\}
  \gg \frac X{\ln X}\exp(-O(d\ln d)).
```
With the other sign, or with no exceptional zero, the usual dyadic logarithmic integral is already a lower bound. The factor $1/[E:J]$ is at least $1/6$. The dyadic lower bound dominates both endpoint errors since $\sqrt{\ln X/m}=\exp(\Omega(b))$. At most $O(d\sqrt X)$ prime ideals of residue degree at least two have norm at most $2X$, and each rational prime accounts for at most $d$ degree-one ideals. Thus this produces $X^{1-o(1)}$ distinct rational primes in the required dyad. [Thorner and Zaman, *A unified and improved Chebotarev density theorem*, equations (1-2) and (1-4)](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf#page=2)

## Keeping the layer partition at high order

For the primes just obtained, raising to $q$ permutes $\mathbb F_p^\times$ because $7\nmid p-1$. Write $x^q=y$; then $F(x^q)=0$ and $x,y$ have the same multiplicative order. Delete primes dividing
```math
             \prod_{i\le(2X)^\eta}|\mathop{\mathrm{Res}}(F,T^i-1)|.
```
All factors are nonzero because $F$ is irreducible of odd degree greater than one. Each is at most $2^dM(F)^i$. The total number of prime divisors is at most $X^{2\eta+o(1)}$, leaving $X^{1-o(1)}$ primes because $2\eta<1$. At every remaining prime the marked order exceeds $p^\eta$.

For each nonzero ternary difference $W$ of two $t$-subsets, discard prime divisors of $`\mathop{\mathrm{Res}}(F(T^q),W)`$ when the resultant is nonzero. There are at most $\binom nt^2=\exp(O(t\ln n))=\exp(O(b^3))=X^{o(1)}$ such words. The logarithm of each nonzero absolute resultant is at most $dq\ln(2t)+n\ln b$, by multiplying over roots and using $M(F(T^q))=M(F)$. Thus these extra deletions cost only $X^{o(1)}$ primes. Every equality at weight $t$ now lifts to the native unit, and every native equality reduces. All $q$ positive packets reduce to zero as well. This proves the two assertions and the erasure bounds at the prime-field width $n=\lceil\log_2 p\rceil$.

## A finite example

Take $F(T)=T^3+T+1$, $q=7$, $n=28$, $t=9$, $p=134217803$ and $x=49782249$. Here $x$ has order $p-1$ and $x^7=35191324\bmod p$. Each of the seven translates of the packet $`\{0,7,21\}`$ by $0\le r<7$ sums to zero. The 6,906,900 nine-site words attain 5,973,846 residues. The residue zero attains the maximum fiber size of 35. The following exact enumeration uses about 134 MB for the counters.

```python
from itertools import combinations
from math import isqrt

p, x = 134217803, 49782249
factors = (2, 59, 1137439)
for a in (p, *factors):
    assert all(a % j for j in range(2, isqrt(a) + 1))
assert 2 * 59 * 1137439 == p - 1
assert all(pow(x, (p - 1) // a, p) != 1 for a in factors)
powers = [pow(x, i, p) for i in range(28)]
assert all((powers[r] + powers[r + 7] + powers[r + 21]) % p == 0
           for r in range(7))
counts = bytearray(p)
for subset in combinations(powers, 9):
    counts[sum(subset) % p] += 1
assert p - counts.count(0) == 5973846
assert counts[0] == max(counts) == 35
```
