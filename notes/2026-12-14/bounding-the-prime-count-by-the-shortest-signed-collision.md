# Bounding the prime count by the shortest signed collision

Fix $1<T\le6/5$. At a prime $p$ put $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2n\rfloor$. For each $x$ of order at least $n$, form the subset sums $S_a(x)$ of $1,x,\ldots,x^{a-1}$. If two subsets have the same sum, let $q+2$ be the least size of their symmetric difference. Count $x$ when $|qS_a(x)|<T^a$, where $qS_a$ is the sum of $q$ copies of $S_a$. At every sufficiently large prime the number of such multipliers is at most
```math
       \exp\!\left(O_T\!\left(\frac{a}{(\log a)^2}\right)\right).
```
Among multipliers whose lifted polynomial has at most $r$ roots outside the unit disk, the bound improves to $\exp(O_{T,r}(\sqrt a))$ for each fixed $r$. Both bounds also apply to the count $C_T(p)$ that requires collisions mixing the exponent classes at every prime stride. The estimates grow with $a$. [Definition of the mixed-class count and its prime mean](factorial-moments-of-binary-sums-that-mix-exponent-classes.md)

## Splitting at the observed collision weight

At each counted multiplier a unique monic irreducible polynomial $P$ divides a trimmed signed collision and vanishes at $x$ modulo $p$. Its degree $d$ is below $a$, and it defines a nontorsion unit $\alpha$. The partition of the $q$-digit words at $x$ equals their partition at $\alpha$, and the sharp alphabet bound gives $M(P)<T$. The first $d$ powers of $\alpha$ are rationally independent, so $(q+1)^d\le |qS_a(x)|<T^a$. Each possible $P$ accounts for at most $d$ field roots. [Exact lifting and alphabet bound](a-19-position-test-for-the-high-degree-mahler-count.md#what-one-prime-certifies)

If $q\le a^{1/3}$, there are at most $\sum_{j\le a^{1/3}+2}\binom aj2^j$ possible signed collisions, and each has at most $a$ field roots. Their total contribution is $\exp(O(a^{1/3}\log a))$. If $q>a^{1/3}$, the independent digits give $d<3a\log T/\log a$. The number of monic irreducible polynomials of measure at most $T$ through degree $D$ is $\exp(O_T(D/\log(2D)))$. Taking $D=\lfloor3a\log T/\log a\rfloor$ and multiplying by $D$ proves the first estimate. With at most $r$ exterior roots the polynomial count is $\exp(O_{T,r}(\sqrt{D\log(2D)}))$, giving the second estimate by the same split. [Bounded-measure polynomial count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md) · [Count with boundedly many exterior roots](../2026-12-11/counting-bounded-mahler-polynomials-after-setting-aside-the-largest-conjugates.md)

## An exact five-term prime mean

The house $\rho(P)$ is the largest modulus of a root of $P$. Let $C_{T,5}(p)$ denote the mixed-class count restricted to $q=3$ and $\rho(P)\ge9/8$. Write $L,S$ for the signed degree-10 and degree-18 Salem polynomials with positive exterior roots in the degree census, and $\lambda=M(L)$. Then, for every sufficiently large prime,
```math
 C_{T,5}(p)=
 \begin{cases}
  0,&1\lt T\le\lambda,
  \\ \#\{x\in\mathbb F_p:L(x)L(-x)=0\},&\lambda\lt T\le6/5.
 \end{cases}
```
Its dyadic prime mean tends to zero and two, respectively. The same formula holds before imposing the mixed-class condition.

Indeed, Smyth's nonreciprocal bound implies that $P$ is reciprocal. Normalize a shortest signed collision $W$ to be monic with nonzero constant term and degree $N$. Evaluating at an exterior root of modulus $\rho=\rho(P)$, the two highest terms together have modulus at least $\rho^N(1-\rho^{-1})$. If $D$ is the distance from the highest site to the third highest, the three remaining terms have total modulus at most $3\rho^{N-D}$. The reversed word also vanishes at this root by reciprocity of $P$. For five sites the two end distances sum to $N$, giving
```math
                 N\le\frac{2\log(3\rho/(\rho-1))}{\log\rho}.            \tag{1}
```
The right side decreases with $\rho$. Since $(9/8)^{28}>27$, we have $d\le N<56$. The catalogue through stable degree 55 gives $P=B(X^h)$ with $B$ one of $L(X),L(-X),S(X),S(-X)$. If $h\ge2$, its house is at most $\sqrt{6/5}<9/8$. Thus only the four original polynomials can occur even in the count without a stride screen. [Smyth's bound](https://doi.org/10.1112/blms/3.2.169) · [Complete catalogue and verification](the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

Both positive exterior roots exceed $7/6$, so $(7/6)^{20}>21$ in (1) gives $N<40$. No five-term word through degree 39 is divisible by $S$, as checked below. Reflection gives the same conclusion for $S(-X)$. Conversely the following two identities supply the indicated signed words:
```math
 \begin{aligned}
 (X^2-X+1)L(X)&=X^{12}-X^7-X^6-X^5+1,
 \\ (X+1)S(X)&=X^{19}-X^{15}-X^{13}-X^6-X^4+1.
 \end{aligned}
```
Neither source has a signed multiple with at most four terms. At a nontorsion unit-circle conjugate, two terms cannot cancel. Three unit complex numbers adding to zero form an equilateral triple, so their ratios are roots of unity. Four summing to zero occur in opposite pairs: their first and third elementary symmetric functions vanish since the third is the product of the four numbers times the conjugate of the first. Their monic polynomial is therefore even. In each case a ratio of two distinct signed powers would be a root of unity. This proves that $L$ has minimum weight five and $S$ has minimum weight six among **all** signed multiples, with arbitrary complementary factors. [The two displayed short multiples in McKee and Smyth, Table 4](https://arxiv.org/pdf/2605.19013#page=19)

Every power of a Salem root has the original degree, since the unique exterior conjugate cannot share its power with another conjugate and Galois transitivity makes all fibers the same size. Reflection preserves this property. Each fixed power-stable source of measure below $T$ passes all the mixed-class conditions at every scalar reduction for all sufficiently large primes. The lifted partitions guarantee the same minimum weights there once the displayed words fit. Thus the degree-18 sources have $q=4$ whenever $M(S)<T$ and contribute nothing to $C_{T,5}$. The strict size comparison excludes sources with $M(P)\ge T$. Each of $L(X)$ and $L(-X)$ contributes one to the limiting prime mean by Chebotarev and the transitive fixed-point formula. [Eventual survival and prime averaging](factorial-moments-of-binary-sums-that-mix-exponent-classes.md#the-unweighted-prime-mean)

For a reproducible exclusion it suffices to evaluate at 7: divisibility in $\mathbb Z[X]$ would imply divisibility of the two integer values. The code tests all trimmed words with positive leading coefficient, including nonreciprocal words.
```python
from itertools import combinations, product

assert 9**28 > 27 * 8**28 and 7**20 > 21 * 6**20
S = [1, -1, 1, -1, 0, 0, -1, 1, -1, 1, -1, 1, -1, 0, 0, -1, 1, -1, 1]
modulus = sum(c * 7**i for i, c in enumerate(S))
assert modulus == 1424256341841593
powers = [pow(7, i, modulus) for i in range(40)]
tested = 0
for degree in range(4, 40):
    for sites in combinations(range(1, degree), 3):
        terms = [powers[i] for i in sites]
        for s0, s1, s2, s3 in product((-1, 1), repeat=4):
            value = powers[degree] + s0 + s1*terms[0] + s2*terms[1] + s3*terms[2]
            assert value % modulus
            tested += 1
assert tested == 1316016
```

Even without the house condition there is a linear bound in the number $r$ of exterior conjugates. Put $H=\log M(P)$ and $Q=\sum_{P(z)=0}(\log^+|z|)^2$. Use the end with $D\ge N/2$. Integrating the Jensen bound for the positive logarithms of the host roots gives $Q\le4H\log(2e\sqrt3/H)/D$; this integration works for every $H>0$ in the present range. Cauchy–Schwarz gives $H^2\le rQ$, and the five-term factor bound gives $H>1/520$. Hence
```math
             r\ \ge\ \frac{HN}{8\log(2e\sqrt3/H)}>\frac{N}{40000}.
```
For the last inequality use $2e\sqrt3\cdot520<6240<e^9$ and $8\cdot520\cdot9<40000$. In particular the host degree is below $40000r$ and the lift degree is at most the host degree. The five-term prime mean is bounded on every family with $r=o(d)$, even when $r$ grows with $d$, since such a family can contribute only bounded degrees. For a Salem source one can instead put $\log\rho=H>1/520$ in (1), giving $N<1040\log(1563)$ by $1/(1-e^{-s})\le1+1/s$. [Integrated Jensen estimate (3) and the five-term factor bound](how-wide-a-six-term-return-must-be-for-a-small-mahler-factor.md)
