# Which divisor sets can occur at the original binary width?

Every integer $g\ge2$ occurs as follows. At physical spans $5g+\lfloor g/2\rfloor\le B<6g$, there is a nontorsion algebraic unit for which the **exact exponent gcds** of six-term signed relations are all the proper divisors of $g$. The same statement holds if we require three plus signs and three minus signs, or if we allow repetitions in equal sums of three powers. The six-term witnesses at the proper divisors use six distinct sites. At the omitted divisor even the triple sums with repetitions are all distinct.

At the original prime width $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$, a positive proportion of primes in every sufficiently large dyad have eligible multipliers realizing such a set of size

```math
 \exp\!\left((\ln 2+o(1))\frac{\ln a}{\ln\ln a}\right).
```

The ordinary binary subset sums at these multipliers can be counted exactly. Their exponential rate is at least $(\ln 56)/6$. Thus an unbounded number of gcds can occur in an instance with a positive binary rate.

## One unit for every list of proper divisors

Take $P(T)=T^5-T-1$, let $\beta>1$ be its real root, and let $\alpha=\beta^{1/g}>0$. The polynomial $P$ is irreducible modulo three. Indeed $T^{243}\equiv T\pmod{(3,P)}$ and $P$ has no root in $\mathbb F_3$. The degrees of the irreducible factors of $T^{243}-T$ divide five.

Write $M$ for Mahler measure. Jensen's inequality gives $`M(P)\le\|P\|_2=\sqrt3`$. If $\beta=\gamma^q$ in $K=\mathbb Q(\beta)$ for a prime $q$, then $\gamma$ is an algebraic unit and $\mathbb Q(\gamma)=K$. The equality of fields gives $M(\gamma)^q=M(P)$. Its minimal polynomial is nonreciprocal because an irreducible reciprocal polynomial of odd degree greater than one has a root at $1$ or $-1$. Smyth's lower bound for $M(\gamma)$ is the real root of $T^3-T-1$, which exceeds $3^{1/4}$. This contradicts $M(\gamma)\le3^{1/4}$. At the real embedding with $\beta>0$, the other possible obstruction $\beta\in-4K^4$ is also excluded. Capelli's binomial criterion now makes $T^g-\beta$ irreducible over $K$. In particular $P(T^g)$ is the minimal polynomial of $\alpha$, with degree $5g$ and measure $M(P)$. [Smyth's nonreciprocal lower bound](https://doi.org/10.1112/blms/3.2.169) · [Capelli's criterion, Theorem 1.1](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/9B22D4A35CB8C35FCE9EBB8BEEF4A38F/S0004972717000648a.pdf#page=2)

Use the positions $0,\ldots,B$, where $5g+\lfloor g/2\rfloor\le B<6g$. For a nonzero difference polynomial take the gcd of all differences between occupied exponents, after collecting equal exponents. A collision at stride $j$ uses only positions that are multiples of $j$. Shifting all exponents by their minimum preserves a collision and puts its support on multiples of its gcd.

Write a relation of degree at most $B$ as $V(T)=\sum_{r=0}^{g-1}T^r V_r(T^g)$. The basis $1,\alpha,\ldots,\alpha^{g-1}$ over $K$ shows that every $V_r(\beta)=0$. Each row has degree at most five, so every nonzero row equals $c_rP$ for a nonzero integer $c_r$. In particular it uses exactly the three positions $r,r+g,r+5g$. Any exponent gcd therefore divides $g$.

A signed relation on exactly six distinct sites must use two rows. A difference of distinct three-term multisets must also use at least two rows because $V(1)=0$ and $P(1)=-1$. Two occupied rows give a pair of exponents differing by a nonmultiple of $g$. In either test the exponent gcd is consequently a proper divisor of $g$.

Conversely, if $j\mid g$ and $j<g$, put $h=g/j\ge2$ and $z=\alpha^j$. The witness is

```math
 (1-z)(1+z^h-z^{5h})=0.
```

Its positive sites in stride coordinates are $0,h,5h+1$ and its negative sites are $1,h+1,5h$. They are six distinct sites of physical span $5g+j\le B$. The exponents include $0$ and $j$ in the original list, so their gcd is exactly $j$. This proves the exact gcd statement. The strides admitting a collision also form precisely the proper divisors of $g$, since every such stride divides the exponent gcd of its witness. The displayed relation contains two vanishing trinomials with opposite coefficient sums.

## The ordinary binary count

Write $a=B+1$ and $r=a-5g$, so $0<r\le g$. There are $r$ rows of length six and $g-r$ of length five. All $32$ binary words of length five are distinct at $\beta$ by its degree. In length six any difference vanishing at $\beta$ must be $P$ or $-P$. The relation $1+\beta=\beta^5$ identifies exactly eight disjoint pairs of words, one for each assignment at positions $2,3,4$. This leaves $56$ distinct endpoints. The basis over $K$ makes the row endpoints independent, which gives the exact count

```math
 |S_a(\alpha)|=32^{g-r}56^r
              =2^a(7/8)^r
              \ge 56^{a/6}.
```

## Many gcds on primes at the prescribed width

Use the dyad $2^{n-1}<p<2^n$, set $a=\lfloor\log_2n\rfloor$, and put $B=a-1$. The following choices of $g$ depend only on $a$. Put $L=\ln a$ and multiply successive primes from $[L,3L]$, starting at the smallest. Stop just before the next multiplication would put the product above $a/L^3$. By the prime number theorem the product of all primes in the interval is $\exp((2+o(1))L)$, so the stopping rule gives $a/(3L^4)<u\le a/L^3$ for the retained product $u$. Take another prime $\ell$ in $(a/(5.8u),a/(5.7u))$, which exists for all large $a$ by the prime number theorem. This prime exceeds $3L$. The squarefree integer $g=u\ell$ satisfies $5.7g<a<5.8g$. In particular $B$ is in the required range. Since the primes in $u$ have logarithms $\ln L+O(1)$ and $\ln u=\ln a-O(\ln L)$, the number of distinct prime factors is

```math
 \omega(g)=(1+o(1))\frac{\ln a}{\ln\ln a}.
```

In the fixed Galois splitting field $E$ of $P$, the prime ideal theorem gives a proportion $\delta+o(1)$ of completely split primes in each dyad, where $\delta=1/[E:\mathbb Q]$. Indeed the prime ideals of residue degree at least two up to norm $X$ lie over rational primes at most $\sqrt X$, while each unramified degree-one prime lies above a completely split rational prime. For each $q\mid g$ the proportion of all dyadic primes with $p\equiv1\pmod q$ is $O(1/(q-1))$ by Brun–Titchmarsh, uniformly since $q=O(L^4)$ and $2^{n-1}$ is the interval length. Summing costs $O(\omega(g)/L)=o(1)$. Thus at least $\delta-o(1)$ of all dyadic primes split and satisfy $\gcd(g,p-1)=1$. Every root $y$ of $P$ at such a prime has a unique $`g`$th root $x\in\mathbb F_p^\times$. [Chebotarev density theorem](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf#page=6) · [Brun–Titchmarsh theorem](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)

The evaluation map $\mathbb Z[\alpha]\to\mathbb F_p$ taking $\alpha$ to $x$ exists because $P(x^g)=0$. If $V(x)=0$ but $V(\alpha)\ne0$, its nonzero integer norm is a multiple of $p$. For each polynomial $V$ used in a six-term or multiset test, its coefficient length is at most six. For a binary difference the length is at most $a$. Therefore for all these tests together

```math
 |N(V(\alpha))|\le\max(6,a)^{5g} (\sqrt3)^B\lt p
```

for all large $n$, since the logarithm on the left is $O(a\ln a)$ and $\ln p>(n-1)\ln2$. This proves that every tested equality, including the full binary partition, is identical at $x$ and $\alpha$. Also $\alpha$ is nontorsion and $|N(\alpha^s-1)|\le 2^{5g}(\sqrt3)^n<p$ for $1\le s<n$ and all large $n$. Hence $`\mathop{\mathrm{ord}}_p(x)\ge n`$. The exact set of exponent gcds at this original multiplier has $2^{\omega(g)}-1$ members, including the $\omega(g)$ pairwise incomparable maximal elements $g/q$ for primes $q\mid g$.

## A finite arithmetic check

For $g=6$ take $B=33$, $p=439$ and $x=2$. The order of $x$ is $73$ and $x^{30}=1+x^6$ modulo $p$. The six-site witnesses at strides $1,2,3$ give common residues $195,325,146$. At stride six the six powers are $1,64,145,61,392,65$. Their $56$ multiset triples all give distinct residues, and none of the $64$ assignments of signs to all six powers has sum zero. This small prime checks the listed strides at physical span $33$. The dyadic argument supplies the assertion about all strides at the natural width.

```python
from itertools import combinations_with_replacement, product

p, x, g = 439, 2, 6
assert pow(x, 73, p) == 1 and x != 1  # 73 is prime
assert (pow(x, 30, p) - pow(x, 6, p) - 1) % p == 0
for j, target in [(1, 195), (2, 325), (3, 146)]:
    h = g // j
    plus = (0, h, 5*h + 1)
    minus = (1, h + 1, 5*h)
    assert len(set(plus + minus)) == 6 and j * max(plus) <= 33
    for sites in (plus, minus):
        assert sum(pow(x, j*i, p) for i in sites) % p == target

row = [pow(x, g*i, p) for i in range(6)]
assert len({sum(triple) % p for triple in combinations_with_replacement(row, 3)}) == 56
assert all(sum(c*y for c, y in zip(signs, row)) % p for signs in product((-1, 1), repeat=6))
```
