# How many products have polynomially many factorizations at every high-order mark?

For an odd prime $p$ take $n=\lfloor\log_2p\rfloor$ and $x\in\mathbb F_p^\times$ of order above $p^{1/3}$. Let $r_n(t)$ count ordered pairs of distinct-endpoint choices from the ordinary binary subset sums with product $t$; the two entries of a pair are allowed to agree. Put $\sigma=1.72864\ldots$, the positive solution of $\zeta(\sigma)=2$. For any fixed $0<\theta<1$, at every sufficiently large prime and every such multiplier, at least
```math
                         \exp((2\log 2-o(1))n^\theta)
```
distinct nonzero residues each have at least $n^{1+(1-\theta)\sigma-o(1)}$ ordered factorizations. In particular one can retain the full previously obtained polynomial exponent $1+\sigma-o(1)$ at more targets than any fixed power of $n$. These assertions also cover high-order marks where the ordinary support grows slowly. The construction realizes each target by integer polynomial identities; a uniform exponential lower bound on the scale required for Lehmer remains open. [Largest-fiber bound and the finite criterion](a-product-with-many-ordinary-binary-factorizations-at-every-high-order-mark.md)

## A comparison for the entire list of multiplicities

Take $w=\lfloor c n(\log\log n)^3/(\log n)^4\rfloor$, where $c>0$ is a sufficiently small absolute constant. Choose a prime stride $h$ with $(w-1)h<n$ such that the two-factor table at $y=x^h$ preserves the distinctions between all integer polynomial products of binary factors of width at most $w$. In particular it distinguishes the individual factors and the zero polynomial. [Product-table stride](a-prime-stride-preserving-ordinary-binary-product-tables.md)

Choose positive integers $b,m$ and a nonnegative integer $J$ with $bm+J\le w$. For a polynomial $Q$ let $d_b(Q)$ be its number of ordered factorizations into two binary polynomials of degree below $b$ with constant coefficient one. At width $m$ choose any nonzero formal product $F$ admitting $R$ ordered factorizations into two such polynomials, and list them as $(U_i,V_i)$. There is an injection from products with $d_b(Q)>0$ into the nonzero residues satisfying
```math
       r_n\big(y^J F(y^b)Q(y)\big)\ \ge\ (J+1)R\,d_b(Q).
```
Indeed for $Q=CD$ and $0\le j\le J$ take the two evaluated polynomials
```math
            T^j C(T)U_i(T^b),\qquad T^{J-j}D(T)V_i(T^b).
```
Each has a binary coefficient array by disjoint base-$`b`$ positions (the low digit runs from zero to $b-1$) and degree below $w$. Their product, $T^J F(T^b)Q(T)$, distinguishes the different $Q$ in the polynomial ring and therefore after evaluation. Their first factor recovers $j$ from its least occupied site and then recovers $C$ from the first $b$ bits. Dividing by $T^j C(T)$ recovers $U_i$, and $D$ and $V_i$ are determined. Distinct choices give distinct ordered pairs of ordinary endpoints. The prime stride also ensures all these factors evaluate away from zero.

There are $2^{2b-2}$ ordered pairs $(C,D)$ in total. The universal upper bound $\exp(O(\sqrt b))$ for the number of binary factorizations of a single integer polynomial proves there are at least $\exp(2b\log 2-O(\sqrt b+1))$ different $Q$. At every sufficiently large $m$ one can take $R\ge m^{\sigma-o(1)}$ in the comparison by the alternating mixed-radix construction; its factors have constant coefficient one. Take $J=\lfloor w/2\rfloor$, $b=\lfloor n^\theta\rfloor$, and $m=\lfloor(w-J)/b\rfloor$. This proves the displayed tail. Taking $b=\lfloor\exp(\sqrt{\log n})\rfloor$ instead leaves the exponent $1+\sigma-o(1)$ and supplies at least $\exp((2\log 2-o(1))b)$ distinct targets. [Formal upper bound](how-many-ordinary-binary-factorizations-can-be-polynomial-identities.md) · [Mixed-radix lower bound at every width](a-product-with-many-ordinary-binary-factorizations-at-every-high-order-mark.md#a-supply-of-binary-polynomial-factors)

For an explicit check take $p=2^{61}-1$ and $x=7$, of order $687285546710490$. With $b=m=4$, $J=5$ and $F=1+T+T^2+T^3$, there are four ordered template factorizations and 64 ordered prefix polynomial pairs. The construction yields 1,536 distinct ordered endpoint pairs using just the first 21 positions. Eight target residues receive 24 of these pairs each, 26 receive 48 each, and one receives 96. These counts concern the displayed construction; the ordinary word at this prime has width 60 and can contribute further pairs.
