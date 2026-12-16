# Repeated products at arbitrary spacings of short power windows

At a prime $p$, let $x$ have multiplicative order $r\ge n=\lceil\log_2p\rceil$. Write $Y$ for the number of subset sums of $1,x,\ldots,x^{n-1}$ and $g=(\ln Y)/n$. Choose $b\in\mathbb F_p^\times$. At a starting index $j\in\mathbb Z/r$ use the window $A_j=\{x^j,\ldots,x^{j+m-1}\}$. A value $w$ is repeated there if $(b-u)(b-v)=w$ for two distinct unordered pairs of elements of $A_j$, with repetitions within pairs allowed.

Take $m\le3n$. Suppose the three windows starting at $t,t+s,t+2s$ have repeated values $w_0,w_1,w_2$. At **every prime and every spacing** $s\bmod r$ there is the implication

~~~math
       (b^2-w_1)^2\ne (b^2-w_0)(b^2-w_2)
                   \quad\Longrightarrow\quad Y>\exp(n/55).           \tag{1}
~~~

More generally, if $g\le1/55$, each occupied window has one repeated value $w_j$, the number $D_j=b^2-w_j$ is nonzero, and $D_iD_j=D_kD_l$ whenever the four occupied starts satisfy $i+j=k+l\bmod r$. The absolute sizes and circular separations of the starting indices are unrestricted. The previous two-window theorem gives a larger support bound on a density-one set of primes in specified lag ranges. [Two-window test](at-most-one-repeated-product-after-translating-a-short-power-list.md)

At the natural window $m=n$, let $J_b$ be the set of occupied starts. Along any sequence with $g\to0$, at every $b\in\langle x\rangle$ for which at least one nonzero repeated value occurs somewhere on the cycle,

~~~math
            \frac{|J_b|}{r}\le\left(\frac3{\ln2}+o(1)\right)g.        \tag{2}
~~~

Thus positive density of occupied starts and a single nonzero repeated value at the same orbit shift suffice for positive exponential growth. The test (1) can also apply when the density in (2) is small.

## Eliminating the starting indices

For a repeated value at $j$, use the four *local* exponent indices in $[0,m)$. Write $S,P$ for the sum and product of the first pair of local monomials and $S',P'$ for the second. Set $T=S-S'$ and $R=P-P'$. The local center is

~~~math
             B_j=b x^{-j}=R(x)/T(x).
~~~

Both numerator and denominator are nonzero. Otherwise the two local pairs have equal sum and product, so coincide. The reciprocal center $C_j=R(x^{-1})/T(x^{-1})$ also exists and is nonzero at a slow input. The numerator is the difference of the reciprocal products, and $T(x^{-1})=0$ would give an off-diagonal pair-sum equality at $x^{-1}$ on the local sites. The original $Y$ is unchanged under inversion by binary-word reversal, and the fixed-scale pair-sum bound excludes such an equality through $32n$ sites. [All-prime pair-sum bound](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

Since $C_j=(P-P')/(PS'-P'S)$ at $x$, direct substitution gives

~~~math
                    D_j=b^2-w_j=x^{2j}B_j/C_j .                        \tag{3}
~~~

For instance the local unscaled deficit is $B_jS-P=(PS'-P'S)/(S-S')$. These calculations apply separately to any choice of a witness.

Take $2h$ occupied starts, with the sum of the first $h$ equal to the sum of the last $h$ modulo $r$. Their local centers have equal products on the two sides, since all use the same $b$. Clearing denominators gives a polynomial $F$ vanishing at $x$. Its one-norm is at most $2\cdot8^h$ and its degree at most $3h(m-1)$. Indeed each term contains $h$ numerators of degree at most $2(m-1)$ and one-norm at most two and $h$ denominators of degree at most $m-1$ and one-norm at most four. None of the remote starting indices occurs in $F$.

When $g\le1/55$ the fixed-scale inverse supplies a reciprocal marked unit polynomial of degree $d\le(\ln p)/12$, log Mahler measure $H<3/160$, and $n\ge256$ with $\ln p/n>11/16$. For $h=2$, $m\le3n$,

~~~math
     d\ln128+6(m-1)H < \ln p ,
~~~

since $(\ln128)/12+(18\cdot3/160)(16/11)<0.90$. The norm bound forces $F$ to vanish at the algebraic root, and its reciprocal involution gives $F(x^{-1})=0$ on reduction. Thus the products of the $C_j$ agree. By (3) so do the products of the $D_j$. Taking coincident starts with different choices of witnesses proves uniqueness because all deficits are nonzero. This proves (1) and the four-start assertion.

For $m=n$ and $g\to0$, the varying inverse supplies a reciprocal marked factor with $H\le(1+o(1))g$ and $d/n=O(g/\ln(1/g))$. Hence for any fixed $0<\epsilon<\ln2$ and all sufficiently small $g$, one may take every $2\le h\le(\ln2-\epsilon)/(3g)$. In fact $d\ln(2\cdot8^h)+3h(n-1)H<\ln p$. Consequently the labels preserve all additive relations of order $h$ on the occupied starts, with additive index sums and multiplicative label products. [Varying inverse estimate and dependence on the degree](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#the-simultaneous-cost-of-the-degree-and-measure)

## A density test on the full cycle

Use the graph $\Gamma=\{(j,D_j):j\in J_b\}$ in $\mathbb Z/r\times\mathbb F_p^\times$ with addition in the first coordinate and multiplication in the second. At each permitted order $h$, the projection to the first coordinate is injective on $h\Gamma$. Thus $|h\Gamma|\le r$. Put $\eta=|J_b|/r$. Kneser's addition theorem implies that the stabilizer $L$ of $h\Gamma$ has size at least $(h|J_b|-r)/(h-1)$. Its projection is also injective, since an element with trivial first coordinate preserves a nonempty set with singleton fibers. When $h\eta>1$, $L$ is therefore the graph of a group homomorphism on the subgroup of multiples of $k$ in $\mathbb Z/r$, with

~~~math
                        k\le\frac{h-1}{h\eta-1}.                       \tag{4}
~~~

Whenever $j,j'$ belong to $J_b$ and agree modulo $k$, the unique element of $L$ above $j'-j$ has second coordinate $D_{j'}/D_j$. Indeed a single translate of $\Gamma$ is contained in $h\Gamma$, whose fibers are singletons. [Kneser's addition theorem](https://arxiv.org/abs/1303.3539)

In particular at $h=2$, if $|J_b|>(r+r/\ell)/2$ where $\ell$ is the least prime divisor of $r$, then $k=1$. The function $D$ on $J_b$ is a multiplicative character of the full cyclic index group times a constant. At prime $r$ the sufficient threshold is $(r+1)/2$.

For (2), suppose on a subsequence that $\eta>(3/\ln2+\tau)g$ for some $\tau>0$. Choose $\epsilon>0$ small in terms of $\tau$ and $h=\lfloor(\ln2-\epsilon)/(3g)\rfloor$. Then $h\eta$ exceeds one by a fixed amount and (4) gives $k=O_\tau(1/g)$. Since $Y\ge n$ from the distinct individual powers, $1/g\le n/\ln n$, so $k<n-1$ eventually. For $b\in\langle x\rangle$ there are $n$ consecutive starts whose window contains $b$. Each gives the repeated value zero and $D=b^2$, because $n\ge2$ and the pairs containing $b$ give that product. Two starts in this interval spaced by $k$ force the homomorphism on the multiples of $k$ to be trivial. The interval meets every class modulo $k$, so every occupied start now has $D=b^2$. This contradicts the assumed nonzero repeated value. The same argument works at an arbitrary $b$ whenever a witness repeated throughout $k+1$ consecutive starts has a target different from another observed target.

At fixed $b$, every occupied start is determined modulo $r$ by four local indices, since $b x^{-j}=R(x)/T(x)$. In particular $|J_b|\le m^4$ unconditionally. For $m=n$ and $r>\sqrt p$ the density in (2) is consequently at most $n^4/\sqrt p$. A uniform argument in this order range would need to force an individual identity failure or use more choices of local inputs. The existence of such a failure at every remaining multiplier is open.

## A remote violation with one repeated value in each window

Take $p=1000000007$, $x=4$, $n=m=30$, $b=788946492$ and $s=447603767$. Then $x^s=758892770\bmod p$. At starts $0,s,2s$, the following are the only repeated products at that shift, each with two unordered representations. Each pair in the table uses indices relative to its own start.

| Start | First pair | Second pair | Product |
| --- | --- | --- | --- |
| $0$ | $(27,0)$ | $(16,5)$ | $332898163$ |
| $s$ | $(28,14)$ | $(20,17)$ | $540063762$ |
| $2s$ | $(21,18)$ | $(13,10)$ | $466448456$ |

Their deficits are $549151967,341986368,415601674$. The middle square is $79148699$ modulo $p$, and the product of the outside deficits is $167993433$. The order is $500000003$, so even the shorter circular distance from the first to the second start exceeds $\sqrt p$. There is no signed relation of coefficient one-norm at most four and span at most $32n$ at this multiplier. [Exact enumeration through span 960](at-most-one-repeated-product-after-translating-a-short-power-list.md#an-example-beyond-signed-four-term-tests)

~~~python
from collections import Counter
from itertools import combinations_with_replacement

p, x, m, b, s = 1000000007, 4, 30, 788946492, 447603767
repeats = []
for start in (0, s, 2 * s):
    window = [pow(x, start + i, p) for i in range(m)]
    products = Counter((b-u)*(b-v) % p for u, v in combinations_with_replacement(window, 2))
    repeats.append([(w, count) for w, count in products.items() if count > 1])
assert repeats == [[(332898163, 2)], [(540063762, 2)], [(466448456, 2)]]
deficits = [(b*b-window[0][0]) % p for window in repeats]
assert deficits[1]**2 % p == 79148699
assert deficits[0]*deficits[2] % p == 167993433
~~~
