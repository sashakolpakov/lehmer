# A product with many ordinary binary factorizations at every high-order mark

Let $p$ be prime, $n=\lfloor\log_2p\rfloor$, and $x\in\mathbb F_p^\times$. Write $A_n(x)$ for the distinct sums of subsets of $1,x,\ldots,x^{n-1}$. Define
```math
 P_n(x)=\max_{a\ne0}\#\{(u,v)\in A_n(x)^2:uv=a\}.
```
Let $\rho=1.72864\ldots$ be the real solution of $\zeta(\rho)=2$. Uniformly over all $x$ of order above $p^{1/3}$,
```math
                         P_n(x)\ge n^{1+\rho-o(1)} .
```
Equivalently, for every $\epsilon>0$, the lower bound $n^{1+\rho-\epsilon}$ holds for every such mark at every sufficiently large prime. The proof also works when $\varphi(\mathop{\mathrm{ord}}_p x)\ge\lfloor n/(4\log n)\rfloor$. The pairs are ordered and their entries are ordinary, unshifted binary sums. Powers used to move digits to higher positions are themselves part of the binary words.

## A supply of binary polynomial factors

For each $0<\eta<\rho$, every positive integer width $w$ admits a family of at least $c_\eta w^{\rho-\eta}$ distinct monic binary polynomials $U$ with constant coefficient one, all of degree below $w$. Each divides the same interval polynomial $`[s](T)=1+T+\cdots+T^{s-1}`$ for some $s\le w$, with a binary complementary factor.

Here is the construction. Choose an integer $b\ge2$ having at least $b^{\rho-\eta}$ ordered factorizations into integers larger than one. Each ordered factorization gives the places and radices for the mixed-radix representation of $[b]$. Assign the odd places to $U$ and the even places to its complement. The length of the initial run of ones in $U$ gives the first radix. Removing it, undoing the stride in both factors, and exchanging sides recovers the rest. Thus the first factor determines the ordered factorization, since its complement is determined by division. Repeat the construction independently in each of $\lfloor\log_b w\rfloor$ base-$`b`$ places. Projecting a first-factor support to each digit recovers all the choices, since each digit support contains zero. This proves the family bound with $s=b^{\lfloor\log_b w\rfloor}$, including $s=1$. For completeness the choice of $b$ has a short elementary proof. Put $u=\rho-\eta$ and choose an integer $K$ with $\sum_{i=2}^K i^{-u}>1$. For ordered lists of $r$ entries from $2,\ldots,K$, the sum of their product weights $b^{-u}$ grows exponentially in $r$. Only $O_K((1+r)^{\pi(K)})$ different products occur, by counting their prime exponents. Thus some product has at least $b^u$ ordered factorizations for all sufficiently large $r$. The sharper maximal-order estimates are available in the literature. [Klazar and Luca](https://arxiv.org/abs/math/0505352) · [Construction and explicit common product](how-many-ordinary-binary-factorizations-can-be-polynomial-identities.md)

## Embedding a whole family into the ordinary prime-field word

For an integer width $w$, let $D_w$ be the largest number of ordered pairs of nonzero binary polynomials of degree below $w$ with one common formal product in $\mathbb Z[T]$. The prior free-stride theorem gives an absolute $c>0$ such that one can take
```math
 w=\left\lfloor c\,\frac{n(\log\log n)^3}{(\log n)^4}\right\rfloor
```
and find a stride $h$ with $(w-1)h<n$ for which all the binary words of width $w$ are distinct at $x^h$. Indeed $\log p\gg w(\log(2w))^2$ and $\varphi(\mathop{\mathrm{ord}}_p x)\ge w$, and the theorem bounds $h$ by $O((\log(2w))^4/(\log\log(3w))^3)$. Its field-size and order conditions also hold with the weaker totient hypothesis in the statement. [Free-stride theorem and proof](../../solved-conjectures/research/lehmer-mahler-measure/one-stride-for-independent-binary-choices-in-a-prime-cycle.md)

At a maximizing formal product, take every pair of factors $U,V$ and evaluate at $x^h$. Each factor is an ordinary endpoint in $A_n(x)$, obtained by occupying positions divisible by $h$. Their product is common to all pairs. Their first factors are distinct, since their binary words are distinct, and neither factor evaluates to zero since the all-zero word is also included in the free-stride theorem. Thus one has the finite comparison
```math
                            P_n(x)\ge D_w .
```
For the family constructed above at width $\lfloor w/2\rfloor$, multiply its first factor by $T^j$ and its complement by $T^{\lfloor w/2\rfloor-j}$ for every $0\le j\le\lfloor w/2\rfloor$. The resulting first-factor polynomial determines $j$ from its lowest degree and its original shape after removing $T^j$. All factors have degree below $w$ and every product is the same. Hence $D_w\gg_\eta w^{1+\rho-\eta}$. Since $\log w/\log n\to1$, the finite comparison gives the claimed uniform exponent.

A stronger choice of stride preserves every equality and inequality among products of any fixed number of factors. In particular the two-factor table on that progression agrees with the formal table, including the small counts. [Full product-table comparison](a-prime-stride-preserving-ordinary-binary-product-tables.md)

## The best exponent from formal polynomial identities

Let $R_B$ be the maximum over formal products of the number of ordered binary factorizations whose factors have constant coefficient one and degree below $B$. There is an exact formula in the extended reals,
```math
 \lim_{w\to\infty}\frac{\log D_w}{\log w}
 = 1+\sup_{B\ge2}\frac{\log R_B}{\log B}.
```
To see the upper bound, strip the lowest monomial from each factor in a maximizing family for $D_w$. The stripped product is fixed and each stripped pair occurs at most $2w$ times, so $D_w\le2wR_w$.

For the lower bound, fix $B$. Repeat a family for $R_B$ independently on successive base-$`B`$ digits, with substitutions $T\mapsto T^{B^i}$. Width $B^a$ accommodates $R_B^a$ distinct first factors with a common product and binary complements. The two sides are binary by uniqueness of the base-$`B`$ digits, and the constant term one at every digit lets one recover each digit support from the full first factor. Take $a=\lfloor\log_B\lfloor w/2\rfloor\rfloor$ and use the shifts above. This proves a lower exponent at least $1+\log R_B/\log B$ for every fixed $B$, including when the supremum over $B$ is infinite.

Consequently every exponent below the full formal limit occurs uniformly in the prime field. Finding a single width $B$ with a better exponent for constant-term-one factorizations immediately improves the uniform bound. The finite comparison $P_n(x)\ge D_w$ also retains growth information beyond a fixed power of $w$.

The uniform bound applies in particular at marks with slow ordinary growth. The existing sufficient lower bound there is $\exp(cn/\log n)$ for an absolute $c>0$. A single formal polynomial product can supply at most $\exp(O(\sqrt n))$ binary factorizations, so reaching the sufficient scale requires at least $\exp(cn/\log n-O(\sqrt n))$ formally different products in a single arithmetic fiber, after choosing one representative word per ordinary endpoint. [Finite criterion](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#a-finite-target-for-the-full-gap) · [Upper bound for a single formal product](how-many-ordinary-binary-factorizations-can-be-polynomial-identities.md)
