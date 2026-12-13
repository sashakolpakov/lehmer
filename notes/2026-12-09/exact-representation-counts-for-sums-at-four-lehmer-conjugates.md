# Exact representation counts for sums at four Lehmer conjugates

Let $\tau=1.176280818\ldots$ be Lehmer's Salem number, with minimal polynomial
```math
       L(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1.
```
Choose $s$ roots $\alpha_1,\ldots,\alpha_s$ from distinct inverse pairs of $L$, where $2\le s\le4$. Write $S_n(a)$ for the ordinary sums $\sum_{i=0}^{n-1}b_i a^i$, with $`b_i\in\{0,1\}`$. A representation is an ordered tuple of endpoint values. Words with the same endpoint supply one choice. For every $n\ge31$ the largest number of representations of any one sum from $S_n(\alpha_1)+\cdots+S_n(\alpha_s)$ is exactly

| Number of summands $s$ | Maximum representations | Prime sumset exponent |
| --- | --- | --- |
| 2 | 7 | $0.46846504\ldots$ |
| 3 | 37 | $0.70269756\ldots$ |
| 4 | 231 | $0.93693008\ldots$ |

At completely split primes reduce the roots to $x_1,\ldots,x_s$ at a common place. With $n=\lfloor\log_2p\rfloor$, all three maxima and the complete native equality partitions transfer to $\mathbb F_p$ after a density-zero deletion. In the table the exponent is $s\log_2\tau$, so the prime sumset has size $p^{s\log_2\tau+o(1)}$. The estimates hold for all choices from distinct inverse pairs simultaneously. [Salem polynomial and root](https://arxiv.org/pdf/math/0308213#page=1)

## Relations between the actual number fields

For each chosen root write $t_i=\alpha_i+\alpha_i^{-1}$. Any relation $u_1+\cdots+u_s=0$ with $u_i\in\mathbb Q(\alpha_i)$ forces all $u_i$ to be rational. To prove this first index all five inverse pairs. Complex conjugation in the splitting field fixes the real pair pointwise and inverts the other four pairs. Conjugating by automorphisms taking the real pair to each of the five possible pairs gives flips of every set of four pairs. Two such flips compose to the flip of just the two pairs they omit. For any selected root choose an unselected pair, which exists since $s<5$. The flip of this pair and the selected pair leaves all the other summands unchanged. Applying it to the relation shows that the selected $u_i$ belongs to the fixed subfield $\mathbb Q(t_i)$ of the inversion in $\mathbb Q(\alpha_i)$.

The trace quintic $F(X)=X^5+X^4-5X^3-5X^2+4X+3$ satisfies $L(T)=T^5 F(T+T^{-1})$. It is irreducible since each chosen root has degree ten and is quadratic over its trace field. Modulo three $F=X\Phi_5(X)$ is squarefree, and $\Phi_5$ is irreducible because three has order four modulo five. Thus the transitive Galois group on the five trace roots contains a four-cycle fixing a single root. Conjugation shows that each point stabilizer acts transitively on the other four points, giving double transitivity. [Field-intersection calculation](how-many-independent-multipliers-can-share-nearly-invariant-frequencies.md#two-marks-with-no-short-additive-relation)

Write $u_i=f_i(t_i)$ with $f_i\in\mathbb Q[X]$. Regard each polynomial as a real function on all five trace roots, and subtract its mean there. The subtracted means are rational, and their sum is zero by averaging the original relation over the Galois group. Let $`\|\cdot\|`$ be the square-mean norm on the five points and use the same symbols $f_i$ for the centered functions. For a uniform Galois element $g$, double transitivity gives each ordered pair of different roots the same probability $1/20$ as $(gt_i,gt_j)$. Hence the corresponding off-diagonal expectation is $-\langle f_i,f_j\rangle/4$. Expanding the square and applying Cauchy–Schwarz yields
```math
  0=\mathbb E_g\left|\sum_i f_i(gt_i)\right|^2
    =\frac54\sum_i\|f_i\|^2-\frac14\left\|\sum_i f_i\right\|^2
    \ge \frac{5-s}{4}\sum_i\|f_i\|^2 .
```
Each centered function is therefore zero. This proves the rationality assertion.

## The upper counts and a width-31 witness

Fix one sum and one endpoint tuple giving it. In any other tuple with that sum, each coordinate changes by a rational algebraic integer and hence by an integer. In any coordinate, choose an embedding carrying its chosen root to $\tau^{-1}$. The images of all binary endpoints lie in the fixed interval $[0,1/(1-\tau^{-1}))$, of length $6.67276695\ldots<7$. Thus, as all tuples in that fiber vary, the possible integer changes in each coordinate lie in some interval of at most seven consecutive integers. Their sum is prescribed. The maximal number of possibilities is at most the largest coefficient of $(1+X+\cdots+X^6)^s$. These coefficients are symmetric and unimodal by convolution of the indicator of an integer interval with a symmetric unimodal sequence. Indeed each symmetric unimodal sequence is a nonnegative sum of indicators of centered intervals, whose convolutions with an interval are symmetric and unimodal. The three central coefficients are $7,37,231$.

All seven consecutive endpoint values occur in a single coset modulo $\mathbb Z$ at width 31. Put $U=1+T+\cdots+T^{30}$. The four masks below encode binary polynomials $F_j$ by their bits, with bit zero the constant coefficient.

| $j$ | Base-ten mask |
| --- | --- |
| 0 | 2013298703 |
| 1 | 1896939583 |
| 2 | 700416255 |
| 3 | 699875327 |

They satisfy $2F_j-U\equiv2j\pmod L$. Complementing within the 31 sites gives the negative shifts. Thus in every coordinate the center $U(\alpha_i)/2$ and all its integer shifts from $-3$ to $3$ are endpoints. Choosing the shifts to sum to zero realizes the central coefficient in the fiber at $\sum_i U(\alpha_i)/2$. Adding zero digits preserves the certificate at every larger width. The identities and the three exact counts can be verified in integer arithmetic with the following code.

```python
from itertools import product

masks = [2013298703, 1896939583, 700416255, 699875327]
lehmer = [1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1]
for j, mask in enumerate(masks):
    coefficients = [2 * ((mask >> i) & 1) - 1 for i in range(31)]
    coefficients[0] -= 2 * j
    for degree in range(30, 9, -1):
        leading = coefficients[degree]
        for i, value in enumerate(lehmer):
            coefficients[degree - 10 + i] -= leading * value
    assert not any(coefficients)

for s, expected in [(2, 7), (3, 37), (4, 231)]:
    assert sum(sum(row) == 0 for row in product(range(-3, 4), repeat=s)) == expected
```

## Prime equality partitions and dense subsets in arbitrary translates

Let $N=\lfloor\log_2(2X)\rfloor$ in the dyad $(X,2X]$. At width $N$ each coordinate has $O_L(N^8\tau^N)$ distinct signed differences over the number field. In the lattice of the fixed order the expanding real coordinate has size $O_L(\tau^N)$, the contracting coordinate has size $O_L(1)$ and the eight real dimensions of the unit-circle conjugates have size $O(N)$. Surrounding points by disjoint translates of a fixed fundamental cell proves the count. For every tuple of these signed values with nonzero sum, the absolute norm of that sum in the fixed splitting field is an integer with logarithm $O_L(N)$ by the same archimedean bounds. Thus only $O_L(1)$ dyadic prime characteristics per tuple can kill its sum. All unwanted modular collisions, for any choice of $s$ roots and any width at most $N$, occur at
```math
                        O_L\!\left(N^{8s}\tau^{sN}\right)
```
distinct primes in the dyad. Zero terms allow the same test to protect each individual summand. Since $\tau^4<2$, this removes a vanishing relative fraction even summed over all three values of $s$. Completely split primes themselves have a fixed positive density. On the remaining primes all native sum equalities and only those equalities hold at every reducing place.

Each individual support has exponent $\log_2\tau$. For the lower bound the interval $I=[0,1/(1-\tau^{-1})]$ is covered by its translates $\tau^{-1}I$ and $1+\tau^{-1}I$, since $1<\tau<2$. Hence $I=S_n(\tau^{-1})+\tau^{-n}I$, giving $|S_n(\tau^{-1})|\ge\tau^n$ by interval lengths. All the conjugates have the same native support size. The preceding lattice upper bound and transfer give the claimed exponent.

Write $C_2=7$, $C_3=37$, and $C_4=231$. For arbitrary translations $a_i\in\mathbb F_p$ and arbitrary subsets $A_i\subseteq a_i+S_n(x_i)$, each sum from these subsets still has at most $C_s$ endpoint tuples. Therefore
```math
                           |A_1+\cdots+A_s|
                         \ge \frac{\prod_i|A_i|}{C_s}.
```
In particular, if one set $B$ meets each of $s$ arbitrarily translated supports in at least a proportion $\delta_i$, then $|sB|\ge(\prod_i\delta_i)|S_n(\tau)|^s/C_s$, where $sB$ is the $s$-fold sumset. Thus $|sB|<(\prod_i\delta_i)|S_n(\tau)|^s/C_s$ excludes a common dense covering for that many different inverse pairs. Conversely the whole prime-field sumset for these selected supports has size between $|S_n(\tau)|^s/C_s$ and $|S_n(\tau)|^s$, giving the exact exponents in the table. This conclusion bounds the number of directions coverable by a specified additive set.
