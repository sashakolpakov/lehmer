# Which entire layers of a multiplicative cube fit inside the ordinary Salem sums?

For a fixed algebraic unit $\alpha$ of positive logarithmic Mahler measure $H$, let $A_n$ be the ordinary binary subset sums of its first $n$ powers. A multiplicative cube of rank $k$ consists of $2^k$ distinct elements $c\prod_{i\in S}y_i$, one per subset of $`\{1,\ldots,k\}`$, with $c,y_i$ nonzero. Write $K_n$ for the greatest such rank inside $A_n$. At every fixed unit,
```math
                     \limsup_{n\to\infty}\frac{K_n\log n}{n}\le H .
```
At every fixed Salem number $1<\alpha<\sqrt 2$ the limit exists and equals $H$. A cube reaching this rank asymptotically can even lie in a single autocorrelation fiber. [Construction inside a relative-norm fiber](how-many-distinct-binary-endpoints-have-one-autocorrelation-value.md#an-entire-multiplicative-cube-for-a-salem-number)

Fix $0<\delta<1$ and let $K_n(\delta)$ be the greatest $k$ for which some $c,y_1,\ldots,y_k$ give distinct nonzero endpoints $c\prod_{i\in S}y_i\in A_n$ for all $S$ of size $\lfloor\delta k\rfloor$. There is no condition on the other levels. For these same small Salem numbers one has
```math
                \lim_{n\to\infty}\frac{K_n(\delta)\log n}{n}
                  =\frac{H}{\min(\delta,1-\delta)} .
```
The same layer limit holds at every fixed radical of a Salem number in this interval, using its own $H$. The upper bound applies in every signature. The maximum cube rank and layer bounds transfer at the natural width $n=\lfloor\log_2p\rfloor$ to all sufficiently large degree-one reductions of the fixed source if $2H<\log 2$. In particular an entire middle layer with $k=(2H-o(1))n/\log n$ can be represented at a small Salem number. Its complementary endpoint pairs realize one nonzero product with almost the largest possible logarithmic multiplicity. [Maximum product multiplicity](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md)

## The norm cost of independent directions

Let $K=\mathbb Q(\alpha)$ and put $d=[K:\mathbb Q]$, $B=(n-1)H+d\log n$. Each nonzero endpoint is integral with absolute field norm at most $e^B$. If all cube vertices lie in $A_n$ then $c$ is an endpoint and each $y_i$ is a quotient of endpoints in $K$. Write the fractional ideal $(y_i)=I_i/J_i$ in coprime integral ideals. Integrality at every vertex implies that $\prod_i J_i$ divides $(c)$. Indeed at each prime choose the subset of directions whose valuations there are negative and use the corresponding vertex. Maximizing the log norm at a vertex now gives
```math
 B\ge\log |N_{K/\mathbb Q}c|+
       \sum_i\max(0,\log NI_i-\log NJ_i)
   \ge \sum_i\max(\log NI_i,\log NJ_i).
```

Write $v=B/d$ and $T=v/(\log v)^3$ for large $v$. Consider directions with $\max(NI_i,NJ_i)\le T$. The vertices obtained using just these directions have at most $dT$ varying prime-ideal valuations. For each such prime $\mathfrak p$ the length of its integer exponent range is at most $a_{\mathfrak p}=\sum_i|v_{\mathfrak p}(y_i)|$, summing over the small directions. The norm budget gives $\sum_{\mathfrak p}a_{\mathfrak p}\le 2B/\log2$. By concavity, the log number of possible endpoint ideals in this subcube is at most
```math
              dT\log\left(1+\frac{2B}{dT\log 2}\right)
                           =o(B/\log v).
```
There are also at most $\exp(O(d\log(2+v)))$ endpoint generators of each ideal. For completeness, the sum of absolute log moduli across embeddings of each endpoint is at most $2B$. This follows from the upper word bounds and integrality of its nonzero norm. Partition the logs and arguments into fixed bins of width $1/8$. Counting integer log indices of total absolute value $O(B+d)$ and the fixed number of argument bins in each coordinate gives the displayed bound by stars and bars. Two generators in one cell have unit ratio $e$ satisfying $|\sigma e-1|<1$ at every embedding. The algebraic-integer norm of $e-1$ then forces $e=1$. [Generator counting with explicit dependence on the degree](../2026-12-09/how-much-binary-growth-one-autocorrelation-value-retains.md#uniform-multiplicity-at-a-reciprocal-unit)

The number of small directions is consequently $o(B/\log v)$, by injectivity of the subcube. Every other direction costs more than $\log T$ in the budget. Hence uniformly when $v\to\infty$ the rank satisfies $k\le(1+o(1))B/\log v$. This gives the stated fixed-field upper bound.

For a layer at level $s$ in dimension $k$, pair up $r=\min(s,k-s)$ disjoint pairs of coordinates. Choose one index from each pair and keep $s-r$ fixed indices outside all pairs. These $2^r$ choices form an injective full cube by taking the directions to be the corresponding ratios. Thus $r\le K_n$, which proves the layer upper bound.

## Normalizing all products in one layer

Write $\lambda=\alpha$ for the fixed small Salem number. For a target dimension $k$ let $s=\lfloor\delta k\rfloor$ and $r=\min(s,k-s)$. It suffices to construct the $r$-layer. Passing to complements replaces $c$ by $c\prod_i y_i$ and each $y_i$ by its inverse, interchanging the $r$- and $(k-r)$-layers without changing their values. Fix $0<\rho<1$ and take
```math
       k=\left\lfloor\frac{\rho nH}{\min(\delta,1-\delta)\log n}\right\rfloor .
```
Choose $k$ distinct totally positive principal prime ideals with norms between $X$ and $2X$, for $X=C_K k\log(2k)$ and sufficiently large fixed $C_K$. Here totally positive principal means generated in the narrow identity class. The prime ideal theorem for that class supplies the required number. Adjust each generator $a_i$ by a totally positive unit to ensure neutral moduli at most one and both real logarithms equal to $(\log N((a_i)))/2+O_K(1)$. Prescribe negative constant log values below the negative unit-lattice covering radius at neutral places, splitting the remaining norm logarithm equally at the two real places. [Landau's theorem in Pollack and Troupe](https://www.pollack-math.net/irreddiv-bams.pdf#page=4)

For each $r$-element subset let $b_S=\prod_{i\in S}a_i$, and set $B_0=r(\log X)/2$. For every subset both real logs of $b_S$ differ from $B_0$ by at most $C_0k$, with a fixed $C_0$, and every neutral modulus is at most one. Also $2B_0\le(\rho+o(1))nH$. Choose $J=\lceil C_0 k/H\rceil+3$ and $m_0=n-4J$. Prescribe a common integral multiplier $g$ belonging to the conductor ideal $D\mathcal O_K$, where $D=[\mathcal O_K:\mathbb Z[\lambda]]$. Take its real log targets to be
```math
        (m_0-1+J)H-B_0-C,\qquad -JH-B_0-C,
```
where $C>H+3$ is fixed, and take its neutral targets near $e^{-C}$. The target vector is positive at both real places and its weighted log sum is $(m_0-1)H-2B_0-dC\ge(1-\rho-o(1))nH$. Dirichlet unit balancing followed by rounding in $D\mathcal O_K$ therefore gives a $g$ matching each real log within one and satisfying the prescribed signs and neutral modulus bound. [Common scalar and lattice rounding](how-many-distinct-binary-endpoints-have-one-autocorrelation-value.md#placing-all-choices-in-one-binary-window)

For each $b_S$ separately, let its real log errors from $B_0$ be $e_+,e_-$. Choose $j$ as the nearest integer to $J-e_-/H$. Choose $m$ as the nearest integer to $m_0+J-j+e_+/H$. Then $0\le j\le 2J$, $m=m_0+O(J)\to\infty$ uniformly, and $j+m\le m_0+2J\le n$. The contracting log of $\lambda^{-j}gb_S$, and its expanding log after subtracting $(m-1)H$, are both within $1+H/2$ of $-C$. Its neutral moduli are bounded by one. The point is in $\mathbb Z[\lambda]$ since $g$ clears the order index and $\lambda$ is a unit of that order. The Salem binary window places it in $A_m$. Consequently the original value $g b_S$ lies in $A_n$, using the shifted width-$`m`$ window starting at $j$. Distinct choices yield distinct ideals. Let $\rho\uparrow1$ for the lower rate. [Binary coverage at both real places](../2026-12-09/exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md#reaching-the-midpoint-in-both-real-places)

For an even $k$ and $s=k/2$, each $g b_S$ pairs with $g b_{S^c}$ and the common product is $g^2\prod_i a_i$. Taking $k$ even in the preceding construction costs at most one dimension. Every allocation on that layer survives simultaneously.

## The layer bound for every radical of the small Salem base

Fix any $q$ and $\alpha^q=\lambda$, where $1<\lambda<\sqrt2$ is Salem. The same formula for $K_n(\delta)$ holds with $H=\log M(\alpha)$. We use the two cases of the radical cube theorem, including its characterization of the positive lift and its zero-centered window in the other case. [Common scalar construction at all radical lifts](complete-multiplicative-cubes-in-one-autocorrelation-fiber-at-every-salem-radical.md)

Write $K=\mathbb Q(\alpha)$, $d=[K:\mathbb Q]$, $r_0=[K:\mathbb Q(\lambda)]$, $N=\lfloor n/q\rfloor$ and $L=\log\lambda$, so $r_0 N L=nH+O_K(1)$. Use $k$ narrow-principal prime ideals in the same range $[X,2X]$ as above. Choose totally positive generators $a_i$ having logarithms at all places within a fixed constant of $d^{-1}\log X$, using units. For every size-$`r`$ subset, with $r=\min(\lfloor\delta k\rfloor,k-\lfloor\delta k\rfloor)$ as above, write $b_S=\prod_{i\in S}a_i$. The log moduli differ from $B_1=(r/d)\log X$ by at most $C_1 k$ at every place, and $dB_1\le(\rho+o(1))nH$.

If the positive lift is absent, the zero-centered window permits all lifts above the expanding real base place to have modulus at most a fixed small multiple of $\lambda^{N-1}$, all lifts over the contracting place to lie in a fixed small ball, and neutral lifts to stay bounded. Choose scalar log targets $(N-1)L-B_1-C_1k-C$ above the expanding place and $-B_1-C_1k-C$ elsewhere. For large fixed $C$ every $gb_S$ lies in this window. The target log norm is at least $(1-\rho-o(1))nH$, so one common $g$ exists in the required sublattice.

If the positive lift occurs, use the two distinguished real places in the radical theorem. Choose $J=\lceil C_1 k/L\rceil+3$ and $m_0=N-4J$. At those two places use the two log targets from the preceding Salem construction with $H$ replaced by $L$ and $B_0$ by $B_1$. At every other place over each of the two real base places use its corresponding target decreased by $4C_1 k+\log(8r_0)+4$. At neutral places take $-B_1-C_1k-C$. The target log norm is $r_0(m_0-1)L-dB_1-O_K(k+1)\ge(1-\rho-o(1))nH$, giving a common scalar with log errors at most one, correct real signs, and membership in the coefficient lattice after multiplication by $b_S$. For each subset let $e_+,e_-$ be the two distinguished log errors of $b_S$ from $B_1$. Choose $j$ nearest to $J-e_-/L$ and $m$ nearest to $m_0+J-j+e_+/L$. Both normalized distinguished logs of $\lambda^{-j}gb_S$ are within $1+L/2$ of $-C$. At either real base place the sum of the moduli of the other lifts is less than half the positive distinguished component. The inverse Fourier formula in the radical theorem therefore puts all normalized real coefficient coordinates in a fixed compact subinterval of $(0,1)$, for fixed $C$ sufficiently large. The neutral coordinates are bounded. Every coefficient has a binary expansion of width $m$, so interleaving and shifting by $qj$ gives $gb_S\in A_n$ since $q(j+m)\le qN\le n$. This proves the full layer lower bound at all radicals. Their rank limit and the upper layer bound follow from the preceding general rank bound and the radical norm-cube theorem.

## Transfer of rank to a prime field

If $2H<\log2$ then the native tables of pair products and endpoints transfer exactly at the natural prime width, by their archimedean norm bounds. Any modular full cube gives a list of native vertices by lifting its endpoints. The identities on its square faces compare products of two endpoints, hence lift. The lifted cube has directions given by its singleton vertices divided by its empty vertex. Indeed induction on subset size uses a square face on the last two indices to determine each remaining vertex. This proves that the upper rank bound also holds in the prime field. The modular upper bound for layers follows by extracting the same disjoint pairs as above. All the native lower constructions transfer, since the participating endpoints remain distinct and nonzero and all multiplicative identities are preserved. Any denominator used to define an inverted direction can be reduced, because it divides a nonzero reduced endpoint or is a quotient of such endpoints. [Pair-product transfer](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#upper-estimate-and-exact-transfer)

The leading constant in the maximum rank is still $H$ at the fixed source. In particular a proof forcing rank at least $cn/\log n$ with an absolute $c>0$ at every slow high-order mark would settle the gap problem. A full cube of that rank pairs its own complementary vertices to give at least $2^k$ ordered factorizations of a single product in the ordinary set.

## A single exchange usually changes the formal polynomial

Use an even-dimensional middle layer from the construction, with one binary representative $U_S$ for each endpoint. At each vertex $S$ color the vertex by the integer polynomial $U_S(T)U_{S^c}(T)$. All these colors have the same evaluated product. A color class has size at most the formal width-$`n`$ binary factorization maximum $D_n$, since its distinct first endpoints have distinct representative polynomials. In particular $\log D_n=O(\sqrt n)$. [Formal factorization bound](how-many-ordinary-binary-factorizations-can-be-polynomial-identities.md)

The fraction of single exchanges $`S\mapsto S-\{i\}+\{j\}`$ that leave the formal product unchanged is at most
```math
                         \frac{2\log_2 D_n}{k}.
```
For any perfect matching of the $k$ indices, the sets choosing one index from each pair form a binary cube of rank $k/2$. A color class of size $s$ in a binary cube spans at most $s\log_2(s)/2$ undirected edges, taking the value zero at $s=0$. To verify this by induction, split at the last bit into parts of sizes $a\le b$. There are at most $a$ crossing edges, and the required inequality reduces to binary entropy at $a/(a+b)$ being at least $2a/(a+b)$, by concavity on $[0,1/2]$. Summing the bound over color classes gives at most the displayed fraction of monochromatic cube edges. Averaging over all perfect matchings weights all single-exchange edges equally by permutation symmetry. At $k\asymp_\lambda n/\log n$ the bound is $O_\lambda(\log n/\sqrt n)$. Thus almost every such exchange changes the integer coefficient vector while preserving the evaluated product, for every assignment of binary representatives.

For the complete relative-norm cube, color each vertex by the full Laurent autocorrelation of its chosen representative. Each color has at most $n^{1+(\log2)/(2\log\vartheta)}$ members, with $\vartheta$ the plastic number. The same edge count directly in the rank-$`k`$ cube gives at most $(1+(\log2)/(2\log\vartheta))\log_2 n/k$ unchanged edges. At the optimal rank this is $O_\lambda((\log n)^2/n)$. Every other single conjugate-prime switch changes the full autocorrelation while fixing the sampled norm. These bounds persist at the reducing primes because they distinguish formal polynomials and use distinct first endpoints. [Full norm cube and ambiguity bound](how-many-distinct-binary-endpoints-have-one-autocorrelation-value.md)

## How often an elementary square fails as a polynomial identity

There is also a bound involving only four nearby vertices, valid in any field. Consider an arbitrary rank-$`k`$ multiplicative cube of distinct nonzero width-$`n`$ endpoints, and choose a representative binary polynomial $U_v$ at each vertex. Call a square defective if its two formal diagonal products differ. Their evaluations always agree. For any integer $2\le h\le k$, the fraction $\epsilon$ of elementary squares that are defective satisfies
```math
                  \epsilon\ge\frac{1-(\log_2 D_n)/h}{h-1}.
```
Consequently a cube of rank at least $2\lceil\log_2 D_n\rceil+2$ has a proportion $\gg1/\log(2D_n)$ of genuinely arithmetic elementary squares. In particular the optimal fixed-source cubes above have at least a proportion $\gg1/\sqrt n$ of them, for all sufficiently large $n$, uniformly in the representatives.

To prove the estimate choose a uniformly random $h$-face and color each of its vertices $v$ by $U_vU_{\bar v}$, where $\bar v$ is its opposite vertex in this face. Each color class has size at most $D_n$. The edge count gives probability at least $1-(\log_2 D_n)/h$ that the colors differ across a uniformly random edge in the face. Orient this edge from coordinate zero to coordinate one in its changing coordinate $i$. Its edge ratio is the polynomial quotient (upper representative)/(lower representative) in $\mathbb Q(T)$. Different colors at its ends imply that this ratio differs from that on the opposite parallel edge, oriented in the same direction. Connect the two edges by flipping the other $h-1$ face coordinates one at a time in a uniformly random order. Successive parallel edges bound an elementary square. If their oriented ratios differ, this square is defective. By permutation and bit-flip symmetry, at each step the visited square is uniformly distributed among all elementary squares of the original cube. A union bound gives probability at most $(h-1)\epsilon$ that any step has a defective square, which proves the claim.
