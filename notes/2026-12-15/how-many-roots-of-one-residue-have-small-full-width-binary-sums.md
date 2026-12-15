# How many roots of one residue have small full-width binary sums?

Let $n=\lceil\log_2 p\rceil$ and let $K_m(y)$ count the distinct binary sums of $1,y,\ldots,y^{m-1}$, with $K_0(y)=1$. Call a residue eligible if its multiplicative order is at least $n$. Fix any nonnegative function $\eta(p)\to0$. There is a set of primes of relative natural density one on which the following assertions hold simultaneously at all sufficiently large primes.

Take any divisor $Q$ of $p-1$ with $Q\le p^{1/2+\eta(p)}$ and all its prime factors greater than $(\log(2n))^3$. Write $\mu_Q$ for the subgroup of order $Q$ in the field. In each coset of $\mu_Q$ the eligible residues with $K_n(y)<e^{n/16}$ are either absent or exactly the eligible members of a single smaller coset of $\mu_s$, for a divisor $s$ of $Q$ with **$`s<n/3752`$**. Every member of that smaller coset has the same partition of labeled words by their sums. If $x$ is their common $`s`$th power and $n=sh+v$ with $0\le v<s$, the common count is

~~~math
                       K_n(y)=K_h(x)^{s-v}K_{h+1}(x)^v .
~~~

Thus, when all prime factors of $Q$ are at least $n/3752$, every pair of distinct eligible roots of one equation $y^Q=z$ includes a multiplier with at least $e^{n/16}$ ordinary subset sums. At the growth base $2049/2048$ in place of $e^{1/16}$, one can replace 3752 by $4.65\cdot10^{24}$. A third conclusion allows arbitrary deletions of sites. If all prime factors of $Q$ are at least $n$, at most one eligible root in each coset can fail the bound $e^{k/16}$ for **any** choice of $k$ sites from its first $n$ powers. The order of the individual roots can be as large as $p-1$. The short-width predecessor proved a coset classification at every sufficiently large prime at width $\lfloor\log_2 n\rfloor$. [Short-width result](../2026-12-14/the-exact-binary-count-at-all-but-one-prime-root-of-a-residue.md)

## One reduction map for all cosets and indices

In $X<p\le2X$ put $T=\log X$ and $B=\lceil\log_2(2X)\rceil$. Form a list of every nontorsion algebraic unit $\beta$ of degree at most $B$ and log Mahler measure $H(\beta)<7/25$, including all conjugates. The list has size at most $\exp(C_0T/\log T)$. Every eligible residue below the ordinary threshold lifts to an entry of degree **less than $n$**. The same is true if just one mask of $k$ positions has fewer than $e^{k/16}$ sums. Indeed the relation lattice on the mask embeds by zero extension in the full one. A full minimum normalized log determinant at least $7/25$ gives the bound for each mask. A smaller minimum gives a common irreducible factor below that measure ceiling, and the full-orbit bound excludes cyclotomic factors. Fix one place over $p$ on a splitting field of the entire list. Factoring each monic polynomial into its conjugate linear factors and reducing shows that all scalar residue roots have lifts through this one place. [Catalogue at every prime](the-ordinary-subset-sum-determinant-at-a-reducing-prime.md#an-exponential-count-outside-a-short-list-at-every-prime) · [Zero extension and mask estimate](ordinary-subset-sum-growth-through-orders-above-the-square-root.md#deleting-positions-and-varying-the-bit-probabilities)

For each catalogue entry and each possible width $n$ in the dyad, choose one word per distinct native endpoint, stopping at $\lceil e^{n/16}\rceil$ representatives. A difference $w$ between distinct selected endpoints satisfies $\log|N(w)|\le B\log n+nH(\beta)$, by multiplying the bounds on its conjugates. Discard all prime divisors in the dyad of all these norms. The number discarded is at most $\exp(n_{\max}/8+o(\log X))=X^{1/(8\log2)+o(1)}$, where $n_{\max}=B$. At remaining primes a residue of full support below $e^{n/16}$ cannot have reached the stopping count in characteristic zero. All its native representatives are therefore present and remain distinct. This proves equality of the entire labeled partition. Also, any listed conjugate with native count below threshold reduces with the same partition, regardless of its reduced multiplicative order.

Put $Y=\sqrt X\exp(-C T/\log T)$ for sufficiently large absolute $C$. For every pair $\beta,\beta'$ in the list and $1\le t\le Y$ discard the prime divisors in the dyad of the norms of the **nonzero** differences $\beta^t-(\beta')^t$. In their joint field, of degree at most $B^2$, the log absolute norm is $O(B^2(1+t))$ by the height triangle inequality. At most

~~~math
          O\!\left(\exp(2C_0T/\log T) B^2(Y+Y^2)/T\right)
~~~

primes are discarded. Their proportion tends to zero. Ford's shifted-prime divisor theorem allows us to discard a further vanishing proportion of primes so that $p-1$ has no divisor in $(Y,p^{1/2+\eta(p)}]$. Indeed either such a divisor or its complementary divisor would lie in the interval around the square root estimated in the cited proof. After dyadic summation the exceptions have relative natural density zero. Thus all catalogue lifts of roots in any single allowed coset have the **same $`Q`$th power** in characteristic zero. The exceptional set was chosen before the index or coset. [Uniform shifted-prime divisor estimate](ordinary-subset-sum-growth-through-orders-above-the-square-root.md#removing-the-remaining-narrow-interval-of-divisors)

## The field generated by the common power

No field $\mathbb Q(\beta)$ from this list contains a primitive $`\ell`$th root of unity for a prime $\ell>(\log(2n))^3$ when $X$ is sufficiently large. Otherwise take $E=\mathbb Q(\zeta_\ell)$ and $D=[\mathbb Q(\beta):E]$. Only one rational prime ramifies in $E$. The relative height bound yields

~~~math
 H(\beta)\ge c(\ell-1)
                \left(\frac{\log\log(5D)}{\log(2D)}\right)^3 .
~~~

Since $D\le B$, the right hand side tends uniformly beyond $7/25$ in the asserted range. This follows, for instance, by monotonicity of the reciprocal ratio for large $D$, and by a fixed positive lower bound on the ratio for bounded $D$. [Amoroso and Zannier, Theorem 1.1 bis](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0.pdf#page=16)

Start with the common power $\gamma$ and field $F=\mathbb Q(\gamma)$, and put $s=Q$, $\delta=\gamma$. All the relevant lifts satisfy $\beta^s=\delta$. If $\ell\mid s$ and $\delta=b^\ell$ in $F$ for a prime $\ell$, then $\beta^{s/\ell}/b$ is an $`\ell`$th root of unity in $\mathbb Q(\beta)$ and hence is one. Replace $s$ by $s/\ell$ and $\delta$ by $b$. The field generated by $\delta$ stays equal to $F$, since the previous $\delta$ is its power. At termination $U^s-\delta$ is irreducible over $F$. Here $s$ is odd, so the binomial criterion only requires $\delta$ to avoid $`\ell`$th powers for primes dividing $s$. Equivalently build the tower one prime at a time. A full odd radical of index $t$ has norm $\delta$ to $F$, so if it were an $`\ell`$th power in that field extension, $\delta$ would be an $`\ell`$th power in $F$. For a prime index a root of degree smaller than $\ell$ would give an $`\ell`$th root in the base field by its relative norm and Bézout. This proves irreducibility at each step. [Binomial descent and the norm proof](../2026-12-14/the-exact-binary-count-at-all-but-one-prime-root-of-a-residue.md#identifying-the-coset-and-its-entire-partition)

All $s$ roots of this last binomial are conjugates over $F$. They reduce to distinct scalar residues in the original coset, since $s\mid p-1$, one reduction is scalar, and $p\nmid s$. If we started with the full-word slow roots and there is at least one, the native partition at every conjugate is identical to the one at that slow lift. Its full count is below threshold. The representative sieve proves the same labeled partition at every reduction of these $s$ roots. Conversely every eligible slow residue in the original coset was included in the descent. Independence of $1,\beta,\ldots,\beta^{s-1}$ over $F$ splits every word into $s$ independent lanes. The counts in the individual lanes agree after reduction, since their relations can be tested on exactly those sites in the full word. This proves the stated product.

Write $d=[\mathbb Q(\beta):\mathbb Q]=s[F:\mathbb Q]$. Every unit of stable degree at most 55 has native support at least $\tau^n$ for all $n$, where $\tau=1.17628\ldots>e^{1/16}$. Here stable degree is the least degree of a positive power. Since $\beta^s=\delta$ generates $F$, a slow $\beta$ therefore has $[F:\mathbb Q]\ge56$. Also $d<n/67$. To see this, at $d\ge n$ the native word is injective. At $n/67\le d<n$, divide the $n$ sites into consecutive independent blocks of length $d$, with a final partial block. The independent-sublist bound gives $K_n(\beta)\ge\prod_{i=1}^d(1+k_i)$, where $k_i$ are the column lengths, each at most 67 and summing to $n$. Since $\log(k+1)/k$ decreases, this is at least $68^{n/67}>e^{n/16}$. These inequalities give $s<n/(67\cdot56)$. [Stable degree through 55 and the independent-sublist bound](which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md)

At base $2049/2048$ perform the same descent starting with the roots below this smaller threshold. The same representative sieve applies. If $s\ge n/L_0$ for $L_0=4.65\cdot10^{24}$, every lane has length at most $L_0$. At all positive lengths $k\le L_0$ every nontorsion unit gives more than $(2049/2048)^k$ native subset sums. Their product excludes the slow case. For arbitrary masks, instead start the descent with the degree-less-than-$`n`$ lifts from all failed masks in that coset. If nonempty, every such lift is a root of the same terminal binomial and its degree is at least $s$. Thus $s<n$. When all primes of $Q$ are at least $n$, this forces $s=1$, proving the simultaneous deletion assertion. [Certified native lane widths](disjoint-large-powers-of-slow-multipliers-at-every-prime.md#the-numerical-interval)

## A test at a single fixed index

Fix $0<c\le1/16$. Suppose on a set of primes of relative density one, every split cube fiber whose three roots have orders in $(p^{1/2+\eta(p)},(p-1)/2]$ and **identical labeled binary partitions** at width $n$ has common count at least $e^{cn}$. Then every nontorsion algebraic unit has $M\ge e^c$. Equality of these three partitions is a test solely on words in the finite field. It is equivalent to attaining the full three-lane product at each of the roots. Indeed, for a difference of words, evaluation at $y,\omega y,\omega^2 y$ is the three-point Fourier transform of its three lane sums times $1,y,y^2$, with $\omega$ a primitive cube root of unity. The transform is invertible. Thus a common equality at all roots is precisely an equality in each lane.

If a unit has $H=\log M<c$, repeatedly take a cube root in its own field whenever possible. Each step keeps the field, preserves integrality and the unit property, and divides $H$ by three. Finiteness of the coefficient box in that fixed degree makes this terminate at a unit $\alpha$ that is not a cube there. For its minimal polynomial $P$, $P(U^3)$ is irreducible by the degree tower. Its roots all have log measure $\log M(\alpha)<c$. The fixed embedding-box estimate gives support at most $O_\beta((n+1)^{\deg\beta})M(\beta)^n<e^{cn}$ eventually at each such root $\beta$. At every sufficiently large prime, nonzero native endpoint differences have log absolute norm at most $(\deg\beta)\log n+(n-1)\log M(\beta)<\log p$. Thus the entire partitions survive at scalar reductions. The three roots over one $\alpha$ have identical native partitions by conjugacy.

Primes splitting the fixed polynomial $P(U^6)$ completely have positive relative density in every sufficiently large dyad by Chebotarev. At these primes all the cube roots above a fixed scalar reduction of $\alpha$ are squares. Outside a zero-density set their orders are at least $n$, by counting prime divisors of the nonzero norms of $\beta^i-1$ for $i<n$ over the dyad. Since each of them is slow at exponent $1/16$, the square-root order theorem puts all three in the asserted high-order interval on the surviving primes. This contradicts the proposed estimate. The estimate for split cubes with identical partitions remains open. It addresses fixed index three, whereas the unconditional coset theorem requires growing prime factors of the index. [Embedding bound and square-root order exclusion](ordinary-subset-sum-growth-through-orders-above-the-square-root.md#deleting-positions-and-varying-the-bit-probabilities)

One may further restrict that test to the fibers on which the partitions still coincide with digits $0,\ldots,b(p)$ and the resulting larger supports still have size below $e^{cn}$, for any prescribed positive integer cap $b(p)=p^{o(1)}$. For the fixed source just constructed, multiplying the digit bound by $b(p)$ adds at most $(\deg\beta)\log b(p)=o(n)$ in both the norm and the embedding-box upper estimates. The strict margin $\log M(\beta)<c$ absorbs this loss.

## Reading the dimension and measure from two integer digit caps

In a split cube fiber with a symbol $y$ at each of its three roots, define $L_k$ as the largest nonnegative integer cap for which all three partitions of the words on $k$ sites coincide. The digits range from zero through the cap. This integer exists for $k\ge2$. In fact $L_k+1$ is the least coefficient maximum of an integer polynomial of degree less than $k$ vanishing at one of the three roots and failing at another modulo $p$. Coefficient differences at cap $b$ run through the whole box $[-b,b]^k$. A linear polynomial vanishing at just one root supplies a finite upper bound.

The cap is also computable from cardinalities alone. At a proposed cap compute the product of the three lane counts at the common cube, with the indicated digit cap in each lane. Every root count is at most this product. The Fourier argument above gives equality of all three partitions precisely when the minimum of their three counts equals the product. For instance at $p=2860681$ the three roots $110,710465,2150106$ have common cube $1331000$. At width 22 the product and all three counts equal 256608 at cap one. At cap two the product exceeds $p$. At width 11 the product and all three counts equal 213712 at cap three. At cap four the product is 1015101 and the respective counts are 980081, 964829 and 971705. Thus $L_{22}=1$, $L_{11}=3$. These integers follow by starting with the set $`\{0\}`$ and replacing it at each site by the union of its translates by the allowed digit multiples of that site.

Take the fixed cube-root source $\beta$ just constructed. Put $D=\deg\beta$, $`u=\#\{\sigma:|\sigma\beta|=1\}`$, $H=\log M(\beta)$, and $m=\lfloor n/2\rfloor$. For $k=m,n$, at all sufficiently large split primes the measured caps satisfy

~~~math
                 D\log L_k=\log p-kH-u\log k+O_\beta(1).
                 \tag{1}
~~~

Here the measurements are for the three scalar cube roots of a fixed reduction of $\alpha$. To prove (1), let $O=\mathbb Z[\beta]$. At each archimedean embedding use radius $s_\sigma=\sum_{i<k}|\sigma\beta|^i$. Their product over embeddings is $V\asymp_\beta k^u e^{kH}$. If the cap is strictly below $(p/V)^{1/D}$, each nonzero native difference has absolute norm below $p$ and survives at every reduction. Conjugacy of the three native roots gives the lower bound for $L_k$.

For the reverse estimate use the evaluation ideal $I$ of one scalar root in $O$. After scaling the real coordinates and complex planes by the reciprocal radii, the lattice $I$ has covolume $c_\beta p/V$. Minkowski's convex body theorem gives a nonzero element $w$ with all scaled absolute coordinates $O_\beta((p/V)^{1/D})$. In particular $|N(w)|=O_\beta(p)$. Distinct residue roots have distinct comaximal evaluation ideals of index $p$ in $O$. If $w$ belonged to two of them, its principal ideal would lie in their intersection of index $p^2$, forcing $p^2$ to divide $N(w)$. Thus $w$ separates the two roots for all sufficiently large $p$.

This element has an integer representative of degree less than $k$ and coefficient maximum $O_\beta((p/V)^{1/D}+1)$. Indeed the real zonotope generated by $1,\beta,\ldots,\beta^{k-1}$ with coefficient magnitudes at most one contains a fixed multiple of the product of embedding discs and intervals of radii $s_\sigma$. This follows by summing the scaled images of the coefficient box on the first $D$ powers over consecutive complete blocks of length $D$. Given a real representative and any integer representative in the window, their difference is a real polynomial multiple of the monic minimal polynomial. Rounding the coefficients of its cofactor costs at most half the coefficient one-norm of the minimal polynomial. This proves the upper estimate in (1), since $p/V$ tends to infinity at both widths. [Embedding boxes, the evaluation ideal and integer rounding](../../research/lehmer-mahler-measure/when-all-freiman-homomorphisms-of-a-power-sum-set-become-affine.md#the-shape-of-the-power-sums-and-the-ideal-lattice)

Writing $W=2\log L_m-\log L_n$, equation (1) gives $D W=\log p-u\log n+O_\beta(1)$. Thus eventually the nearest integer to $(\log p)/W$ is exactly $D$, and then the nearest integer to $(\log p-D W)/\log n$ is exactly $u$. The recovered $D$ also gives

~~~math
                 H=\frac{D(\log L_m-\log L_n)}{n-m}+O_\beta(1/n).
~~~

These are pointwise conclusions for a fixed source. The threshold prime can depend on the source. Eliminating the degree gives an alternative finite-group target:

~~~math
       \lim_{p\to\infty}\frac{\log L_n}{\log L_m}
          =\frac{1-H/\log 2}{1-H/(2\log 2)}
                 \quad\text{on its splitting primes}.
~~~

Consequently it suffices to prove, on a density-one set of primes and just for the slow split cube fibers in the high-order test at $c=1/16$, that $\log(1+L_n)\le(1-\epsilon)\log(1+L_m)$ for one absolute $0<\epsilon<1$. This would give every nontorsion unit the bound $`\log M\ge\min(1/16,\,2\epsilon\log2/(1+\epsilon))`$. Indeed a smaller unit would supply the split-prime construction above, where the observed ratio tends to a strictly larger number. This uniform contraction between the two measured caps is open.

## A uniform error for growing degrees

In (1) the error can be taken to be **$`O(D^2)`$ with an absolute implied constant**, uniformly for $H\le1/16$ and $D^2=o(n)$. In fact the same cap estimate works for any three distinct reductions of the same irreducible unit polynomial at $p$. Use $P_\beta$ for that minimal polynomial, $\alpha_i$ for its $D$ roots, $r_i=|\alpha_i|$, $M=e^H$, and $\Delta=|\mathop{\mathrm{disc}}(P_\beta)|$.

First control roots arbitrarily close to the unit circle. The pair-product polynomial $\prod_{i,j}(Z-\alpha_i\alpha_j)$ is monic integral. Remove its full factor at one and evaluate the result there. The resulting nonzero integer contains every factor $1-r_i^2$ for $r_i\ne1$, using the pair indexed by a root and its complex conjugate. The absolute product of the omitted factors is at most $2^{D^2}M^{2D}$ by bounding each above by $2\max(1,r_i)\max(1,r_j)$. Also $\prod_i(1+r_i)\le2^D M$. Thus $\prod_{r_i\ne1}|1-r_i|$ is at least $2^{-D^2-D}M^{-2D-1}$. The geometric series at every off-circle place satisfies $\max(1,r_i)^{k-1}\le s_i\le\max(1,r_i)^k/|1-r_i|$. The unit-circle radii are exactly $k$. Together these give

~~~math
              k^u e^{(k-1)H}\le V\le k^u e^{kH+O(D^2)} .
~~~

For the inner product box of the zonotope use the individual coordinate factors

~~~math
 c_i=\frac{|P_\beta'(\alpha_i)|}{D\,2^D M},\qquad
 C_i=2D\max(1,r_i)^{2D}.
~~~

The first $D$ powers contain the product of radii $c_i$ in their real coefficient zonotope. Indeed the Lagrange interpolation basis for coordinate $i$ has coefficients bounded by $2^D M/|P_\beta'(\alpha_i)|$. Interpolation of conjugate-symmetric values in the indicated product gives real coefficients of magnitude at most one. The complete blocks of $D$ powers therefore contain the product of radii $a_i=c_i s_i/C_i$, since $s_i\le C_i\sum_{0\le b<\lfloor k/D\rfloor}r_i^{bD}$ when $k\ge D$. All products over coordinates count complex places twice.

Scale this last product by $T$ with $T^D=2^D p\sqrt\Delta/\prod_i a_i$. Its volume exceeds $2^D$ times the covolume of $I$, which is $2^{-r_2}p\sqrt\Delta$ with $r_2$ complex pairs. Minkowski gives a nonzero $w\in I$ in the product and $|N(w)|\le 2^D p\sqrt\Delta$. The Vandermonde determinant bound gives $\sqrt\Delta\le D^{D/2}M^{D-1}$ by bounding the Euclidean row norms. Thus $p>2^D\sqrt\Delta$ for $D^2=o(n)$ and large $n$, ensuring the separating relation by comaximality as above. The interpolation factors satisfy $`\prod_i c_i=\Delta/(D\,2^D M)^D`$ and $\prod_i C_i\le(2D)^D M^{2D}$. Hence $T^D\le (p/V)\exp(O(D^2))$. Integer cofactor rounding adds at most $2^D M$ to the coefficient bound $T$. Since $\log(p/V)\gg n$ at $k=m,n$ in this regime, taking logarithms of the rounded upper bound and the integer lower bound from $(p/V)^{1/D}$ changes $D\log L_k-\log(p/V)$ by at most $O(D^2)$. This proves the asserted uniform error.

It follows that the degree is recovered by nearest integer whenever $D^3+D^2\log n=o(n)$, in particular if $D=o(n^{1/3})$. Indeed $D W=\log p-u\log n+O(D^2)$ and $u\le D$, so the error in $(\log p)/W$ is $O((D^3+D^2\log n)/n)=o(1)$. With $D$ known, the error for the neutral conjugate count is $O(D^2/\log n)$ and the error for log measure from the two caps is $O(D^2/n)$. In particular the neutral count is exact by rounding whenever $D^2=o(\log n)$.
