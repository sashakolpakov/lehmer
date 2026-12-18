# Forcing an equilateral triangle among ordinary subset sums

For a nonzero element $`x`$ of a field, write $`S_n(x)`$ for the set of sums of the first $`n`$ powers $`1,x,\ldots,x^{n-1}`$ with coefficients in $`\{0,1\}`$. In $`\mathbb F_p`$ set $`n=\lceil\log_2p\rceil`$. Call a triple *equilateral* if it is the image of the three distinct cube roots of unity under $`z\mapsto b+sz`$ with $`s\ne0`$.

**Reduction.** The positive Mahler gap for nontorsion algebraic units is equivalent to the following assertion. There exist $`c>0`$ and a set of primes of natural relative density one such that, at every sufficiently large prime of that set, every $`x\in\mathbb F_p^\times`$ satisfying

~~~math
 \sqrt p<\mathop{\mathrm{ord}}_p(x)\le (p-1)/2,\qquad
 S_n(x)\text{ contains an equilateral triple}
~~~

satisfies $`|S_n(x)|\ge e^{cn}`$. The same equivalence holds with an equilateral triple replaced by any one prescribed ordered shape $`(1,\zeta,\xi)`$ of distinct roots of unity of fixed joint order $`t`$. In this case the observed triple must be an affine image of their reductions for some embedding $`\mu_t\hookrightarrow\mathbb F_p^\times`$. The constant may depend on the prescribed shape.

## Which triangles occur in characteristic zero

Let $`\alpha`$ be a nontorsion algebraic unit, $`K=\mathbb Q(\alpha)`$ and $`H=\ln M(\alpha)`$. Suppose

~~~math
                   (1-e^{-4H})/2>H.                                  \tag{1}
~~~

This includes $`0<H\le1/4`$ by strict concavity and the values at $`0`$ and $`1/4`$. Then for **each** $`R\in K\setminus\{0,1\}`$ there are a width $`N`$ and three distinct $`a_i\in S_N(\alpha)`$ with $`(a_2-a_0)/(a_1-a_0)=R`$. Conversely every ratio of such a triple belongs to $`K`$. The width may depend on $`\alpha`$ and $`R`$.

Take $`q=2^j`$ with $`j`$ the first index for which $`\beta=\alpha^q`$ satisfies $`\mathbb Q(\beta)=\mathbb Q(\beta^2)`$. Such an index exists by decreasing degrees. Every preceding inclusion has index exactly two, so $`[K:\mathbb Q(\beta)]=q`$ and the first $`q`$ powers of $`\alpha`$ are a basis over $`\mathbb Q(\beta)`$. By the degree formula for absolute logarithmic height, $`\ln M(\beta)=H`$ and $`\ln M(\beta^2)=2H`$. Put $`B_m=S_m(\beta^2)`$ and $`A_m=\sum_{i=0}^{q-1}\alpha^i B_m`$, where the summands vary independently. The basis gives $`|A_m|=|B_m|^q`$, and the ordinary word estimate gives

~~~math
         \liminf_{m\to\infty} m^{-1}\ln |B_m|
                      \ge (1-e^{-4H})/2 .
~~~

The digits of $`A_m`$ occupy the first $`q`$ positions in each block of $`2q`$ positions. The digits of $`\beta A_m`$ occupy the other $`q`$. Thus $`A_m+\beta A_m\subseteq S_{2qm}(\alpha)`$. [Ordinary word estimate](../2026-12-14/the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md#the-sharp-comparison-in-characteristic-zero)

For fixed $`R`$ and $`d=[K:\mathbb Q]`$, the image $`RA_m+\beta A_m`$ has size at most

~~~math
                   C_{\alpha,R}(1+m)^d e^{2qmH}.                        \tag{2}
~~~

Indeed, a fixed positive integer clears the denominator of $`R`$. After this scaling the image consists of algebraic integers, and in each embedding $`\sigma`$ its coordinates have absolute value at most $`C_{\alpha,R}(1+m)\max(1,|\sigma\alpha|)^{2qm}`$. Attach a bounded fundamental cell of the integer lattice in Minkowski space to each point. The cells have disjoint interiors and lie inside the box enlarged by a fixed amount in each real coordinate. The two real coordinates of each complex embedding count twice in the volume. Multiplying the bounds gives (2).

By (1) the number $`|A_m|^2`$ of inputs exceeds (2) for all sufficiently large $`m`$. A collision $`Ru+\beta v=Ru'+\beta v'`$ gives $`R(u-u')=\beta(v'-v)`$ with both differences nonzero. Take $`a_0=u'+\beta v`$, $`a_1=u+\beta v`$, and $`a_2=u'+\beta v'`$. These are ordinary endpoints of width $`2qm`$ with the required ratio.

For the prescribed shape take $`R=(\xi-1)/(\zeta-1)`$. The native triple exists exactly when $`\mu_t\subset K`$ under (1), since $`\mathbb Q(R)=\mathbb Q(\mu_t)`$. An affine map realizing the shape has scale $`(a_1-a_0)/(\zeta-1)`$ and sends $`1`$ to $`a_0`$. A fixed witness persists at every greater width by padding with zeros. [Recovering the cyclotomic field from the ratio](three-ordinary-subset-sums-in-an-affine-copy-of-roots-of-unity.md#recovering-the-roots-of-unity-from-three-points)

## Forcing the prescribed shape at primes with slow growth

Assume there are nontorsion units of arbitrarily small positive log Mahler measure. Fix $`\epsilon>0`$ and choose $`h>0`$ with $`\varphi(t)h<\min(1/4,\epsilon)`$. Among nontorsion units of log measure at most $`h`$ choose $`\alpha`$ of least degree and write $`K=\mathbb Q(\alpha)`$. Every positive power of $`\alpha`$ generates $`K`$. Indeed, if $`L=\mathbb Q(\alpha^k)`$ were proper and $`e=[K:L]`$, the relative norm $`\nu=N_{K/L}\alpha`$ would satisfy $`\nu^k=(\alpha^k)^e`$. Writing $`h_{\rm abs}`$ for absolute logarithmic height, this gives $`h_{\rm abs}(\nu)=e h_{\rm abs}(\alpha)`$ and hence $`\ln M(\nu)\le [L:\mathbb Q]e h_{\rm abs}(\alpha)=\ln M(\alpha)`$. The nontorsion unit $`\nu`$ would have smaller degree.

For a primitive $`t`$th root of unity $`\omega`$, put $`\gamma=\omega\alpha`$. Since $`\gamma^t=\alpha^t`$, its field contains $`\alpha`$ and $`\omega`$, so $`\mathbb Q(\gamma)=K(\mu_t)`$. Its absolute height equals that of $`\alpha`$ and $`H_\gamma=\ln M(\gamma)\le\varphi(t)h`$. The preceding construction gives three fixed ordinary words in $`\gamma`$ realizing the prescribed shape. In particular this works for equilateral triples even if $`K`$ has a real embedding.

Take primes splitting completely in the splitting field of $`P(T^2)`$, where $`P`$ is the minimal polynomial of $`\gamma`$. These primes have positive natural relative density by Chebotarev. Exclude the finite set of primes dividing $`2t`$, the discriminant, or norms of nonzero pair differences in the witness. At each remaining prime choose a residue map $`\mathcal O_{\mathbb Q(\gamma)}\to\mathbb F_p`$ and let $`x`$ be the image of $`\gamma`$. The prescribed roots retain their orders. For large $`p`$ the three reduced words are distinct in $`S_n(x)`$. Also $`x`$ is a square, so its order divides $`(p-1)/2`$.

The primes at which any root of this fixed $`P`$ has order at most $`\sqrt p`$ have density zero. For $`X<p\le2X`$ and $`Y=\sqrt X/\ln X`$, primes giving order at most $`Y`$ divide the product of $`N_{\mathbb Q(\gamma)/\mathbb Q}(\gamma^j-1)`$ for $`1\le j\le Y`$. Its log absolute value is $`O_\gamma(Y^2)`$, so these primes number $`O_\gamma(X/(\ln X)^3)`$. An order between $`Y`$ and $`\sqrt{2X}`$ gives a divisor of $`p-1`$ in that interval. Ford's shifted-prime divisor estimate bounds the proportion of such primes by $`o(1)`$ since $`\ln(\sqrt{2X}/Y)/\ln Y\to0`$. Removing both sets preserves positive density. [Shifted-prime divisor estimate with hypotheses](../2026-12-15/ordinary-subset-sum-growth-through-orders-above-the-square-root.md#removing-the-remaining-narrow-interval-of-divisors)

Reduction can only decrease the number of endpoints. Applying the conjugate box count above to a single ordinary word gives

~~~math
 |S_n(x)|\le |S_n(\gamma)|
            \le C_\gamma(1+n)^{[\mathbb Q(\gamma):\mathbb Q]}e^{nH_\gamma}
            < e^{\epsilon n}
~~~

for all sufficiently large primes in this positive-density set. The field is fixed before the primes tend to infinity. Its splitting density and the first width realizing the shape may depend on $`\epsilon`$. Taking $`\epsilon<c`$ contradicts the proposed density-one assertion.

Conversely, suppose a positive Mahler gap holds. If the asserted lower bound failed even over all sufficiently large primes, there would be a sequence of eligible marks with $`g=n^{-1}\ln|S_n(x)|\to0`$. The full-width lifting theorem associates to each sufficiently late mark a nontorsion algebraic unit of log Mahler measure $`O(g)`$, contradicting the gap. Its order hypothesis holds since $`\mathop{\mathrm{ord}}_p(x)>\sqrt p\ge n`$ for large $`p`$. [Full-width lifting bound](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width)

The remaining question for the equilateral test is a uniform positive lower exponent at the marked primes. The three witnesses above can use positions throughout the word. A bound whose exponent deteriorates with their width would require additional control. [Existing estimate for a witness of bounded width](three-points-of-a-short-binary-power-cube-in-an-affine-multiplicative-subgroup.md)
