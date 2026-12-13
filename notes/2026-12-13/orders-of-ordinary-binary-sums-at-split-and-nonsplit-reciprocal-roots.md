# Orders of ordinary binary sums at split and nonsplit reciprocal roots

For an odd prime $`p`$, let $`U_p=\{x\in\mathbb F_{p^2}^\times:x^{p+1}=1\}`$. If $`x\in U_p`$ and $`W(T)=T^jW(T^{-1})`$ is a palindrome with $`j\ge1`$ and $`W(x)\ne0`$, then

```math
         W(x)^{p-1}=x^{-j},\qquad
         \mathop{\rm ord} W(x)\ge
             \frac{\mathop{\rm ord}x}{\gcd(j,\mathop{\rm ord}x)} .       \tag{1}
```

At width $`n=\lceil\log_2p\rceil`$ the index is at most $`2n-2`$. Thus for $`\mathop{\rm ord}x>\sqrt p`$, no reduction on this nonsplit torus can produce a nonzero palindrome of order at most $`p^{1/2-\eta}`$ for any fixed $`\eta>0`$ and sufficiently large $`p`$. This is deterministic. It follows directly from $`x^p=x^{-1}`$. [Small-order test at split roots](when-one-palindromic-subset-sum-of-small-order-forces-binary-growth.md)

## Both multiplicative projections for a moving binary word

On dyads $`X=2^k<p\le2X`$ put $`n=k+1`$. Fix any $`T=T(X)\ge2`$ and $`L=L(X)\ge1`$ with $`\ln(TL)=o(\ln X)`$. On a density-one set of primes the following conclusions hold simultaneously for every reciprocal nontorsion algebraic unit $`\alpha`$ with at most $`T`$ distinct native binary sums at this width. For a binary word write $`b=W(\alpha)\ne0`$, let $`\iota(\alpha)=\alpha^{-1}`$, and suppose both

```math
                          u=b\iota(b),\qquad v=\iota(b)/b
```

are nontorsion. At all roots below require $`W(x)W(x^{-1})\ne0`$.

- At any nonsplit root $`x\in U_p\setminus\{\pm1\}`$ of the minimal polynomial, $`\mathop{\rm ord}W(x)>pL`$.
- At split roots $`x,x^{-1}\in\mathbb F_p^\times`$, both ordinary readings have order greater than $`\sqrt p L`$, and the subgroup they generate has order greater than $`p^{2/3}L`$.

If $`\alpha`$ has a positive real conjugate other than one, these statements apply to **every binary word with at least two ones**. Indeed reciprocity gives a positive conjugate $`c>1`$. Then $`W(c)>W(c^{-1})>0`$ and Cauchy–Schwarz gives $`W(c)W(c^{-1})\ge W(1)^2\ge4`$. Thus neither projection is torsion. In particular this applies to Salem sources. For any one fixed such source, the conclusions also hold without a native support cutoff if the words are restricted to an arbitrary family of size $`X^{o(1)}`$ in each dyad. This includes all words with at least two and at most $`k_n=o(n)`$ ones, by the binomial count.

## Counting the exceptional primes

Put $`l=\lceil\log_2(2T)\rceil`$, which is at most $`n`$ eventually. Two width-$`l`$ binary words agree at each source in the theorem. Removing the initial monomial of their difference gives a signed polynomial with leading and constant coefficients of absolute value one. All candidate irreducible factors occur on a list of size at most $`l3^l=X^{o(1)}`$, with degree below $`l`$ and Mahler measure at most $`\sqrt l`$ by Parseval and Jensen. Fix one complex root per factor. All conjugates share the same labelled word equalities. Each factor supplies at most $`T`$ distinct native $`b`$, hence at most $`T`$ pairs $`(u,v)`$. For a fixed source and $`X^{o(1)}`$ prescribed words the same list bound holds directly.

At either type of root, exclude small orders of the reductions of $`u,v,b,\iota(b)`$ when the element is nontorsion. For $`v`$ an order dividing $`a`$ forces $`p`$ to divide the absolute norm of $`\iota(b)^a-b^a`$. For the integral elements use the difference of their $`a`$th power and one. These differences are nonzero and their logarithmic norms are $`O(a n\ln(2n))`$ uniformly on the catalogue, with a source-dependent constant in the separate fixed-source assertion. Indeed at conjugate $`z`$, $`|W(z)|\le n\max(1,|z|)^{n-1}`$, and the embedding sums of the positive logarithms for $`b`$ and $`\iota(b)`$ are each at most $`d\ln n+(n-1)\ln M(\alpha)`$. The order count through $`y`$ costs at most $`X^{o(1)}(1+y)^2`$ dyadic primes over the whole list. All the counts are over rational primes admitting even one such reduction.

For the split subgroup, $`u,v`$ are multiplicatively independent. Applying $`\iota`$ to any relation fixes $`u`$ and inverts $`v`$, forcing an even power of each to equal one. If their joint reduced subgroup has size at most $`y`$, two exponent vectors in $`[0,\lceil\sqrt y\rceil]^2`$ give the same value. Each nonzero difference $`(i,j)`$ of such vectors makes $`p`$ divide a nonzero norm. Indeed $`u^iv^j=b^{i-j}\iota(b)^{i+j}`$, so move the negative powers to the other side before subtraction. The norm charge per vector has logarithm $`O((1+\sqrt y)n\ln(2n))`$ by the same embedding bound. There are $`O(1+y)`$ difference vectors. The exceptional prime count is $`X^{o(1)}(1+y)^{3/2}`$ for all candidates. [Order sieve for finitely generated groups and its square-root threshold](https://arxiv.org/pdf/2106.09813#page=1)

Choose the cutoffs $`y_1=X^{1/2-o(1)}`$ and $`y_2=X^{2/3-o(1)}`$ so that the preceding two exceptional counts are each $`o(X/\ln X)`$. This is possible since the catalogue, its size threshold and all polynomial factors in $`n`$ were fixed before choosing the cutoffs. Use the first count only for projections in a cyclic group of order $`p-1`$ or $`p+1`$. This applies to $`u,v`$ at nonsplit roots, and to all four elements at split roots. The second count is used only for a subgroup of $`\mathbb F_p^\times`$. Ford's shifted-prime divisor estimates exclude another $`o(X/\ln X)`$ primes where $`p-1`$ or $`p+1`$ has a divisor between $`y_1`$ and $`\sqrt{2X}L`$. For divisors of $`p-1`$ between $`y_2`$ and $`(2X)^{2/3}L`$ apply the same estimates to their complementary divisors, lying between $`X^{1/3-o(1)}`$ and $`X^{1/3+o(1)}`$. In both applications the lower endpoint is below $`\sqrt{3X}`$, and the ratio of the logarithms of the endpoints tends to one. One may enlarge the intervals by a factor two at each end. [Ford, Theorems 1(v) and 6](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf#page=12)

At a nonsplit root the two projections reduce to $`W(x)^{p+1}`$ and $`W(x)^{p-1}`$. Their orders have product dividing $`\mathop{\rm ord}W(x)`$. To see this write $`m=\mathop{\rm ord}W(x)\mid(p-1)(p+1)`$. For each prime, its exponent in $`\gcd(m,p-1)\gcd(m,p+1)`$ is at least its exponent in $`m`$. Since the projected orders are $`m/\gcd(m,p\pm1)`$, their product divides $`m`$. Both exceed $`\sqrt p L`$ on the retained primes, proving the claimed bound. At a split root the subgroup generated by the two ordinary readings contains both projections, which proves the split assertion. For instance at $`p=13`$ let $`x^2-3x+1=0`$ in $`\mathbb F_{169}`$. For $`W=1+T`$ the respective orders of $`W(x)`$, $`W(x)^{14}`$ and $`W(x)^{12}`$ are 56, four and 14.

## A consequence stated using only the observed small support

Given the same $`T,L`$, on a density-one set every nonsplit root $`x`$ of order greater than $`\sqrt p`$ with at most $`T`$ ordinary binary subset sums has an integer $`m\le2l^2`$ such that every nonzero ordinary subset sum $`a`$ satisfies

```math
             \mathop{\rm ord}(a)>pL
                     \quad\text{or}\quad a^m\in\mathbb F_p^\times\cup U_p.
```

Indeed the short prefix collision modulo $`p`$ supplies a factor on the same list with $`P(x)=0`$. It is nontorsion, since a cyclotomic factor of order $`h`$ would have $`\varphi(h)\ge\sqrt{h/2}\gg p^{1/4}`$. Frobenius gives $`P(x^{-1})=0`$, so nonreciprocal candidates cost only the prime divisors of their nonzero reciprocal resultants. Their logarithms are $`O(n^2)`$ by the coefficient bound $`2^l\sqrt l`$ and the resultant determinant. For any candidate with more than $`T`$ native values, choose $`\lfloor T\rfloor+1`$ distinct native representatives. Their pairwise differences have nonzero norms of logarithm $`O(n\ln(2n))`$. Excluding $`X^{o(1)}`$ primes over all pairs and candidates forces the selected factor to have at most $`T`$ native values. Use $`m=|\mu(\mathbb Q(\alpha))|`$. The inequality $`\varphi(m)\ge\sqrt{m/2}`$ gives $`m\le2l^2`$. If either native projection is torsion its $`m`$th power is one, giving one of the two indicated subgroups upon reduction. The other case was proved above.

For a palindrome of index $`1\le j\le2n-2`$, the exception $`a^m\in\mathbb F_p^\times`$ is impossible. Indeed (1) would give $`x^{jm}=1`$ although $`jm<\sqrt p`$ eventually. The other exception gives $`a^{m(p+1)}=1`$. Substituting $`a^{p+1}=a^2x^{-j}`$ yields $`a^{2m}=x^{jm}`$. Consequently **at most $`2m`$ distinct values per reflection center**, and at most $`4nm`$ across all centers, can have order at most $`pL`$. If $`L\ge3n^2`$, membership in the exceptional union for any ordinary word conversely implies order at most $`pL`$, since its order divides $`m(p-1)`$ or $`m(p+1)`$.

At a fixed reciprocal source, a Chebotarev condition of positive prime density can be intersected with the density-one conclusions for the specified families. These order estimates leave open both exceptional sparse sets of primes and a uniform positive lower bound for the ordinary binary support exponent. [Conditional almost-maximal orders for fixed degree-two algebraic numbers](https://arxiv.org/pdf/2106.09813#page=3)
