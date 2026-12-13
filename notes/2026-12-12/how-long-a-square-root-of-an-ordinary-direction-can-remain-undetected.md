# How long a square root of an ordinary direction can remain undetected

Write $`D_t(z)`$ for all sums of $`1,z,\ldots,z^{t-1}`$ with coefficients $`-1,0,1`$. These are exactly the differences of pairs of ordinary binary words. A nonzero ratio of two such sums belongs to the direction set $`R_t(z)`$.

## The exact first width at an odd radical

Let $`u=v^2`$ with $`v\in K=\mathbb Q(u)`$. Suppose $`z^q=u`$ has relative degree $`q=2h+1\ge3`$ over $`K`$. Then $`W=vz^{-h}`$ is a square root of $`z`$ in $`K(z)`$. Its least width as a ratio of two signed sums is

```math
 1+\min_{A(u)=vB(u)\ne0}
       \max\{q\deg A,\ h+q\deg B\},
```

where the polynomials $`A,B`$ have signed coefficients. An empty minimum gives infinite width. Changing the sign of the root gives the same width.

To prove the formula, write $`F(z)=\sum_{i<q}z^iF_i(u)`$ and similarly for $`G`$. The $`q`$ basis coordinates are independent. The equality $`F(z)=WG(z)\ne0`$ therefore gives at least one nonzero coordinate relation. A denominator coordinate $`j\ge h`$ gives $`F_{j-h}=vG_j`$ at $`u`$. Its word endpoints have exponents at least $`q\deg F_{j-h}`$ and $`h+q\deg G_j`$. A denominator coordinate $`j<h`$ gives $`F_{j+h+1}=v^{-1}G_j`$ at $`u`$. Swapping these two coefficient polynomials gives the same lower bound with $`A=G_j`$, $`B=F_{j+h+1}`$, as the second coordinate now starts at least at $`h+1`$. Conversely any pair in the minimum supplies the signed words $`A(z^q)`$ and $`z^hB(z^q)`$. This proves equality.

## Two marks at one prime

Suppose the Mahler infimum vanishes. There are constants $`c,\eta>0`$ such that at least a fraction $`\eta`$ of primes in each sufficiently large dyad carry two ordinary marks $`y_+,y_-`$ with all of the following properties. Put $`m=\lfloor(\log_2p)/2\rfloor`$.

- Each mark has odd order greater than $`p^{1/3}`$ and satisfies $`0.18m\le\log|A_m(y_\pm)|\le0.20m`$.
- At both marks the binary words of width $`\lfloor cm\rfloor`$ all evaluate distinctly. Neither mark has a square root among its directions at this width.
- At full width the canonical square root of $`y_+`$ lies in $`R_m(y_+)`$, and neither square root of $`y_-`$ lies in $`R_m(y_-)`$.

Here $`c`$ is fixed before the dyad varies. In particular squarehood at full width can remain invisible to all binary collisions and all square-root equations at a positive fraction of the word width.

Take a primitive, power-stable unit $`\beta`$ of arbitrarily small $`H=\log M(\beta)>0`$ in $`K=\mathbb Q(\beta)`$. Primitivity refers to its vector in the free abelian group of units modulo torsion. Choose a positive even $`k_+`$ and a positive odd $`k_-`$ with both $`k_\pm H`$ in $`[0.19,0.195]`$. Put $`u_\pm=\beta^{k_\pm}`$. Both units generate $`K`$. The first has the square root $`v=\beta^{k_+/2}`$, while the second is nonsquare by primitivity. For both units and all sufficiently large $`t`$, the native support sizes $`Y_t^\pm=|A_t(u_\pm)|`$ have $`0.18<\log Y_t^\pm/t<0.20`$. Also $`v`$ lies in $`R_b(u_+)`$ for some fixed $`b`$ by the embedding box estimate for $`A_t(u_+)+vA_t(u_+)`$. [Source normalization, binary bounds and slope representation](one-prescribed-power-of-a-slope-of-the-ordinary-subset-sum-grid.md#ordinary-witnesses-in-the-fixed-size-window)

Choose an integer $`B>b+2`$ beyond the threshold for both support bounds. Fix the dyad $`[X,2X)`$ with $`X=2^n`$, and choose the largest prime $`q\le m/B`$. For all large $`m`$, Bertrand's postulate gives $`m/(2B)<q\le m/B`$. Increase $`m`$ so that $`q`$ is odd and coprime to $`k_+k_-`$. Adjoin $`\alpha`$ with $`\alpha^q=\beta`$. This extension has degree $`q`$. Indeed the relative norm of $`\alpha`$ from an extension of degree $`e<q`$ would give $`N(\alpha)^q=\beta^e`$, contrary to the primitive unit vector. The same argument applied to $`u_\pm`$ gives relative degree $`q`$ for $`z_\pm=\alpha^{k_\pm}`$ with $`z_\pm^q=u_\pm`$. Thus $`K(z_\pm)=K(\alpha)`$. The norm of $`z_-`$ to $`K`$ is $`u_-`$, ruling out any square root in this extension.

Separating exponents modulo $`q`$, the native support of each $`z_\pm`$ at width $`m=q a+r`$, $`0\le r<q`$, has cardinality $`(Y_a^\pm)^{q-r}(Y_{a+1}^\pm)^r`$. Since $`a\ge B`$, both satisfy the size window. All native binary words of width at most $`q`$ evaluate distinctly. For the positive root the exact width formula bounds its first appearance below by $`h+1`$ and above by $`1+q(b-1)+h\le m`$, where $`h=(q-1)/2`$. Thus one may take $`c=1/(10B)`$.

For simultaneous reduction first take a positive fraction of primes admitting a degree-one reduction of the fixed $`\beta`$ of odd order. Remove primes where the reduction order is at most $`\max(k_+,k_-)(2X)^{1/3}`$, using the nonzero norms of $`\beta^j-1`$ through this threshold. Their product has log absolute value $`O_\beta(X^{2/3})`$, with the fixed exponents absorbed in the constant. Also remove $`p\equiv1\pmod q`$, losing $`O(X/(q\log X))`$ primes by Brun–Titchmarsh. Then the unique $`q`$th root of $`\bar\beta`$ in its odd-order group gives a reduction of $`\alpha`$. The reductions of $`z_\pm`$ both have odd order greater than $`p^{1/3}`$. On the positive branch $`W=vz_+^{-h}`$ reduces inside that same odd-order group, and hence to the canonical square root. [Odd-order density and radical prime selection](comparing-two-dilates-of-the-same-subset-sums-at-one-prime.md#odd-order-and-simultaneous-reduction)

Finally, for each of the two native marks choose one word per endpoint at width $`m`$. Exclude the nonzero norms of all pair differences and of $`a^2-z_\pm b^2`$ for all pairs of nonzero signed differences of the endpoints. Each nonzero norm has log absolute value $`O_\beta(m\log(2m))`$. Indeed the degrees are $`q[K:\mathbb Q]=O_\beta(m)`$ and $`\log M(z_\pm)=\log M(u_\pm)`$ by their full relative degrees. Since each list has at most $`e^{0.20m}`$ endpoints, this removes $`O_\beta(e^{0.80m}m\log(2m))=o(X/\log X)`$ primes. At every remaining prime the two binary partitions and, at every width through $`m`$, the existence or absence of a square-root direction agree with the native calculations. The argument also transfers the exact first width for $`y_+`$.

## The entire multiplication table on short directions

The same pair of marks can be chosen so that every multiplicative relation of the following sizes has the same answer at both marks and in $`\mathbb Q(T)`$. Fix $`c=1/(10B)`$ as above. Take any integers $`L,t\ge1`$ with $`Lt\le cm`$, and $`|a|\le cm`$. On each side take $`L`$ ratios of nonzero signed words of width $`t`$. Compare their products after multiplying one side by the distinguished power $`T^a`$. At each of the two marks the products agree precisely when the rational functions agree identically. This holds simultaneously in $`L,t,a`$ and in the individual words. In particular all short direction equalities and all incidences under the distinguished multiplicative step are the same on the two grids.

Indeed a failed formal comparison gives a nonzero integral cross difference of degree at most $`2L(t-1)+|a|\le3cm<q`$ after clearing a negative power of $`T`$. This stays nonzero at both native radicals by their relative degree. Nonzero denominators survive by the binary partition transfer. At each native radical the integer norm of a cross difference has log absolute value at most $`d'\log 2+2Ld'\log(2t)+(2L(t-1)+|a|)\log M(z_\pm)`$, where $`d'=q[K:\mathbb Q]`$. This is polynomial in $`m`$. There are at most $`3^{4Lt}`$ choices of its signed words and polynomially many choices of the three integers. Deleting the prime divisors of all these nonzero norms costs at most $`3^{4cm}\mathop{\mathrm{poly}}(m)=o(X/\log X)`$ primes. This leaves the earlier positive fraction.

For concrete field calculations outside the prescribed size window, take $`u=v^2`$ with $`v`$ the golden ratio, or the plastic number. In the first case $`v=u-1`$ and $`v\ne\pm1`$, giving first radical width $`q+1`$. In the second $`v(u-1)=1`$ and $`v=u^2-u`$ has degree two in the basis of the cubic $`u`$, so the exact first radical width is $`q+1+h`$. The verifier enumerates the words directly for $`q=3,5`$. [Finite verification](verify_dyadic_square_witnesses.py)
