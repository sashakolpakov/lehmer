# Sharp comparison of digit alphabets for subset sums

Let $`g_1,\ldots,g_n`$ be elements of any abelian group. Write $`A`$ for their binary subset sums and $`rA`$ for the sums with each digit in $`\{0,\ldots,r\}`$. For positive integers $`r<h`$,

```math
      |hA|\le |rA|^{\log(h+1)/\log(r+1)}.                              \tag{1}
```

**Equality holds exactly when all $`h`$-digit sums are distinct after zero generators are deleted.** In particular $`|A+A|\le |A|^{\log_2 3}`$, with free cubes attaining the exponent in every dimension. The same comparison applies to signed differences since the values of the digits $`-j,\ldots,j`$ are a translate of $`2jA`$.

## Counting the larger words

Write $`[r]=\{0,\ldots,r\}`$. For each value, choose the lexicographically least representing word in its digit box. Let $`B\subset[r]^n`$ be the chosen smaller words. For $`0\le t\le h`$ set

```math
       I_t=[\max(0,t-h+r),\,\min(r,t)]\cap\mathbb Z .
```

If $`u`$ is a chosen larger word, then $`\prod_i I_{u_i}\subset B`$. Every word $`v`$ in that product is an $`r`$-digit summand of $`u`$ with $`u-v\in[h-r]^n`$. Replacing $`v`$ by a lexicographically smaller word of equal value would lower $`u`$ within its own box.

For *any* $`B\subset[r]^n`$ let $`J(B)`$ count the $`u\in[h]^n`$ satisfying this product containment. Put $`c=\log(h+1)/\log(r+1)>1`$. In one coordinate, a proper subset $`E\subsetneq[r]`$ contains at most $`|E|`$ of the intervals $`I_t`$, counted with their labels. Indeed, take $`e\notin E`$. If $`I_t\subset E`$, then either $`t<e`$, in which case map $`t`$ to $`t\in E`$, or $`t>e+h-r`$, in which case map it to $`t-h+r\in E`$. This is an injection. The full set contains all $`h+1`$ intervals.

Induct on the number of coordinates, starting from the empty product. Let $`B_i`$ be the slices of $`B`$ in one coordinate and $`a_i=|B_i|`$. In slice $`t`$ of the larger box the other coordinates require containment in $`\bigcap_{i\in I_t} B_i`$. Induction and the one-coordinate count applied at every level of $`a_i^c`$ give

```math
 \begin{aligned}
   J(B)&\le \sum_{t=0}^h \min_{i\in I_t} a_i^c
       \\&\le \sum_{i=0}^r a_i^c+(h-r)\min_{0\le i\le r}a_i^c
        \le \left(\sum_{i=0}^r a_i\right)^c .
 \end{aligned}
```

For the middle inequality, integrate the number of contained intervals in $`E_y=\{i:a_i^c>y\}`$ over $`y\ge0`$. The bonus $`h-r`$ occurs only while $`E_y=[r]`$. For the last inequality start with all $`a_i`$ equal to their minimum, where equality holds. Increasing any of the other entries increases $`(\sum_i a_i)^c-\sum_i a_i^c`$ as long as another entry is positive. This proves $`J(B)\le |B|^c`$ and hence (1).

For equality with nonempty $`B`$, the final inequality forces either exactly one positive slice or all sizes equal and positive. In the latter case equality in the intersection bounds forces all slices to coincide, since each adjacent pair $`i,i+1`$ belongs to $`I_{i+1}`$. In the former case the slice must be at an endpoint, as an interior singleton contains no $`I_t`$. In both cases the remaining slice attains equality in the lower dimension. Thus $`B`$ is a product of full sides and fixed endpoints. For chosen representatives it contains the all-zero word, so all fixed endpoints are zero.

If there are $`d`$ full sides, every chosen larger word is supported on those $`d`$ axes. Equality forces all $`(h+1)^d`$ larger words on them to have distinct values. Suppose an omitted generator were nonzero. Its smaller representative on the full axes has a coordinate $`1\le b_i\le r`$. Add $`r+1-b_i`$ copies of generator $`i`$ to this omitted generator. Its value belongs to $`rA`$ by using the omitted site separately. Its full-axis expression has coordinate $`r+1`$ at $`i`$, and thus cannot equal its smaller representative by injectivity in the $`h`$-box. This contradiction proves the equality criterion. Its converse follows by counting words.

## Exact reduction of a longer digit alphabet

Fix $`C>0`$, put $`n=\lceil C\log p\rceil`$, and write $`S_n(x)`$ for the binary sums of the first $`n`$ powers of $`x`$. A multiplier in $`\mathbb F_p^\times`$ is eligible if its multiplicative order is at least $`(\log_2 p)^2`$. For fixed $`j\ge1`$ assume

```math
       0\lt\delta\lt C\log 2,\qquad
       \big(1+\log_2(2j+1)\big)\delta\lt1 .                              \tag{2}
```

Outside a set of primes of density zero, every eligible $`x`$ with $`|S_n(x)|\le p^\delta`$ is the reduction of a unique monic irreducible nontorsion unit polynomial $`P`$ among those with $`|S_n(\alpha_P)|\le p^\delta`$, where $`P(\alpha_P)=0`$. Every residue root of every such $`P`$ occurs. Under each reduction, two $`j`$-digit words agree exactly when they do at $`\alpha_P`$. For binary words (2) allows every $`\delta<1/\log_2 6`$ subject to $`\delta<C\log 2`$.

Here are the estimates needed from the fixed-exponent inverse theorem. On a dyad $`X<p\le2X`$, write $`M=(2X)^\delta`$ and fix one of the $`O_C(1)`$ possible widths. The candidate list has $`O_C(nM)`$ polynomials of degree $`d<n`$ and multiplicative Mahler measure $`M(P)\le\sqrt n`$. Up to $`O_C(M^2(\log X)^{O(1)})`$ exceptional pairs, a small-support multiplier has a candidate with native binary support of size $`s_P\le2p^\delta`$. Disjointness of the root sets, eligibility of roots of nontorsion candidates and inclusion of all small native sources use only $`2\delta<1`$ and $`\delta<C\log2`$. [Fixed-exponent inverse theorem, estimates (3)–(6) and root-set checks](counting-small-binary-supports-at-a-fixed-positive-exponent.md)

For a candidate with $`s_P\le2M`$, all differences of two $`j`$-digit values at $`\alpha_P`$ form a translate of $`2j S_n(\alpha_P)`$. By (1) there are at most $`(2M)^{\log_2(2j+1)}`$ distinct differences. For each nonzero one, choose a single polynomial $`D`$ representing it with degree less than $`n`$ and coefficients of magnitude at most $`j`$. Reduction can kill it only at a prime dividing the nonzero integer $`\mathrm{Res}(P,D)`$, whose log absolute value is at most $`d\log(jn)+n\log M(P)`$. There are $`O_{C,j}(\log(2n))`$ such primes on the dyad. Summing over all differences and candidates costs at most

```math
        O_{C,j}\left(n\log(2n)\,M^{1+\log_2(2j+1)}\right).
```

This is a density-zero exceptional set under (2). At the remaining primes all $`j`$-digit equalities lift, and zero-padding gives exact equality of native and reduced binary support sizes. The inverse theorem now identifies the asserted sources in both directions. In its small-$`\delta/C`$ range, the degree and Mahler-measure count bounds the number of small candidates by $`X^{\Gamma_C(\delta)+o(1)}`$. There the same proof works under $`2\delta<1`$ and $`\Gamma_C(\delta)+\delta\log_2(2j+1)<1`$.

## An alphabet selected by its measured size in the prime field

Assume $`0<\delta<\min(1/2,C\log2)`$. Fix $`\beta>0`$ with $`\beta+\rho<1`$, using $`\rho=\delta`$ in general or $`\rho=\Gamma_C(\delta)`$ in the small-$`\delta/C`$ range above. Outside a set of primes of density zero, **every eligible multiplier with $`|A|=|S_n(x)|\le p^\delta`$ has a single source $`P`$ that lifts every $`j`$-digit equality on the full window, simultaneously for all $`j\ge1`$ with $`|jA-jA|\le p^\beta`$**. The test uses the measured modular difference set, so the alphabet can depend on both $`p`$ and $`x`$. Here the source is the unique frequent label furnished by the inverse theorem, with $`|A_P|=|S_n(\alpha_P)|\le2p^\delta`$. Whenever the test includes $`j=1`$ this cardinality equals $`|A|`$.

For the proof fix a dyad and a width as above and put $`B=(2X)^\beta`$. The preliminary exceptional set giving the source has density zero because $`2\delta<1`$. Restrict to candidates with $`|A_P|\le2(2X)^\delta`$; their number is $`X^{\rho+o(1)}`$. A useful relative-size estimate follows from testing *distinct native values*. For any one digit set at this source of native size $`N`$ and modular size $`t\le B`$, two independent uniform draws from the native values have an additional collision probability on reduction of at least $`1/t-1/N`$. Thus if $`N>(1+\eta)t`$, the excess is at least $`\eta/((1+\eta)B)`$. Fix one polynomial representative of each value. Each unequal pair can become equal at at most $`(\log X)^{O(1)}`$ pairs $`(p,x)`$ on the dyad, by the nonzero resultant bound above. This holds uniformly for coefficients bounded by a fixed power of $`X`$, as $`\deg P<n=O(\log X)`$ and $`M(P)\le\sqrt n`$.

Consequently, for a digit set specified once per source and width, all but $`X^{\rho+\beta+o(1)}/\eta`$ pairs with $`t\le B`$ have $`t\le N\le(1+\eta)t`$, for $`0<\eta\le1`$. For example take the double alphabet. If $`|2A|\le p^\beta`$ then the doubling ratio of $`A_P`$ is at most $`(1+O(p^{-\kappa}))|2A|/|A|`$ on a density-one set of primes, for any $`0<\kappa<1-\rho-\beta`$. Here reduction gives $`|A_P|\ge|A|`$.

To lift all the requested equalities, put $`V_j(P)=jA_P-jA_P`$, starting with $`V_0(P)=\{0\}`$. Choose the largest $`J`$ with $`|V_J(P)|\le2B`$. This depends only on the source and the dyad's chosen width. Since constant words supply the integers from $`-J`$ to $`J`$, one has $`J\le B`$. Apply the relative-size estimate with $`\eta=1`$ to $`V_{J+1}(P)`$. Its native size exceeds $`2B`$, so all roots where its image has at most $`B`$ values cost only $`X^{\rho+\beta+o(1)}`$ exceptions across the list. At every remaining root, nestedness gives $`j\le J`$ whenever $`|jA-jA|\le p^\beta`$. Now charge the nonzero resultant of one representative of each nonzero value of $`V_J(P)`$. There are at most $`2B`$ such values and their coefficients have magnitude at most $`J`$. This discards at most $`X^{\rho+\beta+o(1)}`$ further primes and proves simultaneous injectivity on $`j`$-digit words up to their native equalities. Both charges have exponent strictly below one.

In terms of $`K=|2A|/|A|`$ and $`R=\max(1,\lceil7\log_2 K\rceil)`$, polynomial growth gives $`|jA-jA|=|2jA|\le(2j)^R|A|`$. For any fixed $`\eta>0`$ with $`\rho+\delta+\eta<1`$, the exact conclusion therefore holds for every

```math
        1\le j\le \tfrac12 p^{(1-\rho-\delta-\eta)/R}.
```

This alphabet grows for every $`K=p^{o(1)}`$ with no restriction involving $`R\log\log p`$. At $`K\le p^c`$ and fixed $`j`$, the ordinary Plünnecke bound $`|2jA|\le K^{2j}|A|`$ also suffices whenever $`\rho+\delta+2jc<1`$. In particular $`j=2`$ is allowed at $`\delta=0.49`$, $`c=0.003`$, using $`\rho=\delta`$ and $`C\log 2>0.49`$. When $`j=2`$ qualifies, native doubling equals $`K`$. The degree then satisfies $`\deg P\le\log K/\log(3/2)`$ by the native dimension bound. For small $`u=\delta/C`$, the initial native support estimate also gives $`\log M(P)\le u+O(u^3)+o(1)`$ by the fixed-exponent height estimate (6), independently of the growth of $`K`$. The all-prime inverse supplies height and degree control under its stronger restriction on doubling. [Polynomial growth of box images](polynomial-growth-and-rectification-of-binary-subset-sums.md) · [Native box doubling, (5)](bounded-binary-doubling-recovers-every-native-quinary-relation.md) · [All-prime inverse](an-all-prime-inverse-for-binary-power-supports-with-growing-doubling.md)

## Converting repeated digits into a longer binary window

Write $`M_t=|S_t(x)|`$ in the prime field, with $`x\ne0`$. Plünnecke's inequality applied to $`S_m(x)+x^mS_n(x)=S_{m+n}(x)`$ gives

```math
    |hS_n(x)|\, M_m^{h-1}\le M_{m+n}^h .
```

Indeed, a nonempty subset of $`S_m(x)`$ grows by at most $`(M_{m+n}/M_m)^h`$ on adding $`h`$ copies of $`x^mS_n(x)`$. [Petridis, *New proofs of Plünnecke-type estimates*](https://arxiv.org/abs/1101.3507)

Starting from $`M_n`$ and applying the bound at $`m=n,2n,\ldots,(k-1)n`$ gives

```math
     M_{kn}\ge
       |hS_n(x)|\left(\frac{M_n}{|hS_n(x)|}\right)^{(1-1/h)^{k-1}} .
```

For example, put $`K=|2S_n(x)|/M_n`$ and take $`k\ge1`$ with $`2^{k-1}\ge\max(1,2\log_2 K)`$. Then $`M_{kn}\ge|2S_n(x)|/\sqrt2`$. Applying Cauchy–Davenport to two such consecutive blocks gives $`M_{2kn}\ge|2S_n(x)|`$ (the cases $`|2S_n(x)|\le2`$ follow already from the preceding bound). In particular if the doubled set covers the field, a binary window of length $`O(n[1+\log(1+\log K)])`$ covers it.

Two binary blocks alone need not suffice. In $`\mathbb F_{13}`$ at $`x=5`$, the respective sizes of $`S_3,2S_3,S_6`$ are $`6,13,12`$. The discrepancy grows in extension fields. For $`D=2^a`$ take a root $`\theta`$ of $`T^D-5`$ in characteristic $`13`$. Its multiplicative order is $`4D`$. Since $`v_2(13^u-1)=2+v_2(u)`$, its degree is $`D`$. Grouping powers by their exponent modulo $`D`$ in the basis $`1,\theta,\ldots,\theta^{D-1}`$ gives the three sizes $`6^D,13^D,12^D`$ at binary width $`3D`$. This illustrates the loss possible in a block argument over general finite fields. The growing family has fixed characteristic and order $`4D`$.
