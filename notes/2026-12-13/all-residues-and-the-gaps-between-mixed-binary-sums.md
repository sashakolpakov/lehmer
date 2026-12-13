# All residues and the gaps between mixed binary sums

For an odd prime put $`m=\lceil\log_2p\rceil`$, $`B=2^m`$ and $`A=S_m(x)`$, the ordinary subset sums of $`1,x,\ldots,x^{m-1}`$. For $`r\ge1`$ fixed let $`C_r=A+BA+\cdots+B^{r-1}A`$ in the prime field. Count representations by ordered tuples of endpoints in $`A`$, including different tuples if they differ in at least one endpoint. Write $`|z|_p`$ for distance to zero on the circle of circumference $`p`$.

Fix a Salem number $`1<\beta<\sqrt2`$ of degree $`d`$, put $`H=\ln\beta`$, $`u=d-2`$, $`V=\beta^m m^u`$, and let $`x`$ be any scalar reduction. On a relative density-one set of reducing primes, simultaneously at all roots of the minimal polynomial there, the following hold.

- If $`rH>\ln2`$, **every residue** has between $`c_{\beta,r}V^r/p`$ and $`C_{\beta,r}V^r/p`$ representations in $`C_r`$.
- If $`rH<\ln2`$, the tuples have distinct images. The circle set $`C_r`$ is a union of clusters of bounded diameter. For some fixed $`K=K_{d,r}`$ all gaps between consecutive clusters are between $`p/(V^r m^K)`$ and $`p m^K/V^r`$. Two tuples lie in the same cluster precisely when their coordinates agree after the first one and their first endpoints, lifted to ordinary sums at $`\beta`$, differ by a rational integer. If the entire sumset is multiplied by $`B`$ first, the clusters are singletons and the gap bounds hold between all consecutive distinct points.

In particular the first $`r`$ covering every residue is $`\lceil\ln2/H\rceil`$, the same as the [first arity giving a mixed collision](mixed-collisions-at-the-next-power-of-two.md). At the degree-ten Lehmer number $`\tau`$, the four-copy intercluster gaps have size $`p^{0.06306991\ldots+o(1)}`$. Five copies cover every residue, each by $`\asymp_\tau p^{5\log_2\tau-1}m^{40}`$ distinct tuples, with $`5\log_2\tau-1=0.1711626\ldots`$. The uniform assertion over all eligible $`x`$ that would settle Lehmer remains open. Here the exceptional primes and the implicit constants can depend on the fixed algebraic source.

## The native boxes and the dyadic sieve

Work on $`X<p<2X`$ for $`X=2^{m-1}`$, and put $`k=\lfloor(m-1)/2\rfloor`$. Use the Minkowski embedding of $`O=\mathbb Z[\beta]`$, with one complex coordinate per conjugate pair. Multiply each ordinary native endpoint by $`\beta^{-k}`$. These centered endpoints lie inside an archimedean box with both real radii $`O_\beta(\beta^k)`$ and circular radii $`O_\beta(m)`$. They include every order point of a translate of a box of the same respective radii up to fixed positive factors. For the latter fact apply the native interior theorem on $`[-k,k]`$, leaving unused the one last site when appropriate. The radii product, counting each complex radius twice, is comparable to $`V`$. [Full lattice box in the centered Salem window](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#completing-an-arbitrary-residue-class)

For any fixed unit $`\alpha`$ of degree $`d`$ with $`0<H=\ln M(\alpha)<\ln2`$, the outer bound alone still applies in the following form. Give a conjugate of modulus $`b>1`$ radius $`b^{m-1-k}`$, one with $`b<1`$ radius $`b^{-k}`$, and one with $`b=1`$ radius $`m`$. Geometric summation gives the outer inclusion up to a source-dependent constant. The product of radii is $`V'=e^{(m-1)H}m^u\asymp_\alpha V`$, with $`V=e^{mH}m^u`$ and $`u`$ the number of unit-circle embeddings. Scale every archimedean place by the reciprocal radius; in the new coordinates the outer box has bounded diameter, and the covolume of $`O`$ is $`c_\alpha/V'`$. In a ball of radius $`t`$ the number of order points is $`O_\alpha(1+Vt^d)`$. Indeed the norm of a nonzero integral difference is at least one, so the Euclidean distance of distinct scaled order points is at least a constant times $`V^{-1/d}`$.

For centered coordinates $`w_i\in O`$ consider the homomorphism to the prime field given by the reading on $`v_i=\alpha^k w_i`$,

```math
          (w_0,\ldots,w_{r-1})\longmapsto
              \sum_{i=0}^{r-1} B^i v_i \pmod {\alpha\mapsto x}.            \tag{1}
```

It is onto since $`\alpha`$ is a unit. In bounded multiples of the outer origin-centered box we have $`|\sigma v_i|\ll_\alpha m\max(1,|\sigma\alpha|)^{m-1}=o(B)`$ at every embedding, uniformly there. In fact $`\max |\sigma\alpha|\le e^H<2`$. Thus the native radix sum in (1) is zero only on the zero tuple: its first nonzero digit would belong to $`B O`$ while having absolute norm smaller than $`B^d`$. More generally, for a rational integer $`z`$ with $`|z|=o(B)`$, the native sum equals $`z`$ only if $`v_0=z`$ and all other $`v_i`$ vanish. This follows by first testing $`v_0-z`$ for divisibility by $`B`$ and then stripping the remaining digits. Whenever the native sum differs from $`z`$, that difference is an algebraic integer with log absolute norm $`O_{\alpha,r}(m)`$. Consequently it can reduce to zero at any scalar root at only $`O_{\alpha,r}(1)`$ dyadic primes. These arguments also work when the entire reading is multiplied by $`B`$. In that case a native equality with $`|z|=o(B)`$ requires $`z=0`$ and all digits zero.

## Above the volume threshold

Let $`D=dr`$, and take $`rH>\ln2`$. In scaled coordinates the kernel lattice $`L`$ of (1) has determinant comparable to $`p/V^r`$. Set

```math
                 t=(X/(V^r m^3))^{1/D}.
```

Every tuple in the origin-centered ball of radius $`t`$ has digits within the outer bounds since $`t\to0`$. There are at most $`O_{\alpha,r}((1+Vt^d)^r)=O_{\alpha,r}(X/m^3)`$ such tuples since $`Vt^d=(X/m^3)^{1/r}`$. Each nonzero tuple charges only boundedly many dyadic primes by (1). After deleting $`O_{\alpha,r}(X/m^3)`$ primes, every scalar reduction simultaneously has first minimum of $`L`$ at least $`t`$. Minkowski's second theorem gives for its last successive minimum and its covering radius

```math
      \lambda_D(L)\ll_{\alpha,r} (p/V^r)t^{1-D}
                 \ll_{\alpha,r} (p/V^r)^{1/D}m^3=o(1),
      \qquad \rho(L)\le D\lambda_D(L).
```

Indeed subtracting integer combinations of independent vectors at the last minimum puts any point in their bounded fundamental parallelepiped. Volume comparison using the Voronoi cells now shows that every coset has $`O_{\alpha,r}(V^r/p)`$ points in the product of outer boxes. Every nonzero difference of two native endpoints has absolute norm at most $`m^d e^{(m-1)H}<p`$ eventually, so ordinary endpoints lift uniquely. The outer count therefore bounds the number of endpoint tuples representing **each specified residue** at every fixed unit in this range, independently of the existence of an inner box.

For a Salem number below $`\sqrt2`$ each coset also has $`\gg_{\beta,r}V^r/p`$ points in the product of translated inner boxes. They are all actual tuples. More precisely for a fixed-shape subbox in scaled coordinates lying inside the native window, its count on every coset is its volume divided by $`\det L`$, times $`1+O(\lambda_D(L))`$. Enlarge or erode the box by the covering radius, and count disjoint cells of volume $`\det L`$. This proves the supercritical assertion. The proof applies also to exact half-weight rows: the native full box in that layer consists of a translate of the fixed-index ideal $`(\beta-1)O`$. Working in that lattice instead multiplies covolumes by a fixed constant and leaves the norm sieve intact; reduction of the ideal is surjective outside the primes dividing its norm. The same holds when every row has a prescribed fixed density in the proved neighborhood of one half, by fixing its weight in the augmented box. [Native box in an exact weight layer, equation (7)](full-volume-in-an-exact-weight-layer-at-a-salem-number.md)

## Below the volume threshold

Take $`rH<\ln2`$ and put $`T=X/(V^r m^3)`$. There are $`O_{\alpha,r}(V^r)`$ centered difference tuples in a fixed multiple of the outer box. Pair these with the $`O(T)`$ integers of absolute value at most $`T`$. Excluding the $`O_{\alpha,r}(X/m^3)`$ primes at which any of the nonzero native differences $`\sum B^i v_i-z`$ vanishes in a scalar reduction, the only pairs within distance $`T`$ have ordinary first-coordinate difference $`z`$ and all other coordinates equal. Such a native integer difference has $`|z|\le (1-b)^{-1}`$ at any fixed contracting conjugate of radius $`b<1`$, by geometric summation for ordinary signed words; this constant does not grow with $`m`$. The equivalence classes specified in the statement are therefore precisely the connected components obtained by joining circle points at distance at most $`T`$. They have bounded size as well as bounded diameter. Taking $`z=0`$ proves ordinary tuple injectivity. For the reading multiplied by $`B`$ there are no nontrivial pairs within $`T`$. These lower spacing bounds hold for every fixed unit of measure below two, in every signature.

For the complementary upper gap at the small Salem inputs set $`D=dr+1`$, $`J=4D-3`$, and $`U=X m^J/V^r`$. Adjoin a last integer coordinate $`z`$, scaled by $`1/U`$, and use the kernel lattice of the reading $`\sum B^i v_i-z\pmod p`$ or $`B\sum B^i v_i-z\pmod p`$. Its determinant in scaled coordinates is comparable to $`p/(V^r U)\asymp_{\beta,r}m^{-J}`$. Test its first minimum in the ball of radius $`t=m^{-4}`$ by the dyadic sieve. Its candidate tuple count is at most

```math
           O_{\beta,r}((1+Vt^d)^r(1+Ut))
                        =O_{\beta,r}(X/m^3).
```

Here $`Ut\to\infty`$ and $`U=o(B)`$ by the strict subcritical inequalities. A native equality for a candidate vector in the unmultiplied reading would require $`v_0=z`$ and all other digits zero, as before. At the contracting embedding the *centered* digit is bounded by $`O(t\beta^k)`$, so its *ordinary* value there is $`O(t)`$. Thus this integer $`z`$ must be zero. For the multiplied reading native equality is already impossible on nonzero candidates. The dyadic norm sieve therefore gives $`\lambda_1\ge t`$ outside $`O_{\beta,r}(X/m^3)`$ primes. Minkowski's second theorem now gives $`\lambda_D\ll m^{-J}m^{4(D-1)}=m^{-1}`$ and the same order for the covering radius.

For a target $`y`$ count the coset mapping to $`y`$ in the product of inner boxes and the final interval $`[-1/2,1/2]`$ in scaled coordinates. Every coset contains such a point by the covering-radius bound. Its $`r`$ digits are actual endpoints and their reading is within $`U/2`$ of $`y`$. Thus every circular gap between consecutive points is $`O(U)`$; together with the lower bound this yields the stated two-sided spacing for consecutive clusters. In fact every interval of length comparable to $`U`$ has $`\asymp_{\beta,r}UV^r/p`$ different tuples mapping into it, by the inner and outer cell counts. For each tuple the corresponding integer error in such an interval is unique since $`U=o(p)`$. The relative density-one statements follow from $`O_{\beta,r}(X/m^3)=o(X/\ln X)`$ dyadic deletions and the positive density of completely split primes in the normal closure of a fixed source. No threshold uniform in the source or in $`r`$ is asserted.

## Every residue at the first allowable rank

Fix an intermediate field $`F\subseteq K=\mathbb Q(\beta)`$, put $`D_0=[K:F]`$, and fix $`1\le s\le D_0`$. Seek two distinct tuples for each prescribed residue whose $`r`$ native coordinate differences span dimension at most $`s`$ over $`F`$. The first such arity, on a relative density-one set of the reducing primes, is exactly

```math
  \begin{cases}
    \lceil D_0 h/s\rceil & s\lt h,
    \\ \lceil h\rceil & s\ge h,
  \end{cases}
  \qquad h=\ln2/H.                                                       \tag{2}
```

When $`s<h`$, every residue at this first arity even has $`\asymp_{\beta,r,F}V^{rs/D_0}/p`$ tuples from one **common** grid of endpoints. The grid lies in an affine $`F`$-space of dimension $`s`$ chosen before the prime in each dyad. At $`\tau`$ with $`F=\mathbb Q`$, one common four-dimensional grid supplies all residues at arity eleven. With unrestricted rank the first arity is five.

The lower bound is the [rank count for one collision](mixed-collisions-at-the-next-power-of-two.md#independence-over-every-intermediate-field). If $`s\ge h`$, take $`r=\lceil h\rceil\le s`$. Every residue has many representations by the supercritical estimate. Any two tuples have at most $`r`$ independent differences.

For $`s<h`$ fix any $`s`$-dimensional $`F`$-space $`W\subset K`$ and write $`l=[F:\mathbb Q]s=ds/D_0`$. Choose a rational basis $`e_1,\ldots,e_l`$ of $`W`$ inside an integral multiple $`c\mathcal O_K\subset O`$, with $`c`$ fixed. Balance the centered box radii $`b_\sigma`$ by one unit $`\eta_m\in\mathcal O_K^\times`$ with $`|\sigma\eta_m|b_\sigma\asymp_\beta V^{1/d}`$ at all archimedean places. Dirichlet's unit theorem gives this by approximating $`(\ln(V'^{1/d}/b_\sigma))_\sigma`$ in the logarithmic hyperplane within bounded distance. Here $`V'`$ is the product of all these radii and is comparable to $`V`$. The scaled Minkowski vectors of $`\eta_m^{-1}e_j`$ consequently have Euclidean lengths $`O_{\beta,W}(V^{-1/d})`$. They still belong to $`c\mathcal O_K\subset O`$. Use in addition a full rational basis of $`K`$ inside $`c\mathcal O_K`$ in the same way to approximate the center of the translated inner box by an order point $`w_m`$ within scaled distance $`O_\beta(V^{-1/d})`$. With $`L=\lfloor c'V^{1/d}\rfloor`$ for sufficiently small fixed $`c'>0`$ the entire grid
```math
                   w_m+\eta_m^{-1}\sum_{j=1}^l t_j e_j ,
                          \qquad 0\le t_j\lt L
```
lies in the represented centered box. Its $`L^l`$ elements are distinct.

Scale each of the $`rl`$ integer coordinates in the corresponding product grid by $`1/L`$. Ignoring the common translation, the map to the residue field sends these coordinates to $`\sum_i B^i\beta^k\eta_m^{-1}\sum_j t_{ij}e_j`$. A basis digit is nonzero after reduction at every sufficiently large prime, since each $`e_j`$ is fixed and both displayed algebraic multipliers are units. The kernel lattice has determinant $`p/L^{rl}`$. At any $`r`$ with $`rsH/D_0>\ln2`$, test its first minimum on the ball of radius $`a=(X/(L^{rl}m^3))^{1/(rl)}`$. There are $`O((1+aL)^{rl})=O(X/m^3)`$ possibilities. A nonzero coefficient vector gives some nonzero native digit by independence, and the native radix test applies since $`a\to0`$ and these digits are inside a fixed enlargement of the centered box. Each costs $`O_{\beta,r,F,W}(1)`$ primes, as before. Thus the last minimum is $`O_{\beta,r,F,W}(m^3(p/L^{rl})^{1/(rl)})=o(1)`$ at the retained primes. The volume argument now gives $`(1+o(1))L^{rl}/p`$ tuples on this common grid over each residue. At the first arity in (2) the strict supercritical inequality follows since $`h`$ is irrational, as no positive power of the unit $`\beta`$ equals an integral power of two. Any two such tuples have all differences in the same space $`\beta^k\eta_m^{-1}W`$. This completes the upper bound for (2).

## How many sites in the last row are needed

There is a finer threshold measured in individual binary sites. Fill the first row from left to right, then the second, and so on. Each full row has $`m`$ sites; an incomplete final row of length $`n`$ uses $`1,x,\ldots,x^{n-1}`$, multiplied by the same radix factor $`B^i`$ as its full row. Let $`T_{\rm hit}`$ be the first total number of sites for which two distinct endpoint tuples give the same residue. Let $`T_{\rm cov}`$ be the first total number for which every residue occurs. Put $`r=\lceil\ln2/H\rceil`$ and let $`w=w(m)\to\infty`$ be any fixed function with $`w=o(\ln m)`$. On a relative density-one set of reducing primes, uniformly over their scalar roots,

```math
\begin{aligned}
 \ln p-(ru+1)\ln m-w-O_{\beta}(1)
   &\le H T_{\rm hit}\le \ln p-ru\ln m+O_{\beta}(1),
 \\ \ln p-ru\ln m-O_{\beta}(1)
   &\le H T_{\rm cov}\le \ln p-(ru-r+1)\ln m+rw+O_{\beta}(1).
\end{aligned}
```

The inner two inequalities hold at every sufficiently large reducing prime. In particular the first collision and complete coverage are at most $`(r\ln m+(r+1)w+O_\beta(1))/H`$ sites apart. Coverage cannot precede a collision: before the end of one row the support is smaller than $`p`$; with at least two nonempty rows each support has size strictly between one and $`p`$. Their product cannot equal the prime $`p`$. At $`\tau`$ the exponents of $`m`$ specifying the two thresholds are respectively between $`40`$ and $`41`$, and between $`36`$ and $`40`$, up to $`o(1)`$.

For the proof take $`r-1`$ full rows and one remaining row of length $`n`$. Let $`n_i`$ denote the row lengths, $`N=\sum_i n_i`$, $`k_i=\lfloor(n_i-1)/2\rfloor`$, $`V_i=\beta^{n_i}n_i^u`$ and $`V_*=\prod_i V_i`$. At any of the proposed cutoffs $`N=\ln X/H+O_\beta(\ln m)`$, the ratio $`n/m`$ tends to $`\ln2/H-(r-1)\in(0,1)`$. Thus $`V_*\asymp_\beta \exp(HN)m^{ru}`$, and each $`V_i`$ grows exponentially with $`m`$. Endpoints lift uniquely in every row. For any such integer $`N`$ the number of distinct endpoint tuples is between $`c_\beta V_*`$ and $`C_\beta V_*`$ by the native boxes. For the lower count, the scaled order has last minimum $`O_\beta(V_i^{-1/d})`$ in row $`i`$ by the norm separation and Minkowski's second theorem. Thus the translated inner box contains $`\gg_\beta V_i`$ order points. The resulting count and pigeonhole give the inner two inequalities.

For the lower bound on the first collision take $`N=\lfloor(\ln X-(ru+1)\ln m-w)/H\rfloor`$. There are $`O_\beta(V_*)=O_\beta(X/(m e^w))`$ candidate difference tuples in the products of the outer boxes. In the radix map (1) use the corresponding factor $`\beta^{k_i}`$ in each row. Its native reading of a nonzero tuple remains nonzero by the digit test, as $`n_i\le m`$. The norm of each reading costs $`O_\beta(1)`$ dyadic primes. Outside the resulting $`o(X/\ln X)`$ primes the map is injective and was also injective at every shorter prefix.

For the upper coverage bound take $`N=\lceil(\ln X-(ru-r+1)\ln m+rw)/H\rceil`$, so $`V_*\asymp_\beta X m^{r-1}e^{rw}`$. Scale each row by its own chart. The kernel $`L`$ of the radix map has determinant comparable to $`p/V_*`$ in real dimension $`D=dr`$. Put

```math
                t=(X/(V_*m e^w))^{1/D}.
```

We have $`t=m^{-O_\beta(1)}`$ and every $`V_i t^d\to\infty`$. The number of candidates of radius $`t`$ is $`O_\beta(\prod_i(1+V_i t^d))=O_\beta(X/(m e^w))`$. Excluding the primes they charge gives $`\lambda_1(L)\ge t`$. To control the last minimum here, exploit that $`L`$ is an $`O`$-module in the original coordinates. Multiplication by each member of a fixed integral basis of the order has bounded operator norm in all the scaled charts, since the placewise scalings commute with that multiplication. Among $`(r-1)d+1`$ rationally independent lattice vectors there must be $`r`$ vectors independent over $`K`$: the underlying rational dimension of a $`K`$-space of dimension $`r-1`$ is $`(r-1)d`$. Multiplying those $`r`$ vectors by the integral basis gives $`dr`$ rationally independent lattice vectors of at most a constant multiple of the initial radius. Hence $`\lambda_D(L)\ll_\beta\lambda_{D-d+1}(L)`$. By Minkowski's second theorem,

```math
       \lambda_D(L)^d\ll_\beta (p/V_*)t^{-(r-1)d},
       \qquad \lambda_D(L)\ll_\beta
       (p/V_*)^{1/D}(m e^w)^{(r-1)/D}\ll_\beta e^{-w/D}.
```

The covering radius therefore tends to zero. On every coset the product of translated inner boxes contains $`\gg_\beta V_*/p`$ lattice points. The outer boxes give the matching upper bound. In particular at this cutoff each residue already has $`\asymp_\beta m^{r-1}e^{rw}`$ distinct endpoint tuples. Both choices of $`N`$ depend only on the dyad, and replacing $`\ln X`$ by $`\ln p`$ in the reported bounds costs at most an absolute constant.

## A coverage consequence from the endpoint count in other signatures

The pointwise upper bound also gives full coverage at a source-dependent fixed arity without a native interior theorem. Suppose a fixed unit $`\alpha`$ with $`0<H<\ln2`$ has $`|S_m(\alpha)|\gg_\alpha e^{mH}m^u`$. Choose any fixed $`r`$ with $`rH>\ln2`$. Unique lifts give $`\gg_{\alpha,r}V^r`$ distinct endpoint tuples, and the upper fiber bound gives at most $`C_{\alpha,r}V^r/p`$ over any residue. Hence $`|C_r|\ge c_{\alpha,r}p`$ for some fixed $`c_{\alpha,r}>0`$ on a relative density-one set of reducing primes. Write the mixed sum on $`jr`$ rows as the sum of the $`j`$ dilates $`B^{hr}C_r`$ for $`0\le h<j`$. Cauchy–Davenport gives cardinality at least $`\min(p,j(|C_r|-1)+1)`$, so any fixed $`j>1/c_{\alpha,r}`$ gives every residue.

The same argument applies if each block of $`r`$ rows is independently restricted to a family of genuine endpoint sets of size $`\gg_\alpha V`$ per row, with a uniform implied constant. The coordinatewise ordinary upper bound still applies to these families. For instance if $`3H\min(r_+,r_-)\le\ln2`$, where $`r_+,r_-`$ count the expanding and contracting embeddings, this gives full coverage at a source-dependent fixed arity even with a prescribed central weight in every row. Each weight may be prescribed separately in every position class modulo a fixed integer. [Full-volume count for the individual layers, equation (8)](full-volume-in-an-exact-weight-layer-at-a-salem-number.md#a-determinant-condition-without-a-salem-assumption)
