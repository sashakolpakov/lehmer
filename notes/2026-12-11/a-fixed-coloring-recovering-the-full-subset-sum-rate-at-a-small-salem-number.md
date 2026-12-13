# A fixed coloring that recovers the full subset-sum rate at a small Salem number

Let $`\lambda>1`$ be Salem, $`H=\ln\lambda`$, and $`S_n`$ the ordinary subset sums of $`1,\lambda,\ldots,\lambda^{n-1}`$, with $`K_n=|S_n|`$. Choose $`2\le q\le r`$ with $`\lambda^r<\sqrt2`$. Reserve exponent classes $`0,\ldots,q-1`$ modulo $`r`$, giving each a different color. A primitive partition splits a signed word into zero sums with no proper nonempty zero subsum. Select a **union of whole parts**. Its profile gives the signed sum of the selected sites in each color. The coordinates sum to zero. Different profiles may use different partitions.

There are periodic signs on the reserve, a finite span bound $`L`$, a positive integer $`Q`$ and a finite set $`F\subset\mathbb Z[\lambda]`$, all depending only on $`\lambda,r,q`$, with the following property. Use all reserved sites in the full physical periods contained in the first $`n`$ positions. Let $`\mathcal P_n`$ be the set of the first $`q-1`$ profile coordinates available with part spans at most $`L`$. For all sufficiently large $`n`$,

```math
 S_n^{\,q-1}\subseteq F^{\,q-1}+Q\mathcal P_n,\qquad
 (K_n/|F|)^{q-1}\le|\mathcal P_n|\le K_n^{q-1}.
```

One fixed dilation and finitely many translations recover every ordinary endpoint tuple. Each profile coordinate belongs to a fixed translate of a subset of $`S_n`$, giving the upper bound.

If Salem numbers approach one, the other sites can simultaneously support the primitive-partition lower bound. For fixed $`q`$, at stages of positive relative prime density with $`n=\lfloor\log_2p\rfloor`$, $`h=(\ln K_n(y))/n\to0`$ and $`\mathop{\mathrm{ord}}_p(y)>p^{1/3}`$, **each** of at least $`c_{\lambda,r,q}K_n(y)^{q-1}`$ profiles on one common word and coloring has at least $`(1/(22h))^n`$ compatible complete primitive partitions. Their part spans are bounded at each fixed stage and the word occupies at least $`(1-O(h))n`$ sites. A partition can realize several profiles.

## The exact unbounded-span count

In any abelian group let $`A_c`$ be the set of signed subset sums in color $`c`$ of a fixed zero word. The available profiles over all primitive partitions are exactly the elements of $`A_1\times\cdots\times A_q`$ whose coordinates sum to zero. Choose one realizing subset per color. Their union and its complement are both zero, so both can be refined into primitive parts. The converse follows by summing the chosen parts.

If $`T_c`$ is the unsigned subset-sum set on that color and $`a_c`$ is the sum of the unsigned powers at its negative sites, then $`A_c=T_c-a_c`$. The profile count is the number of tuples with one value from each $`T_c`$ and total $`\sum_c a_c`$. Twice this last target is the unsigned total of the occupied word. Refining inside each tile imposes the span bound. As a finite check of this identity, direct enumeration compared the attainable profiles from all complete partitions with the zero-total tuples of individual supports in 3,312 prime word and coloring instances. Of these, 2,232 had more than one complete partition.

## Centered subsets on the reserved lanes

Put $`\beta=\lambda^r`$ and $`A=\mathbb Z[\beta]`$. The fields of $`\lambda`$ and $`\beta`$ agree. An embedding fixing the expanding power must send $`\lambda`$ to its unique conjugate of that modulus. Thus $`\beta`$ is Salem. In their common Minkowski space $`V`$, use coordinates $`x_+,x_-,x_0`$ for the expanding, contracting and neutral places. The intersection $`\Lambda=\bigcap_{c=0}^{q-1}\lambda^cA`$ is a full lattice, stable under $`\beta^{\pm1}`$.

Use the native interior theorem for $`\beta<\sqrt2`$. A binary interval represents every order point whose two real coordinates, normalized by the extreme powers in their respective places, are in a fixed compact subinterval of $`(0,(1-\beta^{-1})^{-1})`$, with any fixed bound on the neutral norm, once the interval is sufficiently long. We use it near the midpoint. [Interior and parity theorem](../2026-12-09/exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md#reaching-the-midpoint-in-both-real-places) · [Native lattice box](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#completing-an-arbitrary-residue-class) · [Common unsigned interior](../2026-12-09/a-common-native-interior-for-disjoint-salem-power-lanes.md)

Choose a fixed length $`N_0`$ admitting a full signed zero word at $`\beta`$. Indeed, at every even multiple of the order of $`\beta`$ in $`(A/2A)^\times`$, the full power sum belongs to $`2A`$. Its half is near both normalized real midpoints and its neutral coordinates are bounded by geometric summation. The interior theorem represents the half at large such lengths. Repeat the corresponding signs in each reserved lane. At any multiple $`N`$ of the period the negative sites sum to half the unsigned total. The signed support is the ordinary support translated by its midpoint.

Consequently there is $`\eta>0`$ such that for **each fixed** $`B>0`$ and all sufficiently large aligned lengths $`L=rN`$, the signed support in every reserved lane contains all $`x\in\Lambda`$ with

```math
       |x_+|\le\eta\lambda^L,\qquad |x_-|\le\eta,\qquad \|x_0\|\le B.
```

Divide by $`\lambda^c`$ and add the lane midpoint to apply the interior theorem. Choose $`\eta`$ giving compact real margins in all the lanes. Their neutral rotations preserve norms. Any $`q`$ elements in this box summing to zero are therefore a profile inside the tile.

## Joining tiles with bounded errors at both real places

For every $`\delta>0`$ any point of $`V`$ can be approximated by an element of $`\Lambda`$ with errors at most $`\delta`$ at both real places and at most a uniform $`D_\delta<\infty`$ in neutral norm. Indeed $`\Lambda`$ contains an integer multiple of $`A`$. The number $`t=\beta+\beta^{-1}`$ is irrational since a Salem number has degree at least four. The projections of $`\mathbb Z+\mathbb Zt`$ are dense on the diagonal. Multiplication by $`\beta-\beta^{-1}`$ gives density on the antidiagonal. Thus the real projection of $`\Lambda`$ is dense in the plane. First bring the target into a compact fundamental cell. A finite collection of lattice corrections suffices to approximate the two real coordinates there, with bounded neutral cost.

Choose $`\delta>0`$ with $`2q\delta<\eta/4`$ and $`B>8q(D_\delta+1)`$, then fix an aligned $`L`$ large enough for the lane box. Put $`D=\lambda^L`$, also writing $`D`$ for its action on $`V`$. It scales the reals by $`D,D^{-1}`$ and acts isometrically on the neutral coordinates. For $`k`$ tiles and small fixed $`a>0`$, take any $`x\in\Lambda`$ with

```math
           |x_+|\le aD^k,\qquad |x_-|\le a,\qquad \|x_0\|\le ak .
```

Split $`x=\sum_{j=0}^{k-1}D^ju_j`$ in $`V`$, assigning its expanding contribution to the last tile, its contracting contribution to the first, and equal shares of the global neutral coordinate to all tiles, undoing the respective rotations. The local coordinates of $`u_j`$ obey the bounds $`aD,a,a`$. Put $`P_j=D^{-j}\sum_{i<j}D^iu_i`$. Round each internal $`P_j`$ to $`\gamma_j\in\Lambda`$ as above and take exact endpoints $`\gamma_0=0`$, $`\gamma_k=D^{-k}x\in\Lambda`$. The lattice digits $`v_j=D\gamma_{j+1}-\gamma_j`$ telescope to $`x=\sum_jD^j v_j`$. The errors in $`v_j-u_j`$ are bounded in the three coordinates by

```math
        \delta(1+D),\qquad \delta(1+D^{-1}),\qquad 2D_\delta .
```

Choose $`a`$ sufficiently small that all digits fit in the local box divided by $`q`$. Do this independently for $`q-1`$ global inputs. In each tile choose the last digit as the negative sum of the first $`q-1`$. All $`q`$ digits now fit the full box. Refinement in the individual tiles gives a complete partition realizing the tuple. Partition any remaining complete periods separately and select none of their parts.

Use $`k=\lfloor n/L\rfloor`$. For $`x\in S_n`$, the coordinates satisfy $`|x_+|\le C_\lambda\lambda^n`$, $`|x_-|\le C_\lambda`$ and $`\|x_0\|\le C_\lambda n`$. Choose an integer $`Q`$ sufficiently large that after division by $`Q`$ these fit strictly inside the global box, allowing the final factor $`\lambda^L`$, the ratio $`n/k\to L`$ and an extra unit of contracting error. In every coset of the finite quotient $`\mathbb Z[\lambda]/Q\Lambda`$ choose a representative with contracting coordinate of magnitude at most one by the density just proved. Their finite set $`F`$ also has bounded expanding and neutral coordinates. Then $`(x-u)/Q\in\Lambda`$ is in the global box for all large $`n`$, where $`u\in F`$ represents $`x`$. This proves the simultaneous covering inclusion for all $`q-1`$ ordinary inputs.

## Preserving the partition count on the remaining sites

Suppose Salem numbers approach one. Use the sparse-power selection in the [primitive-partition theorem](a-constant-factor-bound-for-primitive-partitions-of-a-power-word.md#realizing-the-two-size-restrictions-at-primes) on this sequence. Its power operations preserve the Salem property. At each prescribed scale $`a_j\downarrow0`$, first exclude all signed returns up through a chosen arity much larger than $`\ln(1/a_j)`$. Once a power has this exclusion and logarithmic measure below $`a_j`$, a further integer power places its logarithmic measure $`H`$ in $`[a_j,2a_j]`$ and retains the exclusion. Write $`g`$ for the resulting minimum size bound.

Fix $`0<\kappa<(\ln2)/2`$ and set $`r=\lfloor\kappa/H\rfloor`$. The fraction outside the $`q`$ lanes is $`\rho=1-q/r`$. On a long template of physical width $`m`$ divisible by $`r`$, the $`\rho m`$ unreserved sites have at most $`K_m`$ binary values. At a fixed Salem source $`\ln K_m/m\to H`$. For the upper bound, center the exponent window by a unit shift and count in its Minkowski box of volume $`O_\lambda(\lambda^m(m+1)^{\deg\lambda-2})`$. For the lower bound at a real radix below two, the sorted finite binary sums have successive gaps at most one. Induct by adjoining the translated copy at the next power. Its first point exceeds the previous maximum by at most one. The maximum grows on the order of $`\lambda^m`$.

Take $`m`$ sufficiently large at each stage that the support rate per remaining site is at most $`(1+o(1))H/\rho`$. Apply the [finite counting inequality](a-constant-factor-bound-for-primitive-partitions-of-a-power-word.md#a-finite-counting-inequality) to these sites alone. It gives a word with $`Z`$ complete primitive partitions and

```math
  \frac{\ln Z}{m}\ge
  \rho\left[(1-1/g)\ln(\rho/H)+\ln C_*-o(1)\right],
  \qquad C_*=0.0465025\ldots>1/22 .
```

At most $`\ln K_m/\ln2`$ unreserved sites are omitted. Repeat the template on disjoint intervals, starting at multiples of its width. Its boundary may differ from a reserve tile boundary, since the sites used are disjoint. Give the bulk sites any one of the $`q`$ colors. For each profile, select only the specified reserve parts. Combine the reserve refinement with any choice of bulk partitions. The unfinished final template costs a bounded number of sites at each fixed stage. All parts have span at most the larger of the two fixed widths.

For $`qH\ln(1/H)\to0`$, the losses from $`\rho`$ and $`1/g`$ in the log count per original position tend to zero. This includes fixed $`q`$. Alternatively fix $`0<\theta<1`$ and take $`q=\lfloor\theta r\rfloor`$. Then the log of the minimum per-profile multiplicity per original site is at least $`(1-\theta)\ln(1/H)-O_{\theta,\kappa}(1)`$. At each fixed stage the log number of distinct profiles per site tends to $`(q-1)H`$, which tends across stages to $`\theta\kappa>0`$. These profiles have $`q-1`$ free coordinates. A single partition can realize at most $`2^{n/g}`$ profiles because it has at most $`n/g`$ parts. Covering the constructed set therefore takes at least $`(K_n/|F|)^{q-1}2^{-n/g}`$ distinct partitions. In the fixed-fraction regime their required exponential rate per site is at least $`\theta\kappa-o(1)`$ in the successive limits.

Finally reduce at a degree-one prime with $`n=\lfloor\log_2p\rfloor`$. A nonzero difference of distinct ordinary endpoints or signed readings of subsets of the fixed word has nonzero integer norm of absolute value at most $`(2n)^{\deg\lambda}\lambda^{n-1}<p`$ eventually at each fixed stage, since $`H<\ln2`$. The reductions preserve all distinct coordinate values, primitive parts and their proper nonzero subsums. The covering identity reduces with the same fixed corrections. Split primes of order above $`p^{1/3}`$ have positive relative density at each stage by the earlier prime transfer. Thus $`h\to H`$ at each fixed stage and the strict margin $`C_*>1/22`$ gives the lower bound with the actual $`h`$. This recovers the full scalar exponential rate $`H`$ at every fixed source. A positive lower bound for that rate uniform in the Salem number remains open.

## The fraction of endpoint tuples attainable by any coloring

Fix a Salem number $`\lambda<\sqrt2`$ of degree $`d`$ and an integer $`q\ge2`$. For any signed zero word on the first $`n`$ powers and any coloring of its occupied sites with $`q`$ colors, let $`\mathcal P`$ contain the first $`q-1`$ color readings from a union of whole primitive parts, allowing every complete partition of that word. Then

```math
\frac{|\mathcal P|}{K_n^{\,q-1}}
   \le q^{-d(q-1)}+O_{\lambda,q}(K_n^{-1/d}).
```

The error is uniform over the words and colorings as $`n\to\infty`$ at the fixed source. In particular, with two colors the maximum proportion of the full ordinary endpoint count has upper limit at most $`2^{-d}`$. Any restriction on the permitted parts preserves the upper bound. Together with the covering inclusion above, the estimate forces $`|F|\ge q^d`$ for its fixed correction set.

Write $`T_c`$ for the ordinary binary support on the occupied sites of color $`c`$. Its signed support is a translate of $`T_c`$. The sumset $`T_1+\cdots+T_q`$ is the ordinary binary support on all occupied sites, so its size is at most $`K_n`$. The full support satisfies $`K_n\asymp_\lambda\lambda^n n^{d-2}`$. All $`T_c`$ lie in the same lattice grid of side $`R=O_\lambda(K_n^{1/d})`$. Indeed, centering the exponent window by a power of the unit bounds the two real coordinates by $`O_\lambda(\lambda^{n/2})`$ and the neutral coordinates by $`O_\lambda(n)`$. The product of these radii, counting each complex place twice, is comparable to $`K_n`$. A single further unit of the ring of integers balances the radii within fixed factors of $`K_n^{1/d}`$ by Dirichlet's unit theorem. Reading coordinates in a fixed integral basis gives the claimed grid while preserving all sumset cardinalities. [Native count and common lattice grid](../2026-12-09/how-folding-and-increasing-the-digit-cap-count-dimension-at-a-salem-reduction.md#a-count-for-dense-lattice-sets)

Compress all $`T_c`$ in each coordinate successively, replacing each nonempty integer fiber by an interval of the same length starting at zero. At a fixed transverse output, a sum of $`q`$ nonempty fibers of lengths $`b_1,\ldots,b_q`$ has at least $`\sum b_c-q+1`$ elements. The compressed fibers give initial intervals, so their union attains the maximum of this bound over decompositions of that transverse output. Thus each compression preserves the individual sizes and can only decrease the total sumset size. Nesting of the fibers preserves downward closure in coordinates previously compressed. The resulting sets $`D_c`$ and their sum $`D=D_1+\cdots+D_q`$ are downward closed in the nonnegative integer grid, with $`|D|\le K_n`$. [Green and Tao, *Compressions, convex geometry and the Freiman–Bilu theorem*](https://arxiv.org/abs/math/0511069)

Apply the continuous Brunn–Minkowski inequality to $`D_c+[0,1)^d`$, of volume $`|T_c|`$. Their sum is $`D+[0,q)^d`$. Its volume equals the number of integer points in $`D+\{0,\ldots,q-1\}^d`$. Padding in one coordinate adds at most $`q-1`$ points per nonempty fiber, since each fiber is an initial interval. During all $`d`$ steps each transverse coordinate has $`O_q(R+1)`$ possible values. Hence

```math
\left(\sum_{c=1}^q|T_c|^{1/d}\right)^d
 \le |D|+O_{d,q}((R+1)^{d-1})
 \le K_n+O_{\lambda,q}(K_n^{1-1/d}).
```

The selected parts have zero total. Omitting any one color therefore leaves an injective description of their profile, whence $`|\mathcal P|\le\min_i\prod_{c\ne i}|T_c|`$. The geometric mean of the smallest $`q-1`$ values among $`|T_c|^{1/d}`$ is at most the arithmetic mean of all $`q`$ values. Substituting the preceding inequality proves the asserted proportion.

At $`n=\lfloor\log_2p\rfloor`$, the same bound holds for every sufficiently large prime admitting a reduction of the fixed $`\lambda`$, with $`K_n`$ the ordinary prime support. Every equality of signed subset readings of a fixed word, including a zero total or a proper zero subsum, lifts to the native field by the norm estimate above. Thus the profile set and the ordinary support have their exact native cardinalities. The limit in width is taken before varying $`\lambda`$, its degree or the number of colors.
