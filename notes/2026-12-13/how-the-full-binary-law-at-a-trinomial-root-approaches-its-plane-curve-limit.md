# How the full binary law at a trinomial root approaches its plane-curve limit

Let $`\alpha_m`$ be the positive root of $`T^m-T-1`$, $`m\ge2`$. On the line read a binary digit at site $`e`$ as its value times $`\alpha_m^e`$. On the plane use the site value $`X^u(1+X)^v`$ in $`\mathbb Q(X)`$. Give the digits a common Bernoulli law of arbitrary bias. Write $`h_{s,m}`$ for the limiting order-$`s`$ Rényi entropy per site of the ordinary line endpoint, and $`h_{s,\square}`$ for the corresponding limit on growing squares. Include Shannon entropy at $`s=1`$, logarithmic support size at zero, and negative log peak mass at infinity. Then, with one absolute constant,

```math
           |h_{s,m}-h_{s,\square}|\le C/m
                    \qquad (0\le s\le\infty).                         \tag{1}
```

Let $`Z_\Lambda(z)`$ sum $`z^{|\mathop{\mathrm{supp}}W|}`$ over all ternary zero words in a finite input window $`\Lambda`$, including zero. Its logarithm per site has limits $`p_m(z),p_\square(z)`$ on these respective sequences of windows. Throughout $`0\le z\le1/2`$ their difference is at most $`C/m`$. On an absolute complex disk $`|z|<r_0`$ the limits are analytic, using the logarithm zero at the origin. For some absolute $`c>0`$ their Taylor coefficients agree through degree $`\lfloor cm\rfloor`$. In particular, on each disk $`|z|\le r<r_0`$,

```math
            |p_m(z)-p_\square(z)|\le C_r e^{-c_r m}.                    \tag{2}
```

The support rate at this specific trinomial is already known to equal its log Mahler measure, with sharper asymptotics from the trinomial Mahler expansions. Equation (1) also controls the entire family of biased Rényi rates. Equation (2) counts all signed returns, including those with several different decompositions into primitive subsums. [Exact support rates at signed trinomials](../../solved-conjectures/research/lehmer-mahler-measure/why-signed-trinomials-attain-the-mahler-rate-for-binary-sums.md) · [Primitive shapes and the cofactor estimate](which-primitive-relations-at-a-trinomial-root-already-hold-as-function-identities.md)

## How many planar values can merge at one line endpoint

In the plane put $`F=Y-X-1`$, $`F^\#=F(X^{-1},Y^{-1})`$ and $`A=(F^\#)^6`$. On the line specialize $`X=T,Y=T^m`$ and use the same letters for the resulting Laurent polynomials. Every finite ternary zero word has a unique finite integral Laurent cofactor $`V=AW/F`$. Indeed on the line the minimal polynomial is $`F(T,T^m)`$; on the plane the kernel of evaluation at $`Y=1+X`$ is the principal ideal $`(F)`$. The multiplier $`A/F`$ has an absolutely convergent Fourier series on the two-torus after filling its removable continuous values as in the linked cofactor proof. On the line its Fourier coefficients are collected under $`(u,v)\mapsto u+mv`$. Consequently there is an absolute $`C_0`$ giving both bounds

```math
                \|V\|_1\le C_0\|W\|_1,\qquad
                \|V\|_\infty\le C_0\|W\|_\infty .                     \tag{3}
```

Take $`N=mT`$ line sites and unfold the word into the rectangle $`0\le u<m,\ 0\le v<T`$. A plane endpoint determines a line endpoint by specialization of any representing word. Fix one line endpoint and one reference binary word there. Differences from it are ternary line returns $`W`$. Unfold both $`W`$ and $`V`$ into the same infinite strip $`0\le u<m`$ using Euclidean division of each exponent by $`m`$, with zero coefficients elsewhere. Denote the unfolded polynomials by $`\widetilde W,\widetilde V`$. The defect

```math
                     G=F\widetilde V-A\widetilde W
```

has only $`O(T+1)`$ possible coefficient positions, uniformly in $`m`$. To check the vertical range, in the line identity the smallest and largest exponents on both sides add under polynomial multiplication. As $`F`$ and $`A`$ have support in $`[-6m,m]`$, the range of $`V`$ extends beyond the input interval by at most $`O(m)`$ on either end. Thus the possible vertical coordinates of $`G`$ belong to $`[-C,T+C]`$. Horizontally they lie in $`[-6,m]`$. In that interval only $`O(1)`$ residue classes modulo $`m`$ can contain two different horizontal positions (with a uniform enlargement for $`m\le12`$). At every other horizontal coordinate the line identity forces the unfolded coefficient to vanish. This proves the asserted count of positions. The zero difference has zero cofactor and requires no endpoint convention.

The coefficients of $`G`$ are bounded integers by (3) and the fixed coefficients of $`A,F`$. There are at most $`e^{C(T+1)}`$ choices of $`G`$. Substituting $`Y=1+X`$ gives $`G=-A\widetilde W`$, and $`F^\#(X,1+X)=-(X^2+X+1)/(X(1+X))`$ is nonzero. Thus fixing $`G`$ fixes the entire planar reading of $`\widetilde W`$, and hence the planar endpoint relative to the reference word. The fiber of the folding map on distinct planar endpoints has size at most $`e^{C(T+1)}`$.

For the second comparison, partition a plane rectangle of width $`km`$ and height $`T`$ into $`k`$ strips of width $`m`$. A tuple of strip endpoints determines the total endpoint by addition with the requisite monomial translations. Fix a full reference word at each total endpoint. For any other such word, its difference $`W`$ has cofactor $`V`$ on the plane. In each coordinate, viewing Laurent polynomials as univariate over the fraction field of the other coordinate, the minimum and maximum exponents add in products. Thus $`V`$ lies in the bounding rectangle of $`W`$ enlarged by an absolute constant in both coordinates. For strip $`j`$ restrict both $`V,W`$ to its horizontal positions at all vertical coordinates. The defect $`G_j=F V_j-AW_j`$ vanishes outside fixed thickness around the two vertical boundaries: on interior output positions it equals the full zero defect, and far outside the strip neither term contributes. Its vertical range is again $`[-C,T+C]`$. Fixing these $`k`$ bounded-integer defects determines the $`k`$ strip readings of the word relative to the reference, giving at most $`e^{Ck(T+1)}`$ tuples at one total endpoint.

## Entropies at all biases

Under any probability law on a finite set, passing to a deterministic image with fibers of size at most $`D`$ decreases every order-$`s`$ Rényi entropy by between zero and $`\ln D`$. This follows from the power-mean inequality on each fiber for $`s\ne0,1,\infty`$, and from cardinality, conditional entropy and peak mass at the three endpoints. For independent digit strips the entropy of their tuple is $`k`$ times that of one strip. The strip and line endpoint comparisons therefore change entropy by at most $`C(T+1)`$ per strip.

For fixed horizontal width $`m`$, entropy is subadditive in height since adjacent rectangles use independent digits and their joint readings determine the total. The same holds in horizontal width. Normalized rectangle entropies have a limit along squares and more generally as both side lengths tend to infinity, equal to their infimum: tile by any fixed rectangle and bound the remaining digits by $`\ln2`$ each. The strip limit in height exists by one-dimensional subadditivity, and so does the line limit. Compare the line and one strip at height $`T\to\infty`$, and compare the wide rectangle to the independent strips at widths $`km`$ with $`k,T\to\infty`$. Each normalized change costs at most $`C/m`$. This proves (1) after enlarging $`C`$.

Two independent Bernoulli-$`q`$ bits differ by zero with probability $`c=q^2+(1-q)^2`$ and by each sign with probability $`q(1-q)`$. Their endpoint collision probability therefore equals $`c^{|\Lambda|}Z_\Lambda(z)`$, with $`z=q(1-q)/c`$ ranging throughout $`[0,1/2]`$. Applying (1) at order two proves the claimed real pressure bound, including existence of these limits.

## Unique connected components and the low-activity expansion

For an arbitrary ternary return on either lattice, use the finite identity $`FV=AW`$. Make one vertex per nonzero coefficient of $`V`$ or $`W`$, retaining its type, and join vertices whose translated $`F`$ or $`A`$ supports intersect. In each connected component the contributed identity holds separately. It has at least one $`W`$ site and this subword is a return, since $`A`$ is nonzero upon evaluation. Its $`V`$ part is consequently the unique cofactor of that subword. Call a nonempty such connected pair a polymer, with size $`t(P)=|\mathop{\mathrm{supp}}W_P|`$ and footprint the union of all its translated output supports. Two polymers are compatible when their footprints are disjoint. A return decomposes uniquely into its component polymers. Conversely any compatible set adds to one ternary word with precisely those components, since disjoint footprints also exclude a common $`W`$ site or a common $`V`$ site. This gives exactly the hard-core polymer partition with activity $`z^{t(P)}`$. A finite input window restricts only the $`W`$ sites of each allowed polymer to that window.

By (3) and integrality, a size-$`t`$ polymer has at most $`(1+C_0)t`$ vertices and footprint size $`O(t)`$. Through a specified footprint site there are at most $`D^t`$ polymers of size $`t`$, with absolute $`D`$. Choose a type and one support offset of its adjacent vertex. The possible connected vertex sets are bounded exponentially in $`t`$ by traversing a spanning tree in the ambient bounded-degree graph. Their types and the signs of the $`W`$ sites determine $`W`$ and therefore $`V`$. All bounds are uniform in $`m`$. Hence for an absolute radius $`r_0>0`$, with room to enlarge it, the incompatibility sum satisfies

```math
 \sum_{Q:\,Q\text{ incompatible with }P} r_0^{t(Q)}e^{t(Q)}
       \le |\mathop{\mathrm{footprint}}P|\sum_{j\ge1}(De r_0)^j
       \le t(P).
```

The Kotecký–Preiss theorem gives an absolutely convergent expansion of the logarithm into ordered, connected clusters of polymers, with the usual factor $`1/k!`$ for $`k`$ members and weight given by the incompatibility graph. It bounds the absolute cluster sum per input site uniformly at $`r_0`$: sum the rooted-cluster bound over polymers having a $`W`$ site at the specified site, using the same exponential count. At each fixed total size only finitely many cluster types occur modulo translation. Their placement counts divided by window volume tend to one for each translation class of ordered clusters in intervals or squares. This proves existence of the analytic pressure and permits taking its coefficients by translation classes. The uniform bound gives coefficients of order $`j`$ bounded by $`C r_0^{-j}`$. [Kotecký and Preiss, *Cluster Expansion for Abstract Polymer Models*](https://doi.org/10.1007/BF01211762)

In a connected cluster of total size $`j`$, the union of its labeled component graphs is connected after joining vertices that witness footprint intersections. The union has $`O(j)`$ vertices. Each edge displacement is the projection of a lattice step of sup norm at most twelve under $`(u,v)\mapsto u+mv`$. Lift a spanning tree of the labeled union from a chosen origin, retaining the coefficients. For $`m>Cj`$ the resulting coordinate box, enlarged by all output offsets, has diameter less than $`m`$. Projection is injective on this enlarged box. Every component identity $`FV=AW`$ then lifts coefficientwise, and every footprint intersection or nonintersection is preserved. This gives a bivariate cluster with the same incompatibility graph, activities and multiplicities. Conversely a bivariate connected cluster of total size $`j`$ already lies in such a box by the same vertex and step bounds, and projects faithfully. Coincident vertices in labeled copies cause no ambiguity: bounded lifts of any coincident exponent must coincide after matching an origin. This gives the bijection on ordered clusters modulo common translations. Their contributions give identical Taylor coefficients for $`j<m/C`$. Summing the geometric tail on disks strictly inside $`r_0`$ proves (2).

## Finite original words at every reducing prime

There is also a finite-width estimate with the line rate itself. Write $`H_{s,m}(N)`$ for the entropy of an ordinary word on $`N`$ line sites. Then

```math
                  0\le H_{s,m}(N)-N h_{s,m}\le C m.                    \tag{4}
```

Partition $`kN`$ consecutive line sites into $`k`$ intervals of length $`N`$. For a difference at one endpoint, restrict its ternary coefficients $`W`$ and its bounded cofactor $`V`$ to each interval. Inside the interval away from a boundary the defect $`FV_j-AW_j`$ is zero; outside the interval it vanishes beyond the support offsets. Thus at most $`O(m)`$ positions per interval can have a nonzero defect since all offsets on the line have magnitude at most $`6m`$. Each defect coefficient is a bounded integer by (3). At the root the defect fixes $`W_j`$'s reading. The fiber over a full endpoint of the map from tuples of interval readings has size at most $`e^{Ckm}`$. Comparing entropies and letting $`k\to\infty`$ gives (4), also when $`N<m`$.

Let $`N=\lceil\log_2p\rceil`$ and let $`x\in\mathbb F_p`$ satisfy $`x^m=x+1`$. If $`m\ln N<(N-1)\ln(2/\sqrt3)`$, its entire binary equality partition at these sites agrees with the native partition. Indeed any nonzero native ternary difference has absolute norm at most $`N^m M(T^m-T-1)^{N-1}`$. Jensen and Parseval give $`M(T^m-T-1)\le\sqrt3`$, so this norm is less than $`2^{N-1}<p`$. Consequently the Rényi entropy per site of the prime word differs from $`h_{s,\square}`$ by at most $`C(1/m+m/N)`$ under this explicit condition.

For ordinary binary support write $`Y_N(x)`$ for its number of distinct values and $`\mu=m(1+X+Y)`$ for the logarithmic Mahler measure of the plane trinomial. The known equality $`h_{0,m}=\ln M(T^m-T-1)`$ for nondegenerate bias and the signed-trinomial estimates $`|\ln M(T^m-T-1)-\mu|\le C/m^2`$ then yield

```math
                  |\ln Y_N(x)-N\mu|\le C(m+N/m^2).                    \tag{5}
```

This bound applies at every reducing root under the indicated norm condition. It describes these marks when they exist at the specified prime. For $`m\asymp N^{1/3}`$ it gives an error $`O(N^{1/3})`$ in the unnormalized log count. [Signed-trinomial cases and the support identity](../../solved-conjectures/research/lehmer-mahler-measure/why-signed-trinomials-attain-the-mahler-rate-for-binary-sums.md) · [Duke, Theorem 6, for the all-plus form](https://www.math.ucla.edu/~wdduke/preprints/comb.pdf#page=7) · [Flammang on the other sign choices](https://doi.org/10.1017/S1446788713000633)
