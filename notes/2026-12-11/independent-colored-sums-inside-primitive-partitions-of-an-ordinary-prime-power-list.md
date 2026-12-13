# Independent colored sums inside primitive partitions of an ordinary prime power list

Fix a prime $`p`$, a nonzero multiplier $`y`$ and the sites $`0,\ldots,n-1`$. Let $`K`$ count the ordinary binary subset sums of their powers and put $`h=(\ln K)/n`$. A signed word on these sites assigns its occupied positions fixed signs. A primitive partition splits them into zero sums with no proper nonempty zero subsum, respecting these signs.

Fix an arbitrary reference coloring of the sites with $`q\ge2`$ colors. There is a finite extraction theorem for partitions with large minimum part size. After changing a small fraction of colors and deleting a small union of whole parts, the sums of the first $`q-1`$ colored pieces of **all the remaining parts together** have no nonzero integer relation with coefficients of magnitude at most a chosen $`M\lt p`$. The last piece of each part sums to the negative of its first $`q-1`$ pieces. For $`M\ge2`$ and $`b`$ remaining parts, the unions of colored pieces give exactly $`(2^q-1)^b`$ distinct signed binary readings in $`C_p`$. Translation embeds all these readings in the ordinary binary endpoint set.

The coloring and deletion can be fixed on a large family at once. Optimizing over subwords also preserves the exponential partition count per occupied site. All estimates below hold directly in the prime group. They use the common ratio through an estimate for fair binary sums on arbitrary masks.

## A uniform bound on the largest atom of every mask

Let $`H_2(t)=-t\ln t-(1-t)\ln(1-t)`$ and use its inverse on $`[0,1/2]`$. Set

```math
                a=\tfrac12(\ln2)H_2^{-1}(h)>0 .
```

For every set $`E`$ of original sites, every choice of signs, and independent fair bits $`B_i`$, the largest atom of $`\sum_{i\in E}\pm B_i y^i`$ is at most $`e^{-a|E|}`$. To see this, select the lexicographically first binary word for every full endpoint. If these representatives shatter a set of positions, the sums on that set are all distinct. Otherwise two different restrictions would give the same sum, and the later restriction could be replaced by the earlier one with all other positions unchanged. The Sauer–Shelah bound thus gives a set $`D`$ with distinct binary sums and $`|D|\ge n H_2^{-1}(h)`$, using $`\sum_{j\le tn}\binom nj\le\exp(nH_2(t))`$ for $`t\le1/2`$. Each translate of $`D`$ also has distinct sums, by multiplication by a power of $`y`$. Some translate intersects $`E`$ in at least $`|D||E|/(2n-1)`$ sites, by averaging all shifts from $`1-n`$ through $`n-1`$. Condition on the bits outside that intersection. The remaining sums are equiprobable and distinct, including after any prescribed sign changes. Multiplication by a common nonzero scalar preserves the same bound. [Masked power sums and the representative argument](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation)

## One common coloring and one common deleted set

Let $`W`$ have $`m`$ occupied sites and a nonempty family of $`Z`$ primitive partitions with every part of size at least $`g`$. Fix an integer $`1\le M\lt p`$ and $`0<\delta\le1/2`$. Put

```math
 \varepsilon=
 \frac{Mq\big((q-1)\ln(2M+1)+\ln4\big)}
      {(1-e^{-a})\delta g}.
```

Assume $`\varepsilon\le1/2`$. There is a coloring differing from the reference on at most $`\delta m`$ sites and a set $`S`$ of at most $`\varepsilon m`$ occupied sites such that at least $`(Z/4)\exp(-mH_2(\varepsilon))`$ of the original complete partitions satisfy both conditions below.

* The set $`S`$ is a union of their parts.
* Outside $`S`$, the combined list of the first $`q-1`$ colored sums of each part is $`M`$-dissociated. This means the only vanishing linear combination with integer coefficients in $`[-M,M]`$ is the all-zero combination.

Independently at each site, refresh its color with probability $`\delta/2`$, drawing uniformly from all $`q`$ colors on refresh. This experiment is the same for every candidate partition. By Markov's inequality it exceeds the color-change budget with probability at most one half.

Fix one partition with $`b\le m/g`$ parts. Write $`z_{B,c}`$ for the signed sum in part $`B`$ at color $`c`$. Test any coefficients $`d_{B,c}\in[-M,M]\cap\mathbb Z`$ for $`c<q`$, taking $`d_{B,q}=0`$. Give this test weight $`w`$ equal to the total number of sites in the parts on which some coefficient is nonzero. For each such part choose a color with a nonzero coefficient. One common absolute coefficient $`d\in[1,M]`$ occurs on chosen parts of total size at least $`w/M`$.

On those parts, reveal whether a site was refreshed into either its chosen color or color $`q`$. Each such site passes independently with probability $`\delta/q`$. Reveal every other color fully. At the passing sites the two colors are still equiprobable, independently. Up to a fixed offset and multiplication by $`d\ne0\bmod p`$, the test value is a sum of independent fair signed powers on that mask. Averaging the maximum-atom estimate over the mask bounds the probability that the test vanishes by

```math
 \left(1-\frac{\delta}{q}(1-e^{-a})\right)^{w/M}
 \le \exp\!\left(-\frac{(1-e^{-a})\delta w}{Mq}\right).
```

There are at most $`(2M+1)^{(q-1)m/g}`$ tests. The probability of any vanishing test of weight at least $`\varepsilon m`$ is at most $`4^{-m/g}\le1/4`$. For this partition, both the distance budget and the absence of such tests therefore hold with probability at least one quarter. Averaging over partitions yields a single coloring within the budget for which at least $`Z/4`$ partitions pass.

For a passing partition take a maximal family of nonzero vanishing tests with pairwise disjoint sets of parts. Combining their coefficients gives another vanishing test in the same coefficient range, with weight equal to their total weight. Hence their union uses fewer than $`\varepsilon m`$ sites. After deleting that union, another nonzero vanishing test would contradict maximality. At most $`\exp(m H_2(\varepsilon))`$ deleted sets are possible, giving the common $`S`$ and the asserted complete-partition count.

### Dependence on the number of colors

For $`2M<p`$, the following smaller deletion threshold is also valid whenever its denominator is positive and the threshold is at most one half. Write

```math
 \kappa=\frac{(1-e^{-a})\delta}{4Mq},\qquad
 A=(2M+1)2Mq,\qquad T=\ln(2A),\qquad
 \varepsilon_* = \frac{\ln 8}{\kappa g-T}.
```

In a coefficient row let $`k`$ be the number of entries outside its most frequent value, including the anchored last entry when counting multiplicities. Disjointly pair colors of unequal value until this is impossible. The unpaired colors then all have the same value, so at least $`k/2`$ pairs were chosen. Group the pairs by absolute difference, between one and $`2M`$. For one common difference the sum, over parts, of part size times the number of such pairs is at least $`\sum_B k_B|B|/(4M)`$. Reveal which of those pairs a refreshed site fell in, keeping its choice within the pair hidden. The fair-bit estimate gives the fixed test probability at most $`\exp(-\kappa\sum_B k_B|B|)`$.

A nonzero row with parameter $`k`$ has at most $`(2M+1)\binom qk(2M)^k\le A^k`$ possibilities. The constant row can only be zero. For tests of weight at least $`\varepsilon_*m`$, take out the factor $`\exp(-(\kappa-T/g)\varepsilon_*m)`$. The sum of the residual weights is at most $`2^{m/g}`$, since each row contributes at most $`1+\sum_{k\ge1}A^k e^{-Tk}=2`$. Thus the failure probability is again at most $`4^{-m/g}`$. For a fixed target deletion fraction, the sufficient minimum part size in this version grows as $`O(Mq\ln(2Mq)/((1-e^{-a})\delta))`$.

For larger $`g`$ the same summation gives an exponentially small deletion fraction. Put $`z=\kappa g`$, $`r_0=16Ae^{-z}`$ and take $`\varepsilon=4r_0/\ln16`$ when both $`r_0`$ and $`\varepsilon`$ are at most one half. Use $`z-\ln16`$ in place of $`T`$ for the row sum. Each row contributes at most $`(1-r_0)^{-1}`$, so their product is at most $`\exp(2r_0m/g)`$. Every offending test uses at least one full part and has weight at least $`\varepsilon m`$. Its unused factor is at most $`16^{-\max(1,\varepsilon m/g)}`$. Since $`\max(1,t)\ge(1+t)/2`$, the product is at most one quarter. The common coloring and deletion conclusions follow with this value of $`\varepsilon`$.

## Preserving the partition rate on a subword

Suppose the allowed parts form a fixed collection, for example primitive parts satisfying given upper bounds on size and span and a given lower bound on size. Write $`Z(V)`$ for the number of complete partitions of a subword using such parts, with $`Z(\varnothing)=1`$. Choose a nonempty subword maximizing $`R=Z(V)^{1/|V|}`$ among subwords of the input having a partition. Apply the extraction there and write $`m=|V|`$, $`m'=m-|S|`$. A given retained partition has at most $`Z(S)\le R^{|S|}`$ extensions among the counted complete partitions. Hence on the single remaining subword and the single restricted coloring there are $`Z_{\rm ind}`$ distinct partitions satisfying full $`M`$-dissociation, with

```math
 \frac{\ln Z_{\rm ind}}{m'}\ge
       \ln R-\frac{H_2(\varepsilon)+(\ln4)/m}{1-\varepsilon}.
```

The coloring differs from the prescribed one on at most $`\delta m'/(1-\varepsilon)`$ retained sites. The occupancy guarantee here is relative to the maximizing subword. The earlier complete-partition count on the original word remains available if the small deleted set is kept as a union of parts.

In each retained partition all $`q`$ pieces of a part are nonempty. An empty piece among the first $`q-1`$ gives a zero coordinate, and an empty last piece makes the sum of the first coordinates vanish. For two unions of whole pieces let $`t_{B,c}\in\{-1,0,1\}`$ be the difference of their indicator bits. Since $`\sum_c z_{B,c}=0`$, their readings agree exactly when the test with coefficients $`t_{B,c}-t_{B,q}`$ vanishes. For $`M\ge2`$ this forces the differences to be constant on each part. Thus at each part the only two distinct choices with the same reading are taking all colors and taking none. This proves the product count. There is also unique reconstruction from the $`q`$ unordered lists of pieces, already for $`M\ge1`$. For each last-color piece, its negative sum has at most one expression using one piece of each other color. Two distinct candidate tuples would give a nonzero relation with coefficients of magnitude at most one on the combined list. Thus if $`m_c`$ sites of the retained word have color $`c`$, the number of independent partitions with $`b`$ parts is at most $`\prod_c {m_c\brace b}`$, using Stirling numbers of the second kind.

For a finite example at the original logarithmic width, take $`p=100019`$, $`y=3083`$, and $`n=16`$. The identity $`y^2=y+1`$ gives two primitive signed triples at exponents $`(0,1,2)`$ and $`(12,13,14)`$, both with signs $`(+,+,-)`$. Use the three colors in this order in each triple. The first two readings from the two parts are $`1,3083,43965,18350`$. Direct reduction modulo $`p`$ over the $`5^4`$ vectors in $`[-2,2]^4`$ gives just the zero relation. The $`64`$ unions of the six pieces give $`49=(2^3-1)^2`$ distinct readings.

## A single change in each part for distinct targets in the prime group

There is a second conclusion for an arbitrary reference coloring with two colors. It keeps the complete word. Use the dissociated set $`D`$ above and put $`\gamma=|D|/(2n-1)`$. Suppose the minimum part size is $`g\ge3`$ and $`\gamma(g-1)\ge2`$. In every part one can flip a single site so that the resulting red readings of the parts are nonzero and pairwise distinct.

In a part $`B`$ with current red sum $`x_B`$, each flip gives a leaf value $`x_B\pm y^i`$. Discard flips giving an empty or full red part. At most one flip is discarded, since $`|B|\ge3`$. Every remaining leaf value is nonzero by primitivity. For any collection of parts, construct a bipartite multigraph with one center per part, the actual leaf values as right vertices, and one edge labeled by its site per valid flip. Labels throughout this graph are distinct position indices. A translate of $`D`$ retains at least a $`\gamma`$ fraction of these edges. They form a forest, since an undirected cycle, including parallel edges, gives a vanishing signed sum of distinct retained powers by adding edge differences around it. Consequently if $`\mathcal B`$ is a nonempty subfamily, its set of leaf values has cardinality at least

```math
          1+\sum_{B\in\mathcal B}\big(\gamma(|B|-1)-1\big).
```

Hall's theorem assigns every part at least $`\lfloor\gamma(|B|-1)-1\rfloor`$ possible targets, with all these menus mutually disjoint. Choose one target from each menu. If distinctness up to sign is desired, group the actual leaf values into pairs $`\{z,-z\}`$ after counting them in the original graph. This gives at least half as many targets in Hall's test, and $`\gamma(g-1)\ge3`$ suffices for one per part.

Across a family of $`Z`$ partitions, every flip mask obtained this way uses at most $`m/g`$ sites. A single selected mask therefore works on at least $`Z\exp(-mH_2(1/g))`$ complete partitions, retaining all $`m`$ sites. In each partition the two unordered lists of red and blue pieces determine the matching by the pairwise distinct red sums and their negatives. This argument establishes pairwise distinctness. Independence against longer signed sums at a general prescribed coloring uses the extraction above.

## How many different readings can all partitions give at a sparse set of cuts?

There is a joint upper bound that counts readings across every partition at once. Fix one reference coloring, one set $`E`$ outside which the coloring agrees with the reference, and a maximum part span $`s`$ in exponent positions. Let $`I`$ be the occupied sites within distance $`s`$ of a change of reference color between consecutive positions. For every complete zero partition with this span bound, choose an arbitrary union of its whole colored pieces. Every resulting signed reading belongs to

```math
 \left\{\sum_{i\in E\cup I} e_i v_i:e_i\in\{-1,0,1\}\right\},
 \qquad v_i=\text{the signed original power at site }i .
```

Take $`E`$ on the occupied word. For a part on which the reference is constant with value $`c`$, subtract its full zero sum if its color-$`c`$ piece was selected. Every contribution outside $`E`$ then cancels. A part meeting two reference colors is contained in $`I`$ by the span bound. Distinct parts use disjoint sites, so the remaining coefficients all belong to $`\{-1,0,1\}`$. The same argument permits any coloring supported as a change on the fixed set $`E`$.

Thus at most $`3^{|E\cup I|}`$ different endpoints occur across all partitions and piece choices. At an end cut with exactly one common flipped site per part, the red readings, up to sign, are the original powers at the flipped sites. All complete partitions then give **the very same** ternary sum set on those sites. At any single cut $`|I|\le2s+1`$. In the repeated finite templates giving the partition lower bound one may let the prime grow at a fixed stage, so $`s/n\to0`$. Across stages one may also prescribe $`|E|/n=o(h)`$ in the extraction. Taking sufficiently large primes makes the union bound $`\exp(o(hn))`$ for such cuts, even while exponentially many complete partitions coexist. Pooling their whole colored pieces at this edit scale therefore cannot account for the full $`\exp(hn)`$ ordinary subset sums.

The cut locations and the edited sites can also vary. If a reference has at most $`J`$ changes and there are at most $`f`$ edits, every reading just described uses at most $`k=\min(n,f+(2s+1)J)`$ sites in its ternary representation. Across **all** such cuts, edits, color counts and partitions on the fixed signed word, the number of distinct endpoints is therefore at most

```math
      \sum_{i=0}^k 2^i\binom ni
      \le \exp\bigl(nH_2(k/n)+k\ln 2\bigr)
      \qquad (k\le n/2).
```

The same bound holds if the signed word also varies on the given power list because the ternary alphabet absorbs the signs. For $`h\to0`$ and $`k/n=o(h/\ln(1/h))`$ this is $`\exp(o(hn))`$. For a fixed signed word, translation into ordinary endpoints is the same for every choice of cuts, edits and partitions. Their combined readings at this sparsity cover at most a vanishing fraction of the $`K=\exp(hn)`$ ordinary endpoints when $`hn\to\infty`$. If the signed word varies, the bound applies before its word-dependent translation.

For an instance at the original width with a primitive root, take $`p=1019`$, $`y=18`$ of order $`1018`$, and $`n=9`$. Use positive signs at exponents $`4,5,7`$ and negative signs at exponents $`0,1,3,8`$, omitting the other sites. Two complete partitions into primitive zero sums, written as sets of indices, are

```math
 \big\{\{4,5,8\},\{0,1,3,7\}\big\},\qquad
 \big\{\{0,1,4\},\{3,5,7,8\}\big\}.
```

With just sites $`0,5`$ red, the readings in both partitions are $`-1,342`$, up to order. Their nine piece readings are exactly $`0,1,341,342,343,676,677,678,1018`$ in both cases. All four displayed parts have just the empty and full zero subsums by direct enumeration. This is overlap at a multiplier of maximal order already in one finite group.

## Consequence at the original logarithmic width

If Lehmer fails, the earlier finite-group construction supplies stages with $`h\to0`$, minimum signed-return size exceeding any prescribed stage bound, and a word with at least $`(1/(22h))^n`$ partitions at $`n=\lfloor\log_2p\rfloor`$. The prime set has positive relative density at each stage, the multiplier has order above $`p^{1/3}`$, and the counted parts can have any preassigned diverging upper span cap. [Partition theorem and scale quantifiers](a-constant-factor-bound-for-primitive-partitions-of-a-power-word.md)

Prescribe the numbers of colors $`q_j\ge2`$ and the coefficient bounds $`M_j\ge2`$ at each stage, even tending to infinity. Prescribe the reference coloring arbitrarily at each prime. The earlier construction locates $`h`$ in an interval $`[a_j/2,3a_j]`$ fixed before choosing the prime. Choose the stage girth sufficiently large, using the worst value of $`a`$ on that interval, so that both $`\delta_j`$ and $`\varepsilon_j`$ tend to zero. Take primes with $`p>M_j`$. The maximizing subword has $`m\ge g_j\to\infty`$. Its retained partition count per occupied site satisfies

```math
                 Z_{\rm ind}^{1/m'}\ge\frac{1-o(1)}{22h}.
```

Every counted partition has the prescribed independence on the same word and coloring at that prime. Thus a uniform upper bound ruling out even $`(1/(23h))^{m'}`$ such partitions for all subwords and these nearly prescribed colorings on a density-one prime set would imply the conjecture. For a partition into parts of minimum size $`g`$, its product count has logarithm at most $`nq(\ln2)/g`$. The stated large-girth parameter choices can make this smaller than $`hn`$. The open estimate concerns the multiplicity of partitions on the common word and coloring.
