# Why regular bipartite edge labels cannot be one prime power list

Let a finite graph with no isolated vertices have edges $`e_0,\ldots,e_{n-1}`$ in any order. An edge $`uv`$ represents the unsigned incidence vector $`v_i=\mathbf e_u+\mathbf e_v`$ in the integer vertex lattice. We allow parallel edges and exclude loops. A binary subset of the edges has as its endpoint the vector of its vertex degrees. Fix a prime $`p`$, a nonzero multiplier $`y\in\mathbb F_p`$ and a nonzero scalar $`c`$. Call an assignment to the powers $`cy^i`$ faithful if, for all binary edge subsets $`I,J`$,

```math
         \sum_{i\in I}v_i=\sum_{i\in J}v_i
             \quad\Longleftrightarrow\quad
         \sum_{i\in I}cy^i=\sum_{i\in J}cy^i\quad\text{in }\mathbb F_p .
```

This condition is necessary for an additive labeling of the vertex coordinates that is injective on the binary endpoints. For simple bipartite regular graphs of degree $`\Delta\ge3`$ it fails for **every** prime and multiplier. The conclusion also holds after deleting $`t`$ arbitrary edges from such a graph whenever $`t+1<\Delta/2`$. Neither result needs a vertex-connectivity hypothesis or a lower bound on the order of $`y`$. In particular they apply at $`n=\lfloor\log_2p\rfloor`$.

## Disjoint perfect matchings

Suppose the graph has maximum degree $`\Delta`$ and contains $`q>\Delta/2`$ edge-disjoint perfect matchings avoiding $`e_{n-1}`$. All these matchings have the same endpoint $`w=\mathbf 1`$ and use exactly $`|V|/2`$ edges. The forward implication of faithfulness gives them a common prime reading $`z`$. The reverse implication and $`w\ne0`$ give $`z\ne0`$. Adding one to each index in each matching gives $`q`$ disjoint binary subsets of the same size, each with prime reading $`yz`$. Faithfulness makes their integer degree vectors identical, say $`w'`$. At each vertex $`j`$,

```math
                0\le q w'_j\le\deg(j)\le\Delta<2q.
```

Hence $`w'_j\in\{0,1\}`$. Its coordinate sum is $`|V|`$, because its edge set has $`|V|/2`$ elements. This forces $`w'=w`$, whence $`yz=z`$ and $`y=1`$. All singleton prime readings are then equal, so faithfulness forces every edge to have the same pair of endpoints. This excludes every simple graph here with at least two edges.

A $`\Delta`$-regular bipartite graph has a decomposition into $`\Delta`$ perfect matchings. In fact for every subset of either part, the incident edge count gives Hall's neighborhood condition. Remove a perfect matching and repeat; each component was balanced by regularity. After deleting $`t`$ edges and reserving the last remaining edge, at most $`t+1`$ of the matchings are unavailable. The preceding argument applies when $`\Delta-t-1>\Delta/2`$. It also covers any graph admitting the same packing, including graphs with odd cycles.

More generally, write $`d_j=\deg(j)`$ and fix a positive integer $`q`$. The argument works whenever one can find $`q`$ edge-disjoint subsets avoiding the last edge, all with the same nonzero degree vector $`w_j=\lfloor d_j/q\rfloor`$. Indeed the shifted common vector then satisfies $`w'\le w`$ coordinatewise, and the coordinate sums are equal.

An unbalanced bipartite version also gives a polynomial bound on the order. Write the two vertex parts as $`A,B`$, with $`|B|=|A|+u`$. Suppose for every $`u`$-subset $`U\subseteq B`$, the graph after deleting $`U`$ and the last edge admits more than $`\Delta/2`$ edge-disjoint perfect matchings on the remaining vertices. The native endpoint $`w_U`$ of any such matching has ones off $`U`$ and zeros on $`U`$. The shift argument gives another $`0,1`$ degree vector of a matching with $`|A|`$ edges. It therefore covers $`A`$ and omits exactly $`u`$ vertices of $`B`$. Thus multiplying by $`y`$ carries the set of readings of the $`w_U`$ into itself. Those readings are distinct and nonzero by faithfulness, so $`\mathop{\mathrm{ord}}_p(y)\le\binom{|B|}{u}`$. For fixed $`u`$ the bound is polynomial in the vertex count.

## A polynomial order bound from the incidence lattice

Here is a different extension to nonregular bipartite graphs. Suppose all degrees are multiples of an integer $`d\ge2`$, and the maximum degree $`\Delta`$ satisfies

```math
                         \lfloor\Delta/d\rfloor+2\lt d .
```

Assume first just the following two properties.

* A linear evaluation on the integer edge lattice sends $`v_i`$ to $`cy^i`$ in $`\mathbb F_p`$.
* On the first $`n-1`$ and last $`n-1`$ positions, shifting each index by one preserves, in both directions, the signed equalities of binary endpoints.

These conditions already imply $`y^n=1`$. Full faithfulness implies both conditions, and then if $`y\ne1`$ the sum of all the prime readings is zero, although the full native endpoint is nonzero. Thus once again $`y=1`$ and all edges have the same endpoints. In particular the polynomial order conclusion itself persists when one only assumes these weaker conditions.

To prove this, replace the signs of the coordinates on one part of the bipartition. The columns become oriented differences, all directed from one fixed part to the other. The integral lattice of the columns on a connected component is the full lattice of integral zero-sum vectors on that component. Indeed paths express every difference between two vertex vectors. Return to unsigned coordinates by undoing the sign change whenever using a degree vector.

A cut consisting of a single edge is impossible. The sum of the signed vertex degrees on either shore of a cut is divisible by $`d`$ and equals the signed count of its crossing edges. Thus deleting the first edge or the last preserves every old connected component. Write $`H`$ for the graph without the last edge and $`H'`$ for the graph without the first. Each has the same integer lattice as the full graph. All its integer edge dependencies are generated by alternating signed cycle vectors with coefficients in $`\{-1,0,1\}`$. This follows by taking a spanning forest, eliminating coefficients of nontree edges by their fundamental cycles, then using independence of the forest. Since the graph is bipartite, the alternating vectors give binary endpoint equalities. The shift assumption therefore induces an integral isomorphism $`L`$ of the common lattice with $`L v_i=v_{i+1}`$ for $`0\le i<n-1`$. Under full faithfulness the same cycles define the integral evaluation on the original graph, and the two directions of index shifting follow by multiplying or dividing modular readings by $`y`$.

In the exactly regular bipartite case the weaker assumptions also give $`y^n=1`$ already at every $`\Delta\ge3`$. The $`\Delta-1`$ disjoint perfect matchings avoiding the final edge show $`Lw=w`$ by the same coordinate count, using forward preservation of their native equalities. Since $`\sum_{i<n} v_i=\Delta w`$, applying $`L-I`$ gives $`Lv_{n-1}=v_0`$, and evaluating gives the claimed order bound.

We need a bound on the coordinates of $`Lv_{n-1}`$. A bond means an inclusion-minimal nonempty edge cut. In any graph, with every edge oriented, the minimal nonempty supports of real linear functionals on the edge difference vectors are precisely the bonds. Indeed a functional assigns a potential to vertices, and is constant on each connected component left after deleting its support. Thresholding at a potential gap yields a nonempty cut within that support. Conversely for a bond, cutting it leaves two connected shores in its old component. Choosing the two potential levels zero and one gives exactly the bond as support, and any functional supported within the bond is constant on each shore. This proves minimality and the characterization.

Fix a vertex $`j`$ of $`H'`$. The incident edges split into disjoint bonds by the components left after removing $`j`$ from its connected component. Each such bond has its $`0,1`$ indicator as functional on the columns, since all its edges have the same orientation at $`j`$. Pull the functional back by $`L`$ to $`H`$. The edge bijection and invertible linear map preserve minimal support. Hence its support is a bond in $`H`$, and its edge values there are all one on the bond. Its two potential levels on the bond's component differ by exactly one. It is constant on each other component. Consequently it evaluates **any** oriented vertex difference in a single old component in $`\{-1,0,1\}`$, in particular the edge missing from $`H`$. Adding these bond functionals gives the unsigned coordinate at $`j`$, so the number of bonds bounds $`|(Lv_{n-1})_j|`$.

In the original component, each component left after deleting $`j`$ sends a positive multiple of $`d`$ edges to $`j`$. Indeed all the crossing edges meet $`j`$, have the same orientation, and their signed count is divisible by $`d`$. Thus there are at most $`\deg(j)/d`$ such components. Deleting one further edge to pass to $`H'`$ increases their number by at most one. This proves $`|(Lv_{n-1})_j|\le\lfloor\Delta/d\rfloor+1`$.

In unsigned coordinates $`\sum_{i<n} v_i`$ is divisible by $`d`$ in the edge lattice: after division all coordinates are integral, and the signed total is zero separately on each old component. Consequently

```math
       Lv_{n-1}-v_0=(L-I)\sum_{i\lt n}v_i\ \in d\,\mathbb Z^{V}.
```

Its entries have absolute value at most $`\lfloor\Delta/d\rfloor+2<d`$. They vanish, so $`Lv_{n-1}=v_0`$. The evaluation composed with $`L`$ agrees with $`y`$ times the evaluation on the spanning columns of $`H`$, hence on the full lattice. Evaluating the last equality gives $`cy^n=c`$, as claimed.

## A distinction at degree two

The same obstruction cannot hold without a degree or matching-packing hypothesis. Take a six-cycle, numbering its edges so that the alternating classes are $`\{0,1,3\}`$ and $`\{2,4,5\}`$. Its sole integral dependency up to multiples is the difference between these classes, with polynomial

```math
  F(T)=1+T-T^2+T^3-T^4-T^5
      =(1-T)(T^4+2T^3+T^2+2T+1).
```

Let $`Q`$ denote the quartic factor. With $`z=T+T^{-1}`$ its trace polynomial is $`z^2+2z-1`$. One trace root is below minus two, and its conjugate is strictly between minus two and two. Thus $`Q`$ has a root off the unit circle and is irreducible: the trace has degree two, and $`z^2-4`$ cannot be a square in its real quadratic field because one real embedding sends it to a negative number. For a root $`\alpha`$ of $`Q`$ the only signed relations of degree at most five are $`0,F,-F`$. Indeed a vanishing polynomial in that range is $`(a+bT)Q`$ with integer $`a,b`$. Its extremal coefficients give $`|a|,|b|\le1`$, and the coefficients of $`T`$ and $`T^4`$ require $`|2a+b|,|a+2b|\le1`$. The only nonzero choices are $`(a,b)=\pm(1,-1)`$. This proves exact binary faithfulness at $`\alpha`$.

At primes completely split in the normal closure of this fixed field, excluding finitely many prime divisors of the nonzero norms of the other signed words preserves all six-site relations. Excluding relative density zero more ensures the reduced order exceeds $`p^{1/3}`$: in a dyad $`[X,2X)`$ every small order prime divides the product of the nonzero norms of $`\alpha^j-1`$ through $`j=(2X)^{1/3}`$, with log product $`O_\alpha(X^{2/3})`$. Chebotarev gives positive relative natural density for the remaining set. At $`p=167`$, $`y=74`$ gives order $`166`$ and the same three signed relations at these six sites. This family has a fixed six-site window. Its prime width $`\lfloor\log_2 p\rfloor`$ varies.

Exact finite checks also distinguish the shift and the closing condition. Fix the first edge, which loses no graph types in each of the following edge-transitive graphs. For every order of the other edges, take a spanning tree of the graph omitting the final edge. Test whether every signed fundamental cycle still vanishes after shifting its edge labels by one. These tests are necessary and sufficient for the linear shift, as the image spans the equally ranked graph omitting the first edge. For each successful order, express the final edge in the tree by its signed path and check whether the shifted path equals the first edge. The results are counts of orders with the first edge fixed.

| Graph | Orders tested | Linear shift exists | Shift closes at first edge |
| --- | ---: | ---: | ---: |
| Four-cycle | 6 | 6 | 2 |
| Six-cycle | 120 | 120 | 12 |
| Complete bipartite graph with parts of size three | 40,320 | 0 | 0 |

At the natural prime width, the consecutive edges of a path give an example without regularity. Their incidence vectors are linearly independent. The multiplier $`y=2`$ realizes all $`2^n`$ binary sums without collisions at $`n=\lfloor\log_2p\rfloor`$, since they are the integers from zero through $`2^n-1`$. The same prime-divisor argument applied to $`2^j-1`$ gives order greater than $`p^{1/3}`$ on a set of primes of relative natural density one. This example has support rate $`\ln2`$.

At every fixed Salem number $`1<\beta<\sqrt2`$, the corresponding prime reductions eventually exclude **all** unsigned edge graphs. In fact the characteristic-zero signed returns have charges $`F(1)`$ with greatest common divisor $`|P_\beta(1)|>0`$, so some fixed signed return has unequal numbers of plus and minus signs. The two sides are binary subsets of different cardinalities and give the same prime reading at every reduction of $`\beta`$ once the width contains them. Their native unsigned incidence endpoints have different coordinate sums. The same argument works for any column model with a fixed nonzero value under one common linear functional. The return and its required width may depend on the Salem number. [Signed returns generating the Salem polynomial](../2026-12-09/exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md#isolating-the-fixed-salem-polynomial)

The graph proofs address explicitly given edge-column representations. A general list in the fixed-band prime criterion can have a different system of additive relations. [Arithmetic progressions in the ordinary subset sums of a prime power list](arithmetic-progressions-in-the-ordinary-subset-sums-of-a-prime-power-list.md)
