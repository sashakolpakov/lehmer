# Which bipartite graph degree vectors can model consecutive powers?

Let $`e_0,\ldots,e_{n-1}`$ be the distinct edges of a finite simple bipartite graph $`G`$, listed in some order. Discard isolated vertices. For a set of indices $`I`$, write $`d(I)`$ for the vector of vertex degrees in the subgraph consisting of its edges. Suppose $`y\in\mathbb F_p^\times`$ has multiplicative order greater than $`n`$. An exact model of the ordinary subset sums means that, for every pair of subsets,

```math
          d(I)=d(J)\quad\Longleftrightarrow\quad
          \sum_{i\in I}y^i=\sum_{j\in J}y^j\quad\text{in }\mathbb F_p.
```

Then every consecutive window of $`r=|V(G)|-c(G)`$ indices is a spanning forest, where $`c(G)`$ counts the connected components. Yet the graphs obtained by deleting the first and last edges cannot both be 3-vertex-connected on $`V(G)`$. In particular **no 4-vertex-connected bipartite graph** can give an exact model, regardless of its girth and its edge ordering. Both assertions also apply to any contiguous sublist with its own induced graph and isolated vertices discarded. The application is to models built from graph-incidence digits, which can produce slow growth on lists of distinct generators. [Korsky, Section 6](https://arxiv.org/html/2606.24139v1#S6)

## Why every window of rank size spans

Direct all edges from the left part to the right part, and let $`v_i`$ be the oriented incidence column of $`e_i`$. Negating the rows on one side converts the degree vectors into sums of these oriented columns. On a forest the columns are linearly independent, as is seen by removing leaves. Every cycle in a bipartite graph has even length; its two alternating edge sets have equal degrees. Consequently a set of edges is a forest if and only if its binary subset sums of the powers are all distinct. Translating all indices by one whenever they fit in the window multiplies all numerical sums by $`y`$. This preserves both the forest test and the signs of each equality between alternating sets.

If all $`n`$ columns are independent, $`n=r`$ and the assertion is immediate. Otherwise let $`s+1`$ be the first dependent prefix length. The first $`s`$ columns are independent, as are the columns at indices $`1,\ldots,s`$ by translation. The last edge of the dependent prefix closes a unique cycle in that forest. Its alternating column relation has the form $`\sum_{i=0}^s p_i v_i=0`$ for $`p_i\in\{-1,0,1\}`$ with $`p_s=1`$. It has $`p_0=\pm1`$, since the last $`s`$ columns are independent. The relation gives $`\sum_i p_i y^i=0`$. Multiplication by each admissible $`y^j`$ and the exact-model hypothesis imply

```math
           \sum_{i=0}^s p_i v_{i+j}=0,
           \qquad 0\le j\le n-s-1.
```

It follows inductively that all columns lie in the span of the first $`s`$. The full incidence rank equals $`|V(G)|-c(G)`$, so $`s=r`$. Every translated $`r`$-window is independent, hence a basis of the full column space. In a connected graph it is a spanning tree. Thus the connected graph contains $`\lfloor n/r\rfloor`$ edge-disjoint spanning trees, by taking consecutive disjoint windows. In particular every nontrivial edge cut has at least that many edges.

## The two deletions and Whitney's theorem

Assume for contradiction that $`G-e_{n-1}`$ and $`G-e_0`$ are both 3-vertex-connected on the same vertex set. Here 3-vertex-connectivity requires at least four vertices. The bijection $`e_i\mapsto e_{i+1}`$ between their edge sets preserves forests in both directions. Equivalently it is an isomorphism of their cycle matroids. Whitney's theorem gives a bijection $`\sigma`$ of the vertices inducing exactly this edge bijection. Hence $`e_i=\sigma^i(e_0)`$ throughout the given list. [Whitney's theorem in Gortler, Theran and Thurston, Theorem 5.6](https://doi.org/10.1017/fms.2019.16)

If the endpoints of $`e_0`$ lie in the same cycle of the permutation $`\sigma`$, every $`e_i`$ joins two positions at one fixed offset in that cyclic order. Every vertex has degree at most two, contradicting the minimum degree in a 3-connected graph.

Otherwise the endpoints lie in different cycles, of lengths $`a`$ and $`b`$. Writing their vertices as $`u_0,\ldots,u_{a-1}`$ and $`w_0,\ldots,w_{b-1}`$ in permutation order gives

```math
                e_i=\{u_{i\bmod a},w_{i\bmod b}\}.
```

Every vertex is an endpoint of a listed edge, so $`|V(G)|=a+b`$. Minimum degree three in a deletion gives $`2(n-1)\ge3(a+b)`$, hence $`a+b<n`$. If $`a=b`$, then $`e_a=e_0`$, violating distinctness. For $`a\ne b`$ the four positions $`0,a,b,a+b`$ are distinct. The two pairs of edges $`\{e_0,e_{a+b}\}`$ and $`\{e_a,e_b\}`$ have the same degree vector: their left endpoints agree as a multiset because moving $`a`$ places fixes a left endpoint, and their right endpoints agree because moving $`b`$ places fixes a right endpoint. Exactness now gives

```math
              1+y^{a+b}-y^a-y^b=(1-y^a)(1-y^b)=0.
```

Both factors are nonzero by the order assumption. This proves the obstruction. Deleting any edge from a 4-vertex-connected graph leaves a 3-vertex-connected graph: after removing at most two vertices the original graph is still 2-vertex-connected, and deleting one edge cannot disconnect it. The same proof on any contiguous sublist works because its numerical values are a common nonzero multiple of consecutive powers. In particular a window cannot have a middle subgraph, obtained by removing both end edges, that is 3-connected and still contains every vertex of the window.

There are genuine graphical examples at short prime widths. At $`p=53`$ one has $`n=5`$, and $`y=6`$ has order 26. The powers in order are $`1,6,36,4,24`$. On positions $`0,1,2,4`$, the only collision of two binary words exchanges $`1+6`$ with $`36+24`$. Indeed the four translates of $`\{0,1,6,7\}`$ by $`0,24,36,7`$ have 15 distinct elements. Their union and its translate by four are disjoint, so the fifth site creates no further relation. Represent the four sites by the edges of a square, with $`0,1`$ on one diagonal pair of opposite edges and $`2,4`$ on the other. Attach a leaf edge at position three. The resulting graph records exactly the ordinary binary collisions. This example has a separating vertex.

## A Mahler-measure bound from all the forest minors

Suppose $`n>r`$. Let $`P(X)=\sum_{i=0}^r p_i X^i`$ be the monic cycle polynomial found above. Its constant term is $`\pm1`$, its degree is $`r`$, and $`P(1)=0`$ since the cycle alternates. Write $`M(P)`$ for the product of the moduli of its roots outside the unit circle, counted with multiplicities. If $`j`$ roots lie outside, then

```math
                         M(P)^{n-r}\le\binom rj\le 2^r.
```

Use the first $`r`$ incidence columns as an ordered basis of their real span. In these coordinates the matrix of all $`n`$ columns has every square minor in $`\{0,1,-1\}`$. To see this, delete one incidence row per component. The determinant of $`r`$ selected columns in the resulting $`r`$ rows is zero unless the selection is a spanning forest. In that case successive leaf expansion gives absolute determinant one. Basis change divides these determinants by the determinant of the first $`r`$ columns, also of absolute value one. A smaller minor in the new coordinates is, up to sign, a full determinant after appending the standard basis columns indexed by the unselected rows.

Let $`T`$ send each of the first $`r`$ columns to the next one. This is the companion operator of $`P`$, with characteristic polynomial $`P`$. The translated recurrence above shows $`T^q v_i=v_{i+q}`$ whenever the indices exist and $`i<r`$. In particular $`T^{n-r}`$ is the last $`r`$ columns in the original basis. The entries of its $`j`$th exterior power are precisely signed $`j`$-rowed minors. The maximum row sum of their absolute values is at most $`\binom rj`$, hence so is its spectral radius. Triangularizing over $`\mathbb C`$ shows the eigenvalues are all products of $`j`$ eigenvalues of $`T^{n-r}`$, counting algebraic multiplicities. The greatest modulus is $`M(P)^{n-r}`$ by the choice of $`j`$. If $`j=0`$, the displayed bound is immediate. This argument uses neither a lower Mahler gap nor a simplicity assumption on the roots.

There are estimates in terms of the actual number $`K`$ of ordinary endpoints as well. First, the number of independent index subsets in any finite list of vectors over $`\mathbb Q`$ is at most its binary support size. For a nonzero last vector $`v`$, let $`A`$ be the previous support and project it modulo the line through $`v`$. Each nonempty fiber gains at least one point on taking its union with its translate by $`v`$. Thus the full support size is at least $`|A|`$ plus the support size of the projected list. Independent sets omitting $`v`$ are counted on the previous list, while those containing it correspond exactly, after removing it, to independent sets on the projected list. Induction proves the bound; a zero vector changes neither count. By exactness it applies to the incidence vectors with the same $`K`$ as the prime list.

If $`n\ge2r`$, the first and last bases use disjoint sites. The squared Frobenius norm of the $`j`$th exterior power above counts its nonzero minors, since each is $`\pm1`$. Replacing the basis columns indexed by the rows of such a minor with the final-window columns indexed by its columns yields a spanning forest. The omitted and inserted site sets recover the minor, so different minors yield different forests. The squared spectral radius is at most the squared Frobenius norm. Consequently

```math
                          M(P)^{2(n-r)}\le K .
```

More generally put $`k=\lfloor n/r\rfloor`$. The $`k`$ disjoint window bases allow at least $`k(r-i)`$ choices for extending any independent $`i`$-set by one edge, because its span contains at most $`i`$ columns of each basis. Counting the choices in order and dividing by the number of orderings gives at least $`k^j\binom rj`$ independent $`j`$-sets. Summing yields $`K\ge(1+k)^r`$. In particular, with $`h=(\ln K)/n`$ and $`x=r/n`$, one has $`h\ge x\ln(1+\lfloor1/x\rfloor)`$. Along any family with $`h\to0`$, first $`x\le h/\ln 2\to0`$, then $`\ln(1/x)\ge\ln(1/h)+O(1)`$. The exterior-power estimate therefore gives

```math
                 \ln M(P)\le(\ln 2+o(1))\frac{h}{\ln(1/h)}.
```

The polynomial also provides an exact lift. The real kernel of the columns in degree less than $`n`$ is spanned by $`X^iP`$, $`0\le i<n-r`$, since these shifts have different leading terms and the kernel has dimension $`n-r`$. Every integral relation in this kernel is divisible in $`\mathbb Z[X]`$ by the monic $`P`$. Choose an irreducible monic factor $`F`$ of $`P`$ with $`F(y)=0`$ modulo $`p`$, and a complex root $`\alpha`$ of $`F`$. Every equal-degree-vector reading remains equal at $`\alpha`$. Conversely, any binary equality at $`\alpha`$ is divisible by $`F`$, so holds at $`y`$ and is a graph equality. Thus the list of actual powers of this algebraic unit has precisely the same binary fibers. If $`y`$ has order greater than $`2r^2`$, the factor $`F`$ cannot be cyclotomic. Indeed $`\varphi(m)\ge\sqrt{m/2}`$ by the prime factor formula, so $`F=\Phi_m`$ would imply $`m\le2r^2`$ and $`y^m=1`$. The order condition holds eventually at the original prime width with $`\mathop{\mathrm{ord}}(y)>p^{1/3}`$.

Let $`\theta_0`$ be the real root greater than one of $`X^3-X-1`$. Smyth's theorem bounds the Mahler measure of a nonreciprocal algebraic integer below by $`\theta_0`$. Thus whenever $`2^{r/(n-r)}<\theta_0`$, every irreducible factor of $`P`$ is reciprocal up to sign, including its cyclotomic factors. For example, $`n\ge4r`$ suffices. In particular both $`y`$ and $`y^{-1}`$ are roots of $`P`$ in the prime field. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

At this density every sum of two distinct generators determines its unordered pair. A modular pair-sum equality on distinct sites is a graph equality, so its polynomial is divisible by $`P`$ and the corresponding reciprocal pair sums are also equal. The common sum is nonzero, since an ordinary nonempty pair cannot have the zero degree vector. For nonzero field elements $`u,v`$, the reciprocal sum is $`(u+v)/(uv)`$. Hence the two pairs have equal products as well as equal sums and are equal as unordered pairs. This excludes every four-cycle. [Earlier reciprocal-pair argument](../../solved-conjectures/research/lehmer-mahler-measure/additive-sidon-and-affine-spacing-for-small-binary-support-multipliers.md)

At the original prime width, $`n\ge4r`$ also gives the full Sidon condition, allowing a doubled generator. In fact any integral $`E`$ of degree below $`n`$ with sum of absolute coefficients at most four and $`E(y)=0`$ must vanish at $`\alpha`$. Otherwise the nonzero integer resultant of $`F`$ and $`E`$ is divisible by $`p`$, since both reduce to zero at $`y`$. The product over the conjugates of $`\alpha`$ gives

```math
       0\lt|\mathop{\mathrm{Res}}(F,E)|
       \le 4^r M(F)^{n-1}
       \le 2^{n/2+n/3}\lt 2^n\le p .
```

This contradiction proves the lift. Since $`F`$ is reciprocal, a modular pair-sum equality with a repeated generator therefore also holds on the reciprocal powers. Its common sum is nonzero since the prime is odd. The same sum-and-product calculation recovers the pair.

## Fixed inputs with a bounded-width binary relation

If some interval of $`w+1`$ sites has a nontrivial binary collision, translation gives one on the first $`w+1`$ sites. Rank-window rigidity therefore gives $`r\le w`$. Even the crude bound for a simple bipartite graph now gives $`n\le\lfloor(w+1)^2/4\rfloor`$. Indeed one can identify a vertex of each component with one chosen vertex in the first, exchanging the two sides of a component if necessary. This produces a connected simple bipartite graph with $`r+1`$ vertices and the same $`n`$ edges. The product of its two side sizes bounds its edge count.

There is a sharper elementary estimate when $`n\ge4r`$. The graph then has no four-cycle, and identifying components as above preserves this property. Any two vertices have at most one common neighbor in the resulting graph on $`v=r+1`$ vertices. Thus $`\sum_u\binom{\deg(u)}2\le\binom v2`$. Cauchy–Schwarz and $`\sum_u\deg(u)=2n`$ give $`n\le v(1+\sqrt{4v-3})/4`$. The alternative $`n<4r`$ is already linear in $`w`$. In particular any binary relation at a faithful graphical list of growing width must itself span an interval of length at least a constant times $`n^{2/3}`$.

A fixed nontorsion algebraic integer $`\beta`$ with a binary collision at width $`w+1`$ supplies the same collision at every reducing prime: the signed polynomial of that relation vanishes at the residue of $`\beta`$. Hence no such reductions admit these graphical models at unbounded prime widths. Every fixed noncyclotomic algebraic integer with $`M(\beta)<2`$ has such a finite $`w`$. In fact its native binary endpoints in the order lattice $`\mathbb Z[\beta]`$ are bounded in each conjugate coordinate by $`N\max(1,|\sigma\beta|)^{N-1}`$ at width $`N`$. Counting fundamental cells in this box gives at most $`C_\beta N^{\deg\beta}M(\beta)^N`$ endpoints, less than the $`2^N`$ binary words for sufficiently large $`N`$. This argument fixes $`\beta`$ before sending the reducing prime to infinity; it leaves open families whose shortest relation width grows.

The two-deletion condition distinguishes edge cuts from vertex separations. The spanning-forest conclusion puts a lower bound on edge cuts even when two vertices separate the graph. In graphs with those separations, a cycle-matroid isomorphism can involve Whitney flips and need not induce a single vertex permutation. Ruling out the remaining models, or forcing progressions of unbounded length in one fixed positive rate band for arbitrary high-order powers, remains open.
