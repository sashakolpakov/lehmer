# How many ordinary sums a progression of given volume can capture

Fix an algebraic integer $`\alpha`$ of degree $`d\ge2`$. Let $`p`$ be a prime and let $`\alpha\mapsto x`$ be any residue homomorphism from $`\mathbb Z[\alpha]`$ to $`\mathbb F_p`$. For a positive width $`n`$, put

~~~math
 S=\left\{\sum_{j=0}^{n-1}e_jx^j:e_j\in\{0,1\}\right\},\qquad Y=|S|,
 \qquad R_\sigma=\sum_{j=0}^{n-1}|\sigma\alpha|^j,\qquad
 L=\prod_{\sigma} R_\sigma .
~~~

The product counts both embeddings of each complex pair. Assume $`L<p`$. For integers $`r\ge1`$, $`V\ge1`$, let $`C_r(V)`$ be the greatest number of **distinct** elements of $`S`$ in one translated generalized arithmetic progression of rank at most $`r`$ and presentation volume at most $`V`$. A presentation has integer parameters $`0\le a_i<\ell_i`$ and volume $`\prod_i\ell_i`$. Repeated representations are allowed.

**Theorem.** For rank $`d-1`$ define

~~~math
 F(V)=\min\left\{V,L,\max\left\{L^{1-1/d},\,V(L/p)^{1/d}\right\}\right\}.
~~~

Uniformly in $`n,p,x,V`$, there are constants depending only on $`\alpha`$ such that

~~~math
               \frac{Y}{L}\,F(V)\ \ll_\alpha\ C_{d-1}(V)\ \ll_\alpha\ \min\{Y,F(V)\}.                             \tag{1}
~~~

In particular $`C_{d-1}(V)\asymp_\alpha F(V)`$ whenever $`Y\ge c_\alpha L`$ for a fixed $`c_\alpha>0`$. The four consecutive regimes for $`F`$ are linear growth $`V`$, a plateau at $`L^{1-1/d}`$, linear growth $`V(L/p)^{1/d}`$, and saturation at $`L`$. The three transition volumes are $`L^{1-1/d}`$, $`p^{1/d}L^{1-2/d}`$, and $`p^{1/d}L^{1-1/d}`$.

Previous covering estimates give the volume required to contain the complete set or a specified share of the binary word probability. Here the capture is measured by counting distinct endpoints, and the estimate applies at every volume. The upper bound uses how the number of sums of a captured set depends on its cardinality and affine dimension. [Complete-set covers](../2026-12-12/the-rank-and-volume-needed-to-cover-ordinary-powers-in-a-prime-cycle.md) · [Word-probability estimates](../../research/lehmer-mahler-measure/the-rank-and-volume-of-a-progression-capturing-binary-power-sums.md)

## Counting sums before reduction identifies them

Write $`\widetilde S`$ for the ordinary sums at $`\alpha`$ before reduction. A difference of two elements of $`h\widetilde S`$, the $`h`$-fold sumset, has modulus at most $`hR_\sigma`$ at each embedding. A nonzero difference reducing to zero has norm divisible by $`p`$. Indeed multiplication by this difference on $`\mathbb Z[\alpha]/p\mathbb Z[\alpha]`$ has image in the kernel of the residue homomorphism. Its determinant therefore vanishes modulo $`p`$. Consequently reduction is injective on $`h\widetilde S`$ whenever $`h^dL<p`$. For $`h=1`$ this gives unique native lifts of all endpoints.

Put $`T=L^{1/d}`$. In Minkowski space use one real or complex coordinate per archimedean place. Multiply coordinate $`\sigma`$ by $`T/R_\sigma`$. The real determinant of this transformation is one. The transformed lattice of $`\mathbb Z[\alpha]`$ has fixed covolume, and each nonzero vector has Euclidean length at least one: the product of its coordinate moduli, with complex coordinates counted twice, is a nonzero absolute integral norm. The transformed endpoints lie in a ball of radius $`O_d(T)`$.

Let $`B`$ be the native lifts of a nonempty capture in a rank-$`r`$ progression, let $`b=|B|`$, and let $`s`$ be the affine dimension of the lifted points in Minkowski space. This equals their rational affine dimension in any integral basis. Disjoint balls of radius $`1/3`$ around $`B`$ in that affine subspace give $`b\ll_d T^s`$, including $`b=1`$ when $`s=0`$.

For $`h\ge2(s+1)`$ one has

~~~math
                         |hB|\gg_d h^s b .                              \tag{2}
~~~

For $`s\ge1`$, triangulate the convex hull using every point of $`B`$ as a vertex. Such a triangulation is obtained by starting with a vertex triangulation and inserting each remaining point by subdivision of the faces containing it and their incident simplices. There are at least $`b/(s+1)`$ top-dimensional simplices, since each vertex belongs to one. Positive integer weights summing to $`h`$ on the vertices of one simplex give $`\binom{h-1}{s}`$ distinct sums. After division by $`h`$ they lie in its relative interior, so different top-dimensional simplices give disjoint contributions. The singleton case also satisfies (2).

For $`h^dL<p`$ the reductions of $`hB`$ lie in the $`h`$-fold sum of the capturing progression, whose volume is at most $`h^rV`$. When $`(p/L)^{1/d}\ge 8(d+1)`$, choose $`h=\lfloor(p/L)^{1/d}/2\rfloor`$ in (2). For $`s>r`$ this gives $`b\ll_d V(L/p)^{(s-r)/d}`$. When $`(p/L)^{1/d}<8(d+1)`$, the same bound with an enlarged dimension-dependent constant follows from $`b\le V`$. Thus each capture satisfies

~~~math
              b\ll_d \min\{Y,\,L^{s/d},\,V(L/p)^{(s-r)_+/d}\}.          \tag{3}
~~~

For $`r=d-1`$, either $`s\le d-1`$ and the packing bound is at most $`L^{1-1/d}`$, or $`s=d`$ and the volume bound gains the factor $`(L/p)^{1/d}`$. This proves the upper bound of (1).

## Two covers for the lower bound

We use the elementary lattice basis estimate $`\prod_i\|w_i\|\ll_j\det\Lambda`$ for a suitable basis of any Euclidean lattice of rank $`j`$, with intrinsic covolume. For completeness take a shortest vector $`w`$, which is primitive, and project orthogonally to $`w^\perp`$. Every nonzero projected vector has length at least $`\sqrt3\|w\|/2`$: a lift can be adjusted by $`w`$ to have parallel component at most $`\|w\|/2`$. Use induction in the projected lattice and lift the resulting basis in this way. Each lift has norm at most $`2/\sqrt3`$ times the projected length. The projected covolume is $`\det\Lambda/\|w\|`$, proving the estimate.

Apply this to the transformed native lattice. Its shortest length is at least one and its covolume is fixed, so it has a basis of bounded length and bounded inverse matrix, with constants depending on $`\alpha`$. In this integral basis every native endpoint has integer coordinates in a common box of side at most $`C_\alpha T`$. Write $`\varphi:\mathbb Z^d\to\mathbb F_p`$ for reduction in these coordinates.

A parameter box of rank $`k`$ and integer volume $`U`$ can be partitioned into $`O_k(\max\{1,U/V\})`$ boxes of volume at most $`V`$. If $`V<U`$, take full sides successively until the first one that would overshoot $`V`$, use the integer part of the remaining volume allowance on that side, and set later side lengths to one. The chosen lengths have product between $`V/2`$ and $`V`$. Cut the original sides into intervals of those lengths and possibly one shorter interval each. The count follows on multiplying the ceilings.

First fix one coordinate of the native box, then partition the other $`d-1`$ coordinates by this rule. We have covered $`S`$ by at most $`O_\alpha(T\max\{1,T^{d-1}/V\})`$ rank-$`(d-1)`$ progressions of volume at most $`V`$. Some progression captures at least

~~~math
                     \gg_\alpha (Y/L)\min\{V,T^{d-1}\}.                 \tag{4}
~~~

For the second cover, the integer cube with coordinates from zero to $`\lfloor p^{1/d}\rfloor`$ contains more than $`p`$ points. A collision of $`\varphi`$ gives a nonzero kernel vector of Euclidean length $`O_d(p^{1/d})`$. Its coordinate gcd is less than $`p`$ since $`d\ge2`$, so division by the gcd leaves a primitive kernel vector $`v`$. The annihilator $`\Lambda_v=v^\perp\cap\mathbb Z^d`$ has intrinsic covolume $`\|v\|`$. Indeed consecutive nonempty integer layers normal to $`v`$ are $`1/\|v\|`$ apart, by primitivity. Take a basis $`w_1,\ldots,w_{d-1}`$ of $`\Lambda_v`$ with $`\prod_i\|w_i\|\ll_d\|v\|`$.

The map $`a\mapsto(w_i\cdot a)_i`$ from $`\mathbb Z^d`$ onto $`\mathbb Z^{d-1}`$ has kernel $`\mathbb Zv`$. Surjectivity follows by extending the $`w_i`$ to an integral basis of $`\mathbb Z^d`$: adjoining any integer vector with dot product one against $`v`$ does this. Thus $`\varphi`$ factors through those $`d-1`$ integer labels. Each label on the native box lies in an interval of length $`O_\alpha(T\|w_i\|)`$, with the endpoint rounding absorbed since $`T,\|w_i\|\ge1`$. This gives a single rank-$`(d-1)`$ progression covering $`S`$ with volume

~~~math
                U\ll_\alpha T^{d-1}\|v\|
                        \ll_\alpha p^{1/d}L^{1-1/d}.
~~~

Partitioning its parameter box gives a capture of size at least

~~~math
           \gg_\alpha Y\min\{1,V/(p^{1/d}L^{1-1/d})\}
              =(Y/L)\,\min\{L,V(L/p)^{1/d}\}
~~~

up to a fixed positive factor. Taking the larger of this and (4) proves (1). Both averaging arguments require only a lower bound on $`Y/L`$ to make (1) sharp.

## A fixed source for which every volume is sharp

Let $`\alpha`$ be any fixed Salem number below the plastic number (the positive root of $`t^3-t-1=0`$). Then $`L\asymp_\alpha \alpha^n n^{d-2}`$, and the native endpoints have cardinality $`\asymp_\alpha \alpha^n n^{d-2}`$. At width $`n=\lceil\log_2p\rceil`$ one has $`L=o(p)`$. Hence (1) gives $`C_{d-1}(V)\asymp_\alpha F(V)`$ simultaneously for **all** integer volumes at every sufficiently large prime admitting this reduction. The positive fraction of native lattice volume follows from the endpoint count. The argument needs no box of exactly representable lattice points. Its fixed-source constants give no uniform estimate as the algebraic degree varies. [The endpoint count for small Salem numbers](../../research/lehmer-mahler-measure/how-many-binary-subset-sums-does-a-small-salem-number-have.md)

## A rank bound at every fixed source below measure two

Fix a nontorsion algebraic unit $`\alpha`$ with $`0<H=\ln M(\alpha)<\ln2`$. Define the native support rate

~~~math
                 \lambda=\lim_{m\to\infty}\frac{\ln|S_m(\alpha)|}{m}.
~~~

Concatenating words makes the sequence of logarithms subadditive, so the limit equals the infimum. Let $`0<\eta\le1`$ and $`0\le v<1`$. At width $`n=\lceil\log_2p\rceil`$, suppose a progression of rank $`r`$ and presentation volume $`V\le p^v`$ captures at least $`Y^\eta`$ distinct endpoints at a reduction of $`\alpha`$. Along any unbounded sequence of such primes and progressions,

~~~math
                 \liminf_{p\to\infty}\frac rd
                   \ \ge\ \frac{\eta\lambda/H-v}{1-H/\ln2}.            \tag{5}
~~~

Indeed the geometric series at the embeddings give $`\ln L=nH+O_\alpha(\ln(2n))`$. Thus $`L<p`$ eventually, reduction identifies the native and modular support sizes, and $`\ln Y\ge n\lambda`$. The full-dimensional packing bound gives $`\lambda\le H`$. All sufficiently late degree-one reductions are eligible: if $`x^j=1`$ for some $`1\le j<n`$, then $`p\le|N(\alpha^j-1)|\le 2^d e^{jH}<p`$ for large $`p`$.

Set $`a=H/\ln2`$ and $`e=\eta\lambda/\ln2`$. Since $`Y^\eta\le V`$, a sequence as in (5) requires $`v\ge e`$. Hence the right side of (5) is at most $`e/a\le1`$, so ranks $`r\ge d`$ already satisfy it. Otherwise apply (3) to the native affine dimension $`s`$ of the capture. Dividing the two bounds by $`\ln p`$ after taking logarithms gives

~~~math
         e\le a\,s/d+O_\alpha(\ln(2n)/n),\qquad
         e\le v-(1-a)(s-r)_+/d+O_\alpha(\ln(2n)/n).
~~~

It follows that $`r/d\ge e/a-(v-e)/(1-a)-O_\alpha(\ln(2n)/n)`$, which gives (5).

If there is no positive uniform Mahler gap, take fixed nontorsion units $`\alpha_i`$ with $`H_i\to0`$. Their degrees tend to infinity by bounded-degree finiteness at bounded measure. The collision probability of two independent fair binary words at a fixed unit bounds the reciprocal of the support size from above. The all-width fair collision estimate gives

~~~math
                      1-Ce^{-c/H_i}\le \lambda_i/H_i\le1
~~~

for absolute $`c,C>0`$ and all sufficiently large $`i`$. For fixed $`\eta>v`$, (5) therefore forces $`r/d_i\ge \eta-v-o(1)`$ when the primes run sufficiently far for each source. In fact the right side of (5) exceeds $`\eta-v`$ by at least $`(\eta-v)H_i/(2\ln2)`$ for all sufficiently small $`H_i`$. Thus $`r\ge(\eta-v)d_i`$ holds at every sufficiently late qualifying reduction of each such fixed source. The prime threshold here can depend on the source. [All-width fair collision bound, equation (3) with retention one](../2026-12-12/the-mahler-exponent-of-the-zero-sector-for-adjacent-swaps.md#a-fair-collision-on-independently-retained-sites)
