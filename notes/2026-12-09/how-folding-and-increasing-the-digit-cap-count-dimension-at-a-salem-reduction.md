# How folding and increasing the digit cap count dimension at a Salem reduction

For a fixed Salem number $1<\beta<\sqrt2$ of degree $d$, let $A_n$ be its distinct ordinary binary sums on sites $0,\ldots,n-1$, and write $K_n=|A_n|$. The $t$-fold sumset $tA_n$ is exactly the set of words at those same sites with independently chosen digits in $`\{0,\ldots,t\}`$. For every integer $t\ge1$,
```math
    |tA_n| \ge t^d K_n(1-O_\beta(K_n^{-1/d})).
```
The relative error is uniform in the digit cap. There is a corresponding upper bound $|tA_n|\ll_\beta t^dK_n$. At the original width $n=\lfloor\log_2p\rfloor$ and every sufficiently large prime admitting a reduction $y$ of $\beta$, the lower bound holds for the prime-field readings simultaneously for all caps with $t^dK_n\le c_\beta p$. In particular the factor per doubling is at least $2^d(1-o_\beta(1))$. This gives an explicit obstruction to bounding the folded support uniformly across reciprocal units of one fixed small Mahler measure.

## A count for dense lattice sets

Suppose $A\subset\mathbb Z^d$ is inside an integer cube of side length $L\ge1$. For any $t\ge1$ we have
```math
                   |tA|\ge t^d\bigl(|A|-C_d(L+1)^{d-1}\bigr).
```
To prove it, translate the cube and compress the fibers in each coordinate in turn to initial intervals of nonnegative integers of the same cardinalities. This preserves $|A|$ and can only decrease $|tA|$. Indeed, at each fixed sum of transverse positions, the original fiber contains a sum of $t$ nonempty sets of integers and has at least the sum of their sizes minus $t-1$ members. Take the maximum of these bounds over decompositions of the transverse position. The compressed contributions are initial intervals whose union attains that maximum. Compression in a new coordinate preserves the downward closure established in the preceding coordinates, by nesting of the corresponding fibers.

Write $A'$ for the resulting downward-closed set and $S=tA'$. This is also downward closed, since any one positive coordinate of a sum can be lowered by lowering one summand. All $t^d|A'|$ points in the disjoint cubes $`ta+\{0,\ldots,t-1\}^d`$, $a\in A'$, lie in $`S+\{0,\ldots,t-1\}^d`$. Adding $0,\ldots,t-1$ in a single coordinate gains at most $t-1$ points per nonempty fiber. At every stage the other coordinates range over at most $(t(L+1)+1)^{d-1}$ possibilities. Summing the gains proves the estimate.

Center the word at $\beta^{-\lfloor n/2\rfloor}$. Its real embeddings have size $O_\beta(\beta^{n/2})$ and its other embeddings have size $O(n)$. The product of these radii with the complex embeddings counted twice is comparable to $K_n\asymp_\beta\beta^n n^{d-2}$. Multiplication by one unit of the full ring of integers balances the radii within fixed factors of $K_n^{1/d}$ by Dirichlet's unit theorem. In a fixed integral basis, the transformed set lies in an integer cube of side $O_\beta(K_n^{1/d})$. Centering and multiplication by the unit preserve all sumset cardinalities. Applying the lattice estimate gives the lower bound, and the enclosing dilated cube gives the upper bound. [Ordinary native count](../../solved-conjectures/research/lehmer-mahler-measure/many-distinct-binary-sums-at-every-prime-reduction-of-a-salem-number-below-the-square-root-of-two.md)

Applied also to $aA_n$ in its cube of side $O_\beta(aK_n^{1/d})$, the same estimate shows $|(ta)A_n|/|aA_n|\ge t^d(1-O_\beta(a^{-1}K_n^{-1/d}))$ uniformly for all integers $a,t\ge1$ once $n$ is large. Here the estimate from the binary set gives $|aA_n|\gg a^dK_n$. For transfer of this ratio one uses the norm bound at the larger cap $ta$. A separate combinatorial bound gives uniformity in growing algebraic degree at a single width when the ordinary support has small exponential rate. [All cap ratios at the measured width](what-all-digit-caps-must-gain-at-an-original-width-with-small-binary-support.md)

The absolute norm of any nonzero difference of two original cap-$`t`$ words is at most $C_\beta t^d\beta^n n^{d-2}$ by estimating the expanding and contracting geometric series and the remaining $d-2$ conjugates separately. A prime where these two values coincide divides this norm. This gives the asserted range of exact transfer to the prime using $K_n\asymp_\beta\beta^n n^{d-2}$. The argument allows the cap to depend on the prime.

If an integer $k\ge2$ satisfies $\beta^k<\sqrt2$, the upper comparison also satisfies the following bounds.
```math
  1\ \le\ \liminf_{n\to\infty}\inf_{t\ge1}\frac{|tA_n|}{t^dK_n}
     \ \le\ \limsup_{n\to\infty}\sup_{t\ge1}\frac{|tA_n|}{t^dK_n}
     \ \le\ (1-1/k)^{-(d-2)} .
```
Use integer caps throughout. Indeed, in centered coordinates the ordinary representation theorem fills a fraction at least $(1-1/k)^{d-2}-o(1)$ of the order points in the convex hull. The number of order points in the $t$-fold dilation of that hull is bounded by $(1+o(1))t^d$ times its original lattice count, uniformly in $t\ge1$. To see uniformity, use the normalized hulls from that theorem. They converge to one convex body with interior, while the normalized fundamental cells of the scaled order shrink to zero in all coordinates. Dividing the cells by $t$ only improves this estimate. The upper bound follows by inclusion in the dilated hull. Thus along a hypothetical sequence $\beta\downarrow1$, after taking the large-width limits first, the logarithm of every cap gain differs from $d\ln t$ by at most $O(d\ln\beta)$, with an absolute constant. For instance the ratio $\ln(|2A_n|/K_n)/(d\ln2)$ then tends to one. This measures the degree directly from subset sums. [Represented fraction of order points and normalized convex hull](../../solved-conjectures/research/lehmer-mahler-measure/how-many-order-points-inside-the-salem-binary-zonotope-are-represented.md)

## An exact product for the folded support of a radical

Let $q$ be an odd prime, $\alpha=\beta^{1/q}>1$, and suppose $[\mathbb Q(\alpha):\mathbb Q(\beta)]=q$. All but finitely many primes $q$ work. Indeed, if the degree $e$ were smaller, then $\beta^e=N(\alpha)^q$ in $\mathbb Q(\beta)$, and Bézout's identity would make $\beta$ a $`q`$th power in that field. Every such root is a unit. The free part of the fixed field's unit group contains the class of $\beta$ as a nonzero integral vector, which has only finitely many prime divisors common to its coordinates. Thus the minimal polynomial of $\alpha$ is $P_\beta(X^q)$ for all the stated $q$. Its Mahler measure is exactly $\beta$. Its reciprocal involution $\iota$ sends $\alpha$ to $\alpha^{-1}$. For $q>1$ it has $q$ expanding conjugates.

Write $S_m$ for the centered ordinary word set on $[-m,m]$ at $\alpha$. Its fold is $`B_m=\{u+\iota u:u\in S_m\}`$. Choose residues $j$ from $-(q-1)/2$ to $(q-1)/2$ and let $A_j$ denote the binary sums of $\beta^i$ at the consecutive sites satisfying $-m\le j+qi\le m$. Each nonempty $A_j$ is a dilate of an ordinary word set at $\beta$. In the basis $\alpha^j$ over $\mathbb Q(\beta)$, $S_m$ has independent coordinates $A_j$, with $\iota A_{-j}=A_j$. A folded word has central coordinate ranging over $`B_0'=\{u+\iota u:u\in A_0\}`$. For $j>0$ its $j$ coordinate ranges freely over $A_j+A_j$, and its $-j$ coordinate is the conjugate. Consequently, at **every** width containing all the residue classes,
```math
   \frac{|B_m|^2}{|S_m|}
   =\frac{|B_0'|^2}{|A_0|}
       \prod_{j=1}^{(q-1)/2}
                 \left(\frac{|A_j+A_j|}{|A_j|}\right)^2 .
```
If the central window is $[-u,u]$ with $u\ge1$, a binary word $W$ of length $2u$ can be placed at either end of it. Folding the placements gives the two readings $\beta^{-v}W(\beta)+\beta^v W(\beta^{-1})$ for $v=u$ and $v=u-1$. They are independent linear forms because $\beta^2\ne1$. Hence $|B_0'|^2\ge K_{2u}\ge |A_0|/2$. The cap-two estimate applied to every other residue class gives
```math
        \liminf_{m\to\infty}\frac{|B_m|^2}{|S_m|}
                        \ \ge\ \tfrac12\,2^{d(q-1)} .
```

At the same time $\ln |S_m|/(2m+1)\to\ln\beta$, by the exact ordinary product $|S_m|=\prod_j|A_j|$ and the native count. Taking $\beta$ to be Lehmer's degree-ten Salem number gives reciprocal units with the same ordinary exponential growth rate and folded ratios eventually larger than any prescribed constant as $q$ varies. The radicands here are fixed and the resulting radicals have increasing degree. The geometric estimate for Salem numbers themselves is treated separately. [Forward and reverse readings](exceptional-projections-of-the-forward-and-reverse-binary-subset-sums.md)

These examples also hold in prime cycles. Fix each radical first, write $D=dq$, take $n=\lfloor\log_2p\rfloor$ and $m=\lfloor(n-1)/2\rfloor$, and reduce $\alpha$ at any degree-one prime of its order. A nonzero uncentered binary difference of width $2m+1$ has absolute norm at most $(2m+1)^D\beta^{2m}<p$ eventually, since $M(\alpha)=\beta<2$. A folded difference is a Laurent word with coefficients at most two on $[-m,m]$. Multiplying it by the unit $\alpha^m$ costs no norm, so the bound $[2(2m+1)]^D\beta^{2m}<p$ applies. Both cardinalities in the folded ratio are therefore exact at every sufficiently large reducing prime. For $n$ even the full $n$-site binary count may differ from $|S_m|$ by a factor of at most two. A fixed radical has a positive density of completely split primes by Chebotarev. Its order exceeds $p^{1/3}$ outside a density-zero set of primes, since orders at most $(2X)^{1/3}$ on a dyad $[X,2X]$ force $p$ to divide one of the norms of $\alpha^j-1$ in that range, whose total log size is $O_\alpha(X^{2/3})$. Thus the obstruction occurs among the high-order multipliers of the finite-cyclic formulation.
