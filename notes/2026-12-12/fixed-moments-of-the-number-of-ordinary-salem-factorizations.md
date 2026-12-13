# Fixed moments of the number of ordinary Salem factorizations

Let $1<\lambda<\sqrt2$ be a fixed Salem number, $d=[\mathbb Q(\lambda):\mathbb Q]$, and $A_n$ the set of distinct subset sums of its first $n$ nonnegative powers. Put $Y=|A_n|$ and let $r_k(z)$ count ordered factorizations of $z\ne0$ into $k$ members of $A_n$. For fixed integers $k,q\ge2$,
```math
 \sum_{z\ne0}r_k(z)^q\asymp_{\lambda,k,q}
       Y^k(\log Y)^{k^q-q(k-1)-1}.
```
At every sufficiently large degree-one prime reduction, with $n=\lfloor\log_2p\rfloor$, the same formula holds if $k\log\lambda<\log2$. In particular the second moment of the two-factor counts is of order $nY^2$ and the third is of order $n^4Y^2$. For $q=2$ the exponent is $(k-1)^2$. By multiplicative-character orthogonality the prime-field average of $`|\sum_{a\in A_n\setminus\{0\}}\chi(a)|^{2k}`$ is consequently of order $Y^kn^{(k-1)^2}$ in the stated transfer range. The constants can depend on the fixed source and on both moment parameters. Related integer moment problems have the same exponent for $q=2$. [Harper on moments of Steinhaus sums](https://arxiv.org/abs/1804.04114) · [Logarithmic moments and large fibers](how-many-ordinary-salem-products-have-many-factorizations.md)

## The archimedean window

Write $K=\mathbb Q(\lambda)$, $O=\mathbb Z[\lambda]$, and $D=[O_K:O]$. Use one coordinate per archimedean place with weights one and two. Put $s_+=\lambda^{n-1}$, $s_-=1$ at the two real places and $s_v=n$ at each complex place. Their weighted product is $X=\lambda^{n-1}n^{d-2}$, and every endpoint satisfies $|a_v|\le C_\lambda s_v$. The native binary window contains all the $O$-points in an open product of boxes with each side comparable to its associated $s_v$. Both real intervals can be chosen positive. In centered coordinates formula (5) of the native theorem gives real radii comparable to $\lambda^m$ and neutral radius comparable to $m$ at odd width $2m+1$. Multiplying by $\lambda^m$ returns to nonnegative positions and only rotates the neutral balls. Widths $2m+2$ contain the same points with scale ratios bounded above and below. One may shrink the product inside those boxes so its centers at all places have nonzero modulus comparable to $s_v$. There is then a fixed $\epsilon>0$ such that each coordinate tolerates a relative complex or real error of at least $\epsilon$ at those centers. [Native binary window, formula (5) and the ensuing completion](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#completing-an-arbitrary-residue-class)

The totally positive units have a full log lattice in the hyperplane of weighted sum zero. Thus there exists such a unit $u_n$ with $|(u_n)_v|\asymp s_v/X^{1/d}$ at every place. Dividing all points by this unit puts the upper box in a ball of radius $CX^{1/d}$ in $O_K$. For the lower box one may use $D u_n O_K\subset O$ and divide its target box by $D u_n$. Its centers now have modulus comparable to $X^{1/d}$ and the same fixed relative margin. Ordinary lattice point counting uniformly in these centers gives $Y\asymp X$. The use of a unit of the maximal order only changes the lattice used for the two inclusions. [Unit theorem, Chapter 5](https://www.jmilne.org/math/CourseNotes/ANT.pdf)

## Upper bound from the prime ideal allocations

A tuple contributing to the moment consists of a $q$ by $k$ array of endpoints with the same row product. Dividing every entry by $u_n$ preserves this equality, and the associated integral ideals $\mathfrak a_{ij}$ now have norms $\le C_0X$. Given such an ideal of norm $a$, at most
```math
 C_K(1+\log(C_0X/a))^{O_K(1)}
```
of its generators can satisfy all the upper archimedean bounds. Indeed the log-modulus deficits from the coordinate ceiling $\log(CX^{1/d})$ are nonnegative, and their weighted sum is $\log(C^dX/a)$. Diameter in the log lattice of units gives this bound with its finite torsion factor, on increasing $C_0$.

Index $M=k^q$ cells by $`v=(v_1,\ldots,v_q)\in\{1,\ldots,k\}^q`$. Every equal-row-product array of integral ideals admits cell ideals $\mathfrak b_v$ such that
```math
 \mathfrak a_{ij}=\prod_{v:v_i=j}\mathfrak b_v .
```
For each prime ideal independently, make one list for each row, repeating each column index according to that prime's exponent. The lists have equal length. Align them in order and use the resulting column tuples as the cells for the occurrences of this prime. For the upper bound we may count every possible cell array.

Set $L=\lceil\log(C_0X)\rceil$, $t_v=\lfloor\log N\mathfrak b_v\rfloor$ and let $A$ denote the matrix $A_{ij,v}=1_{v_i=j}$. Then $At\le L$ in every coordinate and the number of possible ideals in the $`v`$th interval is $O_K(e^{t_v})$. The latter bound follows from the standard fixed-field ideal count. An elementary proof takes one ideal representative per inverse ideal class, makes any ideal principal by multiplying by its representative, and uses a unit to balance its generator in a ball of radius $O_K(e^{t_v/d})$. Counting lattice points gives $O_K(e^{t_v})$. The rank of $A$ is $r=1+q(k-1)$. Constants and the indicators of the $k-1$ nonbaseline values at each of $q$ coordinates span its rows and are independent, by varying one coordinate at a time.

Put $S=kL-\sum_v t_v\ge0$. The nonnegative margins $L-(At)_{ij}$ sum to $S$ in each row. They cost at most $(1+S)^{O_{k,q}(1)}$ choices up to a constant. For fixed margins, choosing the coordinates outside an independent set of $r$ columns determines $t$ and costs $O((1+L)^{M-r})$. The log deficit of each entry ideal is at most $L-(At)_{ij}\le S$, so the generator choices also cost only a power of $1+S$. The exponential count for the cell ideals is $O_{K,k,q}(e^{kL-S})$. Summing over $S$ proves the upper bound $O_{K,k,q}(X^k(\log X)^{M-r})$.

## Lower bound from coprime cells in the interior

Put $s=k^{q-1}$, the number of cells in one margin. Let $L$ be the largest multiple of $s$ at most $\log X$. There are $\gg_{k,q} L^{M-r}$ integral arrays with $At=L$ at every margin and all $t_v$ between $L/(2s)$ and $2L/s$. Start from the constant array $L/s$, choose a rational basis for the nullspace of $A$ and clear its denominators. Vary its integer coefficients independently up to a sufficiently small fixed multiple of $L$. Every array has $\sum_v t_v=kL$.

Let $y_{n,v}$ be the centers of the lower target box after division by $D u_n$, using $v$ here for an archimedean place. At each such place take any $`s`$th root of $e^{-L/d}y_{n,v}$, positive at the real places. Call the resulting vector $w_n$. Its component moduli are bounded above and below independently of $n$. For each cell $b$, choose an algebraic integer $g_b\in O_K$ in a box about $e^{t_b/d}w_n$ of relative side $\epsilon'$ for a sufficiently small fixed $\epsilon'$ depending on the source, $k$ and $q$. A margin product of these generators differs from $y_n$ by a relative error at most $\epsilon$, since the sum of the margin logs is $L$. Therefore the $qk$ elements
```math
          a_{ij}=D u_n\prod_{b:b_i=j}g_b
```
belong to $A_n$. Their row products all agree.

We can impose pairwise coprimality on the ideals $(g_b)$ and keep $\gg_{K,k,q}\exp(\sum_b t_b)$ choices. Here are details of the sieve, uniform in the permitted arrays. In each box the ordinary lattice count is comparable to $e^{t_b}$ by volume; the same asymptotic volume formula holds in each residue class of a fixed ideal. These assertions follow by counting fundamental domains, as all $t_b\to\infty$ uniformly and the normalized centers and sides stay bounded. For primes of norm at most a fixed $Z$, impose that at most one cell coordinate vanishes modulo each prime. By the Chinese remainder theorem the density is the product of
```math
        (1-1/Q)^M+M Q^{-1}(1-1/Q)^{M-1},\qquad Q=N\mathfrak p .
```
This product is bounded below uniformly in $Z$ for fixed $M$ because $\sum_{\mathfrak p} Q^{-2}$ is finite. At larger primes $\mathfrak p$ the number of eligible entries in a single box divisible by $\mathfrak p$ is $O_K(e^{t_b}/Q)$, with box constants understood. Indeed each nonzero entry has norm $O(e^{t_b})$ and hence no such prime of greater norm up to that constant. Differences of entries in an ideal have absolute norm at least $Q$. Isotropic ball packing at radius $O(e^{t_b/d})$ gives $O(1+e^{t_b}/Q)$ possibilities and absorbs the one whenever any nonzero entry occurs. Summation over pairs of cells and over primes of norm above $Z$ bounds the excluded fraction by $O_{K,k,q}(\sum_{N\mathfrak p>Z}(N\mathfrak p)^{-2})$. Take $Z$ large before $n$. This proves the asserted positive fraction.

From the endpoint array one recovers each cell ideal. Strip the common scalar $D u_n$ from each endpoint. Pairwise coprimality means that each prime ideal seen then occurs in just one column of each row, and this vector of column indices specifies the cell. Its exponent there is read in any row. Each recovered ideal allows $O_{K,k,q}(1)$ possible $t_b$ and generators in the normalized boxes. Indeed $\log |N(g_b)|=t_b+O_{K,k,q}(1)$ and any ratio of two eligible generators is a unit with all log moduli in a fixed bounded interval. Finite torsion and the unit lattice bound the remaining choices. Hence the constructed tuples give $\gg X^k(\log X)^{M-r}$ distinct endpoint arrays.

Finally the difference of two $k$-fold products at width $n$ has absolute norm $\le 2^dn^{kd}e^{k(n-1)\log\lambda}$. If $k\log\lambda<\log2$, any such nonzero difference remains nonzero at all sufficiently large degree-one reductions at natural width. Thus all multiplicities transfer irrespective of $q$. [Product-table transfer](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#more-than-two-factors)

The formula exhibits the power of $n$ in each fixed moment. The positive coefficient needed at order $\log n$ for arbitrary slow marks still has to be bounded uniformly as the source varies.
