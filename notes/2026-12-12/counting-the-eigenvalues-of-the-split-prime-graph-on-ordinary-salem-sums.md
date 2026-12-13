# Counting the eigenvalues of the split-prime graph on ordinary Salem sums

Fix a Salem number $1<\lambda<\sqrt2$ and any root $\alpha^q=\lambda$, with $q\ge1$. Put $K=\mathbb Q(\alpha)$, $d=[K:\mathbb Q]$ and $H=\log M(\alpha)>0$. The involution $\iota$ of $K$ sends $\alpha$ to $\alpha^{-1}$. Take as vertices the distinct nonzero sums of subsets of $1,\alpha,\ldots,\alpha^{n-1}$. Fix $\kappa>0$ and let $k=\lfloor\kappa nH/\log n\rfloor$.

Choose distinct pairs of prime ideals $(\mathfrak p_i,\iota\mathfrak p_i)$, $1\le i\le k$, with all $2k$ ideals distinct, of norms between $n$ and $B n$, and with totally positive generators $a_i$ for $\mathfrak p_i$. Choose $B$ large enough in terms of $K,\kappa,H$. These pairs exist for all large $n$ by the prime ideal theorem in the narrow identity class applied to a fixed proportional interval. One may discard primes of degree greater than one and the finitely many ramified primes in the quadratic extension of the fixed field, and retain just one representative of each conjugate pair. Use the unit lattice to choose each $a_i$ with $|\log |(a_i)_v|-d^{-1}\log N\mathfrak p_i|\le R_K$ at every archimedean place, keeping positivity at the real places. Use the $k$ multipliers $z_i=\iota(a_i)/a_i$ and their inverses, each with averaging weight $1/(2k)$, and zero outside the vertices. [Existence of balanced generators](complete-multiplicative-cubes-in-one-autocorrelation-fiber-at-every-salem-radical.md#common-arithmetic-choices)

Let $G:[0,\infty)\to[0,1)$ be linear between consecutive integers, with
```math
                  G(j)=\cos\!\left(\frac{\pi}{j+2}\right)\qquad(j\ge0).
```
Write $N_n(v)$ for the number of eigenvalues of the graph operator at least $v$, counted with multiplicity. For each fixed $0<v<1$ the following statements hold.

- If $\kappa G^{-1}(v)<1$, then $\log N_n(v)=(1-\kappa G^{-1}(v))nH+o(n)$.
- If $\kappa G^{-1}(v)=1$, then $\log(1+N_n(v))=o(n)$.
- If $\kappa G^{-1}(v)>1$, then $N_n(v)=0$ for all sufficiently large $n$.

The largest eigenvalue consequently tends to $G(1/\kappa)$. For $0<v<w\le1$ and $v<G(1/\kappa)$, the number of eigenvalues in $v\le|\nu|<w$ has the same logarithmic asymptotic as $N_n(v)$. For $v\le1/2$ the inverse is simply $G^{-1}(v)=2v$. These conclusions also hold at every sufficiently large degree-one prime reduction of the fixed source with $n=\lfloor\log_2p\rfloor$.

## The valuation box gives the upper estimate

Every orbit of the directions has invariants
```math
           m_i=v_{\mathfrak p_i}(u)+v_{\iota\mathfrak p_i}(u).
```
On an orbit meeting the vertices these are nonnegative integers. Starting at a fixed vertex, the exponent of each generator in a sequence of moves determines the change in $v_{\mathfrak p_i}(u)$, with a fixed minus sign. Distinct generator exponent vectors yield distinct points by these valuations. Integral vertices of the orbit thus form a subset of a translate of the grid box $`\prod_i\{0,\ldots,m_i\}`$, with the original nearest-neighbor edges. For any subset of that box the largest eigenvalue of its compressed operator is at most the box's largest eigenvalue
```math
                              k^{-1}\sum_i G(m_i).
```
The full box operator is the sum of the commuting single-coordinate path operators. Their top eigenvectors have sine entries indexed by $1,\ldots,m_i+1$, with zero entries at the two exterior sites. Extending a vector by zero proves the inequality for a subset.

The function $t\mapsto\cos(\pi/(t+2))$ is increasing and concave for $t\ge0$, as follows by twice differentiating. Its interpolant $G$ has these properties too. An orbit supporting an eigenvalue at least $v$ must therefore have $\sum_i m_i\ge kG^{-1}(v)$. This holds at every vertex of the orbit. Put $s=\lceil kG^{-1}(v)\rceil$. The ideal of each such endpoint is divisible by a product of exactly $s$ ideals among the chosen $2k$, allowing repetitions. There are at most $\binom{2k+s-1}{s}=\exp(O_v(k))$ such products, each of norm at least $n^s$.

At an archimedean place $w$, all word endpoints have modulus at most $C_K n\max(1,|\alpha_w|)^{n-1}$. The product of these radii with their archimedean weights is $X=\exp(nH+O_K(\log n))$. The number of nonzero points of an integral ideal $D$ inside this box is $O_K(X/N D)$ and is zero if $N D>X$. Indeed the norm of any nonzero ideal member is at least $N D$. After scaling the box to unit radii, distinct ideal points are separated in the maximum norm by at least $(N D/X)^{1/d}$, whether the coordinates are real or complex. Ordinary packing proves the count, using $N D\le X$ when there is a nonzero point. Thus the dimension of the part of the graph supporting these eigenvalues is at most $\exp(O_v(k))X/n^s$ if $n^s\le X$ and zero otherwise. This gives all the claimed upper estimates.

## Equal-norm boxes giving the lower estimate

Assume $\kappa G^{-1}(v)<1$. Write $G^{-1}(v)=j+\delta$ with $j$ a nonnegative integer and $0\le\delta<1$. Give $\lceil k\delta\rceil$ of the $k$ coordinates length parameter $m_i=j+1$ and give the rest $m_i=j$. Then $s=\sum_i m_i=kG^{-1}(v)+O(1)$ and $k^{-1}\sum_i G(m_i)\ge v$. Use the products
```math
       b_{\mathbf e}=\prod_{i=1}^k a_i^{e_i}\iota(a_i)^{m_i-e_i},
                       \qquad 0\le e_i\le m_i .
```
Their ideals distinguish the grid points and $b_{\mathbf e}\iota(b_{\mathbf e})$ is constant over the grid. For some positive constant $R_K$ the archimedean log moduli of every product differ from
```math
                   L=d^{-1}\sum_i m_i\log N\mathfrak p_i
```
by at most $R_K s$. In particular $dL=s\log n+O_{K,B}(s)$.

The common scalar estimate from the complete cube proof supplies at least $\exp(nH-dL-O_K(s+1))$ scalars $g$ for which every $g b_{\mathbf e}$ is an ordinary endpoint. To apply that proof, list each pair of prime generators $m_i$ times. The argument placing their products in the binary window uses the bound $R_Ks$ on the discrepancies, the positivity at real places, the fixed sum of the expanding and contracting distinguished logs, and the scalar slack $nH-dL-O_K(s+1)$. All these conditions hold here. Repetitions cause some different choices in the list to coincide. Taking one copy of each resulting product gives exactly the stated grid. The distinct-prime condition in the cube proof was used to count distinct vertices; here the valuation vectors distinguish the grid directly. [Common scalar estimate in both types of radical](complete-multiplicative-cubes-in-one-autocorrelation-fiber-at-every-salem-radical.md#when-the-positive-root-occurs-over-the-expanding-base-place)

Fix one grid point and vary $g$ to get that many distinct endpoints. The maximum number of endpoints per value of the relative norm is $\exp(O_K(n/\log n))$, by the norm-fiber bound. Hence at least $\exp((1-\kappa G^{-1}(v))nH-o(n))$ different norm fibers each contain a whole grid for the same list of directions. All directions have relative norm one, so the operator is a direct sum on its different norm fibers. In each such fiber extend the top sine vector of the grid by zero to obtain Rayleigh quotient at least $v$. This proves the lower estimate. [Upper bound for one norm fiber](how-many-distinct-binary-endpoints-have-one-autocorrelation-value.md)

## Spectral intervals and prime reduction

Each step changes the parity of $\sum_i v_{\mathfrak p_i}(u)$, so the graph is bipartite and its spectrum is symmetric. For $v<w<G(1/\kappa)$ the strict increase of $G^{-1}$ makes $N_n(w)$ exponentially smaller than $N_n(v)$. At the edge it is subexponential, and beyond it it vanishes eventually. These statements give the asserted counts in fixed intervals of absolute eigenvalue.

At a degree-one reduction with $n=\lfloor\log_2p\rfloor$, all nonzero endpoints, and all differences of distinct endpoints, have nonzero norm of absolute value at most $\exp(nH+O_K(\log n))<p$. The reduction therefore gives a bijection of vertex sets. For each $i$, the norm of a nonzero $\iota(a_i)u-a_i w$ for endpoints $u,w$ obeys the same bound, because every archimedean coordinate of both generators is $O_{K,B}(n^{1/d})$. The generators themselves have norm less than $p$. Thus every edge, including its direction and weight, agrees in the native and reduced graph. These estimates use $H<\log2$, which holds for all the indicated radicals.

Finally the best leading coefficient of $k\lambda_1^2$ as $\kappa$ varies in this family is $H/4$ on the $n/\log n$ scale. Indeed one maximizes $G(t)^2/t$ with $t=1/\kappa$. On each interpolating interval this function is convex, since there it has the form $(a t+b)^2/t$. It vanishes in the limit at zero and at infinity. At integers its largest value is $1/4$, attained at $j=1,2$; at $j=3$ one uses $\cos^2(\pi/5)<3/4$ and at $j\ge4$ one has $\cos^2(\pi/(j+2))<1\le j/4$. Thus $\kappa=1$ and $\kappa=1/2$ attain the optimum. The coefficient still depends on the fixed source through $H$.

## When even moments start seeing the spectral edge

Let $T_n$ be this graph operator and $A_n$ its vertex set. If $2j/(nH)\to\tau>0$ through even positive integers $2j$, the normalized count of weighted closed walks satisfies
```math
  \lim_{n\to\infty}\frac1{nH}
       \log\!\left(\frac{\mathop{\mathrm{Tr}}(T_n^{2j})}{|A_n|}\right)
        =\sup_{0\lt t\le 1/\kappa}\big(\tau\log G(t)-\kappa t\big).
```
Indeed $\log |A_n|=nH+o(n)$ by the endpoint box upper bound and the lower count $N_n(v)$ as $v\downarrow0$. On each fixed interval strictly below the edge the shell count gives the indicated exponential rate after dividing by $|A_n|$. For an upper bound, partition absolute eigenvalues between a fixed $\epsilon>0$ and the edge plus $\epsilon$ into small fixed intervals, use the upper endpoint to bound each moment contribution, and use the shell upper bounds for their counts. The eigenvalues below $\epsilon$ contribute at most $\epsilon^{2j}$ after normalization. Refine the intervals and take $\epsilon\downarrow0$. For the converse use one interval with lower endpoint $G(t)$ for any $0<t<1/\kappa$ and approach the boundary by continuity.

If $\kappa\ge1$ then $G(t)=t/2$ over this whole range. The rate is $\tau\log(\tau/(2\kappa))-\tau$ for $0<\tau\le1$, and $\tau\log(1/(2\kappa))-1$ for $\tau\ge1$. Thus the maximizer first reaches the edge at moment order $2j\sim nH$ for these graphs. For general $\kappa>0$, strict concavity of $\log G$ on the piecewise linear intervals and strict increase of $G$ put the edge transition at $\tau=\kappa G(1/\kappa)/G'_-(1/\kappa)$, using the left derivative.

## The same list of rational directions for every multiplier

There is also a graph one can form in $\mathbb F_p^\times$ with no information about the field or the multiplier when choosing its directions. Fix $\kappa>0$, now put $k=\lfloor\kappa n/\log n\rfloor$, and take the first $2k$ rational primes $\ell_1<\cdots<\ell_{2k}$ at least $n$. For all sufficiently large $n$ these are below $Bn$ with a fixed $B>1+2\kappa$, by the prime number theorem. Use $z_i=\ell_{2i}/\ell_{2i-1}$ and the same averaging weights as above. Write $N_n^{\rm rat}(v)$ for its eigenvalue count. At each of the fixed Salem radical sources,
```math
    \log N_n^{\rm rat}(v)
        =(H-\kappa d\,G^{-1}(v))n+o(n)
            \qquad (0\lt v\lt G(H/(\kappa d))).
```
The count is subexponential at the edge, in the sense of the bound for $\log(1+N)$ above, and eventually zero beyond it. The same formula holds for fixed intervals of absolute eigenvalue starting below the edge. In particular the largest eigenvalue tends to $G(H/(\kappa d))$. These conclusions transfer to the natural prime width for every sufficiently large degree-one reduction.

For the upper bound define $v_\ell(u)$ as the largest $e\in\mathbb Z$ for which $u$ belongs to $\ell^e\mathcal O_K$ at every prime above $\ell$, using the localized ideals there. This exponent is nonnegative for integral $u$, increases by one upon multiplication by $\ell$, and is invariant under all other rational primes. The sums of the two exponents in each pair are orbit invariants. Their sum is bounded by $\log X/(d\log n)$ at any integral endpoint in the archimedean box, since a rational product with at least $s$ prime factors from the list costs ideal norm at least $n^{ds}$. The box comparison, count of possible ideal divisors, and packing proof now give precisely the stated upper bound.

For a lower bound, take the same rounded choice $`m_i\in\{j,j+1\}`$ for a prescribed $v$ and consider the integer grid
```math
       b_{\mathbf e}
           =\prod_i \ell_{2i}^{e_i}\ell_{2i-1}^{m_i-e_i},
                       \qquad 0\le e_i\le m_i .
```
Relative to its smallest element $b_0$, all its elements lie in a fixed interval $[b_0,B^{j+1}b_0]$: the product of the adjacent-prime ratios is at most $\ell_{2k}/\ell_1\le B$. Also $\log b_0=(\sum_i m_i)\log n+O_{B,v}(k)$. The common scalar argument for a binary layer applies with log moduli at every place differing from $\log b_0$ by $O_{B,v}(1)$. Concretely divide the scalar target radii of the native window by $b_0$ and decrease the target by a fixed margin for the factor $B^{j+1}$. Above both real base places all $b_{\mathbf e}/b_0$ are positive and multiply every lifted component by the same bounded factor. Thus one can put every distinguished component inside the required fixed compact subinterval, maintain its dominance over the other components when a positive lift occurs, and keep neutral components bounded for all the choices. In the zero-centered window the fixed shrinkage keeps all components inside their permitted radii. The allowed scalars in the order sublattice number at least $\exp(nH-d\log b_0-O_{K,B,v}(1))$. Equivalently apply the scalar construction for a layer using its common target and a fixed upper bound for the discrepancy at each place. [Native windows and scalar count](complete-multiplicative-cubes-in-one-autocorrelation-fiber-at-every-salem-radical.md#when-the-positive-root-occurs-over-the-expanding-base-place) · [Scalar normalization without the fixed relative norm](which-entire-layers-of-a-multiplicative-cube-fit-inside-the-ordinary-salem-sums.md#normalizing-all-products-in-one-layer)

Fix $b_0$ and vary the scalar. Any given orbit meets the vertex set in at most $\prod_i(m'_i+1)\le 2^{\sum_i m'_i}=\exp(O_K(n/\log n))$ vertices, where $m'_i$ denote that orbit's pair valuation sums. The bound follows from the norm budget above and injectivity of the valuation coordinates on an orbit. Thus the resulting grids occur in at least $\exp((H-\kappa dG^{-1}(v))n-o(n))$ distinct orbits. Their top sine vectors give the lower count. The coloring by the parity of the sum of odd-indexed prime exponents still proves bipartiteness. In the prime transfer it suffices to compare $\ell_{2i}u$ with $\ell_{2i-1}w$; both rational coefficients are $O(n)$, so the same norm argument applies.

Two different thresholds below the edge determine both $H$ and $d$ from the limiting logarithmic counts as a function of $G^{-1}(v)$. Its intercept is $H$ and its slope is $-\kappa d$. The edge itself reads the absolute logarithmic Weil height $H/d$. For every root $\alpha^q=\lambda$ this is $(\log\lambda)/(q[\mathbb Q(\lambda):\mathbb Q])$ by the power formula for heights. Thus at the limits for successive fixed radical sources the edge approaches zero as $q$ tends to infinity. The graphs whose directions came from individual prime ideals measured the logarithmic Mahler measure on the $n/\log n$ scale without this rational-prime degree cost.

The rational-prime edge can tend to zero even while the support exponent stays fixed and positive. Indeed for all but finitely many rational primes $q$, the fixed Salem unit $\lambda$ is not a $`q`$th power in $F=\mathbb Q(\lambda)$, by the nonzero coordinates of its image in the free part of the unit group. If $r=[F(\alpha):F]<q$ then $N_{F(\alpha)/F}(\alpha)^q=\lambda^r$. Since $r$ and $q$ are coprime this would make $\lambda$ a $`q`$th power in $F$. Thus $r=q$ along those primes and $H=\log\lambda$ throughout, while $d=q[F:\mathbb Q]$. For each such fixed radical there is a positive-density set of reducing primes admitting a mark of order greater than $p^{1/3}$, by the splitting-prime and small-order estimates. At these marks the support exponent tends to $\log\lambda$ and the rational-prime edge tends to $G(\log\lambda/(\kappa q[F:\mathbb Q]))$. The limits in the decreasing-edge assertion are taken first along the reducing primes at each $q$, then along the radical degrees. [High-order reductions](which-position-permutations-preserve-all-ordinary-binary-collisions.md#descent-and-the-prime-criterion)
