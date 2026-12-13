# Shared collisions and a fully separated product across geometric blocks

Let the width at a prime $p$ be $m=\lfloor(\log_2 p)/2\rfloor$. Along one geometric progression a proposed Lehmer criterion asks for exponential growth of the ordinary input sums when two progressions induce identical binary collisions and their termwise product has $2^m$ distinct sums. If the common ratio is allowed to restart at an arbitrarily slowly growing number of positions, these two collision properties can coexist with input support $\exp(o(m))$. This happens with fixed conjugate multipliers and with the collision pattern preserved even for coefficients up to $\exp(\sqrt{\log p})$. There is a complementary positive bound for blocks where ordinary powers realize an integer interval of digits. [The single-progression criterion](a-dissociated-product-of-two-conjugate-slow-multipliers.md)

## Restarting fixed conjugate ratios

Use distinct nonreciprocal conjugates $\alpha,\beta$ of Lehmer's degree-ten Salem number $\lambda$, with $H=\log\lambda$. Take primes splitting completely in their common normal closure and reduce them to $x,y$ at a common place. Outside a zero-density set both have order greater than $p^{1/3}$. At every sufficiently large splitting prime the termwise product of the two true progressions has all $2^m$ binary sums distinct. [Native separation and its prime transfer](every-mixed-product-of-two-lehmer-conjugates-separates-binary-words.md)

Fix any positive integer function $R(m)\to\infty$. Choose $d=d(m)\to\infty$ with $d\le m^{1/4}$ and $q=\binom d2\le R(m)+1$. Partition the $m$ sites into $q$ blocks of lengths $`L_e\in\{\lfloor m/q\rfloor,\lceil m/q\rceil\}`$, one per edge $e=ij$ of a complete graph. Put $L=\lceil m/q\rceil$. Choose $G_1,\ldots,G_d$ in the prime field as below. Within block $ij$ the two lists have entries
```math
                 (G_i+G_j)x^t,\qquad (G_i+G_j)y^t,
                    \qquad 0\le t\lt L_e .
```
Thus both ratios are exact except possibly at the same $q-1$ block boundaries. All entries can be taken nonzero and both lists rescaled to begin at one.

For integral coefficients $c_{e,t}$ put $C_i(T)=\sum_{e\ni i}\sum_t c_{e,t}T^t$. The input readings are $\sum_i G_i C_i(x)$ and $\sum_i G_i C_i(y)$. If $|c_{e,t}|\le B=\lceil\exp(\sqrt{\log p})\rceil$, there are at most
```math
                 \big[O((mB+1)^{10})\lambda^L\big]^d=p^{o(1)}
```
different native vectors $(C_i(\alpha))_i$. Each coordinate lies in a fixed lattice embedded in a box with coordinate radii at most $mB\max(1,|\sigma\alpha|)^L$; adding a fixed fundamental cell gives this count. The conjugate $\beta$ sees the very same partition. Moreover every nonzero coordinate in this catalogue has nonzero norm of absolute value at most $(mB)^{10}\lambda^L<p$, so it stays nonzero at both reductions. For independent uniform $G_i$, each nonzero vector can give a zero total at either reduction with probability at most $2/p$. The union bound makes both readings have exactly the native vector's vanishing tests, simultaneously for the whole coefficient range. This also makes their entire binary equality partitions identical.

For a nonzero signed difference $U$ between binary words, let $U_e$ be its polynomial in each block. At least one $U_e(xy)$ is nonzero by full separation of the ordinary $xy$ powers up to $m$. The difference of product readings is
```math
                           \sum_{e=ij} U_e(xy)(G_i+G_j)^2 .
```
The coefficient $2U_e(xy)$ of the monomial $G_iG_j$ occurs only at that edge, so this is a nonzero polynomial. Its probability of vanishing is at most $2/p$ by the elementary polynomial zero bound over a finite field. There are fewer than $3^m$ nonzero signed differences and $3^m=p^{(\log_2 3)/2+o(1)}=o(p)$. Exclude also the $q$ events $G_i+G_j=0$, each of probability $1/p$. One choice of the $G_i$ now satisfies all requirements.

Let $K$ be the common number of binary input sums. The upper lattice estimate with $B=1$ gives $\log K\le dLH+O(d\log(2m))$. For the lower bound choose $d$ edges with linearly independent incidence columns over the rationals. The full edge columns have rank $d$ for $d\ge3$, since the equations $z_i+z_j=0$ at every edge force every $z_i$ to vanish. Vary words only on the selected edges. Their native vector sums are an injective product of those edge endpoints. The fixed-source identity $\log |S_j(\lambda)|=jH+O(\log(2j))$ follows from the one expanding coordinate and the fact that intervals of length one starting at its real binary sums cover their full span. Consequently
```math
             \log K= d(m/q)H+O(d\log(2m)),\qquad
             \frac{\log K}{m}=(1+o(1))\frac{2H}{d-1}\longrightarrow 0 .
```
The estimate holds at the same primes where the product supports all $2^m$ words. This example shows that proving the uniform input exponent by discarding even an arbitrarily slowly growing number of ratio transitions would require extra hypotheses on those transitions.

## An integer-box lower bound for any two lists

Take arbitrary vectors $g=(g_i)_{i=1}^q$ and $h=(h_i)_{i=1}^q$ over $\mathbb F_p$. Suppose the two linear readings $w\mapsto g\cdot w$ and $w\mapsto h\cdot w$ have identical equality tests on $`\{0,\ldots,B-1\}^q`$, where $B\ge2$ is an integer. Denote the common size of their images by $K$. Suppose also that the reading with coefficients $g_i h_i$ is injective on $`\{0,\ldots,B^2-1\}^q`$. Then for some integer $1\le r\le q$,
```math
         \log K\ge \max\!\left(r,\frac{2q}{r+1}\right)\log B
                          -O(q\log(2q)).
                                                        \tag{1}
```
In particular the coefficient of $\log B$ is at least $(\sqrt{8q+1}-1)/2$. The absolute error bound is uniform over the prime and the lists.

Here are details including the passage from integral to modular rank. If $B\le q$, the last lower bound with the maximum in (1) is trivial for an appropriate absolute error constant and $r=1$. Otherwise injectivity implies $p\ge B^{2q}>(qB)^q$ when $q>1$; the same strict lower bound $p>(qB)^q$ holds for $q=1$. Let $V$ be the rational span of the vectors $v\in\mathbb Z^q$ of sup norm less than $B$ with $g\cdot v=0$ modulo $p$, and put $`\mathop{\mathrm{codim}}V=r`$. Each such vector is a difference of points of the first box, so it annihilates $h$ as well. Choose $t=q-r$ independent such vectors. Their nonzero maximal minor has absolute value at most $(\sqrt q B)^t<p$, giving rank $t$ after reduction. Product injectivity excludes $r=0$.

Write $\Lambda=V\cap\mathbb Z^q$ and let $\Delta$ be its Euclidean covolume in $V$. Each fiber in the first box lies in a translate of $\Lambda$ and has cardinality at most
```math
                         (4q^{3/2})^q B^t/\Delta .
```
Indeed the chosen vectors generate a sublattice with a fundamental parallelepiped of diameter at most $t\sqrt q B$. In each coset of this sublattice, translate that cell to each counted point. These cells are disjoint in their interiors and lie in a $t$-ball of radius at most $(t+1)\sqrt q B$ after taking one counted point as origin. Sum the volume bound over the cosets, whose number is the sublattice covolume divided by $\Delta$. This also covers $t=0$ with the zero-dimensional covolume one. Comparing with the average fiber size $B^q/K$ gives
```math
                    1\le\Delta\le (4q^{3/2})^q K/B^r.                  \tag{2}
```

The integral orthogonal complement $V^\perp\cap\mathbb Z^q$ has the same covolume $\Delta$. For instance the exterior product of a basis of a primitive lattice is a primitive integral vector in the exterior power by Smith normal form. Its Hodge dual is the primitive vector of the orthogonal complement up to sign, and preserves length. By Minkowski's second theorem on the $r$-dimensional Euclidean ball, there are independent integral vectors $u_1,\ldots,u_r$ in that complement with $`\prod_j\|u_j\|_2\le r^{r/2}\Delta`$. Here the unit ball contains the cube of side $2/\sqrt r$. The earlier independent short generators give $\Delta\le(\sqrt q B)^t$, so this product is less than $p$. A nonzero maximal minor of the $u_j$ stays nonzero modulo $p$ by Hadamard. They therefore span the full annihilator of the $t$ short constraints modulo $p$, which contains both $g$ and $h$.

The vector of coefficients $(g_i h_i)_i$ is consequently a linear combination modulo $p$ of the $r(r+1)/2$ coordinatewise products $u_j u_k$ with $j\le k$. Their **integer** readings must jointly distinguish the $B^{2q}$ points of the second box. Each reading takes at most $`3B^2\|u_j\|_2\|u_k\|_2`$ integer values by Cauchy–Schwarz. Multiplication gives
```math
              B^{2q}\le 3^{r(r+1)/2} B^{r(r+1)}
                            (r^{r/2}\Delta)^{r+1}.
```
Substitution from (2) cancels the powers of $B$. Taking logs and dividing by $r+1$ gives the second term in (1), while $\Delta\ge1$ gives the first.

When $q=r(r+1)/2$ the coefficient $r$ is sharp as $B\to\infty$ for fixed $q$. Take the $q$ linear forms $X_i$ and $X_i+X_j$ for $1\le i<j\le r$. Evaluate at independent uniform prime-field $X_i$ and use this same list for both readings. The input support has at most $(qB+1)^r$ points. The squares of the $q$ linear forms are linearly independent as formal quadratics over any odd prime: all off-diagonal monomials occur in just one square, and the remaining diagonal squares are independent. For a prime sufficiently large compared with $(2B^2)^q$, a union bound over all signed differences of second-box points then gives injectivity at an evaluation. Two different lists with a common collision partition can equally be obtained using independent choices of the $X_i$ for the two readings, imposing generic injectivity on the finitely many first-box coefficient vectors in $\mathbb Z^r$.

## A case with exact local ratios

Suppose $x^2=y^2=2$ and $y=-x$ in an odd prime field. Divide the original two lists into $q$ blocks of equal length $2l$. At block $i$ they are $g_i x^j$ and $h_i y^j$ for $0\le j<2l$, with arbitrary coefficients $g_i,h_i$. On the even sites each binary word codes every integer $0,\ldots,B-1$ once, with $B=2^l$. If the full two lists have identical binary collisions, the first-box hypothesis follows by using only the even sites. At their product the ordinary block digits are powers of $-2$. Their binary subset sums fill an interval of $2^{2l}=B^2$ consecutive integers exactly, by induction on the width. Its translate to the standard interval preserves equality tests. Hence full product separation implies the second-box hypothesis. At $m=2ql$ the input log support is therefore at least
```math
              \frac{\sqrt{8q+1}-1}{4q}\,m\log 2-O(q\log(2q)).
```
In this case arbitrary exceptional transitions cost at most a square-root factor in the exponent when $l\gg\sqrt q\log(2q)$. The graph construction also works with $\alpha=\sqrt2$, $\beta=-\sqrt2$: replace the native integer order by $\mathbb Z[\sqrt2]$, use the exact two integer coordinates on each block and $\alpha\beta=-2$. In each block there are $2^{2l}$ distinct native ordinary words. At splitting primes $p$ with $m\le(\log_2 p)/2$, the product difference at $-2$ remains nonzero; the norm and polynomial bounds used above apply for $l$ in the stated long-block range and for instance $q\le\sqrt m$. This gives the same square-root dependence up to absolute factors.
