# The cost of a family of collisions with no simultaneous integer lift

Let $a_1,\ldots,a_n$ be residues modulo a prime $p$, with at least one nonzero, and let $Y$ be the number of distinct ordinary subset sums. Write $\phi(z)=\sum_j z_j a_j$ for integral $z$. A collision row is any $r\in\mathbb Z^n$ with $\phi(r)=0$. Ask whether a finite collection of rows admits integers $w_j\equiv a_j\pmod p$ satisfying $r\cdot w=0$ exactly for every row in the collection. Define $`E_*`$ as the minimum of $`n^{-1}\sum_i\|r_i\|_2^2`$ among collections for which these simultaneous representatives do not exist. The rows $pe_j$ show that the minimum exists. Removing rationally dependent rows preserves the obstruction.

At $n=\lceil\log_2p\rceil$, put $g=\ln(Y)/n$. As $g\to0$ one has

~~~math
                   g\ln(1+E_*)\ge 2(\ln2)^2-o(1).                       \tag{1}
~~~

Thus one collection of bounded mean squared cost with no simultaneous lift proves exponential growth at the original multiplier. All costs are charged to the original positions, including repeated uses of the same position.

## Rounding inside the span of the collisions

For a chosen family put $`V=\mathop{\rm span}_{\mathbb Q}\{r_i\}`$ and $L=V\cap\mathbb Z^n$. Simultaneous representatives exist exactly when $\phi(L)=0$. Indeed the quotient $\mathbb Z^n/L$ is free abelian. When $\phi$ vanishes on $L$, express its induced map in a basis of this quotient, lift the values to integers, and compose with the quotient map. Conversely an integer linear functional vanishing on every row vanishes on $L$. When a lift fails, $\phi(L)=\mathbb F_p$.

For each $y\in\mathbb F_p$ choose $z\in L$ with $\phi(z)=y$ and write $z=\sum_i\lambda_i r_i$. Independently round each $\lambda_i$ to one of its adjacent integers with expectation $\lambda_i$. The integer vector $U=z-\sum_i\mathop{\rm round}(\lambda_i)r_i$ still evaluates to $y$. Conditionally on $y$ it has mean zero in each coordinate and $\mathbb E\sum_j U_j^2\le n E/4$, where $`E=n^{-1}\sum_i\|r_i\|_2^2`$.

Take $y$ uniform. Let $b$ be the maximum number of sites with all binary sums distinct, so $b\le\ln Y/\ln2$. For each integer $D\ge1$, round $U_j/(D+1)$ to its nearest integer $K_j$, with fixed tie convention. Given $K$, the possible values of $U$ lie in a translate of an integer box of digit width $D+1$. Its image has size at most $YD^b$ by the binary digit-box inequality. Also $\sum_j\mathbb E K_j^2\le nE/(D+1)^2$, since every nonzero rounded integer has magnitude at most twice the unrounded magnitude. With $t=\ln(4n/b)$, compare the law of $K$ to the product distribution with coordinate weights proportional to $e^{-tk^2}$. Relative entropy gives

~~~math
 H(K)\le n\ln\sum_{k\in\mathbb Z}e^{-tk^2}+tnE/(D+1)^2 .
~~~

The first term is at most $b$ by summing a geometric series. Take $D=\max(1,\lceil\sqrt{tnE/b}\rceil)$. From $\ln p=H(y)\le H(K)+H(y\mid K)$ we obtain

~~~math
           \ln p\le\ln Y+b\ln(1+\sqrt{tnE/b})+2b .                    \tag{2}
~~~

With $b/n\le g/\ln2$, the right side divided by $n$ is at most $g\ln(1+E)/(2\ln2)+O(g\ln(2/g))$. This proves (1). [Digit-box and entropy estimates](the-coefficient-cost-of-representing-many-binary-places-at-one-prime.md#comparing-two-fair-words-in-an-abelian-group)

At any width, write $B$ for the least cap giving full coverage with digits $0,\ldots,B$. There are elementary two-sided bounds

~~~math
                   B\le n\sqrt{E_*},\qquad E_*\le(2nB+1)^2.             \tag{3}
~~~

For the first, take at most $n$ independent rows and use deterministic nearest-integer rounding of the coefficients $\lambda_i$ in the preceding construction. Each integral output coordinate lies in a fixed interval of diameter at most $\sum_i|r_{ij}|\le n\sqrt E$. Thus a translate of the box of that integer cap covers every residue. For the second, represent each $(nB+1)a_i$ using a row $c_i$ with digits in $[0,B]$. The collision matrix $(nB+1)I-(c_{ij})$ is invertible over the rationals by strict diagonal dominance, so its rows preclude a simultaneous lift. Each row has Euclidean norm at most $2nB+1$.

## Exact growth of the cost at reductions of a fixed unit

Let $P$ be the monic minimal polynomial of a fixed nontorsion algebraic unit $\alpha$, $d=\deg P$, $H=\ln M(P)>0$, and $u$ the number of its conjugates on the unit circle. At any prime and any root $x$ of $P$ modulo that prime, use the sites $1,x,\ldots,x^{n-1}$. For every sufficiently large width $n$,

~~~math
         1+E_*\ \asymp_P\ 1+\frac1n
                   \left(\frac{p}{e^{nH} n^{u/2}}\right)^{2/d}.         \tag{4}
~~~

In particular, fix a sufficiently large constant $A$ depending on $P$. The **first width** at which $`E_*\le A`$ equals

~~~math
           \frac{\ln p-\tfrac12(d+u)\ln\ln p}{H}+O_{P,A}(1).           \tag{5}
~~~

Both estimates are uniform over the primes and choices of root. The natural binary width has exponentially large minimum cost at every reduction of every fixed unit with $1<M(P)<2$.

For the lower bound, in an obstructing family some collision polynomial $F$ satisfies $F(\alpha)\ne0$. Otherwise all rows, and hence all integer vectors in their rational span, vanish at $\alpha$ and therefore at $x$ modulo $p$. The nonzero norm of $F(\alpha)$ is divisible by $p$. Cauchy–Schwarz at each conjugate $\beta$ contributes the factor $R_\beta(n)=(\sum_{j<n}|\beta|^{2j})^{1/2}$ times $`\|F\|_2`$. The product of the factors is comparable to $e^{nH}n^{u/2}$ by the geometric sum, also for bounded positive $n$. Consequently $p\ll_P(nE)^{d/2}e^{nH}n^{u/2}$.

For the upper bound let $m=n-d+1$. In the real power-basis coordinates of $\mathbb Z[\alpha]$, let $B_m$ be the image of the Euclidean unit ball of $\mathbb R^m$ under the word map with columns $1,\alpha,\ldots,\alpha^{m-1}$. In coordinates where the order has covolume one,

~~~math
                  \mathop{\rm vol}(B_m)\asymp_P e^{mH}m^{u/2}.           \tag{6}
~~~

Indeed this ellipsoid's volume is the volume of the $d$-dimensional unit ball times the square root of the determinant of the row Gram matrix. The change to the $d$ complex embedding rows is an invertible fixed matrix, so it multiplies that determinant by a fixed positive factor. Normalize the row of $\beta$ by $R_\beta(m)$. The contracting rows converge in their Gram matrix to normalized infinite geometric sequences. Their limiting Gram matrix is positive definite by the Vandermonde determinant on the first few columns. The expanding rows, after multiplying each by the inverse phase of $\beta^{m-1}$ and reversing the column order within this block, have the identical argument with ratios $1/\beta$. Contracting and expanding rows have inner product tending to zero since the normalized sequences concentrate at opposite ends. Distinct neutral rows have normalized inner product $O_P(1/m)$ by the geometric sum. A neutral row pairs with an off-circle row by $O_P(m^{-1/2})$ since each normalized off-circle row has bounded one-norm. Thus after the phase changes the normalized Gram determinant has a strictly positive limit. Restoring the $R_\beta(m)$ gives (6).

At $m\ge d$ the first $d$ columns are the integral power basis. The centered unit fundamental cube of the order therefore lies in $C_P B_m$ for a fixed $C_P$. Covering $K B_m$ by order translates of this cube shows that $(K+C_P)B_m$ contains at least $K^d\mathop{\rm vol}(B_m)$ order points. Every such point has an integral word of width $m$ with Euclidean norm at most $`K+C_P+\sqrt m\|P\|_1/2`$. Indeed subtract a real representation from an integral one, the latter supplied by the first $d$ sites. Their difference is a real linear combination of the width-$`m`$ monomial shifts of $P$. Rounding the coefficients of that combination costs at most $`\|P\|_1/2`$ per site. [Earlier cofactor rounding argument for the digit cap](../2026-12-09/full-coverage-at-the-critical-width-of-a-fixed-unit.md#a-covering-bound-with-a-logarithmic-loss-in-the-radical-degree)

Choose $K$ to be a sufficiently large $P$-dependent multiple of $(p e^{-mH}/m^{u/2})^{1/d}$ so that the body has more than $p$ native order points. Two reduce to the same residue at $x$. Their difference gives an integer polynomial $G$ of degree below $m$, with $G(\alpha)\ne0$, $G(x)=0$, and Euclidean norm $O_P(K+\sqrt n)$. The $n-d$ available shifts of $P$ and the $d$ shifts $G,TG,\ldots,T^{d-1}G$ are independent. Modulo $P$ the latter are a basis because multiplication by $G(\alpha)$ is invertible. This full-rank family has mean squared cost $O_P(1+K^2/n)$, proving (4).

The nonconstant term in (4) equals $(p\exp(-nH)n^{-(d+u)/2})^{2/d}$. The lower cost bound holds also at the finitely many small widths, so these widths cannot satisfy a fixed cost bound as $p\to\infty$. At the other widths the lower bound excludes bounded cost until $nH+(d+u)\ln n/2\ge\ln p-O_{P,A}(1)$. The upper bound gives bounded cost as soon as this expression exceeds $\ln p$ for $A$ sufficiently large. Inverting this strictly increasing function gives (5).

For example, at the degree-ten Salem benchmark, the exponent of $p$ in $`E_*`$ at natural width is $(1-\log_2\tau)/5$. This applies even at high-order marks. Infinitely many completely split primes have order at least $\lceil\log_2p\rceil$ at every root: the norm products for $\alpha^j-1$ with $j\ll\ln p$ exclude only polynomially many primes in the logarithm on each dyad. Thus a uniformly cheap obstruction to integral lifting cannot be forced solely by high order. Uniform positive ordinary growth for all the required multipliers remains open.

## The uniform question at logarithmic width

Fix $C>0$, take $n=\lceil C\ln p\rceil$, and call $x$ eligible when its order is at least $(\log_2 p)^2$. The exact worst exponent is

~~~math
 \limsup_{p\to\infty}\max_{x\ \mathrm{eligible}}
       \frac{\ln(1+E_*(p,x))}{\ln p}
    =2\sup_Q\frac{(1-C\ln M(Q))_+}{\deg Q}.
~~~

Here $Q$ ranges over primitive irreducible noncyclotomic integer polynomials of positive degree with nonzero constant. Removing any density-zero set of primes preserves the formula. Indeed the additive Cayley diameter $D$ with signed steps among the $n$ powers satisfies $D\le nB$ and $B\le2D$. The latter follows by translating the symmetric digit box to a nonnegative one. Hence (3) gives $`\ln(1+E_*)=2\ln D+O(\ln(2n))`$ uniformly, and the asserted equality follows from the existing exact diameter exponent. [Diameter formula and density quantifiers](../../research/lehmer-mahler-measure/a-single-rational-target-for-the-mahler-gap.md#the-worst-cost-exponent-at-a-prescribed-width)

In particular the positive measure gap is equivalent to the existence of one fixed $C$ for which the mean squared cost is at most $p^{o(1)}$ uniformly over all eligible multipliers. For the forward implication increase $C$ if necessary so that $C\ln2\ge1$, which also handles every primitive irreducible nonunit polynomial. This gives a uniform statement involving only simultaneous lifting of families of ordinary modular relations.
