# A multiplicative Cayley graph test for large ordinary product fibers

Let $A$ be a nonempty subset of a finite abelian group $G$, written multiplicatively. Write $r(t)$ for the number of ordered pairs from $A$ with product $t$, and $P(A)=\max_t r(t)$. Choose $k\ge1$ directions $z_i\in G$ whose $2^k$ subset products are distinct. On functions supported on $A$, extend by zero and compress the symmetric Cayley averaging operator
```math
           f(u)\longmapsto \frac1{2k}\sum_{i=1}^k
                       \big(f(uz_i)+f(u/z_i)\big)
```
back to $A$. Write $\rho$ for its largest eigenvalue. The boundary is thus absorbing. Put
```math
 J(v)=\tfrac12\big((1+v)\log(1+v)+(1-v)\log(1-v)\big),
 \qquad 0\le v\le1,
```
with $0\log0=0$. Then
```math
               \log P(A)\ge kJ(\rho^2)\ge \tfrac12 k\rho^4 .
```
The eigenvalue concerns one-step multiplication inside the set. No assumption about all choices along a path of several steps is needed. The argument pairs two walks to keep their product fixed, then uses the distinct subset products to control the Fourier spectrum of those paired walks. Lev discusses the related edge-isoperimetric question for independent directions and its Fourier counterpart for dissociated directions. [Lev, *On Isoperimetric Stability*](https://discreteanalysisjournal.com/article/3699-on-isoperimetric-stability)

## A weighted inequality on one-step overlaps

For any real $f\ge0$ supported on $A$ with $\sum f^2=1$, put $a_i=\sum_u f(u)f(uz_i)$. The stronger statement is
```math
  \log\!\left(\sum_t r(t)\sum_u f(u)^2 f(t/u)^2\right)
                 \ge \sum_{i=1}^k J(a_i^2).
```
Indeed write $h_t(u)=f(u)f(t/u)$ and, on the character group with uniform probability $m$, set
```math
   F(\chi)=\sum_t\left|\sum_u h_t(u)\chi(u)\right|^2.
```
Orthogonality gives $`\int F\,dm=1`$. The support of $h_t$ has size at most $r(t)$, so $`F(\chi)\le\sum_t r(t)\|h_t\|_2^2\le P(A)`$. Moreover
```math
 \int F(\chi)\Re\chi(z_i)\,dm(\chi)
    =\sum_{t,u}h_t(u)h_t(uz_i)=a_i^2 .
```
Replacing $t/u$ by a new variable splits the last sum into the two equal correlations in opposite directions.

For $0\le s_i<1$, the function $R(\chi)=\prod_i(1+s_i\Re\chi(z_i))$ has integral one. In its expansion only the constant term can have trivial character, by distinctness of the subset products. Nonnegativity of relative entropy gives $`\int F\log F\,dm\ge\int F\log R\,dm`$. On $[-1,1]$ the graph of $v\mapsto\log(1+s_i v)$ lies above its endpoint chord. Therefore
```math
 \int F\log R\,dm\ge\sum_i
 \left(\tfrac{1+a_i^2}{2}\log(1+s_i)
             +\tfrac{1-a_i^2}{2}\log(1-s_i)\right).
```
Take $s_i=a_i^2$, using a limit at one, and use $`\int F\log F\,dm\le\log\|F\|_\infty`$. This proves the weighted inequality. The matrix has nonnegative entries so its top eigenvalue is attained at a nonnegative unit vector. There $k^{-1}\sum_i a_i=\rho$. Convexity and monotonicity of $J$, followed by $J(v)\ge v^2/2$, give the claimed eigenvalue estimate.

## A criterion at high-order prime marks

For $n=\lfloor\log_2p\rfloor$, take $`A=A_n(x)\setminus\{0\}`$, the nonzero sums of subsets of the first $n$ powers of $x\in\mathbb F_p^\times$, and work in $G=\mathbb F_p^\times$. Lehmer's conjecture is equivalent to the existence of absolute $a,b>0$ such that at every sufficiently large prime and every $x$ of order above $p^{1/3}$ at least one of the following holds:

- The ordinary subset sums satisfy $|A_n(x)|\ge e^{an}$.
- Some set of $k$ directions with distinct subset products gives $k\rho^4\ge b n/\log n$.

Under Lehmer the ordinary all-prime support theorem supplies the first alternative. In the other direction the graph inequality gives $P(A)\ge\exp(bn/(2\log n))$ in the second alternative. The ordinary two-factor criterion now implies Lehmer. An arithmetic cube of rank $k$ inside $A$ gives such directions with $\rho\ge1/2$: use the normalized indicator of its $2^k$ vertices. For each direction at least half of the vertices have their translate in the cube. This gives a way to witness a large eigenvalue, and the test also permits arbitrary nonnegative vectors supported on $A$. [Ordinary two-factor criterion](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#a-finite-target-for-the-full-gap) · [Complete cubes for small Salem radicals](complete-multiplicative-cubes-in-one-autocorrelation-fiber-at-every-salem-radical.md)

## Why the uniform vector misses these examples

At a fixed Salem number $1<\lambda<\sqrt2$, write $`A=A_n(\lambda)\setminus\{0\}`$ and $K=\mathbb Q(\lambda)$. For every fixed $s>2$ there is a constant independent of $n$ such that
```math
           \sum_{y\in K^\times}
                   \left(\frac{|A\cap y A|}{|A|}\right)^s\le C_{K,s,\lambda}.
```
The terms vanish off the ratio set. The same bound applies in the prime field at every sufficiently large degree-one reduction of this fixed source at the natural width.

For the proof take $d=[K:\mathbb Q]$ and $X=\lambda^{n-1}n^{d-2}$. The word embedding box and the full native Salem window give $|A|\asymp_\lambda X$. Dividing all endpoints by a single unit of the maximal order puts them into an integral box with each archimedean modulus at most $C_\lambda X^{1/d}$, without changing any ratio or overlap. This follows by balancing the word bounds $O(\lambda^{n-1}),O(1),O(n)$ at the expanding, contracting and neutral places with the unit logarithm lattice. The matching lower box has side lengths comparable to these bounds, by the centered native window. [Window and unit normalization](fixed-moments-of-the-number-of-ordinary-salem-factorizations.md#the-archimedean-window)

For $y\in K^\times$ write $(y)=I/D$ as a quotient of relatively prime integral ideals. Use the relative height
```math
            H_K(y)=N D\prod_{v\mid\infty}\max(1,|y_v|)^{d_v},
```
where $d_v$ is one or two. If $u,yu$ are both in the normalized box of endpoints, then $u\in D$ and $|u_v|\le C_\lambda X^{1/d}/\max(1,|y_v|)$. The product of these radii with archimedean weights is $O_\lambda(X N D/H_K(y))$. A box of weighted volume parameter $V$ contains $O_d(1+V/N D)$ members of $D$: after scaling its radii to one, any two points have maximum-coordinate distance at least $(N D/V)^{1/d}$ by the lower bound on the absolute norm of their difference. A nonzero $u$ also shows $H_K(y)\ll_\lambda X$ by its own norm. Thus $|A\cap yA|/|A|\ll_\lambda1/H_K(y)$ on the ratio set.

For completeness $\sum_{y\in K^\times}H_K(y)^{-s}$ converges whenever $s>2$. Indeed $H_K(y)=H_K(1/y)$ by the product formula, and both $N I,N D$ are at most $H_K(y)$. There are $O_{K,\epsilon}(T^{1+\epsilon})$ integral ideals of norm at most $T$ by absolute convergence of the ideal zeta series at $1+\epsilon$. Each possible fractional ideal has only $O_K((1+\log T)^d)$ generators with height at most $T$, since the archimedean logs lie in $[-\log T,\log T]$ and their differences are unit logarithms. Counting in dyadic intervals gives convergence by taking $2+2\epsilon<s$. Distinct realized ratios and all pairs at each ratio transfer under the same product-comparison bound as for the ordinary product table. [Prime transfer](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#upper-estimate-and-exact-transfer)

In particular if $R_{\rm flat}$ is the Rayleigh quotient of the normalized indicator of *all* of $A$, then $kR_{\rm flat}^4\le C_{K,4,\lambda}$ for every choice of distinct directions, by Jensen's inequality. At the same marks there are $k=(H+o(1))n/\log n$ directions, $H=\log\lambda$, for which the top eigenvalue is at least $1/2$. The uniform vector would give a bounded value in the finite criterion even at these marks where the spectral quantity grows on the required scale. The unresolved estimate is a lower bound with an absolute coefficient at all remaining slow marks.

## Where a vector witnessing the bound must put its weight

For the same fixed Salem source there is one small set of endpoints that captures a positive fraction of the squared norm of every vector witnessing a given spectral bound. Fix $0<r_0\le1$ and $\kappa>0$. Take
```math
        0<\gamma<\min\big(1,\,\kappa r_0^4/(64\log2)\big).
```
In the native model let $E_n$ consist of the nonzero endpoints $u$ for which the ideal $(u)$ has at least $\exp(\gamma(\log2)nH/\log n)$ ideal divisors. Then
```math
 |E_n|/|A|\le\exp((-\gamma H+o(1))n).
```
At all sufficiently large widths, for *every* set of $k\ge\kappa nH/\log n$ dissociated directions and every nonnegative unit vector $f$ on $A$ with Rayleigh quotient at least $r_0$, one has
```math
                       \sum_{u\in E_n} f(u)^2\ge r_0^2/36 .
```
The same set, transported by reduction, works simultaneously for all such direction sets in the prime field. For this assertion the high eigenvector can be prescribed in the prime field even if the directions had no chosen native lifts.

The size estimate is the ideal-divisor tail at log norm $nH+O_K(\log n)$, counting the polynomial number of possible generators per ideal. On $A'=A\setminus E_n$, both factors of any product have fewer divisors than the cutoff. By submultiplicativity of the ideal-divisor count and the polynomial bound on generators,
```math
      \log P(A')\le (2\gamma\log2+o(1))nH/\log n .
```
Both product multiplicities and the deleted set are preserved by reduction. The spectral inequality thus gives largest eigenvalue on $A'$ at most $(4\gamma\log2/\kappa+o(1))^{1/4}<r_0/2$. To apply it natively, take the character integral on the compact dual of the finitely generated abelian group generated by the finite set and directions. Its orthogonality and the finite Fourier sums in the proof are unchanged. Let $\delta=\sum_{E_n}f^2$. In the Rayleigh quotient, the part wholly inside $A'$ contributes at most $r_0/2$. The two cross terms contribute at most $2\sqrt{\delta}$ and the remaining term at most $\delta$, since the averaging operator has norm at most one. Hence $r_0\le r_0/2+3\sqrt{\delta}$. [Arithmetic tail and deletion estimates](how-many-ordinary-salem-products-have-many-factorizations.md#counting-ideals-with-many-divisors)

At $p=2^{89}-1$ and width 20, the finite certificate gives a cube of 32 distinct endpoints in one autocorrelation fiber of size 48. Each of its five directions maps exactly 16 cube vertices back into the cube, giving Rayleigh quotient $1/2$ for the unit vector uniform on those 32 vertices. In three of the directions all 16 cube edges change the full integer autocorrelation polynomial for every assignment of representatives. [Exhaustive certificate](verify_arithmetic_autocorrelation_fiber.py)

## How long the words defining the directions must be

There is an exact threshold for constructing the graph from short ordinary words in the Salem radical examples. Fix $C>0$, put $m=\lfloor C\log n\rfloor$, and restrict the allowable directions to
```math
                    z_i\in A_m^{\times}/A_m^{\times},
                 \qquad A_m^\times=A_m\setminus\{0\}.
```
Let $S_{n,m}$ be the maximum of $k\rho^4$ over these dissociated direction sets, on the graph with vertex set $A_n^\times$. Fix any root $\alpha^q=\lambda$ of a fixed Salem number $1<\lambda<\sqrt2$, put $H=\log M(\alpha)$ and use $n=\lfloor\log_2p\rfloor$ in its degree-one reductions. Both natively and at those reductions,
```math
            \lim_{n\to\infty}\frac{\log S_{n,\lfloor C\log n\rfloor}}{\log n}
                         =\min(CH,1).
```
For $C<1/H$, every possible set of these directions gives $S_{n,m}=o(n/\log n)$. For $C\ge1/H$ the maximum is of order $n/\log n$, with constants depending on the fixed source and $C$. For $C>1/H$ one can choose $(H+o(1))n/\log n$ directions with $\rho\ge1/2$, all ratios of words in this short prefix. Thus one can specify a graph using short words even though its eigenvector uses endpoints of the much longer word.

For the upper bound, take any fixed algebraic unit $\beta$ with positive log measure $H$. The norm of every nonzero width-$`m`$ endpoint is at most $X_m=\exp(mH+O_\beta(\log m))$, and every archimedean log modulus is $O_\beta(m)$ in absolute value. Choose native lifts of the $k$ ratios, also when working at a reduction. Dissociation at the prime implies dissociation of these lifts. Every prime ideal occurring in a ratio has norm at most $X_m$, so at most $O_K(X_m)$ prime ideals can occur. At each such place the valuation of any subset product has absolute value $O_\beta(km)$, and each archimedean log modulus satisfies the same bound. By counting the valuation vectors and then the unit multiples of each fractional ideal in the log box, we find
```math
    k\log2\le (O_K(X_m)+O_K(1))\log(O_\beta(1+km)).
```
The elementary bound $k\le4^m$ thus gives $k\le\exp(mH+O_\beta(\log m))$. Since $\rho\le1$, this bounds $S_{n,m}$. The other upper bound $S_{n,m}\ll_\beta n/\log n$ follows directly from the graph inequality and the known upper bound for the largest product multiplicity, with exact transfer when $2H<\log2$ as holds for these radicals. [Largest multiplicity and transfer](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md)

For the lower bound use the narrow-principal split prime pairs in the full norm-cube construction. There is a fixed $D_0$ such that for every sufficiently large $m$, all their directions $\iota(a)/a$ from prime ideals of norm $p_a\le\exp(mH-D_0)$ occur in $A_m^\times/A_m^\times$. Indeed apply the construction to the two elements $a,\iota(a)$ alone at width $m$. Their logs differ from $(\log p_a)/[K:\mathbb Q]$ by at most the fixed covering radius at every place. In the positive-lift case only a fixed number of end sites and a fixed amount of shrinkage at the other lifts are needed. In the zero-centered case all components can use fixed shrinkage. In both cases the weighted logarithm of the scalar target is at least $mH-\log p_a-O_K(1)$. Choose $D_0$ sufficiently large for the lattice approximation to supply one scalar $g$ putting both $ga$ and $g\iota(a)$ in $A_m$. This gives the desired ratio with no common scalar requirement between different directions. [Full cube construction and scalar count](complete-multiplicative-cubes-in-one-autocorrelation-fiber-at-every-salem-radical.md)

If $C>1/H$, choose $k=\lfloor\eta nH/\log n\rfloor$ for any fixed $0<\eta<1$. The full-width cube uses prime norms at most $C_K k\log(2k)$, hence at most $\exp(mH-D_0)$ for all sufficiently large $n$. Its indicator gives $\rho\ge1/2$. Taking $\eta\uparrow1$ yields the rank statement with the norm-fiber upper bound. At $C=1/H$ the same choice works for a sufficiently small fixed $\eta>0$, since $\exp(mH-D_0)\ge n\exp(-D_0-H)$. If $C<1/H$, choose $X=\exp(mH-D_0-2)$ and take $k\asymp_K X/\log X$ narrow-principal split prime pairs of norms in $[X,2X]$, with one representative per pair. They fit in the width-$`n`$ cube because $k\log(2X)=o(nH)$ and $k=o(n)$, giving even more margin in the same scalar construction. Their directions belong to the short ratio set by the preceding argument. This proves the claimed exponent and the threshold. The modular lower bound follows from the distinctness of all cube vertices after reduction, which also preserves dissociation of the directions. The value $1/H$ depends on the source.
