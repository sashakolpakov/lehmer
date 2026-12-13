# How often a Freiman relation fails after reversing the words

Let $`p`$ be an odd prime and $`x,y\in\mathbb F_p^\times`$. Write $`W_{n,k}`$ for the difference of two independent sums of $`k`$ uniform binary words of width $`n`$, read as a polynomial. Every bit in these words is independent. Define

```math
 R_{n,k}(x,y)=\Pr(W_{n,k}(y)=0\mid W_{n,k}(x)=0),\qquad
 E_{n,k}(y)=-\ln\Pr(W_{n,k}(y)=0).
```

When $`y=x^{-1}`$, a scalar collision survives digit reversal precisely when the second evaluation vanishes. If reversal already preserves the binary partition, it induces a bijection on the binary support. This bijection preserves all equalities of $`k`$-fold sums exactly when $`R_{n,k}=1`$. The fair-word distribution weights equalities by their ordinary representation counts.

## What the rank-two quotient forces for distinct attainable sums

For $`n\ge2`$ and $`x\ne y`$ put $`B=\{(U(x),U(y)):U\in\{0,1\}^n\}\subseteq\mathbb F_p^2`$. The points $`0,(1,1),(x,y)`$ show that $`B`$ spans the plane. At order $`Q\ge2`$ the set of attainable pairs is the sumset $`QB`$. Pick any line direction with two points of $`B`$ on a common parallel. Let $`a`$ be the number of occupied parallel lines and $`b`$ the greatest number of points of $`B`$ on one. Both are at least two and $`ab\ge|B|`$. For $`q=\lfloor Q/2\rfloor`$,

```math
 |QB|\ge\min(p,q(b-1)+1)\min(p,(Q-q)(a-1)+1).
```

In fact $`q`$ copies of the richest parallel produce at least the first factor on one line by Cauchy–Davenport. The other $`Q-q`$ copies produce at least the second factor after projection to the quotient by this direction. Take one representative per quotient value and add the first line set to each. The resulting translates are disjoint.

If the two readings give the same order-$`Q`$ partition then $`|QB|=|Q S_n(x)|\le p`$. Neither factor in the bound can saturate at $`p`$, since the other is at least two. Consequently $`|Q S_n(x)|\ge Q^2|B|/18`$ and in particular $`Q\le\sqrt{18p/|S_n(x)|}`$. Here $`b-1\ge b/2`$, $`a-1\ge a/2`$, and $`q(Q-q)\ge2Q^2/9`$ for $`Q\ge2`$. Even without preservation,

```math
 \frac{|QB|}{p}\ge\frac1{18}\min\left(p,Q,\frac{Q^2 |S_n(x)|}{p}\right).
```

In the unsaturated case this follows from the same product argument. In the saturated case the other factor is at least $`\min(p,q+1)`$. For a uniform draw from the *distinct attainable pairs*, any prediction of the second reading from the first succeeds with probability at most $`\min(1,p/|QB|)`$. The same bound holds for two independent draws to agree in the second reading conditional on first-reading agreement. Indeed, if $`l_a`$ is the number of second readings at first reading $`a`$, this probability is $`|QB|/\sum_a l_a^2\le p/|QB|`$. This sampling weights each attainable pair once. The estimate (1) below uses the representation counts of the actual input words.

The sharp dimension bound below the first full line is

```math
       |QB|\ge\min\left(p+1,\binom{Q+1}{2}|B|-Q^2+1\right).               \tag{A}
```

In particular, if reversal preserves individual words' equalities and $`|2S_n(x)|<\min(p+1,3|S_n(x)|-3)`$, its induced map fails to preserve some **two-sum equality**. There are at least $`\min(p+1,3|S_n(x)|-3)-|2S_n(x)|`$ extra attainable joint two-sums beyond one per scalar outcome. For two independent uniform draws from the distinct joint two-sums, survival conditional on equality of the first coordinate is at most $`|2S_n(x)|/\min(p+1,3|S_n(x)|-3)`$, by the preceding fiber calculation with the actual scalar support instead of $`p`$.

For (A), make the chosen line direction vertical by a linear change of variables. In each vertical fiber replace its points by the initial interval $`0,\ldots,l-1`$ of the same length $`l`$. Such compression cannot increase the size of the $`Q`$-fold sumset: over each fixed quotient sum, Cauchy–Davenport bounds the original fiber from below by the greatest of $`\min(p,1+\sum_{i=1}^Q(l_i-1))`$ over all contributing tuples of nonempty fibers. After compression their interval sums are nested, so their union has exactly this size. Next apply the same compression horizontally. The resulting set $`D`$ of $`b_0=|B|`$ points is a downset in $`[0,p-1]^2`$, since the horizontal fibers before this second compression are nested. It contains $`(0,0),(0,1),(1,0)`$ by the choice of direction and the fact that the original set was noncollinear.

If $`|QB|\le p`$, then $`|QD|\le p`$. Neither maximum coordinate of $`D`$ times $`Q`$ can be at least $`p-1`$: that would fill an entire coordinate axis in $`QD`$, with a further point off that axis. Hence $`QD`$ has its ordinary integer sumset size. Triangulate $`D`$ in the Euclidean plane with every point of $`D`$ a vertex. Euler's formula gives at least $`2b_0-3`$ edges and $`b_0-2`$ triangles (if the hull boundary contains $`h`$ vertices the exact counts are $`3b_0-h-3`$ and $`2b_0-h-2`$). In the dilated triangulation each vertex, each of the $`Q-1`$ interior equally spaced points of every edge, and all $`\binom{Q-1}{2}`$ interior points with positive integer barycentric numerators summing to $`Q`$ in every triangle are distinct elements of $`QD`$. Their total is at least $`\binom{Q+1}{2}b_0-Q^2+1`$. This argument extends the two-block coordinate compression to repeated additions of the same support. [Coordinate compression for distinct power readings](../../solved-conjectures/research/lehmer-mahler-measure/split-binary-supports-and-the-number-of-common-roots.md#a-dimension-bound-below-the-prime-cardinality)

This proves (A), including the case when $`|QB|>p`$. For ordinary planar sets the expression is attained, for instance on rectangles $`\{0,\ldots,t\}\times\{0,1\}`$ before wraparound.

For instance, at $`p=53`$, $`n=5`$ and $`x=7`$ of order $`26`$, the inverse is $`y=38`$. The binary map gives $`31`$ distinct pairs and $`31`$ first coordinates, so it has a nontrivial equality and preserves reversal. At order two the first-coordinate sums cover all $`53`$ residues while the joint sums have $`211`$ values. The attainable pairs $`(0,0),(21,30),(1,1),(20,9)`$ exhibit the defect: their first coordinates give $`0+21=1+20`$, while their second-coordinate sums are $`30`$ and $`10`$. These counts follow by starting with the singleton zero pair, successively adjoining its translate by each power pair, and adding the resulting support to itself. Keeping multiplicities gives conditional survival $`9826/21082`$ for two sums of two independent fair words.

## Agreement with an affine function under the original word law

When $`y=x^{-1}\ne x`$, irrespective of whether reversal preserves the partition, a single fair word satisfies

```math
   \max_{a,b\in\mathbb F_p}\Pr(U(y)=a U(x)+b)
           \le \exp[-E_{n-1,1}(x)/(4\coth(1/2))].                         \tag{B}
```

The factor $`x^{n-1}`$ needed to express digit reversal at $`x`$ only changes the optimizing affine parameters. For $`a\ne0`$ put $`c_i=y^i-a x^i`$. With the same $`n-1`$ fair bits in both lists, the observations on $`c_0,\ldots,c_{n-2}`$ and $`c_1,\ldots,c_{n-1}`$ jointly determine the observation on the original powers, since $`c_{i+1}-yc_i=a(y-x)x^i`$. The joint collision cost is therefore at least $`E_{n-1,1}(x)`$. For any two observations of the same fair bits their joint collision cost is at most $`\coth(1/2)`$ times the sum of their two costs. Each of these costs is at most that of the whole $`n`$-site list $`c_i`$, by convolution. The largest atom of that list is at most the square root of its collision probability. This proves (B). When $`a=0`$ reversal identifies the collision cost at $`y`$ with the one at $`x`$, giving the required bound directly. The same estimate multiplied by $`t`$ applies to any list of $`t`$ affine predictions, even when the choice among them depends on the first reading. Thus at a fixed slow reciprocal source an exactly Freiman reversal may still agree with every affine prediction on only an exponentially small fraction of original input words. [Joint cost of scalar observations on the same bits, inequality (1)](../../solved-conjectures/research/lehmer-mahler-measure/when-one-slow-residue-class-remains-slow-at-all-prime-power-lifts.md#how-many-cheap-lifts-suffice)

## Amplification of the observed defects at any earlier window

Let $`B`$ be any nonempty subset of $`[0,m)`$, where $`1\le m\le n`$, and $`1\le k_0\le k`$. Use only the sites in $`B`$ of $`W_{m,k_0}`$ to form a local polynomial $`W`$. Put

```math
 \delta=\Pr(W(x)=0,\ W(y)\ne0),\quad L=n-m+1,\quad
 t=\lfloor k/k_0\rfloor,\quad \chi=\min(m,|B-B|).
```

Thus $`\delta`$ is the total probability of **all** local defects. At every prime, for all widths, orders and nonzero multipliers,

```math
 \begin{aligned}
 \max_b\Pr(W_{n,k}(y)=b\mid W_{n,k}(x)=0)
 &=R_{n,k}(x,y)
 \\ &\le \frac1p\sum_{h\bmod p}
     \exp\!\left[-\frac{2t\delta}{\chi}
             \sum_{i=0}^{L-1}\sin^2(\pi h y^i/p)\right]
 \\ &\le \exp\!\left[-\sup_{j\ge1}\tanh\!\left(\frac{t\delta}{\chi j}\right)
                                                  E_{L,j}(y)\right] .
 \end{aligned}\tag{1}
```

For inverse multipliers $`E_{L,j}(y)=E_{L,j}(x)`$ by reversing the sites. A single asymmetric signed relation on $`s`$ sites at order one gives $`\delta\ge2\cdot4^{-s}`$ on its support and $`\chi\le s(s-1)+1`$, irrespective of the gaps. More generally one can restrict the $`k_0`$ bit rows separately at each selected site. An asymmetric relation $`Q`$ with coefficients of magnitude at most $`k_0`$ can then be realized on $`\sum_i |Q_i|`$ individual bits and gives $`\delta\ge 2\cdot4^{-\sum_i|Q_i|}`$. In this version one retains the same row pattern in all translates. A reversal-invariant full $`k`$-word partition has $`\delta=0`$ in every such window.

To prove (1), for one block let $`u(a)`$ be the mass of the original sum at $`x`$, and let $`v_h(a)`$ be that mass weighted by the additive character of its simultaneous $`y`$-sum at frequency $`h`$. Then $`|v_h(a)|\le u(a)`$, and

```math
 D(h)=\sum_a(u(a)^2-|v_h(a)|^2)
   =\mathbb E\big[(1-\cos(2\pi h W(y)/p))\mathbf 1_{W(x)=0}\big].
```

The Fourier coefficient of the full conditional law is nonnegative: before normalization it is the sum, over scalar endpoints, of squared moduli of the corresponding character-weighted masses. Consequently its largest atom is at zero.

Take disjoint translates $`B+i`$ in one group of $`k_0`$ rows. For the joint numerator at frequency $`h`$, convolution and the triangle inequality allow replacing the complex local measures by their pointwise moduli, bounding all remaining bits by unsigned measures. Compare this majorant with the full unsigned collision mass by shrinking one block at a time. Let $`U`$ be the outside unsigned measure at the current step, including earlier shrinkages. Its difference autocorrelation peaks at zero with mass $`A_0=\sum_a U(a)^2`$. The current collision mass is at most $`A_0`$, since the unsigned block still has mass one. Shrinking the block reduces the within-block diagonal contribution by $`A_0D(hy^i)`$; every other contribution also decreases. Translation scales the scalar endpoint by $`x^i`$ and the observed displacement by $`y^i`$. The reduction factor is therefore at most $`1-D(hy^i)`$, and then at most $`\exp[-D(hy^i)]`$.

The translates for $`0\le i<L`$ admit a coloring by $`\chi`$ disjoint families. Color by $`i`$ modulo $`m`$, or use the greedy coloring of their intersection graph, of maximum degree at most $`|B-B|-1`$. Take the color with largest sum of $`D(hy^i)`$ and repeat in $`t`$ disjoint groups of bit rows. The full conditional coefficient at $`h`$ is at most $`\exp[-(t/\chi)\sum_{i<L}D(hy^i)]`$. If $`\delta>0`$, write $`D(h)=2\delta\,\mathbb E_z\sin^2(\pi h z/p)`$, where $`z`$ is the nonzero second displacement conditional on a local defect. Convexity of the exponential gives an upper bound by the mean over $`z`$ of the exponentials with fixed $`z`$. In the uniform frequency average every $`z\ne0`$ permutes $`h`$, proving the middle bound of (1). At $`\delta=0`$ it holds trivially.

For the last inequality distribute the softening parameter $`2t\delta/\chi`$ across $`j`$ copies of the $`L`$ sites. On a single copy use the secant upper bound for $`e^{-a s}`$ on $`0\le s\le1`$, with $`a=2t\delta/(\chi j)`$. The product of the secants is the return integrand of two fair input arrays with bitwise correlation $`e^{-a}`$. Noise hypercontractivity and interpolation over the endpoint atoms give the exponent $`\tanh(a/2)E_{L,j}`$. [Secant and hypercontractive bound](../../solved-conjectures/research/lehmer-mahler-measure/when-one-slow-residue-class-remains-slow-at-all-prime-power-lifts.md#how-many-cheap-lifts-suffice)

## How the defect frequency changes at a reciprocal unit

Fix a reciprocal nontorsion algebraic unit $`\alpha`$ with minimal polynomial $`P`$, degree $`d`$, Mahler measure $`M`$, and $`u`$ conjugates of modulus one. Let $`x`$ be any reducing root with $`x\ne x^{-1}`$, $`y=x^{-1}`$, $`n\ge d`$, and set

```math
       V=M^n n^{u/2},\qquad N=V k^{d/2}.
```

At every such prime, for $`k\ge C_P\ln(2n)`$ with $`C_P`$ sufficiently large, the following hold uniformly:

```math
 R_{n,k}(x,y)\asymp_P \frac{1+N/p^2}{1+N/p}.                           \tag{2}
```

```math
 1-R_{n,k}(x,y)\ll_P\exp[-c_P(p/N)^{2/d}]\qquad (N\le p).                \tag{3}
```

```math
 0\le pR_{n,k}(x,y)-1\ll_P e^{-c_P(N/p^2)^{2/d}}+n e^{-c_P k}
                         \qquad (N\ge p^2).                               \tag{4}
```

Thus $`R`$ has size $`p/N`$ between the two scales $`p`$ and $`p^2`$. When $`N/p^2\to\infty`$ and $`C_P`$ is large enough with $`n\to\infty`$, even the largest atom of the conditional law is $`(1+o(1))/p`$. Before the first scale, (3) bounds the probability that a fair scalar equality fails under reversal. These statements concern actual sums of independent fair words at order $`k`$.

Here are the joint-lattice details. In $`O=\mathbb Z[\alpha]`$ use either $`I=\ker(\mathrm{ev}_x)`$ of index $`p`$, or $`J=\ker(\mathrm{ev}_x,\mathrm{ev}_y)`$ of index $`p^2`$. The latter index follows by interpolating arbitrary two residue values with a linear polynomial, since $`x\ne y`$. Denote the chosen ideal by $`A`$ and its index by $`m_A`$. Let $`C_A`$ be the probability that the unreduced difference belongs to $`A`$. Its Fourier expansion sums over the $`m_A`$ characters of $`O/A`$. In the carry-free lattice every character has a lift in the trace dual $`A^\vee`$, via the nondegenerate trace pairing. Use coordinates $`v_i=\mathrm{Tr}(t\alpha^i)`$ for $`t\in A^\vee`$ and $`0\le i<n`$. The mean-return Gaussian comparison for a single ideal carries over with $`m_A`$ in place of $`p`$: each character is still determined by its phases at the first $`d`$ powers, the centered phases have integral $`P`$-recurrence carries, and all lifts with a fixed carry pattern lie in one affine translate of this lattice. The same orthogonal-projection and shifted Gaussian bounds consequently give, with $`W=\|P\|_1`$ and $`\Theta_k(A)=\sum_{t\in A^\vee}e^{-\pi^2 k\|v(t)\|^2}`$,

```math
 (1-Cd/k)\Theta_k(A)\le m_A C_A
 \le \Theta_k(A)\left(\sum_{j\in\mathbb Z}e^{-\pi^2 k j^2/W^2}\right)^{n-d}.
```

The scalar proof also gives $`\|v(t)\|^2\asymp_P\sum_\sigma s_\sigma^2|\sigma t|^2`$, where $`s_\sigma=(\sum_{0\le i<n}|\sigma\alpha|^{2i})^{1/2}`$. The product of these radii, with complex roots counted individually, is comparable to $`V`$. The scaled trace dual has covolume comparable to $`V/m_A`$. For a fixed positive integer $`c`$ satisfying $`c O^\vee\subset O`$ and any nonzero $`t\in A^\vee`$, we have $`ctA\subset O`$: for $`b\in A`$, $`tb\in O^\vee`$ by the ideal property. The determinant of this inclusion implies $`m_A|N_{\mathbb Q(\alpha)/\mathbb Q}(ct)|\ge1`$. The scaled lattice thus has shortest length at least a constant times $`(V/m_A)^{1/d}`$ by the arithmetic-geometric mean inequality. Packing, the zero term and the Poisson zero term give $`\Theta_k(A)\asymp_P1+m_A/N`$. When $`N\ge m_A`$, packing on successive annuli also gives $`\Theta_k(A)-1\ll_P e^{-c_P(N/m_A)^{2/d}}`$. Increasing $`C_P`$ in the repetition threshold absorbs the prefactors above. Therefore $`C_A\asymp_P m_A^{-1}+N^{-1}`$. Using $`R=C_J/C_I`$ proves (2). The same upper bound on $`p^2 C_J`$ with its zero term kept, and $`C_I\ge1/p`$, prove the upper bound in (4). Given agreement in the first coordinate, collision in the second has probability at least $`1/p`$ by conditional Cauchy–Schwarz on each endpoint fiber, proving the lower bound in (4). [Single-ideal Gaussian comparison, inequalities (1)–(2)](../../solved-conjectures/research/lehmer-mahler-measure/when-repeated-fair-binary-words-have-the-homogeneous-gaussian-profile.md#a-finite-comparison-at-every-prime)

For (3), split the $`k`$ differences of words into two independent groups as equal as possible. Both groups have maximum native atom $`O_P(1/N)`$. To see this, at fixed $`n,k`$, take arbitrarily large reducing primes, where the finite native partition for these bounded digits transfers by the norm, and apply the scalar upper bound before passing to the limit. The upper bound at zero applies to every atom by the autocorrelation inequality. Each half has a subgaussian tail in the scaled primal coordinates $`Z=(\sigma z/s_\sigma)_\sigma`$, specifically $`\Pr(\|Z\|>B)\ll_P e^{-c_P B^2/k}`$. This follows from Hoeffding for the real and imaginary coordinates of the sums of independent centered bits, since the sums of squared single-word weights in each coordinate are at most one. In a pair of half sums adding to a given native $`z`$, one of them has scaled norm at least $`\|Z\|/2`$. Bound the other half's atom by $`O_P(1/N)`$ and sum the tail of the first. Thus

```math
             \Pr(W_{n,k}(\alpha)=z)\ll_P N^{-1}e^{-c_P\|Z\|^2/k}.
```

Every nonzero element of the scaled primal ideal $`I`$ has norm at least $`c_P(p/V)^{1/d}`$, because its field norm is a nonzero multiple of $`p`$. For $`N\le p`$, packing its nonzero elements on successive annuli bounds their total probability by $`O_P(N^{-1}e^{-c_P(p/N)^{2/d}})`$. A scalar collision that fails in the other coordinate must be one of these elements. Dividing by $`C_I\gg_P1/N`$ proves (3).

At logarithmic width $`n=\lfloor\log_2p\rfloor`$ and a fixed reciprocal source with $`M<2`$, exact Freiman preservation at any fixed order already follows from $`p>(kn)^dM^n`$ at every sufficiently large reducing prime. The deterministic first asymmetric relation has height comparable to $`(p/(M^n n^u))^{1/d}`$, whereas the fair relations in (2) start failing at repetition counts of order $`(p/(M^n n^{u/2}))^{2/d}`$, in the sense that $`N/p\to0`$ gives (3) and $`N/p\to\infty`$ gives $`R\to0`$. In particular even exact preservation on the entire support at order two is compatible with arbitrarily small ordinary support exponents if Lehmer fails, by taking fixed reciprocal units of arbitrarily small measure and their high-order reductions. [Deterministic Freiman threshold](../../solved-conjectures/research/lehmer-mahler-measure/the-exact-worst-exponents-for-reversing-binary-power-sums.md#the-scale-at-a-fixed-label) · [Reciprocal native comparison and high-order reductions](../../solved-conjectures/research/lehmer-mahler-measure/what-a-reciprocal-root-pair-costs-at-a-slow-prime-multiplier.md)
