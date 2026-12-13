# The last nonprincipal eigenvalue of a random matching at a moving algebraic unit

Let $N$ be even, $p>2^N$ prime, and $x\in\mathbb F_p$ a reduction of a nontorsion algebraic unit $\alpha$ of degree $d\le2\log N$ with $H=\log M(\alpha)\le(25/44)\log2$. The unit and prime can vary with $N$. Match the positions $0,\ldots,N-1$ uniformly in pairs. Fix $0<t\le1/2$ and write
```math
   \lambda_M(h)=\prod_{ij\in M}\big[1-t+t\cos(2\pi h(x^i-x^j)/p)\big],
   \quad \gamma_M=1-\max_{h\ne0}\lambda_M(h),\quad
   N_M(\varepsilon)=\#\{h:\lambda_M(h)\ge1-\varepsilon^2\}.
```
Put $m=\lceil N^{2/3}\rceil$, $D=d+1$ and $r_p=(e^{(N-1)H}/p)^{1/d}$. For large $N$, with failure probability at most $N\exp[-cN^{1/3}/D^2]$, one has
```math
       \log\gamma_M=2\log r_p+O_t(D^2m).                              \tag{1}
```
```math
       \log N_M(\varepsilon)=[\log p-(N-1)H+d\log\varepsilon]_+
                                          +O_t(D^3m+d\log N).          \tag{2}
```
Equation (2) holds simultaneously for $0<\varepsilon\le\exp(-C_tD^2m)$. The bounds are independent of the unit and of the size of $p$ above $2^N$. In particular, on the same event every nonprincipal frequency has defect at least $r_p^2 e^{-C_tD^2m}$. A nonprincipal frequency has defect at most $C_tNd^2r_p^2$ for every matching. These conclusions concern the pair-choice walk whose fixed-band count is given separately. [The original matching and its eigenvalues](counting-the-eigenvalues-near-one-for-a-typical-matching-of-powers.md)

## Short blocks constrain a rational point of the character torus

Partition the positions into consecutive blocks of lengths between $m$ and $2m$ by adjoining any final remainder to its predecessor. In a block starting at $s$ write $u_i$ for the integer coefficient vector of $\alpha^i$ in the power basis of $O=\mathbb Z[\alpha]$, with indices $i$ measured from $s$. With the stated probability, every block contains $d$ matched edges wholly inside it for which the rows $u_i-u_j$ are linearly independent over $\mathbb Q$.

Indeed any $d+1$ consecutive powers affinely span $\mathbb Q(\alpha)$: their consecutive differences are an invertible multiple of $1,\alpha,\ldots,\alpha^{d-1}$. In a block of length $l$ every affine hyperplane thus misses at least $\lfloor l/D\rfloor$ sites. Expose partners of as-yet unexposed sites of this one block, for $\lfloor l/(8D)\rfloor$ trials. Even when a partner is local at most two block sites are used in a trial. While the known local differences have rank below $d$, choose any proper hyperplane through their span. For the current site $i$ at least $c l/D$ still available local partners give $u_i-u_j$ outside it. The conditional probability of a rank increment is therefore at least $c l/(DN)$. Until full rank is reached the count of increments stochastically dominates these binomial trials stopped at $d$. Their untruncated mean is at least $c m^2/(D^2N)\gg d$. A binomial lower-tail bound and a union over the blocks give the failure probability above. Independence between blocks is unnecessary.

Use the torus of additive characters of $O$ in its successive phase coordinates $y=(\theta(1),\ldots,\theta(\alpha^{d-1}))\in\mathbb R^d/\mathbb Z^d$. Multiplication by $\alpha$ on the arguments acts by an integer automorphism $T$ on $y$. Each coefficient of the monic minimal polynomial $P$ is at most $2^d M(\alpha)\le2^{d+1}$ in absolute value, by elementary symmetric functions. Consequently $`\|T\|,\|T^{\mathsf T}\|\le e^{CD}`$ in Euclidean norm. In every block fix an invertible $d$-row matrix $A_s$ supplied by the event just proved. Its entries are at most $e^{CDm}$, since the relative exponents are below $2m$. Hadamard's inequality for all its minors gives
```math
            1\le|\det A_s|\le e^{CD^2m},\qquad
                   \|A_s^{-1}\|\le e^{CD^2m}.                         \tag{3}
```

Suppose a torus character has $\lambda_M\ge1-\varepsilon^2$. Each factor is at least $1-\varepsilon^2$, so the phase difference on every matched edge has distance at most $C_t\varepsilon$ from an integer. At a block start put $y_s=T^s y$. Invert its $d$ selected rows after rounding $A_s y_s$ to the nearest integer vector. By (3) there is $z_s\in\ker(A_s:\mathbb T^d\to\mathbb T^d)$ such that
```math
         \mathop{\mathrm{dist}}(y_s,z_s)\le e^{C_tD^2m}\varepsilon,\qquad
                        \mathop{\mathrm{ord}}(z_s)\le e^{CD^2m}.          \tag{4}
```
At the next block start $s+l$ the point $T^l z_s$ obeys (4) with a possibly larger absolute constant in the exponent. The two rational candidates have denominators at most $e^{CD^2m}$ each. Distinct such torus points have distance at least $e^{-2CD^2m}$. Enlarging the cutoff constant in (2) therefore forces $z_{s+l}=T^l z_s$. Within a block, applying $T^j$ for at most $2m$ steps still gives distance at most $e^{C_tD^2m}\varepsilon$. Thus $z=z_0$ follows the entire segment, including the state at $N-1$. The shortest real representatives of $T^j(y-z)$ obey the exact one-step recurrence: the difference between the propagated representative and the next representative is integral and has norm below one, by the same cutoff and $`\|T\|\le e^{CD}`$.

In fact $z$ annihilates **all** matched differences. Each corresponding phase at $z$ differs from its value at $y$ by at most $2e^{C_tD^2m}\varepsilon$. Its distance from an integer is therefore smaller than the reciprocal of $`\mathop{\mathrm{ord}}(z)`$ for the chosen cutoff. The full group of matched character solutions is contained in $\ker A_0$, which has cardinality $|\det A_0|\le e^{CD^2m}$.

## The prime grid in the scaled archimedean metric

Use $K=\mathbb Q(\alpha)$ and represent real lifts by $v\in K\otimes_{\mathbb Q}\mathbb R$. Their phase coordinates are the traces $`\mathop{\mathrm{Tr}}(v\alpha^j)`$ for $0\le j<d$. For each conjugate put $S_\sigma=\max(1,|\sigma\alpha|^{N-1})$; on a complex plane use the same scale for real and imaginary coordinates. Write $`\|Sv\|`$ for the Euclidean norm in these scaled archimedean coordinates. The change from the $d$ embeddings of $v$ to its trace coordinates is Vandermonde. Its complex matrix has entries of magnitude at most $2^d$ and its absolute determinant is $`|\mathop{\mathrm{disc}} P|^{1/2}\ge1`$. The inverse therefore has norm at most $e^{CD^2}$. Restriction to conjugate-symmetric vectors changes the real norm by at most $\sqrt2$.

Apply that inverse to the unwrapped first and last states of $y-z$. They are the trace coordinates of $v$ and $\alpha^{N-1}v$ by the one-step recurrence. The initial state bounds the compact and contracting coordinates, and the last state bounds the expanding coordinates. Hence every character counted at (2) has a lift relative to one of the exact centers just found with
```math
                         \|Sv\|\le e^{C_tD^2m}\varepsilon.             \tag{5}
```

Let $I=\ker(O\to\mathbb F_p)$ at the reduction. Prime characters form $I^\vee/O^\vee$, with the dual taken under trace. The monogenic order has $O^\vee=P'(\alpha)^{-1}O$. Indeed the trace of $f(\alpha)/P'(\alpha)$ is the leading coefficient of the representative of degree below $d$, by Lagrange interpolation. This gives one inclusion and equality follows by the discriminant indices. Also $`|\mathop{\mathrm{disc}}P|\le4^{d(d-1)}`$, by bounding each conjugate modulus by two. If $0\ne u\in I^\vee$, the inclusion $P'(\alpha)u I\subset O$ gives the positive integer $[O:P'(\alpha)u I]=p|N(P'(\alpha)u)|$. Thus $`|N(u)|\ge1/(p|\mathop{\mathrm{disc}}P|)`$. The product of all the scales, counting complex coordinates twice, is $e^{(N-1)H}$. It follows that
```math
 \begin{aligned}
  \min_{0\ne u\in I^\vee}\|Su\|&\ge e^{-CD}r_p,\qquad
  \mathop{\mathrm{covol}}(SI^\vee)=2^{-r_2}|\mathop{\mathrm{disc}}P|^{-1/2}r_p^d,
  \\ \min_{0\ne u\in O^\vee}\|Su\|&\ge e^{-CD}e^{(N-1)H/d} .

 \end{aligned} \tag{6}
```
Here $r_2$ counts complex places. The last spacing follows by using $O$ in place of $I$. Minkowski's second theorem with the first lower bound in (6) gives a covering radius at most $e^{CD^2}r_p$ for $SI^\vee$: the product of successive minima is at most $(C\sqrt d)^d r_p^d$, and the independent vectors at the last minimum span a sublattice with covering radius at most $d$ times that minimum. Minkowski's first theorem also gives a nonzero vector with $`\|Su\|\le C\sqrt d\,r_p`$. By the last bound in (6) and $p^{1/d}\ge2^{N/d}$ this vector is nonprincipal. [The trace-dual prime grid and its covering argument](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#coupling-the-finite-characters-to-haar-measure)

## The last nonprincipal mode and the count

For $h\ne0$ in a ball (5) let $`q=\mathop{\mathrm{ord}}(z)\le e^{CD^2m}<p`$. Then $qv\in I^\vee$ represents the nonzero class $qh$. Equations (5) and (6) force $\varepsilon\ge r_p e^{-C_tD^2m}$. Outside the small-cutoff regime this lower bound follows directly from $r_p<1$, after adjusting the constant. In the other direction the shortest nonprincipal vector from (6) has every one of its $N$ phases within $C d r_p$ of zero by Cauchy–Schwarz over the embeddings. The deficit of a product of factors in $[0,1]$ is at most the sum of their deficits. This gives $\gamma_M\le C_t N d^2r_p^2$, proving (1).

Within a ball (5) the grid representatives are spaced by at least $e^{-CD}r_p$. Euclidean packing gives at most $(1+e^{C_tD^2m}\varepsilon/r_p)^d$ representatives per center, after adjusting constants. Multiplying by $|\ker A_0|$ gives the upper bound in (2).

For the lower bound, take the ball about zero in the scaled torus of radius $R=c_t e^{-CD}\varepsilon/\sqrt{Nd}$. Every finite character in this ball has deficit at most $\varepsilon^2$, by the same sum-of-deficits estimate. Its embedded ball of radius $R/2$ has Haar measure $`v_d(R/2)^d/\mathop{\mathrm{covol}}(SO^\vee)`$, by the third bound in (6), where $v_d\ge(2/\sqrt d)^d$ is Euclidean unit-ball volume. A maximal $R$-separated set in the finite subgroup has disjoint balls of radius $R/2$. Its $R$-balls cover the subgroup, each with the same number of subgroup points. Thus $N_M(\varepsilon)$ is at least $p$ times that Haar measure, and always at least one. Since $`\mathop{\mathrm{covol}}(SO^\vee)\le e^{(N-1)H}`$, the resulting logarithmic lower error is only $O_t(D^2+d\log N)$.

For a fixed source at the natural even width with $\log p/N\to\log2$, (1) places the last nonprincipal defect at $\exp[-N(2(\log2-H)/d+o(1))]$. Each fixed interval of defect exponents $[s_1,s_2]$ with $0<s_1<s_2$ and $s_1<2(\log2-H)/d$ contains $\exp[N(\log2-H-ds_1/2+o(1))]$ characters by subtracting (2). If $s_1>2(\log2-H)/d$ that interval is empty on the high-probability event for all sufficiently large $N$. These limits also hold for each fixed source with $H<\log2$ outside the numerical height restriction in the opening statement: use its fixed strict gap to make $r_p$ exponentially small at the natural width. At the transition itself the exponent does not determine the annular count.

## The annular volume and a single-matching measurement

Let $B$ be the integer matrix with all matched differences $u_i-u_j$ as rows, now at their original, unshifted exponents. Put $J=|\ker(B:\mathbb T^d\to\mathbb T^{N/2})|$, finite by the first block, and let $v_d$ denote Euclidean unit-ball volume. There is a constant $C$ independent of $d$ such that, with $`b_p=e^{CD^2}\sqrt{ND}\,r_p`$, one has on the same event
```math
 N_M(\varepsilon)=
  \frac{p J v_d\,\varepsilon^d}
       {(\pi\sqrt{2t})^d\sqrt{\det(B^{\mathsf T}B)}}\,
  \big[1+O_t(d\varepsilon^2+d b_p/\varepsilon)\big] .                \tag{7}
```
Use $\varepsilon\le e^{-C_tD^2m}$ and $d\varepsilon^2+d b_p/\varepsilon$ sufficiently small depending only on $t$. The matrix determinant, kernel size and other constants on the right are identical across these thresholds.

For the native torus upper set, (5) applies to every torus point. It separates the set into neighborhoods of the $J$ exact centers. The centers are separated in the unscaled coordinate torus by at least $1/|\det A_0|$, since they all lie in $\ker A_0$. Conversely, for a real coordinate vector $a$ with $`\|Ba\|_2\le C_t\varepsilon`$, (3) in the first block gives $`\|a\|\le e^{C_tD^2m}\varepsilon`$. Thus the real ellipsoids used below embed disjointly about the centers after the cutoff constant is enlarged. Within one such neighborhood the phase errors are taken without wrapping: (5) bounds each of them by $2\sqrt{2d}e^{C_tD^2m}\varepsilon$. For a point above the threshold, $\sum_e[1-g((Ba)_e)]\le-\log\lambda_M\le-\log(1-\varepsilon^2)$ then implies $`\|Ba\|_2\ll_t\varepsilon`$. Taylor's formula gives
```math
              -\log\lambda_M=2\pi^2t\,\|Ba\|_2^2
                                   [1+O_t(\varepsilon^2)] .
```
Consequently the native upper set is sandwiched between the two unions, over the same exact centers, of the ellipsoids defined by $`\|Ba\|_2\le (\varepsilon/(\pi\sqrt{2t}))(1\pm C_t\varepsilon^2)`$.

Tile the torus by Voronoi cells of the prime subgroup in the scaled metric. Every cell has Haar volume $1/p$ by translation invariance, and radius at most $e^{CD^2}r_p$ by (6). A lift of a cell displacement therefore changes the Euclidean norm of its matched phase vector $Ba$ by at most $b_p$, after increasing $C$: each of its $N/2$ entries is bounded by $2\sqrt{2d}$ times the scaled archimedean displacement. Expanding and contracting the preceding ellipsoid radii by $b_p$ bounds the total volume of cells centered at counted characters on either side. The Euclidean-coordinate volume of a single ellipsoid of radius $R$ in the norm $`\|Ba\|_2`$ is $v_d R^d/\sqrt{\det(B^{\mathsf T}B)}$. Haar measure in these phase coordinates is normalized Lebesgue measure. Taking the $`d`$th powers of the two radius ratios proves (7).

In particular, on the entire moving family one can take the predetermined threshold $\varepsilon=\exp(-N^{5/6})$. Both $\varepsilon$ and $2\varepsilon$ meet (7) for large $N$. Indeed $\log(1/r_p)\ge c N/d$ and $D\le2\log N+1$. The ratio of observed counts is $2^d(1+o(1))$ uniformly. Thus $d$ is the nearest integer to $\log_2(N_M(2\varepsilon)/N_M(\varepsilon))$, using just one matching at one width. With this $d$, (1) gives
```math
       H=\frac{\log p+\tfrac d2\log\gamma_M}{N-1}
                               +O_t(D^3N^{-1/3}).                     \tag{8}
```
Both counts and the nonprincipal edge in this formula come from the same finite spectrum.

## Which integer lattice the matched differences generate

On an event of the same probability as (1), after possibly decreasing the absolute constant $c$, the integer row span of $B$ is exactly $(\alpha-1)O$ in power coordinates. Its Smith invariants are
```math
                      1,\ldots,1,|P(1)|,\qquad J=|P(1)|.              \tag{9}
```
Indeed each difference lies in that ideal. A character annihilating the ideal has the same phase on all powers, so it lies in $\ker B$ for every matching. Conversely the block rank event implies every point of $\ker B$ has order at most $Q=\exp(CD^2m)$ by (3). One can union bound over all points of order at most $Q$ in the torus, independently of the matching. There are at most $\sum_{q\le Q}q^d\le Q^{d+1}$ such points.

Fix a candidate $z$ outside the annihilator of $(\alpha-1)O$ and color site $i$ by its phase at $z$. No $d+1$ consecutive sites have the same color: their $d$ consecutive differences form an integral basis of $(\alpha-1)O$, since multiplication by $\alpha^i$ is an integral automorphism. Thus each color omits at least $\lfloor N/D\rfloor$ sites. Some union of colors has size $l$ between $cN/D$ and $N/2$. If the largest class has more than half the sites use its complement. Otherwise use any single sufficiently large class, or add small classes until the lower threshold is reached. For all edges to be monochromatic this union must be isolated by the matching. Its probability is zero for odd $l$; for even $l$ exposing partners from the union gives probability at most $(l/N)^{l/2}\le2^{-l/2}$. Over all candidates the extra failure probability is $\exp(CD^3m-cN/D)\le\exp(-c'N/D)$. This establishes equality of the two character annihilators. The corresponding full-rank sublattices are equal, and their common quotient is
```math
                    O/(\alpha-1)O\simeq\mathbb Z/P(1)\mathbb Z,
```
by evaluation at one. This proves (9). In particular the kernel is trivial at the degree-ten Lehmer unit.

The order in (9) can grow even under the height bound of this note. Let $f(T)=T^3-T-1$, $`f^*(T)=1-T^2-T^3`$, and $`F_k(T)=T^k f(T)-f^*(T)`$. For every $k=360j+8$ with $j\ge0$, the polynomial $P_k=F_k/(T-1)$ is an irreducible Salem polynomial of degree $k+2$, with
```math
                         |P_k(1)|=k-7,\qquad
           M(P_k)\longrightarrow 1.32471795\ldots < 2^{25/44}.       \tag{10}
```
At $k=8$ the same quotient gives Lehmer's degree-ten polynomial. The growing family proves unboundedness under the uniform numerical height assumption. It does not assert that every one of these units can occur as a short-prefix minimizer.

For (10), $f$ has a unique real root $\beta>1$ and its complex-conjugate pair lies inside the disk since their product is $1/\beta$. For $b>1$, Rouché's theorem on the unit circle shows that $`bT^k f-f^*`$ has exactly one root outside the disk. Sending $b$ down to one gives at most one root of $F_k$ strictly outside. For $k>7$, $F_k(1)=0$, $F_k'(1)=7-k<0$, and $F_k(\beta)>0$. Thus an exterior root lies in $(1,\beta)$; it tends to $\beta$ since $F_k(\beta-\delta)<0$ for large $k$ at each fixed $1<\beta-\delta<\beta$. Every other irreducible factor is cyclotomic by Kronecker's theorem since $F_k$ is monic with constant coefficient $-1$.

Here is an elementary check of the cyclotomic factors. Write $`g=f^*`$. At any root of unity $z$ of $F_k$, $z^k=g(z)/f(z)$. If its order $q$ is odd, $z^2$ is a conjugate. If $4\mid q$, $-z=z^{1+q/2}$ is a conjugate. If $q\equiv2\bmod4$, $-z^2=z^{2+q/2}$ is a conjugate. Comparing the original equation with its conjugate gives the following table. The factors are obtained by direct multiplication and are listed up to a nonzero scalar.

| Condition | Polynomial vanishing at $z$ | Factorization in cyclotomic polynomials |
| --- | --- | --- |
| Odd $q$ | $g(T^2)f(T)^2-g(T)^2 f(T^2)$ | $\Phi_1^3\Phi_2\Phi_3^2\Phi_5$ |
| $4\mid q$, even $k$ | $g(-T)f(T)-g(T) f(-T)$ | $T\Phi_{12}$ |
| $4\mid q$, odd $k$ | $g(-T)f(T)+g(T) f(-T)$ | $\Phi_1\Phi_2\Phi_8$ |
| $q\equiv2\bmod4$, even $k$ | $g(-T^2)f(T)^2-g(T)^2 f(-T^2)$ | $\Phi_{12}\Phi_{30}$ |
| $q\equiv2\bmod4$, odd $k$ | $g(-T^2)f(T)^2+g(T)^2 f(-T^2)$ | $T\Phi_1\Phi_2^3\Phi_{18}$ |

The possible orders divide $360$. For even $k\equiv8\bmod360$ the only candidates are $1,3,5,12,30$. Direct reduction of $T^8 f-g$ modulo $\Phi_q$ for $q=3,5,12,30$ gives a nonzero remainder in each case, and the root one is simple. Thus $P_k$ is precisely the noncyclotomic factor. Anti-reciprocity of $F_k$ makes this factor reciprocal, and its unique exterior root makes it Salem. Formula (10) follows by differentiation. This computation also agrees with the plane torsion-point finiteness theorem applied to $Yf(X)-g(X)$. [Beukers and Smyth, *Cyclotomic points on curves*](https://www.maths.ed.ac.uk/~chris/preprints/beukers_smyth.pdf)

## Removing the long-block error from the edge

After the exact-kernel conclusion, the error in (1) improves to $O_t(D^2+\log N)$ with additional failure probability $O(d^2/N)$. The error in (2) then improves to $O_t(D^3+d\log N)$ over its stated range of thresholds. In particular the single-width error in (8) becomes $O_t((D^3+d\log N)/N)$.

To see this, take the real $N$ by $d$ matrix of all power-coordinate rows and center its columns by subtracting their sample means. Call the resulting matrix $A$. Its rank is $d$ by affine spanning. Let $U=A(A^{\mathsf T}A)^{-1/2}$. For the permutation matrix $\Pi$ that swaps the two sites of each matched edge, the difference Gram matrix is exactly
```math
 (A^{\mathsf T}A)^{-1/2}B^{\mathsf T}B(A^{\mathsf T}A)^{-1/2}
                            =I-U^{\mathsf T}\Pi U .                    \tag{11}
```
For any two centered unit vectors $u,v\in\mathbb R^N$, $\mathbb E|u^{\mathsf T}\Pi v|^2\le C/N$. In the expanded sum, identical ordered edges have total absolute contribution at most $1/(N-1)$, as do reversed edges by Cauchy–Schwarz. Four distinct indices have matching probability $1/((N-1)(N-3))$. Their signed coefficient sum has magnitude at most $1+4N$: summing without restrictions between the two edges gives $(\sum_{i\ne j}u_i v_j)^2=(u\cdot v)^2\le1$, and the union of the four index overlaps has absolute sum at most $4N$ by $`\|u\|_1,\|v\|_1\le\sqrt N`$. All incompatible edge pairs have probability zero. Hence $`\mathbb E\|U^{\mathsf T}\Pi U\|_F^2\le Cd^2/N`$. Except with the asserted additional probability the matrix in (11) is at least $I/2$.

For any real vector $a$ of successive trace coordinates of an archimedean vector $v$, the Euclidean norm of the consecutive differences of the full phase list is at most $`2\|Aa\|_2`$, since centering does not affect differences. On the first $d$ differences and on the last $d$ differences the Vandermonde inverse used above recovers the embeddings of $(\alpha-1)v$ and $\alpha^{N-d-1}(\alpha-1)v$. Each conjugate obeys $|\sigma\alpha-1|\ge3^{-(d-1)}$ by $|P(1)|\ge1$ and the upper bound three for all other factors. The missing $d$ powers at the far end cost at most $2^d$. Consequently
```math
                 \|Sv\|\le e^{CD^2}\|Aa\|_2\le e^{C'D^2}\|Ba\|_2.     \tag{12}
```
For a counted character the block argument first places it close to an exact center. Subtract this center and take the unwrapped lift. As in (7), $`\|Ba\|_2\ll_t\varepsilon`$. Now (12) sharpens its scaled displacement to $e^{C_tD^2}\varepsilon$. All exact centers have order dividing $|P(1)|\le3^d$ by (9). The spacing argument in (6) thus gives $\gamma_M\ge r_p^2 e^{-C_tD^2}$ whenever the last mode falls in the small-cutoff regime. It does fall there at large $N$, since the deterministic upper bound for $\gamma_M$ has $\log(1/r_p)\ge cN/d\gg D^2m$. Counting these sharper balls with the exact number of centers in (9) proves the stated improvement in (2). The same argument in (8) gives the sharper error in $H$.

There are also deterministic leading terms for the random matching count and its last gap. On the event $`\|U^{\mathsf T}\Pi U\|\le1/2`$, (11) gives
```math
   \left|\log\frac{\det(B^{\mathsf T}B)}{\det(A^{\mathsf T}A)}\right|
                       \le 2\sqrt d\,\|U^{\mathsf T}\Pi U\|_F .
```
The right side is $O_{\Pr}(d^{3/2}/\sqrt N)=o_{\Pr}(1)$. Thus the prefactor $J/\sqrt{\det(B^{\mathsf T}B)}$ in (7) may be replaced by $|P(1)|/\sqrt{\det(A^{\mathsf T}A)}$ with relative error $o_{\Pr}(1)$.

For the last gap, let $L_0=(\alpha-1)^{-1}O^\vee$, the lattice of lifts of all exact fixed phases. One has $x\ne1$ at large $N$ because $0<|P(1)|\le3^d<p$. Thus $I$ and $(\alpha-1)O$ are comaximal and their intersection is $(\alpha-1)I$. Dualizing gives the lattice of all differences between lifts of prime characters and exact centers:
```math
        \Lambda=I^\vee+L_0=(\alpha-1)^{-1}I^\vee .
```
The dual-of-intersection identity follows directly by dualizing a sum of full lattices with a common finite-index sublattice. Let $\ell$ be the minimum of $`\|Aa\|_2`$ over nonzero elements of $\Lambda$, where $a$ denotes real trace coordinates. The minimum is positive since $A$ has full rank. A nonzero element of $L_0$ has at least one nonzero integer among its first $d$ consecutive phase differences, so its centered norm is at least $1/\sqrt2$. By (6), $\Lambda$ contains a nonzero prime-grid lift with centered norm at most $`C\sqrt N\,d r_p=o(1)`$. Hence its shortest vector lies outside $L_0$ and gives a nonprincipal prime character after adding a suitable exact center.

The Gram comparison (11) holds simultaneously in every direction with squared-norm relative error $O_{\Pr}(d/\sqrt N)$. The shortest vector gives a nonprincipal character with defect at most $`2\pi^2t\,\ell^2(1+o_{\Pr}(1))`$ by Taylor's formula. Conversely the actual last character has exponentially small defect by (6), so (5) subtracts an exact center. Its unwrapped displacement is a nonzero element of $\Lambda$. The same Taylor formula and (11) therefore give
```math
                       \frac{\gamma_M}{2\pi^2 t\,\ell^2}
                                       \longrightarrow 1               \tag{13}
```
in probability, uniformly over the indicated inputs. Both the ordinary centered Gram and this shortest-vector quantity are determined before the matching is drawn.

## Reading the degree and measure at one prime

Use the same $p,x$ at $N$ and at the even width $L=2\lfloor N/4\rfloor$, with any joint sampling that makes each individual matching uniform. Assume $d\le\log N$, as at the selected multiplier. Then $d\le2\log L$ for large $N$ and both estimates hold outside a union of the two exceptional events. Put $G_j=-\log\gamma_{M_j}$. One obtains
```math
       I=\frac{(N-1)G_L-(L-1)G_N}{N-L}
                       =\frac{2\log p}{d}+O_t(D^2m).
```
In particular $d$ is exactly the nearest integer to $2\log p/I$ for all large widths on that event. The rounding error before rounding is at most $C_t D^4m/\log p=o(1)$. With the recovered degree,
```math
        \widehat H=\frac{d(G_L-G_N)}{2(N-L)}
                         =H+O_t(D^3 N^{-1/3}).
```
This recovers the degree and logarithmic Mahler measure of the moving lift from two edge eigenvalues at one prime. It still permits those inferred measures to approach zero. [The selected prime and its bounded-measure lift](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md#what-a-short-minimizer-guarantees-at-full-width)
