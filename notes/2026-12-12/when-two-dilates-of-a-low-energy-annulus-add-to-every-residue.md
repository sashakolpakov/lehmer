# When two dilates of a low-energy annulus add to every residue

Let $y$ be a fixed nontorsion algebraic unit, of degree $d$ and logarithmic Mahler measure $0<H<(\ln2)/2$. Let $u$ count its conjugates of modulus one, with complex places counted twice. At each prime admitting a reduction $y\mapsto x$, take $n=\lfloor\log_2p\rfloor$ and put
```math
 E_n(h)=\sum_{i=0}^{n-1}\sin^2(\pi h x^i/p),\qquad
 A=\{h\in C_p:1/2\le E_n(h)\le3/2\},\qquad L=|A|.
```
Then $L\asymp_y p e^{-nH}n^{-u/2}$. For any $a\in\mathbb Z[y]$ with nonzero reduction $\bar a$, set $J(a)=\prod_\sigma\max(1,|\sigma a|)$, over all $d$ embeddings, including multiplicities. Both $a$ and the reduction may vary with $p$.

* At every positive integer $k$, $|kA|\asymp_y\min(p,k^dL)$, and $kA=C_p$ whenever $k\ge C_y(p/L)^{1/d}$.
* Whenever $J=J(a)\le\max(L,p/L)$, one has
```math
 |A+\bar a A|\asymp_y\min(p,L^2,LJ),\qquad
 \sum_t r_a(t)^2\asymp_y L^2\max(1,L/J,L^2/p),                         \tag{1}
```
  where $r_a(t)$ counts ordered pairs in $A^2$ with sum $h+\bar a h'=t$.
* There are $c_y,C_y>0$ such that $C_y p/L\le J\le c_y L$ implies $A+\bar a A=C_p$. If both $LJ/p$ and $L/J$ tend to infinity, then
```math
                       r_a(t)=(1+o_y(1))L^2/p                             \tag{2}
```
  uniformly in the target residue, including zero. The limit is uniform as the smaller of the two displayed ratios tends to infinity.

For $a=y^j$, $j\ge0$, one has $J=e^{jH}$. Thus (2) holds simultaneously at all lags satisfying
```math
 jH-nH-(u/2)\ln n\longrightarrow+\infty,\qquad
 \ln p-nH-(u/2)\ln n-jH\longrightarrow+\infty.                         \tag{3}
```
There are linearly many such lags because $2H<\ln2$. For $0\le j\le n$, (1) instead gives $|A+x^jA|\asymp_y L e^{jH}$. These estimates measure the amplification at one multiplier and every sufficiently large prime reducing the chosen unit. Their constants depend on the unit. A uniform positive lower bound for $H$ remains open.

## Comparisons that need only the finite group

Write $`D_m(b)=|\{h:E_m(h)\le b\}|`$, with the power window starting at zero. For $`A_0=\{E_n\le b\}`$, $L_0=|A_0|$ and $0\le j<n$, one always has
```math
   L_0^2/D_{n+j}(8b)\le |A_0+x^j A_0|\le D_{n-j}(4b).                  \tag{4}
```
The square root of the energy is half the Euclidean chord distance of the vector of phases from the identity, hence is subadditive. Both summands have energy at most $b$ on the initial common window of $n-j$ sites, proving the upper bound. A common difference of $A_0-A_0$ and $x^j(A_0-A_0)$ has energy at most $4b$ on two windows shifted by $j$. After translating the window start by multiplication by $x^j$, its energy on the union of $n+j$ sites is at most $8b$. Thus there are at most $D_{n+j}(8b)$ common differences, each of which contributes at most $L_0^2$ to the mixed additive energy. Cauchy–Schwarz gives the lower bound. For a polynomial $F$ of degree at most $m<n$, the same chord inequality bounds the square root of the first $n-m$ sites' energy of $F(x)h$ by $`\|F\|_1\sqrt{E_n(h)}`$.

## A fixed bounded region for the entire annulus

Use the order $O=\mathbb Z[y]$, the evaluation ideal $I=\ker(O\to C_p)$, and the trace-dual lattices $\Gamma=O^\vee\subset\Lambda=I^\vee$. Thus $\Lambda/\Gamma$ parametrizes the $p$ characters and reduction of an algebraic multiplier acts by ordinary multiplication. In real embedding coordinates let $W$ have the scalar weight $(\sum_{i<n}|\sigma y|^{2i})^{1/2}$ on each place, using the same scalar twice for a complex place. Its determinant satisfies $\det W\asymp_y e^{nH}n^{u/2}$. For the real map $V_n(\gamma)=(\mathop{\rm Tr}(\gamma y^i))_{0\le i<n}$, all singular values of $V_nW^{-1}$ are bounded above and away from zero, uniformly for $n\ge d$. These facts follow by separating the Vandermonde columns at the contracting, expanding and neutral conjugates. [Trace lifts, scaled Gram matrix and ideal norm bounds](../../solved-conjectures/research/lehmer-mahler-measure/how-the-mahler-measure-governs-small-set-expansion-in-prime-fields.md#how-many-nonconstant-characters-have-polynomially-small-eigenvalue)

Every character of energy at most $3/2$ has a representative in a fixed bounded ball in $W$ coordinates. To verify this for the stated **fixed** cutoff, use the action $\sum_{i\in\mathbb Z}(1-\cos(2\pi t_i))$ of a bilateral character orbit. If $`e_*`$ is the minimum-action infimum over nonzero finite-action orbits (infinite if there are none), the action estimate gives $`He_*\ge2\ln2`$. In particular $`e_*>3`$. Write the phases in turns centered in $[-1/2,1/2]$. Their readings under the minimal polynomial recurrence are integers. The localized action lemma gives an integer $m_y$ such that any nonzero reading at distance at least $m_y$ from the endpoints forces action strictly above 3 in its neighborhood. Thus every recurrence reading of the middle word vanishes exactly over the reals. Its first $d$ centered phases give unique trace coordinates since the power basis is nonsingular. Extending by the real recurrence in both directions gives a lift of the original character; the leading and constant coefficients of the recurrence are units, so the extension also agrees modulo one with all original phases. Its first $d$ coordinates therefore restrict to the required character on $O$, placing the lift in $I^\vee$. The middle phases have bounded squared norm since $4t^2\le\sin^2(\pi t)$ for centered $t$. Extending across a bounded number of boundary sites by the fixed recurrence keeps this norm bounded in terms of $y$. The lower singular-value bound gives the asserted fixed ball. The argument also holds for native torus characters, with unrestricted real lifts. [Localized carry argument and action bounds, equations (4) and (5)](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#the-first-order-term-at-the-endpoint)

The annulus contains the image of a translate of a fixed smaller ball in $W$ coordinates. Choose a contracting real direction $v$ with $\mathop{\rm Tr}(v)=1/2$, using the real plane of a complex contracting place when necessary. Then $`\|Wv\|`$ is bounded and the real trajectory along $tv$, $0\le t\le1$, has energy zero initially and at least one at the other endpoint by its first observation. At a point of energy exactly one, a whole fixed-radius ball stays in the annulus: the change in square root of energy is at most $`\pi\|V_n\delta\|_2\ll_y\|W\delta\|_2`$. Enlarge the fixed outer ball if needed to contain these inner balls.

## Packing in rectangular boxes of all eccentricities

For any diagonal positive scaling $S$ in the embedding places, scalar on each complex plane, $S\Lambda$ has covolume $c_y\det S/p$. Its shortest nonzero vector is at least $c_y'(\det S/p)^{1/d}$. Indeed for $\gamma\in I^\vee$ one has $\gamma I\subset O^\vee$, and a fixed integer $b$ sends $bO^\vee$ into $O$. The positive integral index of $b\gamma I$ in $O$ gives $p|N(\gamma)|\ge b^{-d}$. Use the product bound by the $d$-th power of the Euclidean norm in the scaled coordinates. The same assertions for $S\Gamma$ hold with $p$ replaced by one. Minkowski's successive minima theorem now bounds the covering radius in both cases by a constant depending on $y$ times the covolume to the power $1/d$. Packing gives an upper bound $C_y(1+V)$ in every translate of a rectangular box of normalized volume $V$ (box volume divided by lattice covolume). If $V$ is larger than a sufficiently large fixed constant, every translate contains at least $c_y V$ lattice points, by tiling with Voronoi cells. Products of disks and intervals, with one radius per embedding place, are equivalent to these boxes with fixed constants.

In $W$ coordinates write $B$ for the product of the unit intervals and disks, and $\Lambda'=W\Lambda$, $\Gamma'=W\Gamma$. Put $M=p/\det W$. These lattices have covolumes comparable to $1/M$ and $p/M$, respectively. Since $M\to\infty$ and $M/p\to0$, the fixed outer box contains at most one representative of a given character for large $n$. Its points in $\Lambda'$ that satisfy the energy condition map bijectively onto $A$. The inner translated ball and the outer box give $L\asymp_y M$. Below, fixed multiples of $B$ account for the inner and outer radii. Multiplication by $a$ commutes with $W$, rotates complex planes, and scales each place by $|\sigma a|$.

## Positive folds and mixed additive energy

Let the inner translate be $z_0+cB$. Each lattice point $q$ of $kz_0+(ck/2)B$ is a sum of $k$ lattice points in $z_0+cB$: approximate $jq/k$ by its nearest $\Lambda'$ point for $1\le j<k$ and use the successive differences with endpoints $0,q$. The error per difference tends uniformly to zero as $M\to\infty$. The outer box gives the opposite containment up to its fixed radius. Counting in $kB$ gives order $k^d M$ before projection. Each residue has at most $C_y(1+k^d M/p)$ lifts in the outer box, by the packing bound on $\Gamma'$. Along with the trivial upper bound $p$, this proves the fold count. Once $k\ge C_y(p/M)^{1/d}$ the inner box after summation meets every prescribed residue class by the covering-radius bound for $\Gamma'$.

Let $B_+$ have radii $\max(1,|\sigma a|)$, and $B_-$ radii $\min(1,|\sigma a|^{-1})$. Their volumes are fixed dimensional constants times $J$ and $1/J$, respectively. The possible sums of the outer boxes lie in $C_y B_+$. Their number in $\Lambda'$ is $O_y(1+MJ)$, giving the upper bound on sumset size along with $L^2$ and $p$. To bound the energy, consider a common difference of $A-A$ and $\bar a(A-A)$. There are difference representatives $s,t$ in $C_y B\cap\Lambda'$ with $s-at=q\in\Gamma'$. There are $O_y(1+MJ/p)$ possibilities for $q$ in $C'_y B_+$. For fixed $q$, the possible $t$ lie in the intersection of $C_y B$ and $a^{-1}(C_y B-q)$, which if nonempty lies in a translate of $C'_y B_-$. Thus at most $C_y(1+M/J)$ such lattice vectors occur. Each possible common difference contributes at most $L^2$ to the energy. For every mask this proves
```math
       \sum_t r_a(t)^2\le C_y L^2(1+LJ/p)(1+L/J).                     \tag{5}
```
If $J\le\max(L,p/L)$, the extra term $LJ/p$ in the product is bounded by $\max(1,L^2/p)$. Cauchy–Schwarz and the sumset upper bounds now give both assertions in (1).

## Rounding the output and its splitting

For a target residue $t$, the pairs of representatives $(s,v)\in(\Lambda')^2$ with $s+av\equiv t\bmod\Gamma'$ form a translate of a lattice of index $p$ in $(\Lambda')^2$. Its covering radius in the fixed product box norm is at most
```math
              C_y\left((p/(MJ))^{1/d}+(J/M)^{1/d}\right).              \tag{6}
```
Indeed, from arbitrary centers $s_0,v_0$ choose a representative $q$ of the target whose difference $q-s_0-av_0$ is small in the $B_+$ norm. Its size there is at most $C_y(p/(MJ))^{1/d}$ by the covering bound for $\Gamma'$ in that scaling. Split the difference into a correction to $s_0$ on places with $|\sigma a|\le1$ and a correction divided by $\sigma a$ to $v_0$ on the other places. Both corrections have that same bound in the original box norm. Approximate the corrected $v_0$ by a $\Lambda'$ point $v$ within $C_y(J/M)^{1/d}$ in the $B_-$ norm. Then $s=q-av\in\Lambda'$ since $a\Lambda\subseteq\Lambda$. The second rounding moves both summands by at most $C_y(J/M)^{1/d}$ in the box norm. This proves (6). If its right side is sufficiently small compared with the inner ball radius, every target occurs inside the product of two inner balls. This proves full coverage throughout the stated range.

For the asymptotic in (2), the right side of (6) tends to zero. In $W$ coordinates let $\Omega_n$ be the intersection of the fixed outer box with the energy annulus. Its volume is bounded above and below. Moreover its boundary neighborhoods have volumes tending uniformly to zero with their thickness. To verify uniformity write the energy as $g_n(s)=\sum_i\sin^2(\pi\ell_i(s))$ for real linear forms $\ell_i$ with bounded Gram matrix, hence $`\sum_i\|\ell_i\|^2\le C_y`$. These functions extend holomorphically to $\mathbb C^d$, uniformly bounded there on any fixed compact set since $|\sin^2(\pi z)|\le C_R |z|^2$ for $|z|\le R$. Each subsequence has a further subsequence converging uniformly on compact sets to an analytic function $g$ with $g(0)=0$. Neither nonzero threshold can be identically attained by $g$, so each of its two corresponding level sets has Lebesgue measure zero. Uniform continuity on the outer box and this subsequence argument give the boundary assertion, also including the fixed faces of the box.

Voronoi cells of the pair lattice from (6) consequently count points in $\Omega_n^2$ by its volume divided by their covolume, with relative error tending to zero, uniformly in the translated lattice. The same statement holds for $\Lambda'$ on $\Omega_n$ since its covering radius is $O_y(M^{-1/d})$. The pair covolume is exactly $p$ times the square of the single covolume. The resulting ratio proves (2).

Finally, for any $s\ge2$ shifts with span $j\le n$ their sumset size lies between $c_y L e^{jH}$ and $C_y s^d L e^{jH}$, uniformly in their positions and with repetitions allowed. Divide out the smallest power and use (1) on the extreme pair for the lower estimate, translating it by fixed points from the other summands. All lift sums on the upper side lie in $C_y s B_+$ with $a=y^j$. Thus polynomially many dilates within the original window have exponential growth rate in their span given by $H$, up to $O_y(\ln n)$ in the logarithm. Full coverage in (3) after a longer lag is compatible with arbitrarily small positive $H$.

## Uniformity over all marked multipliers at a polynomial cutoff

Fix $\tau>0$ and let $A$ instead be the annulus $p^{-\tau}\le E_n(h)\le2p^{-\tau}$. There is $C_\tau$ such that, at every sufficiently large prime and **every** $x$ of order greater than $p^{1/3}$ for which $L=|A|>C_\tau$, the positive-fold estimates and (1), (2), (5), (6) hold with constants depending only on $\tau$. Here $y$ is the unit root of the unique marked polynomial on the finite list of degree $O(1/\tau)$ and $H\le\ln2$ provided by the very-low-frequency inverse. One uses its $d,H,u$ and computes $J(a)$ over its field. If its annular exponent is zero or negative then the counts on the finite list are uniformly bounded, so the condition on $L$ excludes all such cases. Distinct polynomials on the list cannot share a reduction root at sufficiently large primes by their pairwise resultants. [Very-low-frequency inverse, fixed-source ellipsoid and finite list](which-primes-have-many-eigenvalues-in-a-polynomially-small-energy-annulus.md)

For the remaining sources change the scaling to $S=p^{\tau/2}W$. The scale parameter is now $M=p/\det S\asymp_y p^{1-\tau d/2}e^{-nH}n^{-u/2}$, tending uniformly to infinity on this finite list. All relevant phases are initially small, so every integer recurrence reading vanishes without trimming boundary sites. The lifted annulus is between a translated inner ball and a fixed outer box in $S$ coordinates. More explicitly, its normalized energy there is the sum of $p^\tau\sin^2(\pi p^{-\tau/2}\ell_i(s))$, which on fixed compact sets differs from $\pi^2\sum_i\ell_i(s)^2$ by $O_y(p^{-\tau})$ from the Gram bound. The quadratic forms are uniformly positive definite by the lower singular-value bound. This gives both the inner ball and the uniform boundary-volume estimate at thresholds 1 and 2. The lattice and rounding arguments apply in the new coordinates, and finite-list compactness makes all comparisons uniform in the eligible mark.

## Products of the actual fixed-annulus frequencies

Return to the fixed annulus $[1/2,3/2]$. If $H<(\ln2)/4$, all translated products have uniform counts:
```math
 \#\{(h,k)\in A^2:(h-b)(k-d_0)=v\}
                   =(1+o_y(1))L^2/p
       \quad (b,d_0\in C_p,\ v\ne0).                                    \tag{7}
```
More generally, let $r$ be a fixed positive integer with $rH<(\ln2)/2$. For any $r$ invertible fractional linear maps on the projective line whose poles are distinct, including at most one affine map, the number of finite inputs away from the poles whose $r$ images all belong to $A$ is $(1+o_{y,r}(1))p(L/p)^r$, uniformly in the list of maps.

Here is a Fourier approximation at the actual cutoff. For every fixed $\epsilon>0$ sandwich $1_{\Omega_n}$ between two smooth functions taking values in $[0,1]$ with integral difference at most $\epsilon$ for all large $n$. In the scaled coordinates, convolve indicators of a fixed small erosion and enlargement of $\Omega_n$ with a smooth probability kernel supported in a ball of smaller radius. This works by the uniform boundary-volume estimate. The supports stay bounded and all derivative bounds depend only on $y,\epsilon$ and the differentiation order. Periodize these functions modulo $\Gamma'$ (their translated supports are disjoint for large $n$) and restrict to the finite subgroup. Their means on the subgroup differ from $L/p$ by at most $O_y(\epsilon L/p)+o_{y,\epsilon}(L/p)$ by the vanishing mesh of $\Lambda'$ and the lower bound on the volume of $\Omega_n$.

Their normalized Fourier coefficients have absolute sum bounded by $C_{y,\epsilon}$. Before restriction, the coefficients are the Euclidean Fourier transform of the compact smooth function on $`(\Gamma')^*`$ divided by $\mathop{\rm covol}(\Gamma')$. The dual lattice is a fixed-coordinate version of $W^{-1}O$ under the trace pairing. Its shortest vector has norm at least $c_y(\det W)^{-1/d}$ by the norm of a nonzero algebraic integer. Consequently it has $O_y(1+R^d\det W)$ points of length at most $R$. Uniform Fourier decay and $\mathop{\rm covol}(\Gamma')\asymp_y\det W$ give the asserted bound; restriction to the subgroup only sums coefficients over fibers.

Expand the products of the smooth majorants or minorants on the $r$ images. The constant term is $(p+O(r))$ times the product of their finite means. Every term with a nonzero Fourier index has character sum $O_r(\sqrt p)$. A nonzero coefficient at a finite pole gives a rational phase with a simple pole, so the additive Weil bound applies. With only the affine coefficient nonzero, the complete linear sum vanishes before removing the finitely many excluded inputs. The total error is $O_{r,y,\epsilon}(\sqrt p)$. As $p(L/p)^r\gg_y p^{1-rH/\ln2}n^{-ru/2}$, it dominates this error under the strict inequality on $rH$. Letting $\epsilon$ decrease to zero proves the claim. To get (7) use the identity map and $h\mapsto d_0+v/(h-b)$. [Distinct-pole Weil estimate, equation (3)](../../solved-conjectures/research/lehmer-mahler-measure/when-products-of-nearly-lossless-frequencies-are-uniform-at-every-residue.md#counting-lists-of-fractional-linear-maps)

Lehmer's degree-ten Salem number $y=1.176280818\ldots$ satisfies $y^4<2$. At every sufficiently large reducing prime its annular modes therefore satisfy (7). They also supply $(1+o_y(1))L^2/p$ representations of every residue, separately, as $h+x^{2n}k$ and as $h+x^{3n}k$ by (3). This example uses a fixed, known algebraic unit. [McKee and Smyth, degree-ten polynomial and Salem root](https://arxiv.org/pdf/math/0308213#page=1)

## An all-prime theorem with the field and degree allowed to vary

Fix $0<\epsilon<1/2$. Let $1\le\omega\le\sqrt n$, $b=\exp(-n/\omega)$, and take any multiplier of order at least $(\log_2p)^2$ such that $D_n(b)\ge p^{1/2+\epsilon}$. Use the actual annulus $`A=\{h:b/2\le E_n(h)\le b\}`$. The small-cutoff inverse supplies a marked nontorsion unit $y$ with degree $d$ and log measure $H$. For **every** $a\in\mathbb Z[y]$ with nonzero reduction and
```math
               |\ln J(a)-(\ln p)/2|\le (\epsilon/2)\ln p
```
one has
```math
    \#\{(h,k)\in A^2:h+\bar a k=t\}=(1+o_\epsilon(1))\,|A|^2/p         \tag{8}
```
at every $t\in C_p$. The convergence is uniform in prime, multiplier, cutoff, marked source, admissible mask and target as $p\to\infty$. The annulus is populated and every target occurs. This covers $a=y^j$ for the full interval of integer lags specified by $\ln J=jH$. The last section determines such a lag from two ordinary ball counts at the same prime. One can also take the ordinary integer multiplier $a=\lfloor p^{1/(2d)}\rfloor$, for which $\ln J=d\ln a=(\ln p)/2+o(1)$ in this range.

Indeed, the finite inverse gives, for absolute $C,A_0$,
```math
 nH+(v-C)d\le \ln(p/D_n(b))+C,\qquad
           v=\tfrac12\big(n/\omega-\ln(A_0\ln n)\big).
```
Thus $d\le ((1-2\epsilon)\ln2+o(1))\omega$, uniformly, and $H<\ln2$. If $P$ is the minimal polynomial then $`\|P\|_1\le 2^d e^H`$. Since $\omega\le\sqrt n$ and $(\ln2)^2<1/2$, this gives $`\|P\|_1\sqrt b=o(1)`$. At every frequency in the ball the centered real phases have squared norm at most $b/4$, by the chord inequality. Every integer reading of the recurrence therefore vanishes, and the real tape lifts to one trace-dual lattice point exactly as before. Two lifts of norm $O(\sqrt b)$ with the same reduction must agree: their trace difference is integral at all sites and has Euclidean norm below one, and the first $d$ phases determine the lift. [Pointwise inverse at a shrinking radius, equation (8)](reading-the-mahler-infimum-from-one-interval-above-the-zero-eigenvalue.md#a-degree-bound-at-radii-that-approach-zero-faster)

To control the mesh without a source-dependent constant, put $`q(v)=\|V_n(v)\|_2/\sqrt b`$. Give each embedding place the radius
```math
   R_\sigma=\frac{\sqrt b}{d\sqrt n\max(1,|\sigma y|)^n},\qquad
   V=\prod_\sigma R_\sigma
     =b^{d/2}e^{-nH}/(d\sqrt n)^d .
```
The product here counts both complex embeddings. The box with these radii lies in the unit $q$-ball by the trace formula, and the same holds for any constant multiple with correspondingly enlarged radius. For any embedding radii $s_\sigma$, the Euclidean dual to the lattice obtained by scaling $I^\vee$ by $1/s_\sigma$ is the trace embedding of $I$ scaled by $s_\sigma$. Complex coordinates carry the ordinary factor two and complex conjugation. Every nonzero element of this dual has Euclidean length at least $(p\prod_\sigma s_\sigma)^{1/d}$, by divisibility of its field norm by $p$. For $O^\vee$ the same bound holds with $p$ replaced by one. The Euclidean transference bound $`\mu(\mathcal L)\lambda_1(\mathcal L^*)\le C d`$ converts these estimates to covering radii; the block supremum norm is at most Euclidean length. [Euclidean transference bound](https://arxiv.org/pdf/1907.09020#page=1)

Round the output with radii $R_\sigma\max(1,|\sigma a|)$ in $O^\vee$, then the second input with radii $R_\sigma\min(1,|\sigma a|^{-1})$ in $I^\vee$, as in (6). The covering radius of each translated pair lattice in the product $q$ norm is at most
```math
         C d\big((VJ)^{-1/d}+(pV/J)^{-1/d}\big).
```
Now $\ln(1/V)\le\ln(p/D_n(b))+O(d\ln n)$ by the inverse estimate. Since $d=O(\sqrt n)$, the two logarithms $\ln(VJ)$ and $\ln(pV/J)$ are both at least $(\epsilon/3)\ln p$ eventually. The pair mesh is therefore $O(d\exp[-c_\epsilon n/d])$; the single lattice has the same upper bound. Passing from the maximum of the two $q$ norms to their Euclidean product costs only $\sqrt2$.

On the lifted annulus the sine Taylor bounds put $q$ between the radii $1/(\pi\sqrt2)$ and $1/\pi$, with relative endpoint errors $O(b)$. Conversely, lifts between the appropriately contracted radii belong to the annulus. One can sandwich using these concentric quadratic annuli because all true annular frequencies have the small lift proved above. In the $q$ norm the relative volume error on moving either radius by $O(b+\delta)$ is $O(d(b+\delta))$ whenever $d(b+\delta)=o(1)$: use the $d$-th powers of the radii, with inner-to-outer ratio $1/\sqrt2$. This applies to the single annulus and its square for the mesh $\delta=O(d\exp[-c_\epsilon n/d])$. Counting by Voronoi cells on the single lattice and on each translated pair lattice gives relative errors tending to zero uniformly, and the index $p$ of the latter in the pair product gives (8). In particular the relative lower estimate is positive for all sufficiently large $p$.

There is a choice of lag based solely on finite counts when $\omega=\ln n$ and the order exceeds $p^{1/3}$. Set $s=e^{-\sqrt n}$, $K=\lfloor n/(4\ln n)\rfloor$ and
```math
    \widehat H=-K^{-1}\ln\left(
       \frac{|\{h:E_n(h)\le s,\ E_n(x^Kh)\le s\}|}{D_n(s)}\right).
```
The two-window retention estimate for this same witness gives $\widehat H=H+O((\ln n)^2/n)$. Its proof uses the unit from the displayed inverse above. Dobrowolski and $d=O(\ln n)$ imply that the error is $o(H)$ uniformly. Consequently $j$ nearest to $(\ln p)/(2\widehat H)$ is admissible in (8), as is every $j$ with $|j\widehat H-(\ln p)/2|\le(\epsilon/3)\ln p$. For general $\omega\le\sqrt n$, the witness-based lags have $j\ll n(\ln n/\ln\ln n)^3$ by the same degree bound and Dobrowolski, so these lags fall below the specified multiplicative order. [Two-window retention rate, equation (9)](how-often-one-multiplicative-step-leaves-a-low-energy-spectral-set.md#exponential-retention-over-a-growing-number-of-steps)

## A lag from two ball counts throughout the varying-degree range

Under the hypotheses of (8), define solely from the prime group
```math
 \widehat d=\mathop{\rm round}\!\left(\log_2\frac{D_n(b)}{D_n(b/4)}\right),\qquad
 H_0=\frac1n\left(\ln\frac{p}{D_n(b)}
                         -\frac{\widehat d}{2}\ln(1/b)\right).
```
Uniformly throughout $1\le\omega\le\sqrt n$, for sufficiently large $p$ one has
```math
               \widehat d=d,\qquad H_0=H+O(d\ln n/n)=H(1+o_\epsilon(1)).
```
In particular (8) holds with $a=y^j$ for $j$ nearest to $(\ln p)/(2H_0)$, and more generally for every $j$ with $|jH_0-(\ln p)/2|\le(\epsilon/3)\ln p$. Equivalently the completely finite prescription uses the multiplier $x^j$. The integer multiplier $\lfloor p^{1/(2\widehat d)}\rfloor$ works as well.

Indeed, the single-lattice cell comparison applies also to the two cumulative balls. Their radii in the $q$ norm are respectively $1/\pi$ and $1/(2\pi)$ up to relative errors $O(b)$, and the mesh above is $o(1/d)$. The counts therefore have ratio $2^d(1+o_\epsilon(1))$, proving exact degree recovery. For the absolute volume, take the coordinates of a character on the integral power basis. Then the period lattice is $\mathbb Z^d$ and the evaluating character lattice has covolume $1/p$. If $V$ is the integer matrix whose $n$ columns give the powers through $y^{n-1}$ in that basis and $G=VV^\top$, the ellipsoid volume yields
```math
 \ln\frac{p}{D_n(b)}
    =\frac d2\ln(1/b)+\ln\sqrt{\det G}+O(d\ln(2d)).
```
The error accounts for the unit Euclidean ball volume and the $\pi$ in the radius. Cauchy–Binet gives $\sqrt{\det G}\le\binom nd^{1/2}d!e^{nH}$: the power-basis minor is the determinant of the corresponding conjugate evaluations divided by the Vandermonde determinant of absolute value at least one, and every term upstairs has modulus at most $e^{nH}$. For the lower bound write $V=[I\ B]$. The kernel lattice has basis the columns of $[-B;I]$, so its covolume is $\sqrt{\det(I+BB^\top)}=\sqrt{\det G}$. Another integral basis consists of the $n-d$ shifts of the monic minimal polynomial. The outer-factor triangular minor gives their covolume at least $e^{(n-d)H}$. It follows that $|H_0-H|\le C d\ln n/n$. Finally $d\ll\sqrt n$ and Dobrowolski gives $H\gg(\ln\ln(6n)/\ln(6n))^3$ uniformly. This proves the relative error and the finite prescriptions. [Power-basis minor bound](../../solved-conjectures/research/lehmer-mahler-measure/how-many-characters-stay-close-to-one-along-geometric-powers.md#a-lower-bound-from-a-power-basis) · [Outer-factor shift determinant](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

### Larger cutoff parameters

The relative asymptotic (8) and the two-count lag prescription also hold for
```math
               1\le\omega\le c_0(n/\ln n)^{2/3}
```
with a sufficiently small absolute $c_0>0$. In this range the inverse again gives $d=O(\omega)$ and $H<\ln2$. The bounded-measure irreducible coefficient estimate $`\ln\|P\|_1\le C\sqrt d\ln(2d)`$ ensures $`\|P\|_1\sqrt b=o(1)`$: it suffices that $C'\omega^{3/2}\ln(2n)\le n/4$, which holds with the specified $c_0$. Thus all centered tapes still lift. Here $d\ln n=o(n)$, the meshes still satisfy $d^2\exp(-c_\epsilon n/d)=o(1)$, and $d\ln n/n=o(H)$ by Dobrowolski. The proofs of (8) and degree recovery therefore apply. [Coefficient estimate for bounded-measure irreducibles and its recurrence consequence](../2026-12-11/which-recurrence-every-low-frequency-must-satisfy.md#the-short-common-recurrence)

The full-coverage conclusion $A+\bar a A=C_p$ holds at every eligible prime in the larger range $1\le\omega\le n/(C_\epsilon\ln n)$ for a sufficiently large constant $C_\epsilon$. In particular the cutoff can be the fixed negative power $b=n^{-C_\epsilon}$. The hypotheses on $D_n(b)$ and $J(a)$ are unchanged. The inverse gives $d\le C'\omega$ there with an absolute $C'$, hence $O(d\ln n)$ in the bound for $\ln(1/V)$ is at most $(\epsilon/4)\ln p$ upon increasing $C_\epsilon$. Both roundings have total $q$-error $O(d e^{-c_\epsilon n/d})=o(1)$, after a further increase if needed.

For this inclusion one needs only an inner region. In the real lift choose a center $z$ with $q(z)=\sqrt{3/4}/\pi$. The energy there is $(3/4+O(b))b$ by Taylor's formula. A fixed small $q$-ball about $z$ therefore projects inside $A$, using the chord metric to control the change in square root of energy. The two roundings approximate $(z,z)$ in this product of inner balls in every target coset. This last proof requires no assertion about lifting every member of $A$.
