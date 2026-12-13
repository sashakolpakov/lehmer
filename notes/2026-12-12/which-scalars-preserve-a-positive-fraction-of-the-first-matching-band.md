# Which scalars preserve a positive fraction of the first matching band?

Take the prime, multiplier and first band $J_1$ of the explicit block matching. Let $A\subset\mathbb F_p^\times$ be its actual set of character indices. Put $d=[\mathbb Q(\alpha):\mathbb Q]$ for the degree of the lifted unit, $H=\ln M(\alpha)$, and $K=\mathbb Q(\alpha)$. We use $d\le\ln n$, $H\le(25/44)\ln2$, $2^n<p<2^{n+1}$, $k=\lceil\ln n\rceil$ and $N=4k\lfloor n/(4k)\rfloor$. Only these bounds and the marked reduction of $\alpha$ are needed. In particular any fixed unit with strict slack $H<\ln2$ can also be used for sufficiently large reducing primes at the natural width, with constants in the mesh bound allowed to depend on that slack. [The band and its finite prime selection](reading-the-degree-and-mahler-measure-from-two-explicit-matching-gaps.md#two-actual-annuli-of-one-graph-suffice)

For fixed $0<\eta<1$ form the set measured entirely in the prime cycle
```math
       D_\eta=\{y\in\mathbb F_p^\times: |A\cap y^{-1}A|\ge\eta |A|\}.
```
There is $c_\eta>0$, independent of the degree, with the following property for all sufficiently large inputs. For every list $y_i\in D_\eta$ and integer coefficients $c_i$ with $\sum_i|c_i|\le c_\eta\sqrt d$,
```math
    \sum_i c_i y_i=0 \quad\Longleftrightarrow\quad
                           \sum_i c_i y_i^{-1}=0 \qquad\text{in }\mathbb F_p.      \tag{1}
```
Thus inversion on all the dilations passing a fixed overlap test preserves additive relations of growing length. For large $d$, all equalities $a+b=c+f$ among these scalars have equal unordered pairs or $a+b=c+f=0$. Indeed, if their common sum is nonzero, (1) gives the equality of their products. A triple $a+b=c$ requires $(a/b)^2+a/b+1=0$. These restrictions apply however the passing dilations were chosen.

There is a stronger conclusion for Salem units. For fixed $\eta>1/2$ and sufficiently large Salem degree, all members of $D_\eta$ are reductions of units in a **single cyclic group up to sign**. In the order $O=\mathbb Z[\alpha]$ let $\beta>1$ generate its positive units of relative norm one at the Salem embedding. Then $\alpha$ itself is a power of $\beta$ when the expanding embedding is chosen. There is a uniform containment
```math
 D_\eta\ \subseteq\ \{\pm (\beta\bmod\mathfrak p)^j:
                                  |j|\ln\beta\le C_\eta\}.                         \tag{2}
```
For a fixed Salem source of sufficiently large degree, the cutoff is exact in the prime limit except at equality: the limiting overlap of each such fixed unit is $4\arctan(e^{-|j|\ln\beta})/\pi$. In particular the interval in the exponent has a definite geometric meaning. A uniform absolute bound on its length at a fixed threshold would imply a Salem gap. The cyclic description by itself allows $\ln\beta$ to tend to zero.

## Lifting a dense intersection

Use additive trace coordinates on the real algebra $K\otimes\mathbb R$. The finite characters lift to $\Lambda=I^\vee$, where $I=\ker(O\to\mathbb F_p)$ and the dual is for the trace pairing. Their quotient by $\Lambda_0=O^\vee$ is the character group of the prime cycle. Multiplying all frequency indices by $1-x^k$ leaves every overlap unchanged, so the retained readings are just the powers $\alpha^j$ for $`j\in R=\{0\le j<N:j\bmod 2k<k\}`$. Write
```math
 \|z\|_G^2=\sum_{j\in R}(\mathop{\mathrm{Tr}}(z\alpha^j))^2,\qquad
 S_\sigma=\max(1,|\sigma\alpha|^{N-1}),\qquad r=e^{-\sqrt n}/\pi.
```
This is a norm because $R$ contains the first $d$ positions. Write $E$ for its unit ball. A character passing the outer threshold has retained phases of distance $O(r)$ from zero. The monic recurrence extends these bounds to $e^{O(dk)}r$ at every site. The first $d$ centered phases specify a lift $z$ modulo $\Lambda_0$, and all centered phases then satisfy the real recurrence exactly: the sum weighted by the polynomial coefficients is integral and has magnitude $<1$. The lift is unique since a nonzero vector of $\Lambda_0$ has a nonzero integral reading among the first $d$. Taylor's bound $-\ln\cos^2(\pi v)=\pi^2v^2(1+O(v^2))$ shows that the outer set is between $\Lambda\cap (1-Cr^2)rE$ and $\Lambda\cap (1+Cr^2)rE$. The inner cutoff of the band removes a vanishing relative fraction by the two-annulus count. Differences in set size of relative order $o(1)$ change each normalized overlap by $o(1)$, uniformly in the dilation.

Here are the geometry estimates used below. In ordinary real Minkowski coordinates,
```math
 \|z\|_G\le C\sqrt{nd}\,\|Sz\|,\qquad
 \|Sz\|\le e^{C(d^2+dk)}\|z\|_G .
```
For the first estimate apply Cauchy-Schwarz to the embedding sum. For the second, the real recurrence bounds all $N$ readings by $`e^{O(dk)}\|z\|_G`$. Invert the Vandermonde matrix on the first and last $d$ consecutive readings. The conjugates have moduli at most two, the determinant has absolute value at least one by the integral discriminant, and cofactors are $e^{O(d^2)}$ by the row norms. The terminal block controls the expanding coordinates up to a factor $2^d$. In scaled coordinates $S\Lambda$ has covolume $`e^{(N-1)H}2^{-r_2}|\mathop{\mathrm{disc}}P|^{-1/2}/p`$, with $r_2$ complex places. Its covering radius is at most $e^{C(d+1)^2}(e^{(N-1)H}/p)^{1/d}$ by the algebraic norm and Minkowski's second theorem. Consequently the $G$-covering radius of $\Lambda$ divided by $r$ is at most $\exp(-c n/d)$ for large inputs. In particular the continuous and finite volumes of the outer ball agree up to relative $o(1)$ after dividing by the lattice covolume. [Uniform separation and covering in the prime grid](the-last-nonprincipal-eigenvalue-of-a-random-matching-at-a-moving-unit.md#the-prime-grid-in-the-scaled-archimedean-metric)

For each surviving $h$ let $z_h,z_{yh}$ be the small lifts. All pairs belong to the lattice of pairs in $\Lambda^2$ whose second residue equals $y$ times the first. This lattice has index $p$ in $\Lambda^2$. If two such pairs are linearly independent over $K$, multiply both by $1,\alpha,\ldots,\alpha^{d-1}$ to get $2d$ rationally independent vectors in that lattice. In $(S,S)$ coordinates the translated vectors and all original pairs belong to a box of radii $e^{C(d^2+dk)}r$; multiplication by one of these powers costs at most $2^d$. Counting lattice points of the box using the parallelepiped of the $2d$ independent vectors gives at most
```math
       p r^{2d} e^{-2(N-1)H+O(d^3+d^2k+d\ln(2d))}
```
points. In detail, count in each coset of the sublattice generated by the vectors using its disjoint fundamental cells. The union of cells lies inside a $(2d+1)$-fold enlargement of the box. Summing over the cosets replaces the sublattice covolume by that of the full lattice. The discriminant contributes $e^{O(d^2)}$. This is $o(|A|)$ by $\ln |A|=\ln p-NH-d\sqrt n+O((\ln n)^3)$, since the extra $d\sqrt n$ in the loss dominates the errors. Thus for any passing dilation, **every** surviving pair satisfies $z_{yh}=\theta z_h$ for one $\theta\in K^\times$. It is unique because the band excludes zero. This argument allows $|A|$ far above $\sqrt p$. [Related height formula at the square-root scale](../2026-12-09/the-number-field-height-of-every-rich-dilation-of-a-measured-power-interval.md)

## Bounded denominators and bounded distortion

Put $\Gamma=\Lambda\cap\theta^{-1}\Lambda$ and $b=[\Lambda:\Gamma]$, $b'=[\Lambda:\theta\Gamma]$. Both indices are at most $1/\eta+o(1)$. To see this, $\Lambda$ is generated by vectors of $G$-norm at most three times its covering radius. One way to prove generation is to subdivide any segment joining two lattice points into short pieces and round the subdivision points to the lattice. If the index is at least a fixed $B$, there are $B$ distinct cosets reached in at most $B-1$ steps by these generators, by connectivity of the quotient Cayley graph. Translate the surviving lifts into these cosets. They are disjoint and fit in $(1+o(1/d))rE$. Its lattice count is $(1+o(1))|A|$, by the mesh estimate. This proves the bound on $b$; use the surviving image for $b'$. In particular both indices equal one if $\eta>1/2$.

The multiplier ring of $\Lambda$ is $O$. Away from $p$ the trace dual equals $O^\vee=P'(\alpha)^{-1}O$ locally. At $p$, the discriminant is prime to $p$ because $`|\mathop{\mathrm{disc}}P|\le 4^{d(d-1)}<p`$ for large $n$. The order localized over $\mathbb Z_p$ is a product of unramified integer rings, and $I$ is principal in that product. The trace dual again has multiplier ring $O\otimes\mathbb Z_p$. Intersect the local conditions. In particular $b\theta,b'\theta^{-1}\in O$. Acting by $b\theta$ on any nonzero surviving character shows $\theta\bmod\mathfrak p=y$, since $b<p$ and $O$ acts on the prime character group via the marked evaluation. All the denominators of $\theta$ and its inverse are cleared by one integer $L_\eta$, for instance the factorial of $\lceil2/\eta\rceil$. For $\eta>1/2$ the lifts are units of $O$.

Let $T$ be multiplication by $\theta$ in coordinates making $E$ a Euclidean ball. Its absolute determinant is $b'/b$. The surviving proportion is at most $`\mathop{\mathrm{vol}}(E\cap T^{-1}E)/\mathop{\mathrm{vol}}(E)+o(1)`$ uniformly in $T$. Indeed count the surviving lifts using their disjoint Voronoi cells of $\Lambda$, each of radius at most the mesh. The intersection is inside $(1+O(r^2))rE$; its enlargement by the mesh changes volume by $`o(\mathop{\mathrm{vol}}(rE))`$ uniformly. For example monotonicity of mixed volumes bounds every positive-order term in the Steiner expansion by the corresponding term for the containing ball. Equivalently, partition the boundary of a convex body by the largest signed normal coordinate and bound the added volume along successive coordinate axes using its projections onto the coordinate hyperplanes of the containing ball. The mesh relative to $r$ is exponentially small.

Write $s_i$ for the singular values of $T$. Express the equal-level intersection volume as the integral of the minimum of the two unnormalized Gaussian densities with exponents $`-\|v\|^2/2`$ and $`-\|Tv\|^2/2`$, divided by the standard Gaussian integral. This follows by integrating their homothetic level sets. The minimum is bounded by the geometric mean. Evaluating its Gaussian integral gives
```math
 \eta-o(1)\le |\det T|^{-1/2}
          \prod_{i=1}^d\cosh(\ln s_i)^{-1/2}.
```
Hence $\sum_i\ln\cosh(\ln s_i)=O_\eta(1)$, and then $\sum_i(\ln s_i)^2=O_\eta(1)$, because each $|\ln s_i|$ is bounded. Eigenvalue log moduli are majorized by singular-value logarithms: apply the spectral-radius bound to every exterior power, with equality for the determinant. Convexity of the square gives the source-independent estimate
```math
             \sum_{\sigma:K\hookrightarrow\mathbb C}
                         (\ln|\sigma\theta|)^2\le C_\eta .               \tag{3}
```
Complex places count twice. This controls both tails of the conjugate moduli even when the degrees increase.

One can now keep the denominator in the observed fraction. Estimate (3) was obtained after bounding every singular value above and below. The convex intersection $E\cap T^{-1}E$ therefore contains $c_\eta E$. Since $\Gamma$ contains $b\Lambda$, its mesh is at most $b$ times that of $\Lambda$. Its covolume is $b$ times that of $\Lambda$. All its points in a slightly contracted $r(E\cap T^{-1}E)$ give simultaneous outer characters, since $b\theta\in O$ and $b<p$ identify the image residue. Removing either inner cutoff costs $o(|A|)$ by the individual band counts and invertibility of $y$. Together with the one-line statement this gives, uniformly for passing dilations,
```math
 \frac{|A\cap y^{-1}A|}{|A|}
       =\frac1b\frac{\mathop{\mathrm{vol}}(E\cap T^{-1}E)}{\mathop{\mathrm{vol}}(E)}
                               +o(1).
```

## Inversion on additive relations

Suppose $\sum c_i y_i=0$. Let $\theta_i$ be the corresponding lifts. The algebraic integer $L_\eta\sum c_i\theta_i$ vanishes modulo $\mathfrak p$. If nonzero, its norm is at least $p$. By (3) the norm is at most $(C_\eta\sum|c_i|)^d<p$ for $\sum|c_i|\le\sqrt d$ and $d\le\ln n$, hence $\sum c_i\theta_i=0$ in $K$. At each complex embedding its complex conjugate vanishes as well. Subtracting it from the inverse sum bounds the latter by $`\sum_i|c_i|\,2|\sinh(\ln|\sigma\theta_i|)|`$. By (3) the sum over all $\sigma$ of this last hyperbolic-sine factor for each $i$ is $O_\eta(\sqrt d)$, by Cauchy-Schwarz on the bounded logarithms. The arithmetic-geometric mean now gives
```math
     \left|N\left(L_\eta\sum_i c_i\theta_i^{-1}\right)\right|^{1/d}
                            \le C'_\eta\sum_i|c_i|/\sqrt d .
```
For sufficiently small $c_\eta$ this is less than one. Integrality implies an exact inverse relation, and reduction proves the forward implication of (1). The reverse follows because inversion permutes $D_\eta$ by symmetry of the intersection count.

## Relative units in reciprocal signatures

Suppose $\alpha$ is reciprocal and let $\iota$ be the automorphism of $K$ sending $\alpha$ to $\alpha^{-1}$. Let $v$ be the number of unit-circle conjugates, counting both members of a complex pair. On each of those embeddings $\sigma\iota$ is exactly complex conjugation of $\sigma$ on $K$. Thus $|\sigma(\theta\iota(\theta)-1)|\le C_\eta|\ln|\sigma\theta||$ there. Its value at the other embeddings is bounded by $C_\eta$. By (3) and arithmetic-geometric mean, a nonzero relative-norm defect would imply
```math
  1\le\left|N\big(L_\eta^2(\theta\iota(\theta)-1)\big)\right|
                      \le C_\eta^d v^{-v/2} .
```
Consequently $v\ln v>C'_\eta d$ forces $\theta\iota(\theta)=1$. This includes all Salem units of sufficiently large degree.

When $\eta>1/2$ the Salem lifts are integral units, all of whose compact absolute values equal one. Their logarithmic absolute values at the chosen real embedding form a discrete subgroup of $\mathbb R$: in any bounded interval all archimedean coordinates are bounded, including the second real one by the norm-one equation, and the order is a lattice. The kernel is $`\{1,-1\}`$ since this embedding is real, and the subgroup is nonzero since it contains $\ln\alpha$ at the expanding embedding. Its positive generator is $\ln\beta$. Estimate (3) at the real place gives (2).

For completeness consider sampling a fixed sufficiently high-degree Salem source at all large reducing primes. There are just finitely many possible units in (2) for this source. For a fixed $u=\pm\beta^j$, multiplication preserves $\Lambda$ and the marked quotient. The lifts in $rE\cap u^{-1}rE$ always contribute, giving a limiting lower bound by its volume fraction whenever the normalized matrices have bounded condition numbers. For a sequence on which the scalar passes, the one-line lemma gives the matching upper bound for the same lift; distinct members of the finite list have distinct residues at all sufficiently large reducing primes.

In this fixed-source limit the contracting and expanding real columns in the observation matrix defining $G$ are localized at opposite ends of $R$. Keep the contracting column unscaled, and divide the expanding column by $\alpha^{N-k-1}$, its last retained value. Their squared lengths tend to $1/(1-\alpha^{-2})$ by geometric summation. All compact columns have length of order $\sqrt{|R|}$. After this latter normalization their Gram matrix tends to the usual diagonal circle-coordinate Gram matrix: for any fixed quotient $z\ne1$ of different compact roots, each retained $k$-block contributes at most $2/|1-z|$ to the cross sum, so its normalized mean vanishes as $k\to\infty$. The same calculation gives orthogonality of the sine and cosine coordinates. The cross products of the normalized compact columns with each real column tend to zero by the geometric series bound. The two real columns have vanishing mutual product after scaling. Thus the singular values of multiplication by $u$ in $G$ tend to $e^{\pm |j|\ln\beta}$ and ones; its compact actions are rotations. The overlap of a Euclidean ball with its image under this limiting map is $4\arctan(e^{-|j|\ln\beta})/\pi$. One obtains it by slicing along the unchanged directions and integrating the two-dimensional disk by angle. For a fixed $u$, even when its limiting volume fraction is below $\eta$, no other small-lift branch contributes at large primes: the norm of its matrix in $G$ is bounded, and the difference between the two lifted readings is in $\Lambda_0$, whose first $d$ integral readings give $G$-norm at least one when nonzero. Hence the limiting overlap formula holds for every fixed $j$. [Two-dimensional angular overlap calculation](how-often-one-multiplicative-step-leaves-a-low-energy-spectral-set.md#the-exact-finite-dimensional-distortion)

One consequence for the Salem case is a finite-group test at any fixed $1/2<\eta<1$. A uniform bound on the number of passing scalars in these fixed-source prime limits would imply a uniform lower bound on Salem numbers. Indeed the powers $\alpha^j$ with $|j|\ln\alpha<\ln\cot(\pi\eta/4)$ all pass at large enough primes and have distinct residues there. Conversely a uniform Salem gap bounds $|D_\eta|$ via (2) in all sufficiently high degrees, since $\alpha\in\mathbb Q(\beta)$ forces $\mathbb Q(\beta)=K$, making $\beta$ itself Salem. At the finitely many smaller degrees there are only finitely many sources under the fixed bound on $H$, and (3) and integrality bound their lists in each field. This describes why almost preservation by many scalars is possible only along a single multiplicative progression in this signature.
