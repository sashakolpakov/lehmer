# How recurrence errors affect one-step escape at a polynomial energy cutoff

Let $n=\lfloor\log_2p\rfloor$, $\mathop{\rm ord}_p(x)>p^{1/3}$, $Y(h)=\sum_{i<n}\sin^2(\pi h x^i/p)$, and $`D(b)=\{h:Y(h)\le b\}`$. Put $A(b)=D(b)\setminus D(b/2)$ and $`e(S)=|\{h\in S:xh\notin S\}|/|S|`$. Fix $0<\eta<1$ and a sufficiently large constant $C=C(\eta)$; take the polynomial cutoff $b=n^{-C}$. At every sufficiently large prime and every eligible multiplier with $|D(b)|\ge p^\eta$, the small-cutoff inverse gives a marked nontorsion unit polynomial $P$ of degree $d$ and logarithmic Mahler measure $H$. Uniformly over these marks,
```math
 \begin{split}
 e(D(b))&\ge \Psi(H)-o(H),
 \\ e(A(b))&\ge \Psi(H)-o(H),\qquad
      \Psi(H)=1-\frac4\pi\arctan(e^{-H}).
 \end{split}                                                             \tag{1}
```
The same bounds hold, for a sufficiently large absolute $C$, if one replaces the abundance hypothesis by the preliminary spectral test $\min_{h\ne0}Y(h)/n\le b n^{-12}$. That version uses the marked unit from the spectral-diameter inverse. The error terms are for fixed $C$ and, when relevant, fixed $\eta$. A more precise inequality below measures the additional loss caused by recurrence errors.

For example, the test and the statistic can both use just the annulus. For fixed sufficiently large $C$,
```math
  \liminf_{p\to\infty}\min_{\mathop{\rm ord}_p(x)>p^{1/3},\ |A(b)|\ge p^{9/16}}
        e(A(b))=\Psi(H_*),\qquad H_*=\inf_y\ln M(y),                       \tag{2}
```
with the infimum over nontorsion algebraic units and an empty minimum set to one. The equality survives deletion of any set of primes of relative density zero. This extends the one-step boundary criterion to a fixed power of the word length even when the low trajectories have several distinct recurrence errors. A uniform positive lower bound for (2) remains open. [Earlier exact-lift criterion](how-often-one-multiplicative-step-leaves-a-low-energy-spectral-set.md#the-sharp-constant-using-only-one-nonzero-annulus)

## A common recurrence at the tested energy

Under the abundance hypothesis the inverse gives $H<\ln 2$, $d\ll n/(C\ln n)$ and
```math
 nH+\tfrac12 d\ln(1/b)\le\ln(p/|D(b)|)+O(d\ln\ln n+1).                  \tag{3}
```
Under the preliminary test the diameter inverse gives $H\le\ln2$ and $d\ll n/(C\ln n)$ instead. All constants here are absolute. Each site is represented by its centered phase in turns. [Small-cutoff inverse](reading-the-mahler-infimum-from-one-interval-above-the-zero-eigenvalue.md#a-degree-bound-at-radii-that-approach-zero-faster) · [Diameter inverse and homogeneous lattice](../2026-12-11/which-recurrence-every-low-frequency-must-satisfy.md#the-short-common-recurrence)

There is an integer multiple $F=P Q$ with nonzero end coefficients, $k=\deg Q\le 1+8d/C$ and $`\sqrt b\,\|F\|_1=o(1)`$. To see this set $B=\lfloor n^{C/4}\rfloor$ and $l=d+1+\lceil8d/C\rceil$. All native words at a root $y$ of $P$ with $l$ digits from $0$ through $B$ take at most $(C_0(B+1)l)^d e^{lH}$ values, with an absolute $C_0$. Indeed each embedding coordinate has magnitude at most $Bl\max(1,|\sigma y|^{l-1})$; after scaling by the last factor the sup distance between distinct sums is at least $e^{-(l-1)H/d}$ by the norm of an algebraic integer. Packing gives the stated bound. It is less than $(B+1)^l$ for large $n$, since $(l-d)\ln(B+1)> d\ln(C_0l)+lH$. A difference of words gives the multiple. Removing any initial zero coefficients leaves degree at most $l-1$ and $`\|F\|_1\le lB`$. This construction uses the actual polynomial cutoff, even if the least energy is much smaller.

Every tested word is annihilated by $F$ over the reals: the shifted readings are integers by $F(x)=0\bmod p$, and their absolute values are $o(1)$. The same holds at any fixed constant multiple of $b$. It also holds for every centered word passing two consecutive tests, using its overlapping length-$`n`$ segments. Let $V_F\subset\mathbb R^n$ be the rational space of trajectories annihilated by $F$ and $E\subset V_F$ the space annihilated by $P$. Their dimensions are $d+k$ and $d$. For $L=\mathbb Z^n+p^{-1}\mathbb Z(1,x,\ldots,x^{n-1})$ write $L_P=L\cap E$. The slices of $L\cap V_F$ parallel to $E$ are indexed by the orthogonal projections $z$ onto $V_F\ominus E$. These projections form a lattice $\Gamma$ of rank $k$ because both spaces are rational. Equivalently a slice is specified by the integral length-$`(n-d)`$ error word $w=P(\mathrm{shift})v$. Distinct errors correspond to distinct projected points.

Form a directed edge $w\to w'$ if some $h,xh\in D(b)$ visit these two errors. This finite directed graph has at most one successor and at most one predecessor at each vertex. Indeed the last $n-d-1$ coordinates of $w$ equal the first $n-d-1$ coordinates of $w'$. Both satisfy $Q(\mathrm{shift})w=0$. Its nonzero end coefficients and $k<n-d-1$ determine any missing entry uniquely, in either direction. A constant $Q$ permits only the zero error.

## Mesh in the homogeneous slices

In the $d$-dimensional recurrence space use the Euclidean norm of the full $n$ phase readings. Write $R=\sqrt b/\pi$ and let $\delta R$ be an upper bound on the covering radius of $L_P$. Under either stated hypothesis and for sufficiently large fixed $C$ one has $\delta=O(n^{-2})$.

For the abundance hypothesis embed the trace-dual of the evaluation ideal $I=\ker(\mathbb Z[y]\to\mathbb F_p)$ in the real embedding space. It gives exactly $L_P$ on applying the $n$ consecutive traces. Place radii $r_\sigma=\sqrt b/(d\sqrt n\max(1,|\sigma y|)^n)$ make the trace norm of their product box at most $\sqrt b$. Their product with multiplicity is $V=b^{d/2}e^{-nH}/(d\sqrt n)^d$. By (3), $\ln(pV)\ge\ln|D(b)|-O(d\ln n)\ge(\eta/2)\ln p$ when $C$ is sufficiently large depending on $\eta$. The scaled dual lattice is the embedding of $I$ with reciprocal scaling, up to conjugating complex coordinates and the fixed real-coordinate convention. Every nonzero element of $I$ has norm divisible by $p$. Euclidean transference thus bounds the mesh relative to $R$ by $O(d(pV)^{-1/d})$. Since $d\ll n/(C\ln n)$ we can make this $O(n^{-3})$ by increasing $C$ depending on $\eta$. [Uniform norm and transference calculation](when-two-dilates-of-a-low-energy-annulus-add-to-every-residue.md)

Under the preliminary test the covering bound from the diameter inverse gives $\delta R\ll n^4\sqrt{\min_{h\ne0}Y(h)/n}$. The stipulated factor $n^{-12}$ gives $\delta\ll n^{-2}$. In either case $d\delta=O(n^{-1})$. The same mesh bounds hold relative to $R/\sqrt2$ after changing the constant. [Covering from shifts of a short vector](../2026-12-11/which-recurrence-every-low-frequency-must-satisfy.md#the-lattice-of-trajectories-satisfying-the-marked-recurrence)

## Intersections of slices with different radii and centers

In homogeneous power-basis coordinates, shifting one site and retaining $n$ readings has matrix $T=G_n^{1/2}UG_n^{-1/2}$ in orthonormal coordinates. Here $U$ is the transpose of multiplication by $y$ and $G_n$ is the sum of the first $n$ power columns times their transposes. It has determinant of absolute value one and singular values $t,1,\ldots,1,t^{-1}$ with $e^H\le t\le3$ for sufficiently large $C$. Indeed $0\le\ln t-H\ll d\ln n/n$ by the two-rank perturbation of $G_n$. The exact overlap fraction of a Euclidean ball with its image-preimage under this map is $\kappa(t)=4\arctan(1/t)/\pi$. [Finite Gram shift and planar integral](how-often-one-multiplicative-step-leaves-a-low-energy-spectral-set.md#comparing-the-finite-group-with-the-intersection-of-two-ellipsoids)

For Euclidean balls $B_r,B_s$ in $E$ the following stronger inequality holds for every displacement $c$:
```math
      |B_r\cap(c+T^{-1}B_s)|
                  \le\kappa(t)\sqrt{|B_r||B_s|}.                          \tag{4}
```
Replacing the displacement by zero increases the upper bound on volume: half the difference body of the intersection is contained in $B_r\cap T^{-1}B_s$, and Brunn–Minkowski bounds its volume from below by that of the original intersection. Diagonalize $T$ by singular value decomposition using ball invariance, and put $I(r,s)=|B_r\cap T^{-1}B_s|$. The function $I(e^a,e^b)$ is log-concave in $(a,b)$. In one orthant set each coordinate equal to $e^{v_i}$. The two constraints are $\sum e^{2(v_i-a)}\le1$ and $\sum t_i^2 e^{2(v_i-b)}\le1$. Their joint feasible set is convex in $(v,a,b)$; the Jacobian $e^{\sum v_i}$ is log-affine. Integration in $v$ preserves log-concavity by Prékopa's theorem. Moreover $I(r,s)=I(s,r)$ because $|\det T|=1$ and the multiset of singular values is unchanged by inversion. Midpoint log-concavity yields $I(r,s)\le I(\sqrt{rs},\sqrt{rs})$, which is the right side of (4). Radii zero follow by continuity.

On each edge $w\to w'$ the map from the first centered word to the second, in their affine slices, is the homogeneous shift $T$ plus a displacement depending on the edge. Indeed the first $d$ entries of the next word are fixed by the overlap. Differences within these slices obey $P$ and propagate by the linear shift. Both domain and image slices use the same full-window Gram norm. There is no restriction on their perpendicular distances or on the displacement in (4).

## Controlling the boundary of all slices at once

Write $W=\mathop{\rm covol}(L_P)$ in the full-word norm. For each slice, put
```math
       K_z(r)=\frac{\omega_d}{W}(r^2-\|z\|^2)_+^{d/2},\qquad
       K(r)=\sum_{z\in\Gamma}K_z(r).
```
Between the true energy and Euclidean radius there is relative error $O(b)$ at $R$ or $R/\sqrt2$, by the sine Taylor inequality. Thickening lattice points by Voronoi cells of $L_P$ in each slice costs at most $\delta R$ in radius, or $3\delta R$ after one shift. Thus at $r=R$ or $R/\sqrt2$, for a sufficiently large absolute $C_1$ and $\xi=C_1(b+\delta)$, individual ball counts are between $K_z(r(1-\xi))$ and $K_z(r(1+\xi))$. Indeed thickening the ambient radius enlarges the intrinsic slice radius by at least the same amount whenever the old slice was nonempty. The same upper operation for intersections followed by (4) bounds the retained count on an edge by
```math
       \kappa(t)\sqrt{K_z(r(1+\xi))K_{z'}(r(1+\xi))}.
```
All vectors in these small balls are unique centered representatives, and the two-successive-window test only restricts the intersection further.

Uniformly at both radii one has
```math
       K(r(1+\xi))/K(r(1-\xi))=1+o(H).                                  \tag{5}
```
If $d\le\ln n$, then $`\|P\|_1\ll2^d`$ forces zero readings of $P$ throughout even the enlarged balls, so only the homogeneous slice contributes to the lattice counts. For (5) itself a slice with positive enlarged volume has a homogeneous-lattice point within $\delta R$ of its nearest point to the origin, hence in a slightly larger ball, so it too has zero error. The remaining power of radii costs $O(d\xi)$.

For $d>\ln n$, points of $\Gamma$ with $`\|z\|\le0.8r`$ have their volume terms altered by a factor $1+O(d\xi)$ when comparing the two radii. For all other points, each term in the enlarged kernel is at most $(\omega_d/W)(0.65r)^d$ eventually. Meanwhile each point of norm at most $r/2$ contributes at least $(\omega_d/W)(0.85r)^d$ to the contracted kernel. The number of projected points out to $(1+\xi)r$ is at most $5^k$ times that within $r/2$: split modulo $5\Gamma$, subtract a representative in the larger ball in each occupied class, and divide by five. As $k\le1+8d/C$, these outer terms together are $O(e^{-c d})K(r(1-\xi))$ for some absolute $c>0$ when $C$ is large. This proves an error $O(d\xi+e^{-c d})$. Since $d\le n$ and $H\gg(\ln\ln(6n)/\ln(6n))^3$ by Dobrowolski and bounded-degree finiteness, both error estimates give (5). [Degree and measure inequality](https://doi.org/10.4064/aa-34-4-391-401)

## The cost of incompatible recurrence errors

Let $\mu_w$ be the actual proportion of $D(b)$ in error class $w$, and take its partial shift graph above. Then
```math
 e(D(b))\ge 1-\kappa(t)\sum_{w\to w'}\sqrt{\mu_w\mu_{w'}}-o(H).          \tag{6}
```
Indeed the nonnegative majorant masses $K_z(R(1+\xi))$ dominate the actual counts in every slice, and their total exceeds $|D(b)|$ by a relative $O(d\xi+e^{-cd})$ in the large-degree case or $O(d\xi)$ in the small-degree case. On dividing by $|D(b)|$ this is also their total absolute difference from the actual proportions. Cauchy–Schwarz and $|\sqrt v-\sqrt w|^2\le |v-w|$ show that replacing those majorants by $\mu_w$ in the edge sum costs at most a constant times the square root of this difference, since every row and column is used at most once. Even that square root is $o(H)$ by the preceding estimates. This proves (6). The sum is at most one. Its deficit from one equals half the sum of $(\sqrt{\mu_w}-\sqrt{\mu_{w'}})^2$ over the edges, plus half the combined masses of vertices missing incoming or outgoing edges. Thus recurrence classes which cannot be matched, or carry unequal mass before and after a shift, increase the escape lower bound.

Since $t\ge e^H$, (6) gives the ball statement of (1). For $d>\ln n$, pointwise $K_z(R/\sqrt2)\le2^{-d/2}K_z(R)$, so (5) and the same comparison at both radii show $|D(b/2)|/|D(b)|\le2^{-d/2}(1+o(H))$. Passing from the ball to its annulus then changes its directed boundary fraction by $o(H)$. For $d\le\ln n$ all lifts obey $P$ exactly, and the two balls have one-step escape $1-\kappa(t)+o(H)$ by the homogeneous cell comparison. Their inner-to-outer population ratio is $2^{-d/2}(1+o(H))\le1/2+o(1)$ as $d\ge2$. Under a permutation the directed boundary of a set is half its symmetric difference with its image. The triangle inequality for the two nested balls gives $|\partial A|\ge |\partial D(b)|-|\partial D(b/2)|$. This gives (1) also in this case, with no assumption about edges crossing both boundaries.

For (2) the lower bound follows from (1) since $H$ is bounded. For the other direction fix a unit below the height threshold $(7/16)\ln2$, take its radicals of arbitrarily large prime relative degree preserving $H$, and then let $p$ tend to infinity at high-order completely split reductions of each fixed radical. The native homogeneous ellipsoid at radius $\sqrt b/\pi$ has $p\exp[-nH-o(n)]$ points on the exponential scale. Exact lifts, vanishing mesh and the same count at $b/2$ show that the annulus passes the required abundance test. In both directions the inner ball maps into the outer ball because $t\to e^H<\sqrt2$ and the mesh and sine errors tend to zero. Consequently the annular escape tends to $(1+2^{-d/2})(1-2^{-d/2})^{-1}\Psi(H)$ for that fixed radical, by adding the two directed boundary counts. Let the radical degree tend to infinity and then $H$ to $`H_*`$. A fixed unit below the threshold exists, for instance the plastic cubic. The high-order reducing sets have positive relative density; taking limits in this order proves the same sharpness after density-zero deletion. [Radical and high-order reduction argument](how-often-one-multiplicative-step-leaves-a-low-energy-spectral-set.md#the-sharp-constant-using-only-one-nonzero-annulus)
