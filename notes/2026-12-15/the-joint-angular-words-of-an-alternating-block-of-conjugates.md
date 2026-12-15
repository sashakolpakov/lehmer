# Joint angular words in a block of conjugates

Let $P$ be the monic minimal polynomial of a reciprocal nontorsion algebraic unit $x$ of degree $d$ and put $H=\log M(P)$. Select a set of $b\ge4$ distinct conjugates such that its setwise stabilizer in the splitting group induces all even permutations on these $b$ roots. Fix $t\le b-2$ different roots from the set, in order. Under a uniformly chosen simultaneous Galois embedding read the argument of each of the $t$ images in a partition of the circle into $m\ge2$ equal half-open arcs. The offsets may be different at every coordinate. Write $\nu$ for the resulting probability on $m$-letter words of length $t$ and $U$ for the uniform probability there.

**Theorem.** Suppose $M(P)<1.177$. The relative entropy in natural logarithms satisfies

~~~math
 D(\nu\Vert U)\ \le\ \frac{100 t m^2\log^2(2b)}{b}
                 +\frac{m t(t-1)}{2(b-1)(b-t+1)}.                       \tag{1}
~~~

Every one of the $m^t$ words occurs whenever

~~~math
                t\le \min\big(b-2,\ b/m-10\sqrt b\log(2b)\big).         \tag{2}
~~~

For example, every prescribed binary word of length $\lfloor b/3\rfloor$ occurs for sufficiently large $b$, with arbitrary choices of the testing semicircles. At every $t=o(b/\log^2 b)$ the entire binary distribution tends to uniform in total variation by (1) and Pinsker's inequality. These are joint tests on a single embedding shared by all coordinates.

## The averaged angular distribution inside the block

Let $S$ denote the selected set of $b$ roots. Under a uniform splitting-field automorphism $\sigma$ form the monic polynomial $Q_\sigma(T)=\prod_{g\in S}(T-\sigma g)$. It has algebraic integer coefficients and nonzero discriminant. The product of its discriminants over the whole splitting group is the nonzero rational integer norm of $\mathrm{disc}(Q_{\rm id})$. Hence the mean of $\log|\mathrm{disc}(Q_\sigma)|$ is nonnegative. Each root has the uniform marginal distribution on all $d$ conjugates of $x$, so $\mathbb E\log M(Q_\sigma)=bH/d$. Also every $Q_\sigma$ uses a subset of the original roots, giving $\sum_{g\in S}|\log|\sigma g||\le2H<1/2$.

Fold each root of $Q_\sigma$ outside the disk to its inverse conjugate, keeping the argument, and denote all $b$ folded points by $z_i=r_i e^{i\theta_i}$. They satisfy $r_i>1/2$ and $\sum_i(1-r_i)\le2H$. Define

~~~math
 E_\sigma=\sum_{k=1}^{b}\frac{1}{k}\left|\sum_i z_i^k\right|^2 .
~~~

The folded Vandermonde energy estimate applies to each individual list before using integrality. Multiplying the pair inequalities, smoothing by $e^{-1/b}$ and inserting the diagonal terms gives

~~~math
 E_\sigma\le \exp(1)\left(2(b-1)\log M(Q_\sigma)
      -\log|\mathrm{disc}(Q_\sigma)|+(b-1)/2+b\log(b+1)\right).
~~~

Averaging now gives $\mathbb E E_\sigma\le6b\log(2b)$. This uses integrality only after taking the product over embeddings. The coefficient field of an individual block polynomial may have arbitrarily large degree. [Vandermonde and diagonal estimates](separated-conjugates-in-a-prescribed-angular-interval.md#the-discriminant-bounds-a-smoothed-angular-energy)

Let $\delta_\sigma$ be the supremum over arcs of the absolute difference between their normalized lengths and the fractions of the $b$ root arguments in them. Use normalized circular Haar measure. Smooth each point first by its Poisson kernel and then by the Fejér kernel of order $b$. With $\epsilon=1/\sqrt b$, the total mass from inside an arc that can escape the enlargement by $2\epsilon$ is at most $\pi(2H+1)/\epsilon$. This follows by bounding the kernels at displacement $v\in[-\pi,\pi]$ by $\pi^2(1-r_i)/v^2$ and $\pi^2/(bv^2)$, respectively. Boundary points of the disk use a point mass for the first kernel. The enlargement raises the target constant mass by at most $2b\epsilon/\pi$. For a deficit use the complementary arc. The absolute value of the $`k`$th nonconstant Fourier coefficient of any arc indicator is at most $1/(\pi k)$. The smoothed density has frequencies below $b$, equal to the folded moments times multipliers of modulus at most one. Cauchy–Schwarz therefore gives

~~~math
 b\delta_\sigma\le6\sqrt b+(2/\pi)\sqrt{(1+\log b)E_\sigma},
 \qquad
 \mathbb E\delta_\sigma^2\le 100\log^2(2b)/b.                           \tag{3}
~~~

The latter follows by squaring with $(u+v)^2\le2u^2+2v^2$ and using the mean energy bound. The discrepancy bound is uniform in the location of every arc. [Smoothing individual conjugate arguments](a-finite-degree-cutoff-from-the-angular-discrepancy-of-a-cyclic-word-relation.md#a-degree-bound-for-a-union-of-arcs-with-arbitrary-endpoints)

## Sampling distinct labels under one embedding

Condition on a coset of the block stabilizer. The target block $\sigma S$ is fixed. The $t$ images are uniform ordered distinct roots of that block, since $A_b$ is transitive on ordered lists of at most $b-2$ distinct labels. One can extend any assignment of the labels to an even permutation by adjusting parity at two unused positions.

Fix the offset of the partition for the next coordinate after $i$ labels have been sampled. Write $u_a$ for the block fraction in cell $a$ and $Z_a$ for the number of those $i$ labels in this cell, for $a=1,\ldots,m$. The conditional probabilities for the next letter given the actual previous roots are $p_a=(bu_a-Z_a)/(b-i)$. Sampling without replacement gives $\mathbb E Z_a=i u_a$ and $\mathrm{Var}(Z_a)=i u_a(1-u_a)(b-i)/(b-1)$ by summing indicator variances and covariances. Consequently

~~~math
 \mathbb E\sum_a(p_a-1/m)^2
 \le m\delta_\sigma^2+\frac{i}{(b-1)(b-i)} .
~~~

The relative entropy from the uniform next letter is bounded by $m\sum_a(p_a-1/m)^2$ using $\log v\le v-1$. Conditioning on the previous letters instead of their actual root labels replaces the conditional law by a mixture. Convexity of relative entropy preserves the upper bound. Sum the conditional entropies over $i=0,\ldots,t-1$ by the chain rule and use (3), averaging over cosets by the same convexity. This proves (1).

For (2), choose a coset with $\delta_\sigma\le 10\log(2b)/\sqrt b$, which exists by (3). Every cell at every one of the selected offsets contains at least $b/m-10\sqrt b\log(2b)$ labels. For an arbitrary prescribed word, assign the roots successively. At step $i+1$ at most $i<t$ labels have been used. Each desired cell therefore has an available root. Transitivity realizes the entire assignment under a single embedding.

## A certificate on the original cyclic subset sums

For $y\in\mathbb F_p^\times$ write $Y_n(y)$ for the number of sums of subsets of $1,y,\ldots,y^{n-1}$. Take the gcd of all the nonzero differences of equal binary words at a measured width $a$, or count $2^n$ directly if the words at that width are distinct. Let $P$ as above divide this gcd. If one joint word is missing in the range (2), or if its distribution has relative entropy exceeding (1), then $M(P)\ge1.177$ and

~~~math
                        Y_n(y)\ge 1.1768^n\qquad(1\le n\le a).
~~~

Indeed every equality of cyclic words of length $n\le a$ holds at $x$ by padding with zeros and using the common factor. The available large-measure binary bound applies at every native width. For offsets given by roots of unity, the missing-word test only requires finite group actions, comparisons of algebraic phases and the equality partition. Its conclusion holds at every prime passing the test. [Collision gcd and cyclic surjection](a-finite-degree-cutoff-from-the-angular-discrepancy-of-a-cyclic-word-relation.md#returning-to-the-original-binary-words) · [Large-measure estimate](which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md#comparing-exponential-growth-with-an-explicit-remainder)

Every sufficiently high-degree *power-stable* reciprocal source of measure below $1.177$ has such a block with $b\gg d/(\log(2d))^{26}$. Here power-stability means that every positive power has degree $d$. The splitting-group theorem supplies blocks of reciprocal pairs, with an orientation of a block admitting ordinary alternating permutations. The argument uses the orientation supplied by that theorem. The size estimate follows from the degree of the joint field of two distinct oriented labels. In particular there is a block on which the total variation conclusion holds for every $t=o(d/(\log d)^{28})$ at fixed $m$, and all words of length up to $\lfloor b/(2m)\rfloor$ occur for large $d$. [Alternating actions and orientations](../../research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md#the-signs-on-reciprocal-pairs) · [Block-size bound with exponent 26](../2026-12-14/when-the-conjugates-of-complex-conjugation-detect-a-salem-unit.md)

Every proper subset of the oriented block is multiplicatively independent modulo torsion in the power-stable case. To see this, map $\mathbb Q^b$ to the rational vector space generated by the conjugates modulo torsion, using the selected roots as basis images. The kernel is invariant under $A_b$. The augmentation subspace of coordinate sum zero is irreducible for $A_b$ when $b\ge4$, by double transitivity. It cannot lie in the kernel, since the quotient of two distinct roots is nontorsion by power-stability. Subtracting from a relation its group average shows the coefficient vector must be constant. A relation supported on fewer than $b$ labels must therefore vanish. Power-stable sources suffice in the small-measure reduction by relative norm descent. The current joint-word estimates still allow their measures and binary growth rates to approach one. [Independence in an oriented block](../2026-12-09/which-rational-functions-of-a-slow-conjugate-tuple-can-remain-slow.md) · [Stable-degree descent](../2026-12-14/the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md)

For an arbitrary reciprocal factor $P$ of the cyclic collision gcd one may run the same angular tests on its normalization. Partition its conjugates by quotients which are roots of unity and take the product $\gamma$ of one complete class. The conjugates of $\gamma$ are the distinct class products, since products from different classes have nontorsion quotient. Each class has the same size by transitivity, and all members of a class have the same modulus. Hence $M(\gamma)=M(P)$ and every power of $\gamma$ has the same degree as $\gamma$. A failure of the joint-word tests for its minimal polynomial forces $M(P)\ge1.177$ and gives the full original bound $Y_n(y)\ge1.1768^n$, even at unbounded degree loss under normalization. The common factor used for the cyclic surjection is still $P$. [Normalized class products and Mahler measure](../2026-12-14/the-only-rotated-gcd-profile-left-at-small-measure.md)

## Arbitrary lists of distinct reciprocal pairs at a power-stable source

In the power-stable small-measure regime, write $h=d/(2b)$ for the number of blocks of reciprocal pairs. One can choose one orientation in each block so that the splitting group contains a subgroup acting as the product $A_b^h$ by ordinary permutations on all the oriented lists. This is explicit in the case where the sign kernel contains the independent even sign changes. In the other case the local orientation theorem supplies two intrinsic halves per block and only blockwise constant sign changes. Restrict to the preimage of the block-fixing unsigned product $A_b^h$. Its sign vector on the $h$ blocks is a homomorphism into an abelian group in these orientations. The commutator subgroup has trivial signs and still projects onto the perfect group $A_b^h$ for $b\ge5$. Its action is therefore the required pure product. [Signed actions on the blocks](../../research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md#the-signs-on-reciprocal-pairs)

Choose arbitrary ordered roots, at most one root from each reciprocal pair, with $t_j\le b-2$ positions in block $j$ and $t=\sum_jt_j$. Each chosen root equals the oriented representative or its inverse. Reflect the cell partitions at positions using the inverse. Under a uniform embedding conditional on a coset of the pure product, the assignments of distinct oriented labels in different target blocks are independent. The preceding conditional entropy proof within each block gives

~~~math
 D(\nu\Vert U)\le \frac{100 t m^2\log^2(2b)}{b}
       +\sum_{j=1}^h\frac{m t_j(t_j-1)}{2(b-1)(b-t_j+1)}.              \tag{4}
~~~

For each source block the mean over cosets of its target squared discrepancy is bounded by (3). A single coset therefore has squared discrepancies summing to at most $100h\log^2(2b)/b$. All $m^t$ prescribed words occur under simultaneous embeddings whenever

~~~math
 \max_j t_j\le\min\big(b-2,\ b/m-10\sqrt{hb}\log(2b)\big).             \tag{5}
~~~

In that coset every target cell has at least the needed number of labels. Assign them greedily in each block and use the independent alternating factors to implement all the assignments at once.

For fixed $m$ and sufficiently large degree, (4) gives total variation tending to zero for **every** tuple of $t=o(d/(\log d)^{28})$ distinct reciprocal pairs with arbitrary choices of signs. Also $h\ll(\log(2d))^{26}$. Thus (5) applies whenever $t_j\le\lfloor b/(2m)\rfloor$ in every block. Taking exactly this many in each block gives $t=d/(4m)+O(h)$ and every one of the $m^t$ words occurs. All such tuples are multiplicatively independent modulo torsion. Indeed for a putative relation on the oriented lists, subtract its average over the alternating factor of a single block. This produces a relation supported on that block's augmentation subspace, hence zero by the independence argument above. The original coefficients are therefore constant on each block. The omission of a position in every block forces each constant to vanish, also after the changes of signs.

## An arbitrary independent tuple without a permutation hypothesis

For any nontorsion unit of degree $d$ and measure below $1.177$, select any $t$ multiplicatively independent conjugates. The law on the $t$ cell labels under simultaneous embeddings tends to product uniform for every fixed alphabet size $m$ and every

~~~math
 t\le (1/2-\varepsilon)\frac{\log d}{\log\log\log d},
 \qquad 0<\varepsilon<1/2 ,
~~~

as $d\to\infty$. The convergence is uniform in the tuple and in the individual offsets. It also applies to non-power-stable sources whenever the indicated number of independent conjugates exists.

Indeed for a nonzero integer frequency vector $v$ of maximum coordinate magnitude at most $K$, the monomial $z=\prod_{i=1}^t g_i^{v_i}$ is nontorsion, since a torsion relation could be raised to give a relation equal to one. Its absolute logarithmic height satisfies $h_z\le Kt H/d$. The Fourier coefficient of the angular orbit law is the mean of the arguments $z'/|z'|$ of the conjugates $z'$ of $z$, up to conjugation. Each conjugate appears equally often in the common splitting field. Writing $D=\deg z$, unfolding the first moment costs at most $2Dh_z$ before division by $D$. The folded energy estimate with the nonzero integer discriminant of the minimal polynomial of $z$ gives

~~~math
 |\widehat\mu(v)|\le 2h_z+
 \sqrt{\exp(1)\big(2h_z+(\log(D+1)+1)/D\big)} .
~~~

Voutier's explicit bound gives $h_z\ge c/[D\log^3(3D)]$ with absolute $c>0$ for nontorsion units. Degrees below three are included by the elementary quadratic bound. If $D\le d$, this controls $1/D$ by $O(h_z\log^3(3d))$. For $D>d$, the quantity $(\log(D+1)+1)/D$ decreases with $D$. Thus when $Kt\le d$ the displayed Fourier bound is at most $C\sqrt{(Kt+1)\log^4(3d)/d}$ for an absolute $C$. [Voutier's height estimate](https://arxiv.org/abs/1211.3110) · [Folded energy bound](separated-conjugates-in-a-prescribed-angular-interval.md#the-discriminant-bounds-a-smoothed-angular-energy)

Choose $K=\lceil(\log d)^2\rceil$ and convolve the angular probability on the $t$-torus with the product of $t$ Fejér kernels of order $K$. Put $\delta=C\sqrt{(Kt+1)\log^4(3d)/d}$. For an arc $I$ its indicator has absolute Fourier coefficient at most $1/(\pi |k|)$ at a nonzero frequency $k$, and at most one at zero. Its coefficient one-norm on $|k|<K$ is therefore at most $C_1\log(2K)$. Integrating the smoothed density over a product of $t$ cells, its difference from the Haar mass is bounded by $\delta(C_1\log(2K))^t$, by multiplying the one-dimensional coefficient bounds. The Fejér multipliers have modulus at most one and eliminate all higher frequencies. Summing over the $m^t$ cells and dividing by two gives a total variation bound $\delta(C_1m\log(2K))^t/2$ for the smoothed cell law. At fixed $m$ its logarithm is at most $-(\varepsilon+o(1))\log d$, since $\log(C_1m\log(2K))=\log\log\log d+O_m(1)$ and $\log\delta=-(1/2+o(1))\log d$.

To recover the discrete cell labels, couple every point to its randomly smoothed image. The one-coordinate marginal is the full conjugate orbit of the original unit. The one-block discrepancy argument (3), applied directly to the single polynomial $P$ with $b=d$, bounds the excess on each arc by $10\log(2d)/\sqrt d$. This energy argument for the complete set of roots uses no permutation hypothesis. A displacement can change the label only if the point is within angular distance $1/\sqrt K$ of a cell endpoint, or the Fejér displacement exceeds $1/\sqrt K$. The sum of those probabilities at all coordinates is $O_m(t/\sqrt K+t\log(2d)/\sqrt d)$ and tends to zero in the stated range. This proves the comparison of the original finite distributions.
