# The largest lattice slope of consecutive polynomial shifts

Let $`P\in\mathbb Z[T]`$ be fixed and nonzero. Give the lattice $`U_l=P\mathbb Z[T]_{<l}`$ the Euclidean coefficient norm. Write $`M=M(P)`$ for the multiplicative Mahler measure, $`H=\log M`$, and $`\tau=\sum_{|\lambda|=1}m_\lambda^2`$, where $`m_\lambda`$ denotes root multiplicity. Its largest stable-filtration slope satisfies

```math
 H\le\mu_{\max}(U_l)\le H+O_P\left(\frac{1+\tau\log(2l)}{l}\right).       \tag{1}
```

For a nonmonomial the error has this order up to positive constants depending on $`P`$. For a monomial every slope equals $`H`$. Thus for every fixed $`w>H`$ the entire shift lattice eventually lies below the cutoff, uniformly in the ambient lattice into which it embeds isometrically.

## The determinant of consecutive shifts

Write $`D_l=\det U_l`$ for the Euclidean covolume in its span, and set $`D_0=1`$. Then

```math
                    D_l\asymp_P M^l(1+l)^{\tau/2}.                     \tag{2}
```

Let $`d=\deg P`$, let $`a`$ be its leading coefficient, and put $`N=l+d`$. The constant case is immediate. The $`N\times l`$ coefficient matrix $`C`$ of the shifts is annihilated by a matrix $`W`$. Its columns are indexed by $`0\le i<N`$, and its rows by the roots $`\lambda`$ and the integers $`0\le j<m_\lambda`$. Its entry is the Taylor coefficient of order $`j`$ of $`T^i`$ at $`\lambda`$, namely $`\binom ij\lambda^{i-j}`$ for $`i\ge j`$ and zero otherwise. The first $`d`$ columns form an invertible matrix $`W_0`$, since a polynomial of degree below $`d`$ with all these Taylor coefficients zero vanishes. The last $`l`$ rows of $`C`$ form a triangular matrix with diagonal $`a`$. The complementary maximal minors of $`W`$ and $`C`$ are proportional up to sign, with their ratio fixed by these minors. Cauchy–Binet gives

```math
               D_l=|a|^l\frac{\sqrt{\det(WW^*)}}{|\det W_0|}.           \tag{3}
```

At a contracting root the row norms are bounded, including the coordinate rows at zero. At an expanding root replace $`\binom ij\lambda^{i-j}`$ by $`\binom{N-1-i}j\lambda^{i-j}`$. Within this block the row operation is triangular with diagonal $`(-1)^j`$, by the leading coefficients of these polynomials in $`i`$. After division by $`\lambda^{N-1-j}`$ the entries, read backwards, are $`\binom ij\lambda^{-i}`$ and have bounded norm. At a circle root divide row $`j`$ by $`N^{j+1/2}`$, again obtaining a bounded norm. The expanding factors removed, combined with $`|a|^l`$, give $`M^l`$ up to a fixed positive factor. The circle factors give $`N^{\tau/2}`$. Hadamard proves the upper bound.

For the lower bound, the Gram matrix of the normalized rows converges to a positive definite block diagonal matrix. The contracting rows are linearly independent square-summable sequences by interpolation on their first finitely many entries. The reversed expanding rows have the same property at the reciprocal roots, with fixed nonzero row scalings. The two groups become orthogonal since they concentrate at opposite ends. Each normalized circle row has entries $`O_P(N^{-1/2})`$ and becomes orthogonal to both end groups. Different circle roots have vanishing inner products by summation by parts in a geometric progression. At one circle root the limiting block is the Gram matrix of the functions $`\lambda^{-j}v^j/j!`$ in $`L^2[0,1]`$ by Riemann summation. Their linear independence completes (2), including repeated roots.

Every rank-$`j`$ sublattice of $`U_l`$ has covolume at least $`M^j`$. Replace each factor $`T-\lambda`$ with $`|\lambda|<1`$ in $`P`$ by $`1-\overline\lambda T`$. The resulting polynomial $`B`$ has $`|B(0)|=M`$ and $`|B|=|P|`$ on the circle. Thus Parseval preserves the Gram matrix of every set of multiples. Give an integral basis of the cofactor sublattice distinct first nonzero rows by unimodular column operations. Multiplication by $`B`$ preserves those pivots and multiplies each by $`B(0)`$. Their triangular minor has magnitude at least $`M^j`$. In particular the least slope is at least $`H`$. [Outer factors in the coefficient norm](an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md)

Finally $`a_h=D_{h+1}/D_h`$ is the distance from either neighboring shift to the span of a run of $`h`$ consecutive shifts, by the Gram-volume ratio. It is nonincreasing, since translating a run and allowing one more approximating shift can only decrease the distance. Thus $`a_h\downarrow M`$ by (2), and $`a_h\le D_h^{1/h}`$ for $`h\ge1`$.

## Where the largest slope can occur

The slopes are the successive increments of the lower convex hull of minimum log covolume at each rank, starting at zero. For a cutoff $`w`$ the low subspace includes all slopes at most $`w`$. Each sublattice of its orthogonal quotient has determinant strictly greater than $`e^{wj}`$ at every positive rank $`j`$. The low lattice has maximum slope at most $`w`$, so its projected quotient by a primitive kernel has determinant at most $`e^{wj}`$ at its rank $`j`$. Consequently any lattice map that contracts lengths takes the low subspace into the target low subspace: a positive-rank image in the target high quotient would violate these determinant bounds. This argument also applies at a repeated slope by including the entire equal-slope block. [Filtration and orthogonal quotients](lattice-slopes-and-sparse-returns-of-binary-powers-at-every-prime.md#lattice-slopes-under-an-automorphism)

Choose $`A_l=C_P+(\tau/2)\log(2l)`$ with $`C_P\ge1`$ large enough that $`\log D_m-mH\le A_l`$ for all $`1\le m\le l`$. Fix $`\eta=B_P A_l/l`$ and $`w=H+\eta`$, with $`B_P\ge8(1+\|P\|_1^2/M^2)`$. For each $`m\le l`$ express the low subspace in cofactor coordinates as $`V_m\subset\mathbb Q[T]_{<m}`$, and put $`k_m=m-\dim V_m`$. Because every slope is at least $`H`$, summing the slopes gives $`k_m\le b=\lfloor A_l/\eta\rfloor`$. If $`k_m=0`$, the two isometric copies of $`U_m`$ under inclusion and multiplication by $`T`$ span $`U_{m+1}`$ over the reals and lie in its low subspace. Thus $`k_{m+1}=0`$.

Suppose $`k_l>0`$. Then all earlier $`k_m`$ are positive. For $`m>b`$, the nonzero $`V_m`$ satisfies $`V_m+TV_m\subset V_{m+1}`$. Its two copies span at least $`\dim V_m+1`$ dimensions by considering largest degrees. Hence $`k_m`$ is nonincreasing there. We have $`l>2b`$ and there are only $`b`$ possible positive values. Take the last consecutive equal pair $`k_m=k_{m+1}=k`$. Each of the $`l-m-1`$ subsequent steps strictly decreases the rank, so $`m\ge l-k`$. At this pair the two copies of $`V_m`$ span exactly $`\dim V_m+1`$ dimensions. Equality implies $`V_m=R\mathbb Q[T]_{<m-k}`$. Indeed for any such space $`V`$ of dimension greater than one, $`E=\{f\in V:Tf\in V\}`$ has codimension one, and $`E+TE=V`$ by the same dimension bound. Induction from dimension one gives the assertion. [The equal-rank argument](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#a-finite-inverse-for-the-diameter)

At width $`m`$ let $`\Pi`$ be the orthogonal projection in the span of $`U_m`$ off its low subspace. Every nonzero projection of a lattice point has norm greater than $`e^w`$. The coefficient matrix of convolution with $`P`$ has Euclidean operator norm at most $`\|P\|_1`$, since it is a weighted sum of shifts. Taking the trace on the rank-$`k`$ projection gives

```math
       \sum_{i=0}^{m-1}\|\Pi(T^iP)\|_2^2\le k\|P\|_1^2 .
```

At most $`k\|P\|_1^2 e^{-2w}<m`$ shifts have nonzero projections, by the choice of $`B_P`$. Hence some monomial $`T^i`$ lies in $`V_m`$. Its polynomial divisor $`R`$ must be a monomial up to scalar. The low space therefore consists of the span of one consecutive run of $`h=m-k\ge l-2b`$ shifts. Since $`k>0`$ this run has a neighboring shift within the list. Its orthogonal distance to the run is $`a_h`$. But

```math
       \log a_h\le\frac{\log D_h}{h}\le H+\frac{A_l}{h}\lt H+\eta=w .
```

The neighbor is outside the run and would give a nonzero lattice projection shorter than $`e^w`$. This contradiction gives $`k_l=0`$ and proves (1).

For $`\tau>0`$, the largest slope is at least the mean $`(\log D_l)/l=H+(\tau/2)(\log l)/l+O_P(1/l)`$ by (2). For $`\tau=0`$ and a nonmonomial $`P`$, the reflected polynomial has a nonconstant term. Thus $`D_1=\|P\|_2=\|B\|_2>M`$. Since every ratio $`a_h\ge M`$, the mean slope is at least $`H+l^{-1}\log(D_1/M)`$. These are the matching lower bounds. A monomial gives orthogonal columns of length $`M`$.

## Consequence at a fixed irreducible reduction

Suppose a primitive irreducible $`P`$ of degree $`d\ge1`$ has a nonzero root modulo $`p`$. Fix $`w>H(P)`$. The congruence lattice in width $`t`$ contains $`U_{t-d}`$ isometrically. Once $`t-d`$ is sufficiently large in terms of $`P,w`$, (1) and the projection property place the entire subspace of multiples of $`P`$ in its low subspace. At any positive equal-rank pair in these widths, the congruence low space is $`Q\mathbb Q[T]_{<t-k}`$ and $`Q`$ vanishes at the marked root, by the finite inverse argument. Since this space contains $`P`$, its primitive generator $`Q`$ divides $`P`$ and must equal $`P`$ up to sign. Containment of all multiples gives $`k\le d`$, while $`\deg Q\le k`$ gives $`k=d`$. This identification holds uniformly in the prime. [The marked generator at a positive plateau](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#a-finite-inverse-for-the-diameter)
