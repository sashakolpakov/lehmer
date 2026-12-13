# The full Mahler increment with bounded expanding dimension

Fix $d\ge1$. Let $\beta_i$ be nontorsion reciprocal algebraic units with at most $d$ expanding conjugates, counting both members of a complex pair. Put $H_i=\log M(\beta_i)$ and let $Y_n(\beta)$ count the distinct ordinary binary sums of its first $n$ powers. If $H_i\to0$ and $m_i H_i\to\infty$, then
```math
            \frac{Y_{2m_i}(\beta_i)}{e^{m_iH_i}Y_{m_i}(\beta_i)}
                        \longrightarrow\infty.                             \tag{1}
```
In particular, for each $A>0$ there exist $c_{d,A},H_{d,A}>0$ such that for every such unit with $H=\log M(\beta)\le H_{d,A}$ and every $n\ge1$,
```math
                     Y_n(\beta)\ge c_{d,A}e^{nH}(1+n)^A .
```
The degree and the number of neutral conjugates can grow. The proof captures the entire expanding determinant, including when every expanding place is complex. The all-width consequences below strengthen the width condition in (1) to $m_i\to\infty$ and identify the exact minimum normalized increment. The polynomial estimate is consistent with native lattice upper bounds whose polynomial exponents grow with the degree.

## Tracking continuous digits with ordinary signs

Let $T$ be a real invertible operator on a fixed $s$-dimensional space with all eigenvalue moduli in $[1,e^H]$, let $v$ be a vector and put
```math
                   Z_b=\sum_{j=0}^{b-1}[-T^jv,T^jv].
```
We work on the cyclic span when needed. Use an integer $n$ divisible by $s$, sufficiently large in terms of $s$, with $2nH\le1$. There are constants depending only on $s$ for which the following three assertions hold.

First, $T^jv\in(C_s/b)Z_b$ for every $j<b$ and $n\le b\le2n$. For any real functional $f$ put $z_j=f(T^jv)$. For each stride $1\le t\le\lfloor(b-1)/(2s)\rfloor$, the characteristic polynomial of $T^t$ provides a recurrence of order $s$. All coefficients are bounded by a constant depending only on $s$, and the constant coefficient has magnitude at least one. If $j\le(b-1)/2$, express $z_j$ in terms of $z_{j+t},\ldots,z_{j+st}$ by that recurrence. Otherwise use the $s$ earlier values with this stride. Averaging the resulting absolute value bounds over strides proves the assertion: each index other than $j$ occurs at most $s$ times.

Second, $T^n Z_n\subset D_s Z_n$. Split the scalar sequence into the residue classes modulo $n/s$. Within each such class the first $s$ entries are followed by $s$ more entries controlled by a recurrence with coefficients bounded in terms of $s$, this time from $T^{n/s}$. Their sum of absolute values is at most $D_s$ times the sum over the first $s$. Thus $Z_{2n}\subset(1+D_s)Z_n$ as well.

Third, every point of $Z_b$, for $n\le b\le2n$, can be approximated by an actual signed sum with error in $(E_s/n)Z_n$. Take an extreme point of the fiber in $[-1,1]^b$ representing the specified point. At most $s$ coordinates are off the endpoints, since any larger collection of the corresponding columns is linearly dependent. Round to nearest signs. The first two assertions give the error bound.

For any width $m\ge2n$, every point of $(1-E_s D_s/n)Z_m$ can now be approximated by an actual signed word with error in $(E_s/n)Z_n$. Fix representing real digits bounded by $1-E_s D_s/n$ in magnitude. Process blocks from the highest positions toward the lowest. Start with a block of length between $n$ and $2n-1$, and use length $n$ for all remaining blocks. After each block the error in that block's unshifted coordinates can be kept in $(E_s/n)Z_n$. Indeed the carried error at the next block is multiplied by $T^n$, hence lies in $(E_s D_s/n)Z_n$. Add this error to the next desired continuous block, whose sum is in $(1-E_s D_s/n)Z_n$. The target lies in $Z_n$, and the third assertion gives the induction. The initial block uses the same rounding estimate with zero incoming error.

## The signed attractor fills its convex hull at small determinant growth

For an expanding real operator $B$ in fixed dimension $s$, with a cyclic input $v$, put $H=\log|\det B|$. Write $K$ for the set of infinite sums $\sum_{j\ge1}\epsilon_j B^{-j}v$ with $`\epsilon_j\in\{-1,1\}`$, and $Z$ for its convex hull. Then
```math
                             (1-C'_s H) Z\subseteq K\subseteq Z
```
for all sufficiently small positive $H$, with constants depending only on $s$. Indeed $Z$ is the corresponding sum of the centered continuous segments. Choose the block length $n$ divisible by $s$ of order $1/H$ with $2nH\le1$. Apply tracking to the first $m$ terms of a prescribed continuous expansion with digit magnitudes at most $1-E_s D_s/n$, after multiplying it by $B^m$ and reversing the order of its coefficients. On dividing by $B^m$, the error lies in $(E_s/n)B^{-m}Z_n$, which tends to zero for the fixed operator because all eigenvalues of $B^{-1}$ have modulus below one. Extend each tracked prefix with arbitrary signs. The extensions belong to the compact attractor and their tails tend uniformly to zero as $m\to\infty$. Choosing $C'_s$ large enough gives the inclusion.

In particular the ratio of the attractor's volume to its convex hull's volume is at least $(1-C'_s H)^s$. The depth-$`m`$ cylinder cover then gives $Y_m\ge e^{mH}$ for the native binary alphabet at the expanding places of any unit in this range, by the sign-to-bit correspondence and the positive volume of $K$. This conclusion about the expanding attractor uses no neutral conjugates or reciprocity.

## Separating expanding and neutral projections of the convex hull

Work along any subsequence, and pass to a further subsequence on which the actual expanding dimension $d'\le d$ is fixed and the arguments of all expanding conjugates converge. Their moduli tend to one. Choose an open arc inside the upper semicircle separated from all the limiting expanding phases by a distance bounded below in terms of $d$ only. Such an arc can be taken from the middle of a largest gap between these at most $d$ points and the two endpoints of the semicircle, shrinking it further if necessary.

Fix arbitrarily many, say $k$, distinct angles inside this arc which, after division by $2\pi$, are rationally independent together with one. Along our sequence, choose neutral conjugates $\mu_1,\ldots,\mu_k$ converging to the corresponding phases $\lambda_1,\ldots,\lambda_k$. Indeed the degrees tend to infinity: bounded degree and bounded Mahler measure bound all integer coefficients, leaving finitely many minimal polynomials. Bilu's theorem on the equidistribution of conjugates applies since the heights tend to zero; the at most $2d$ nonneutral conjugates form a vanishing proportion by reciprocity. One can select conjugates in arbitrarily small neighborhoods of the chosen targets. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

Use the joint real embedding space of the $d'$ expanding directions and $k$ neutral pairs. Let $T$ be coordinate multiplication by the selected conjugates and $v$ the image of one. Write $B$ for its expanding part, $Z_m^{+}$ and $Z_m^0$ for the two projections of the joint body $Z_m$. For all sufficiently large indices there is an inclusion
```math
                       Z_m\supset a_d (Z_m^{+}\times Z_m^0)                 \tag{2}
```
with $a_d>0$ independent of $k$. To see this, for a joint real functional write its values on the successive generators as $g_j+f_j$, where $g_j$ comes from the expanding places and $f_j=\Re\sum_{h=1}^k c_h\mu_h^j$. The polynomial $Q$ of degree $d'$ given by the characteristic polynomial of $B$ annihilates $g_j$ under the forward shift. Its coefficient sum in absolute value is bounded in terms of $d$ and $|Q(\mu_h)|$ has a positive lower bound depending only on $d$, by the chosen separation. Consequently
```math
   \|Q\|_1 \sum_{j\lt m}|g_j+f_j|
         \ge \sum_{j\lt m-d'}\left|\Re\sum_{h=1}^k c_h Q(\mu_h)\mu_h^j\right|.
```
The averages of the neutral powers in either interval tend to Haar averages on the product of $k$ circles, by geometric summation for every nonconstant Fourier character and trigonometric approximation. For fixed $k$ convergence for the absolute linear forms is uniform on the coefficient unit sphere by compactness, and applies to the varying normalized coefficients on the right. If $X=\Re\sum b_h z_h$ for independent Haar phases, then $`\mathbb E X^2=\|b\|_2^2/2`$ and $`\mathbb E X^4\le3\|b\|_2^4/4`$ by expansion. Interpolating the first, second and fourth absolute moments gives $`\mathbb E|X|\ge\|b\|_2/\sqrt6`$, while Cauchy–Schwarz gives the reverse bound $`\mathbb E|X|\le\|b\|_2`$. It follows that $\sum_{j<m}|f_j|\le C_d\sum_{j<m}|g_j+f_j|$, where the constant is independent of $k$ though the index threshold may depend on it. The triangle inequality bounds the expanding sum as well. These support inequalities prove (2). Also $Z_m^0/m$ converges to the body with support function $\mathbb E|X|$, so the limit has interior and is invariant under the separate complex coordinate rotations.

## Packing the full expanding factor and the extra neutral copies

Use ordinary signs at first: the signed word set equals twice the ordinary binary word set minus the sum of all its generators. This translation and scaling preserve the two successive cardinalities. Put $s=d'+2k$ and choose $n$ divisible by $s$ tending to infinity with $nH\to0$, for instance asymptotic to $H^{-1/2}$. The width assumption gives $m\ge2n$ eventually. Applying the tracking result jointly, every target in $(a_d/2)(Z_m^{+}\times Z_m^0)$ is approximated by one signed word of width $m$, with expanding error in $(E_s/n)Z_n^{+}$ and neutral error $O_s(1)$ in Euclidean norm. Indeed each neutral generator has bounded norm and $Z_n^0$ sums $n$ such segments.

Let $W=B^{-m}Z_m^{+}$. It contains $B^{-n}Z_n^{+}$, by its last $n$ inverse powers closest to exponent zero. From $B^n Z_n^{+}\subset D_s Z_n^{+}$ it follows that $Z_n^{+}\subset D_s W$. Thus the expanding tracking error belongs to $o(1)W$. The first $d'$ projected power vectors span the expanding space by the Vandermonde determinant at its distinct complexified conjugates, with every component of $v$ equal to one. Thus $Z_m^{+}$ and $W$ have full dimension. In $(a_d/2)Z_m^{+}$ select a maximal collection of centers with distinct differences outside $4W$. It is finite, and the $4W$ translates cover the target body. Volume gives at least
```math
                  (a_d/8)^{d'}\,|\det B|^m=(a_d/8)^{d'}e^{mH}
```
centers. For a given center $x$ use all the approximants with expanding target $x$ and arbitrary neutral target in $(a_d/2)Z_m^0$. Let $T_x$ consist of their native sums multiplied by $\beta^m$. Add the full signed base set $P$ of width $m$ to each $T_x$. The resulting families for different centers are disjoint, because after rescaling the expanding coordinates by $B^{-m}$ they lie in $x+(1+o(1))W$.

In the neutral coordinates normalized by $m$, the projections of $P$ lie in $C_m=Z_m^0/m$. For each center the translations in $T_x$ approximate every target in $(a_d/3)C_m$ with Euclidean error $o(1)$: multiplication rotates the tracked targets by the $\mu_h^m$, and $C_m$ converges to a body with interior invariant under all such rotations. The [neutral grid counting argument](an-exact-ordinary-block-increment-at-small-salem-measure.md#arbitrarily-large-normalized-increments-along-a-salem-sequence) gives
```math
                         |P+T_x|\ge (1+a_d/4)^{2k}(1-o(1))|P|.
```
Indeed the desired displacements on a sufficiently fine fixed grid lie within $O_k(h)$ of $(a_d/4)C_m$, with $h$ the mesh. The difference from $a_d/3$ gives room for these perturbations. The grid rounding loss tends to zero for fixed $k$, uniformly in the centers.

Summing over the centers gives a lower limit for the ratio in (1) of at least $(a_d/8)^{d'}(1+a_d/4)^{2k}$. We can decrease $a_d$ to at most one and use $d$ in the prefactor. The argument holds on a further subsequence of every subsequence and for arbitrary fixed $k$. This proves (1).

## An exact inequality at every width for sufficiently small measure

For each $d$ there is $H_d>0$ such that every nontorsion reciprocal unit of expanding dimension at most $d$ and $H=\log M(\beta)\le H_d$ satisfies
```math
                       Y_{2m}\ge 2e^{(m-1)H}Y_m\qquad(m\ge1),\qquad
                       \lim_{n\to\infty}\frac{\log Y_n}{n}=H .
```
In fact, if $H_i\to0$ and $m_i\to\infty$ in this class, the ratio in (1) tends to infinity with no condition on $m_i H_i$.

Write $D=[\mathbb Q(\beta):\mathbb Q]$ and $R=\min(D,m)$. Without any hypothesis on expanding dimension, the direct cube estimate gives
```math
                          Y_{2m}/Y_m\ge(3/2)^R .
```
If $m\ge D$, the native binary support $P_m$ splits as $`E+\{0,1\}^D`$ in the integral power basis, so $|E|\ge2^{-D}|P_m|$. For lattice sets $X,Y\subset\mathbb Z^D$,
```math
       |X+Y+\{0,1\}^D|\ge (|X|^{1/D}+|Y|^{1/D})^D .
```
This follows by adding the half-open unit cube to each of $X,Y$, applying continuous Brunn–Minkowski, and partitioning the resulting doubled cube into lattice translates of the unit cube. Taking $X=E$ and $Y=\beta^m P_m$ proves the estimate. For $m<D$, $P_m$ itself is the full cube on the first $m$ basis elements. Partition $\beta^m P_m$ into cosets of this coordinate sublattice and apply the same lattice inequality with $`X=\{0\}`$ on each nonempty coset. Every slice has cardinality $b\le2^m$, so its expanded size is at least $(1+b^{1/m})^m\ge(3/2)^m b$. Distinct cosets give disjoint outputs. [Discrete Brunn–Minkowski inequality, Lemma 2.6](https://arxiv.org/pdf/2512.14403#page=7)

The degrees tend to infinity along $H_i\to0$ as above. If $m_i\to\infty$ and $m_iH_i$ stays bounded, the cube estimate therefore forces the normalized ratio to infinity. Together with (1), extraction of subsequences yields the stated conclusion for every $m_i\to\infty$. It follows that there are $m_0,H_d>0$ such that the normalized ratio is at least two at every $m\ge m_0$ when $H\le H_d$. Otherwise a sequence $m_i\to\infty$, $H_i\to0$ would contradict divergence. Decrease $H_d$ until every such unit has degree at least $2m_0$ and $H_d<\log 2$. For $1\le m<m_0$ the first $2m$ powers are then independent and the normalized ratio equals $(2e^{-H})^m$. As $2e^{-H}>1$, its minimum over all widths is exactly $2e^{-H}$, attained at $m=1$.

For each $A>0$, the same argument supplies a width $m_{d,A}$ and a smallness threshold $H_{d,A}$ such that the normalized increment is at least $2^{A+1}$ at every $m\ge m_{d,A}$ below that threshold. Decrease it so $e^H\le2$. In passing from $m$ to either $2m$ or $2m+1$ the normalized count $Y_n e^{-nH}$ increases by a factor of at least $2^A$ for these $m$, using monotonicity at odd widths. Repeated halving ends at a width below $2m_{d,A}$, where $Y_n\ge1$ gives a uniform positive lower bound for the normalized count. This proves $Y_n\ge c_{d,A} e^{nH}(1+n)^A$.

At each fixed unit below this threshold, the all-width inequality and $Y_n\le Y_aY_{n-a}$ identify the lower limiting rate. In detail $n^{-1}\log Y_n$ has a limit by subadditivity, while iteration at dyadic widths gives $Y_{2^j}\ge Y_1 e^{(2^j-1)H}$. For the upper bound use the fixed-field embedding box. Contracting coordinates are bounded, neutral coordinates are $O_\beta(n)$ and expanding coordinates are $O_\beta(|\rho|^n)$ at each conjugate $\rho$. The embedded order is a full lattice, so covering this box by bounded cells bounds the native count by $O_\beta(e^{nH}(1+n)^D)$. This proves the equality for the original binary alphabet.

## Transfer of both widths to prime cycles

Fix $C>0$ and $d$. On a dyad $X=2^j\le p<2X$ put $m=\lfloor C\log X\rfloor$. For sufficiently small fixed $a>0$ depending on $C,d$, let $N=e^{am}$, $b=\lceil\log_2 N\rceil$ and $\gamma=Ca(4+\log_2 3)<1$. Apart from at most $X^{\gamma+o(1)}$ primes of the dyad, the following holds simultaneously for all $y\in\mathbb F_p^\times$ with $\varphi(\mathop{\mathrm{ord}}_p y)>b$ and $Y_m(y)\le N$. A nonzero signed polynomial of degree at most $b$ vanishes at $y$. Trim its initial monomial and normalize the leading sign. For **every** irreducible factor $P$ of any such polynomial with $P(y)=0\bmod p$, put $H=\log M(P)$. If $P$ has at most $d$ expanding conjugates, then
```math
                   Y_{2m}(y)\ge 2e^{(m-1)H}Y_m(y).
```
For fixed $A>0$, decreasing $a$ further gives $Y_m(y)\ge c_{d,A}e^{mH}(1+m)^A$. Along any sequence of these retained marks and factors with $p\to\infty$, bounded expanding dimension and $m^{-1}\log Y_m(y)\to0$, the ratio $Y_{2m}(y)/(e^{mH}Y_m(y))$ tends to infinity.

For the common prime set use the two-width representative sieve with ordinary digits. Because $a<\log 2$, the first $b+1$ sites fit in the shorter word eventually and have more than $N$ binary inputs, giving a signed return. The trimmed host is monic up to sign with constant term $\pm1$. Any marked factor is a nontorsion unit polynomial: a cyclotomic factor of index $s$ would give $\mathop{\mathrm{ord}}_p y\mid s$ and $\deg P=\varphi(s)\ge\varphi(\mathop{\mathrm{ord}}_p y)>b$. Enumerate the $O(3^b)$ possible hosts and their factors. For each factor keep one native representative per distinct width-$`2m`$ endpoint, up to $\lceil N^2\rceil+1$. Exclude primes dividing the nonzero norms of differences of these representatives. The degree is $O(m)$ and the host's Euclidean coefficient norm bounds $M(P)$ by $O(\sqrt m)$, so each log absolute norm is $O(m\log(2m))$. The exception count is at most $3^b N^4\mathop{\mathrm{poly}}(m)=X^{\gamma+o(1)}$. At a retained prime this list injects while $Y_{2m}(y)\le Y_m(y)^2\le N^2$. It therefore exhausts the native endpoints. Evaluation at $y$ identifies the entire width-$`2m`$ partition and, by zero padding, the width-$`m`$ partition for the very same factor. [Two-width representative sieve](a-fixed-power-expansion-test-on-macroscopic-subset-sums.md#the-loss-and-the-degree-at-an-individual-prime)

For each such factor the native finite atom estimate gives $(1-e^{-2H})/2\le m^{-1}\log Y_m(y)$. Thus choosing $a$ small forces $H$ below $H_d$ and below Smyth's nonreciprocal threshold, and the native support theorem applies whenever its expanding dimension condition holds. The sieve supplies the partition comparison; it does not bound the number of expanding conjugates of the short signed factor. [Finite atom bound](periodic-corrections-bound-the-expansion-of-an-ordinary-block.md#an-ordinary-increment-with-relative-error-tending-to-zero-at-small-support) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)
