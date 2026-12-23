# A volume limit for binary sums with neutral conjugates

For a fixed unit with conjugates on the unit circle we determine a leading coefficient for the number of distinct binary sums. We also obtain the joint distribution of the contracting endpoint, the average displacement in the unit-circle coordinates and the expanding endpoint. The main issue is that the outermost average displacements can occur at very few endpoints. We characterize the ones that contribute to volume by a positive-measure condition along subsequences, and show that all of them occur near almost every endpoint at **every** sufficiently large scale, in the sense of convergence in measure.

## The counting theorem

Let $\theta$ be a nontorsion algebraic unit. Write $F=\mathbb Q(\theta)$, $L=\mathbb Z[\theta]$ and $H=\ln M(\theta)$. Use real embedding space with one plane per complex place. Denote by $`V_-,V_0,V_+`$ the contracting, neutral and expanding subspaces, and let $`b=\dim V_0>0`$. We assume the [binary central box property (2)](../2026-12-20/pointwise-binary-overlaps-by-replacing-the-last-block.md#coordinates-and-the-central-box). In particular this holds if

~~~math
                  H\le\tfrac12\ln(49/48),
~~~

which includes $H\le1/100$. It also holds for Salem numbers below $2^{1/4}$ by the [same result](../2026-12-20/pointwise-binary-overlaps-by-replacing-the-last-block.md#the-relative-estimate).

Take any fixed nonempty list $`\beta_i\in F^\times`$. Form the finite digit set, additive lattice and set of distinct readings

~~~math
    \mathcal D=\sum_i\{0,\beta_i\},\qquad L_{\mathcal D}=\sum_i\beta_i L,
    \qquad A_n(\mathcal D)=\sum_{j=0}^{n-1}\theta^j\mathcal D .
~~~

Thus a single weight one gives ordinary binary sums. Two weights $1,\alpha$ give two rows at ratio $\alpha$, including the case $\theta=\alpha^Q$ in a common field.

Write $T,R,S$ for multiplication by $`\theta_-,\theta_0,\theta_+^{-1}`$, respectively, so $R$ is orthogonal and $T,S$ are strict contractions. Use the compact sets

~~~math
 E_-=\left\{\sum_{j\ge0}T^j a_{j,-}:a_j\in\mathcal D\right\},
 \qquad
 E_+=\left\{\sum_{j\ge0}S^j a_{j,+}:a_j\in\mathcal D\right\}.
~~~

For a word $a$ of length $n$ put

~~~math
   \phi_a(x)=\sum_{j\lt n}T^j a_{j,-}+T^n x,\qquad
   D_a=\sum_{j\lt n}R^j a_{j,0}.
~~~

Call $`w\in V_0`$ **visible** if for every $\epsilon>0$,

~~~math
        \limsup_{n\to\infty}
           \left|\bigcup_{\|D_a/n-w\|<\epsilon}\phi_a(E_-)\right|>0.    \tag{1}
~~~

Here and below a union over words in a length-$`n`$ expression uses words of length $n$, and bars on measurable sets denote Lebesgue volume in their ambient space. Denote the set of visible $w$ by $K$. This definition uses only the contracting and neutral coordinates.

**Theorem.** The set $K$ is a compact convex body of positive volume and $R K=K$. For every $w\in K$ and every $\epsilon>0$, the volume in (1) tends to $`|E_-|`$. Moreover

~~~math
 \boxed{\displaystyle
   |A_n(\mathcal D)|\ \sim\ C(\mathcal D)\,e^{(n-1)H} n^b,\qquad
       C(\mathcal D)=\frac{|E_-|\,|K|\,|E_+|}
                             {\mathop{\mathrm{covol}}(L_{\mathcal D})}.}   \tag{2}
~~~

For a uniform **distinct reading** $z$, the distribution of

~~~math
                     U_n z=(z_-,z_0/n,S^{n-1}z_+)
~~~

converges weakly to normalized Lebesgue measure on $`E_-\times K\times E_+`$. In fact the union of the cells at these points in a fundamental tiling converges in volume of symmetric difference to this product whenever the diameters of the cells tend to zero.

This identifies the constant in the [bounded-error log count](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums) at a fixed unit under the stated hypothesis. No uniform rate in the degree is asserted.

## The central box for a sum of binary rows

Write $`B_n=A_n(\{0,1\})`$. The assumed property for $`B_n`$ means there are $`e_-^*,e_+^*`$ and $`c_*>0`$ such that the points of $`U_n L`$ within $`c_*`$ of $`(e_-^*,0,e_+^*)`$ belong to $`U_n B_n`$ for all sufficiently large $n$. We claim that, with $`e_\pm=\sum_i\beta_{i,\pm} e_\pm^*`$, some $c>0$ has

~~~math
    z\in L_{\mathcal D},\quad
    \|z_- -e_-\|\le c,\quad \|z_0\|\le cn,\quad
    \|S^{n-1} z_+-e_+\|\le c
           \quad\Longrightarrow\quad z\in A_n(\mathcal D)             \tag{3}
~~~

for all sufficiently large $n$. Products in an embedding block are coordinatewise.

Indeed the lattices $`\beta_i L`$ contain a common full lattice $J$, their intersection, preserved in both directions by $\theta$. For any fixed bounded fundamental cell $P$ of $J$, the cells $`U_n\theta^{\lfloor n/2\rfloor}P`$ have diameter tending to zero. First split $`z=\sum z_i`$ arbitrarily with $`z_i\in\beta_i L`$. For all but the last $i$, adjust $`z_i`$ by an element of $J$ so that its normalized point is within $o(1)$ of $`(\beta_{i,-} e_-^*,0,\beta_{i,+}e_+^*)`$. Compensate with the last summand. For $c$ sufficiently small each adjusted summand divided by $`\beta_i`$ satisfies the binary box condition. This proves (3).

The same cell argument gives a product of balls of fixed positive volume filled by normalized lattice points up to vanishing mesh. Since $0\in\mathcal D$, the two endpoint projections lie in $`E_-`$ and $`E_+`$. Thus neighborhoods of $`e_\pm`$ lie inside the respective attractors, and the normalized cell volume of all the readings together stays bounded below. Fix open products $`W_\pm`$ of intervals and disks centered at $`e_\pm`$ in the respective coordinates, with closures in those interiors and within radius $c/8$ of the centers.

## Reaching a displacement at ordinary lengths

The visible set is bounded by $`B=\max_{a\in\mathcal D}\|a_0\|`$ and closed by (1). It is nonempty. More generally, for any compact subset $`P_0`$ of the radius-$`B`$ ball disjoint from $K$,

~~~math
         \left|\bigcup_{D_a/n\in P_0}\phi_a(E_-)\right|\to0.           \tag{4}
~~~

Indeed each point of $`P_0`$ has an open neighborhood for which the volume tends to zero. Use a finite subcover. Taking the full ball if $K$ were empty would contradict $`|E_-|>0`$.

For $w\in K$ the [return tiling lemma](return-tilings-for-the-neutral-displacement.md#the-return-tiling-lemma) on $`W_-`$ supplies the following. For each $\eta>0$ there is a finite menu of partitions of $`W_-`$ up to null sets into disjoint copies $`\phi_a(W_-)`$ with positive word lengths $l$. Given any phase $g$ in the closed group generated by $R$, a partition can be chosen so that, for a uniform point in $`W_-`$ and the word of its cell,

~~~math
            \mathbb E\|gD_a-lw\|\le\eta\mathbb E l,\qquad
                                \mathbb E l^2\le C_\eta .             \tag{5}
~~~

The constant can depend on $w$ and the fixed system. The inverse map of each cell carries conditional uniform measure to uniform measure on $`W_-`$. Iteration is therefore possible using the actual phase after all preceding letters.

Starting with any phase, stop these iterations when their total length $j$ first reaches $N$. It takes at most $N$ iterations. The second moment of the overshoot is at most $`C_\eta N`$ by bounding its square by the sum of the squared lengths. The accumulated sum of branch errors in (5), less $\eta j$, is at most a stopped sum of centered martingale differences with second moment $`O_\eta(N)`$. Indeed subtract the conditional mean from each error minus $\eta l$, use its nonpositive conditional mean and sum the conditional second moments up to the stopping time. For the concatenated word $a$, its displacement error is at most the sum of the branch errors because the phase updates by $g\mapsto gR^l$. Consequently, for every $\epsilon>0$, taking $\eta$ sufficiently small gives

~~~math
          N\le j\le (1+\epsilon)N,\qquad
                         \|gD_a-Nw\|\le\epsilon N                    \tag{6}
~~~

with probability tending to one as $N\to\infty$, uniformly in the initial phase. Here use $j-N=o(N)$ in probability and $`\|w\|\le B`$. The remainder lies in $`W_-`$.

The same conclusion holds for any finite convex combination of visible points. Run the respective rules successively with targets equal to the integral parts of their positive fractions of $N$, putting the bounded rounding remainder into the final target. The next initial phase can depend on all preceding choices, and the inverse branch still gives a uniform remainder conditionally on the preceding words. Sum the errors. Taking closures by approximation gives (6) on the closed convex hull. Applying the result for phase $g^{-1}$ and then multiplying by $g$ also gives (6) for each rotated target $gw$ at phase one.

The conclusions extend from $`W_-`$ to $`E_-`$ in the sense that the volume of points admitting **some** such word with remainder in $`W_-`$ tends to $`|E_-|`$. To see this, the union of all prefix images of $`W_-`$ covers $`E_-`$ up to a null set. Indeed if $`F_0`$ is the uncovered part, every $`x\in F_0`$ has an expansion of length $k$ followed by a tail in $`E_-`$. Replacing that tail by $`W_-`$ gives a set disjoint from $`F_0`$ inside $x+T^k D$ of volume $`|\det T|^k |W_-|`$, for a fixed ball $D$ containing $`W_--E_-`$. Thus

~~~math
       |F_0|\,|W_-|\le \int_D |F_0\setminus(F_0-T^k u)|\,du\to0
~~~

by continuity of translations in measure. For any desired accuracy, finitely many prefix images therefore cover all but that much volume. On each use (6) after the prefix with the updated phase, decreasing the length target by the fixed prefix length. The bounded extra displacement is absorbed by first choosing a smaller error. The same covering argument with $S$ holds for the high endpoint $`E_+`$ and $`W_+`$, reading letters from the high end.

To deduce the statement at exact length $n$ in (1), take $N=\lfloor(1-\delta)n\rfloor$ in (6) with its error less than $\delta/2$. Extend the resulting word to length $n$ along any expansion of its remainder in $`E_-`$. The extra displacement is at most $B(n-N)$. Taking $\delta$ sufficiently small proves full limiting volume in (1) for every target just obtained. This proves convexity and rotation invariance of $K$.

## The upper count and the exceptional endpoints

For an integer $`J_n`$ with $`J_n,n-J_n\to\infty`$, tile the normalized space by translates of $`U_n\theta^{J_n}P`$ at $`U_n L_{\mathcal D}`$, now taking $P$ to be a bounded fundamental cell at zero for $`L_{\mathcal D}`$. Let $`G_n`$ be the union of the cells for the attained readings. Each cell has volume

~~~math
          v_n=\mathop{\mathrm{covol}}(L_{\mathcal D})
                                  e^{-(n-1)H} n^{-b}.
~~~

Let $`G=E_-\times K\times E_+`$. We show that $`|G_n\setminus G|\to0`$ for every such choice of $`J_n`$.

All cells stay in a fixed bounded box and have diameter tending to zero. Both endpoint coordinates of their centers belong to the corresponding compact sets. Fix $\epsilon>0$, choose a small fixed $\delta>0$ in terms of $\epsilon$ and $B$, and first use $`J_n=\lfloor(1-\delta/2)n\rfloor`$. At any center whose neutral coordinate is at distance at least $\epsilon$ from $K$, truncate the corresponding word at $k=\lfloor(1-\delta)n\rfloor$. Its prefix $a$ has $`D_a/k`$ at distance at least $\epsilon/2$ from $K$, since changing the average costs at most $2B(n-k)/n$.

Every contracting projection of the cell lies in $`\phi_a(E_-+D')`$ for a fixed bounded ball $D'$ about zero. In fact the remaining digits give a tail in $`E_-`$, and $`T^{J_n-k}`$ times the contracting projection of $P$ is bounded. For **any** collection of length-$`k`$ words,

~~~math
   \left|\bigcup_a\phi_a(E_-+D')\right|
                 \ll \left|\bigcup_a\phi_a(E_-)\right| .             \tag{7}
~~~

Select a maximal disjoint subfamily of the copies of $`W_-`$. A rejected copy meets a selected copy. In the coordinates of the latter, the entire enlarged set of the rejected word is inside $`E_-+D'+W_--W_-`$. Summing over the selected copies proves (7). Consequently (4) bounds the total volume of the exceptional cells by $o(1)$, since their remaining coordinates stay bounded.

The number of these centers times $`v_n`$ is independent of $`J_n`$. Thus for any admissible sequence of cells, all but volume $o(1)$ lies in a $2\epsilon$ neighborhood of $G$ for large $n$. Let $\epsilon$ tend to zero and use compactness to get the claim. In particular $`|G|>0`$ by the central box, so $K$ has interior.

## The lower count by joining two prescribed ends

Fix $`0<\delta<1/4`$ and choose $`J_n=\lfloor(1-\delta/2)n\rfloor`$. We show

~~~math
   \left|(E_-\times (1-\delta)K\times E_+)\setminus G_n\right|\to0.   \tag{8}
~~~

Take $u=(x,(1-\delta)w,y)$ in this product. We give a sufficient condition for the center $`U_n z`$ of its lattice cell to be attained. All bounds on cell errors below are uniform over points in the cell.

Choose a finite net of $K$ of mesh $c\delta/32$. For each net point use (6) at $N=\lfloor(1-\delta)n\rfloor$, starting with phase one, with accuracy small enough in terms of $c,\delta$. Except for a set of $x$ of volume tending to zero, every $w\in K$ thus has a prefix $a$ at $x$ with

~~~math
   N\le j=|a|\le N+\delta n/8,\qquad
   x\in\phi_a(W_-),\qquad
                \|D_a-n(1-\delta)w\|\le c\delta n/8 .                \tag{9}
~~~

For the high end fix finitely many prefix images of $`W_+`$ covering $`E_+`$ up to arbitrarily small volume. For covered $y$ choose the corresponding high word of bounded length $h$ in reverse order. Write $a'$ for the low reading in positions $0,\ldots,j-1$ and $a''$ for the high reading in positions $n-h,\ldots,n-1$.

Consider the remaining length and lattice point

~~~math
         l=n-j-h\ge 3\delta n/4,\qquad
                     z'=\theta^{-j}(z-a'-a'')\in L_{\mathcal D}.
~~~

The contracting coordinate of $z'$ is in $`W_-`$ up to $o(1)$ by (9). The cell error there is $`O(\|T^{J_n-j}\|)`$ and the high reading costs $`O(\|T^l\|)`$. Similarly the expanding coordinate $`S^{l-1} z'_+`$ is in $`W_+`$ up to $o(1)$. Indeed it is $S^{-h}$ times the normalized high coordinate after removing both readings. The cell error is $`O(\|S^{n-1-J_n-h}\|)`$, and the low reading costs $`O(\|S^l\|)`$ by geometric summation. In the neutral coordinates, removing the high reading and the cell error costs $O(1)$ before dividing by $n$, and multiplication by $R^{-j}$ preserves norms. Thus

~~~math
                   \|z'_0\|\le c\delta n/8+O(1)\le cl .
~~~

All conditions of (3) are satisfied. Attach the chosen words to the reading of $z'$ to obtain $`z\in A_n(\mathcal D)`$. Letting the exceptional high volume tend to zero proves (8).

It follows that $`\liminf |G_n|\ge(1-\delta)^b |G|`$ independently of the cell choice, since $`|G_n|=v_n|A_n(\mathcal D)|`$. Let $\delta$ decrease to zero. The upper estimate now gives (2) and $`|G_n\mathbin{\triangle} G|\to0`$ for every sequence of the stated cells. For any other tiling by shrinking fundamental cells at the same points, the exceptional-center bound and total volume are unchanged, so the same conclusion holds. Uniform continuity of continuous functions on the common bounded box gives weak convergence for the centers.

## The radial singularity

With $q=e^H z$ and $`\mathcal S_{\mathcal D}(z)=\sum_{n\ge1}|A_n(\mathcal D)|z^n`$, (2) gives

~~~math
    \lim_{q\uparrow1}(1-q)^{b+1}\mathcal S_{\mathcal D}(q e^{-H})
                          = b!\,e^{-H} C(\mathcal D).
~~~

Indeed $`(1-q)^{b+1}\sum_{n\ge1} n^b q^n\to b!`$ by repeated differentiation of the geometric series, and any fixed finite prefix disappears. This is an Abelian consequence of the pointwise count. The return tilings give the pointwise result independently of the averaging. The radial limit alone gives no meromorphic continuation.

For the two digit sets $`\{0,1\}`$ and $`\{0,1\}+\{0,\alpha\}`$ in a common field, the ratio of the two counts tends to the ratio of their constants in (2). The same is true for the ratio of the generating functions on this radius. See the [application to individual two-row coefficients](the-limit-of-each-two-row-coefficient-and-its-abel-mean.md).
