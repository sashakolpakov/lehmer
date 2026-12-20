# A tail bound for primitive returns using all contracting conjugates

## A signed return without a short vanishing part

Take a nontorsion algebraic unit $\beta$ with $0<H=\ln M(\beta)\le1/2$. At first work with labels $\beta^i$ and equality in $\mathbb Z[\beta]$. Write $J$ for any finite set of integer exponents, $m=|J|$. A signed return is a word $`c\in\{0,\pm1\}^J`$ with $\sum c_i\beta^i=0$. Its size is the number of occupied sites. A **part** uses a nonempty subset of those sites with the signs unchanged. A return is primitive if it is nonempty and no proper part returns.

Fix an integer $K\ge2$. Let $Y_{J,K}(z)$ sum $z^{|\mathop{\mathrm{supp}}c|}$ over returns with **no returning part of size less than $K$**, including the empty word. In particular it includes every primitive return of size at least $K$.

**Theorem.** There is $B=(C K/H)^{C^K}$ for an absolute $C$ such that

~~~math
         \boxed{\displaystyle
           \ln Y_{J,K}(z)\le B m z^K
                          \qquad(0\lt z\le 1/B).}                        \tag{1}
~~~

The same bound holds in a prime cycle with $J\subseteq[0,n)$, $n$ the bit length, under the projection hypothesis below. All returns and parts in the prime version are tested modulo that prime.

In either version let $Z_J(z)$ be the sum for all returns, and $Z_J^{(<K)}(z)$ the sum for words admitting a partition into returning parts of size less than $K$, counting each word once. Both include zero. Removing disjoint short parts until none remain gives

~~~math
          0\le\ln Z_J(z)-\ln Z_J^{(\lt K)}(z)\le Bm z^K .             \tag{2}
~~~

Indeed each pair of the removed word and the remainder determines the original word. This bounds the cost of **all** larger sizes together, with no dependence on the degree or on the slowest radial contraction. Compare the [bound using one real conjugate](../2026-12-19/large-primitive-returns-below-the-real-root-threshold.md), which permits larger activities in that case.

The proof builds a finite list of patterns of size less than $K$. An interaction between two disjoint patterns either combines them into a pattern on the list or uses at least $K$ positions. After these combinations, the remaining contributions are controlled by shifting the contour in an independence polynomial.

## Ordering several families of powers

In real coordinates let $A$ act by multiplication by the contracting conjugates of $\beta$, with one plane per nonreal conjugate pair. Write $v(g)$ for the vector of these embeddings of $g\in\mathbb Z[\beta]$. Thus $A$ is invertible, $|\det A|=e^{-H}$ and $v(\beta^i g)=A^i v(g)$. For every $g\ne0$ the vectors $A^i v(g)$ for $i\ge0$ span this space by the Vandermonde determinant, since no embedding vanishes.

For each of finitely many nonzero labels $g_a$ choose an integer offset $h_a$. Display the family at time $j\in\mathbb Z$ by the vector $A^j w_a$ where $w_a=A^{h_a}v(g_a)$. Order by increasing time and break ties in a fixed order of the families. At time zero put

~~~math
      G=\sum_a\sum_{j\ge0} A^j w_aw_a^{\mathsf T}(A^j)^{\mathsf T},
      \qquad
      G_a=AGA^{\mathsf T}+\sum_{b>a} w_bw_b^{\mathsf T}.
~~~

The sums converge and all matrices are positive definite. Thus $G_a$ sums over all entries strictly later than the head of family $a$. Define

~~~math
       r_a=w_a^{\mathsf T}G_a^{-1}w_a,\qquad c_a=\ln(1+r_a),
            \qquad f_a=G_a^{-1}w_a/r_a .
~~~

Then $f_a^{\mathsf T}w_a=1$ and the sum of the squared readings of $f_a$ on all later entries is $1/r_a$, the minimum subject to this normalization. Two key facts are

~~~math
         \sum_a c_a=2H,\qquad
           e^{-2H}G\preceq AGA^{\mathsf T}\preceq G .                 \tag{3}
~~~

The first telescopes the determinant lemma over the heads. The second holds since the eigenvalues relative to $G$ are at most one and their product is $e^{-2H}$. For a head at time $j$ apply $f_a^{\mathsf T}A^{-j}$, so all statements are translation invariant.

## Adding families while keeping the old order

Keep all old offsets fixed, put $`c_*=\min_{\rm old} c_a`$ and add $N\ge1$ new families after the old ones in the tie order. For any $0<\tau<H/N$ we can choose their offsets so that each new cost lies in $[\tau/4,4\tau]$.

To see this, minimize over the new integer offsets

~~~math
                      \ln\det G+\tau\sum_{\rm new}h_a .
~~~

There is a minimum. The old families give a fixed lower bound on $\ln\det G$. Each new family alone gives a lower bound of the form $C_a-2Hh_a$ by translation of its Gram matrix. These bounds force the objective to infinity if the least offset tends to minus infinity, or if the greatest goes to infinity with all offsets bounded below.

Use $G$ at the minimum. Increasing $h_a$ by one removes $w_aw_a^{\mathsf T}$, and decreasing it by one adds the outer product of $A^{-1}w_a$. Thus for every new family

~~~math
     w_a^{\mathsf T}G^{-1}w_a\le 1-e^{-\tau},\qquad
     w_a^{\mathsf T}(AGA^{\mathsf T})^{-1}w_a\ge e^\tau-1 .
~~~

Since $AGA^{\mathsf T}\preceq G_a\preceq G$, (3) gives
$e^{-2H}(e^\tau-1)\le r_a\le e^{2H}(1-e^{-\tau})$. This gives the claimed interval, using concavity of the logarithm for the lower bound.

Every old cost decreases weakly, since the later matrix only increases. By (3) each old cost drops by at most $4N\tau$. If $`4N\tau\le c_*/2`$, the change in the **entire list of readings on the old later entries** satisfies

~~~math
   \sum_{\rm old\ later}
       |(f_a^{\rm new}-f_a^{\rm old})^{\mathsf T} A^j w_b|^2
                  \le \frac1{r_a^{\rm new}}-\frac1{r_a^{\rm old}}
                  \le \frac{16N\tau}{c_*^2}.                          \tag{4}
~~~

The first inequality is orthogonality for the old minimum, followed by including the new entries in the new sum. The second follows by integrating the derivative of $1/(e^x-1)$, whose magnitude is at most $1/x^2$. We use (4) to keep the same tests for pairs of old patterns.

## The finite list of patterns

A pattern is a finite signed word, taken up to overall sign and translation. Normalize its least exponent to zero and its coefficient there to one. Keep only patterns of nonzero value at $\beta$. Each pattern supplies one family above, with $g_a$ its value. Thus a placement starting at $i$ is displayed at time $i-h_a$.

Set $\eta=1/(32K)$. Start with the single site, of cost $2H$ and offset zero. In rounds $q=2,\ldots,K-1$ do the following.

* For each earlier head, consider every strictly later placement whose reading in absolute value exceeds $\eta/2$. There are at most $`4/(\eta^2 c_*)`$ such entries, by the squared sum bound. Use only disjoint pairs of placements with total size $q$.
* Combine them with either relative sign, normalize and add all resulting nonzero patterns to the list without duplicates. If $N$ patterns are added, use the preceding construction with

~~~math
                    \tau=\frac{\eta^2 c_*^2}{2^{12}K^2 N}.
~~~

Here $`c_*\le 2H\le1`$, so $\tau<H/N$. By (4) each earlier reading on a later old entry changes by at most $\eta/(16K)$ in this round. Consequently in the **final** order every disjoint pair of total size $q<K$ with absolute reading greater than $\eta$ has each combination of nonzero value at $\beta$ on the list up to sign and translation. Indeed both constituents already existed before round $q$ and their order and relative offsets have been preserved. The assertion includes the case when just one combination is nonzero.

There is a bound $D=(C_0 K/H)^{C_0^K}$ for the final number of families, all $1/c_a$, and the quantities below after increasing the absolute $C_0$. Indeed if $S$ bounds both the old number and $`1/c_*`$ and is at least two, then $N\le 8S^2/\eta^2$ and the next bound can be taken to be $C_1 K^6 S^4$. Iterate from $S=\max(2,1/(2H))$.

Make a graph on all placements contained in $J$ of the listed patterns. Join any two which overlap or whose earlier functional has absolute reading greater than $\eta$ at the later vector. Signs do not affect adjacency. There are at most $mD$ vertices. The maximum degree is at most $D$ after increasing the constant. Indeed the outgoing list per head has length at most $1/(r_a\eta^2)$. For incoming pairs use the sum of these bounds over families, since each relative time determines at most one earlier placement in its family. For overlaps use at most $K^2$ offsets per pair of families.

Every placement now has a real additive functional on $\mathbb Z[\beta]$ with value one at its label. On later nonneighbors, its readings $d_i$ satisfy

~~~math
                   |d_i|\le\eta,\qquad \sum_i d_i^2\le D.             \tag{5}
~~~

## Shifting a contour with exclusions

For an induced subgraph $F$ and angles $\theta_i$ define

~~~math
           R_F(\theta)=\sum_{S\ {\rm independent\ in}\ F}
                          \prod_{i\in S}2u^{s_i}\cos\theta_i ,
~~~

where $s_i$ is the pattern size, $1\le s_i<K$. Take $0<u\le (C_2 K D)^{-C_2}$ for a sufficiently large absolute $C_2$. The polynomial is positive on all real angles. We will use, with $T=4K\ln(1/u)$, the pointwise estimate

~~~math
       |R_F(\theta+\mathrm i T d)|\le 2 R_F(\theta)                   \tag{6}
~~~

for any real $\theta$ and $d$ as in (5).

Here is a proof. In the strip $|\Im\theta_i|\le T\eta+1$ each vertex weight has modulus at most $2e u^{7/8}$. For every induced graph and vertex $i$, induction on the number of vertices gives nonvanishing and

~~~math
       \left|\frac{R_F}{R_{F-i}}-1\right|\le\frac1{2(D+1)} .
~~~

Indeed the difference from one is the weight at $i$ times $R_{F-N[i]}/R_{F-i}$, where $N[i]$ includes the vertex and all its neighbors. Removing its neighbors successively costs at most $(1-1/(2(D+1)))^{-D}\le e$ by induction. This proves the claim, including positivity for real angles.

The derivative of $\ln R_F$ in each coordinate has modulus at most $C u^{7/8}$ on this strip, by differentiating just that vertex weight and using the same ratios. On the strip of width $T\eta$ the absolute row sums of the Hessian of $\ln R_F$ are therefore $O(u^{7/8})$. Apply Cauchy's derivative estimate to each first derivative along a complex line of radius one with direction entries of modulus one chosen to align that row. Symmetry gives the same column bound. Along $\theta+\mathrm i t d$ the second derivative of the real log modulus is bounded above by $C u^{7/8}\sum_i d_i^2$. The first derivative vanishes at $t=0$ since $R_F$ is real and positive there. Thus (6) follows from $C u^{7/8} D T^2\le\ln 2$.

Now evaluate angles at a Haar character of $\mathbb Z[\beta]$ on the vertex labels. The integral $\Xi_F(u)$ of $R_F$ is the total weight of independent signed configurations with zero sum. We claim

~~~math
                          \ln\Xi_F(u)\le 4|F|u^{4K}.                  \tag{7}
~~~

Take the earliest vertex $a$ in $F$. The integral with that vertex present is $u^{s_a}$ times the sum of the two integrals of $e^{\pm\mathrm i\theta_a}R_{F-N[a]}$. In each translate the power basis angles by the imaginary vector given by its functional times $\pm\mathrm i T$, choosing the sign so that the exponential gains the factor $e^{-T}$. The integral is unchanged by periodicity and analyticity. All other entries are later nonneighbors, so (6) bounds the absolute integral for each sign by $2u^{4K}\Xi_{F-N[a]}(u)$. The latter integral without its prefactor is at most $\Xi_{F-a}(u)$ by counting configurations. This proves (7) by iteration.

## The prime projection hypothesis

In the prime version let the labels be $x^i$ modulo $p$, where $\beta$ reduces to $x$. Assume that on width $n$ an orthogonal projection $P$ has the following properties for the lattice $\Lambda$ of integer relations modulo $p$.

* For $c\in\Lambda$, the vector $Pc$ determines $\sum_i c_i\beta^i$.
* The projected group is a lattice and $e^{-t}P\Lambda$ is weakly stable, meaning each sublattice has covolume at least one in its span. We require $e^{2t}\ge 8\pi e K$.

The [common lift construction](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) gives these hypotheses for every fixed $K$ eventually if the log binary count per site tends to zero on some nonempty selection of positions, with $x$ of order at least $n$.

Let $\Xi_{F,p}(z)$ count independent signed configurations returning at the prime. Then

~~~math
                    \Xi_{F,p}(z)
                \le (1-z^{2K})^{-m}\Xi_F(\sqrt z).                    \tag{8}
~~~

Expand each configuration to a signed word $c$. Its occupied sites are disjoint across patterns, so its size is $`\|c\|^2=\sum_{i\in S}s_i`$. Even if two configurations give the same word they are counted separately. At a fixed projection $y=Pc$ pay a factor $`\exp(-\tfrac12\ln(1/z)\|y\|^2)`$ and bound the remaining weight by that at $\sqrt z$. All these configurations have the same reading at $\beta$. The weight at any reading is bounded by the weight at zero since $R_F$ is pointwise positive at real angles. The projections for words on $J$ lie in the projection of the sublattice supported on $J$, of rank at most $m$. The [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) on its rescaling bounds the sum of the paid factors by $(1-z^{2K})^{-m}$ since $e^{2t}/(4\pi e)\ge 2K$. This proves (8).

## Completing the count

Take any word counted by $Y_{J,K}$ and start with the occupied sites as individual patterns. Whenever two current patterns are adjacent in the graph, their sites are disjoint, so combine them with their actual signs. If their total size is less than $K$, their value at $\beta$ is nonzero, since otherwise this would be a forbidden returning part, also in the prime version. Thus their combination occurs in the list. If the size is at least $K$, put the combined signed word aside and remove its two constituents. Continue until the remaining collection is independent. The procedure terminates since each operation decreases the number of patterns.

The possible words put aside have size at least $K$ and there are at most $4mD^2$ possibilities by the graph bounds. Each is used at most once. The set of words put aside and the final signed configuration determine the original word by addition. For any fixed set put aside, the final configuration must have a single prescribed reading, whose total weight is bounded by the weight at zero using positivity of $R_F$ on the relevant group. Therefore

~~~math
         Y_{J,K}(z)\le (1+z^K)^{4mD^2}
              \begin{cases}
                    \Xi_F(z)&\text{at the unit},
                    \\ \Xi_{F,p}(z)&\text{at the prime},
              \end{cases}
~~~

where $F$ is the whole graph. Apply (7) and (8), taking $B$ large enough that $\sqrt z$ lies in the stipulated range. This gives (1).

The dependence on $K$ matters. This proof controls each fixed order and activities tending to zero. A bound with a fixed positive activity sufficient for the full binary growth problem remains open.

## An activity proportional to the log measure

There is a stronger version of (1) using a different choice of patterns. For $H\le1/10$, with the same prime projection hypothesis when needed, we have

~~~math
       \boxed{\displaystyle
       \ln Y_{J,K}(z)\le m (C K^5 z/H)^K
                         \qquad (0\lt z\le H/(C K^5)).}               \tag{9}
~~~

In characteristic zero the right side can be multiplied by $H$. The point of (9) is that the exponent on $1/H$ inside the parentheses is **one**, uniformly in $K$.

We use the [simultaneous scalar product and pair count](short-primitive-relations-on-random-sets-of-almost-linear-size.md#counting-the-pairs). Translate $J$ into an interval of some finite width in the unit case. Take its good placements as vertices, with its conflicts as edges. They have the same closure under signed combinations at disjoint adjacent pairs of total size below $K$. Order by the times there. Write $B_0=C_0 K^5/H$. We have, increasing the absolute $C_0$ as needed,

* at most $m(C_0 K^3/H)^{b-1}$ vertices of size $b$ and at most $B_0^b$ neighbors of size $b$ per vertex,
* a functional at each vertex giving one there and readings $d_i$ on later nonneighbors satisfying
  $|d_i|\le 1/(50K)$ and
  $\sum_{i:s_i=b} d_i^2 \le (C_0 K/H)(C_0 K^3/H)^{b-1}$.

Indeed use the scalar product with its normalized head divided by the squared norm of that head as in the [shift calculation](short-primitive-relations-on-random-sets-of-almost-linear-size.md#a-positive-polynomial-for-families-without-conflicts). The factor from normalization is at most $e^{2H}$ on each reading. The count of vertices uses $N_1=1$ and the Catalan bound there.

Put $B=C_1 K^5/H$ for $C_1$ sufficiently large compared with $C_0$. Write

~~~math
            z=a^2/B,\qquad u=a/B,\qquad T=2K\ln(1/a),
                      \qquad 0\lt a\le1/2 .
~~~

For the independence polynomial with activity $u$, the bound (6) holds with this $T$. In fact on the strip of width $T/(50K)+1$ a weight at a vertex of size $b$, and its derivative, have modulus at most

~~~math
                  2e u^b a^{-1/25}\le 2e(a^{1/2}/B)^b .
~~~

The deletion induction now gives $|R_F/R_{F-i}-1|\le 4e(a^{1/2}/B)^{s_i}$, since deleting neighbors costs at most

~~~math
                 \prod_{b\ge1}(1-4e(a^{1/2}/B)^b)^{-B_0^b}\le2 .
~~~

On the narrower strip the same Cauchy argument bounds the absolute Hessian row sum at $i$ by $C(a^{1/2}/B)^{s_i}$. By symmetry and $2|d_i d_j|\le d_i^2+d_j^2$, the change of log modulus is at most

~~~math
    C T^2\sum_i(a^{1/2}/B)^{s_i} d_i^2
       \le C T^2 \frac{C_0 K\sqrt a}{BH}\le\ln2 ,
~~~

using boundedness of $\sqrt a\ln^2(1/a)$ and the choice of $C_1$. This proves (6), including real positivity at the smaller activity $z$ by the same induction.

The earliest-vertex argument for (7) thus gives

~~~math
              \ln\Xi_F(u)\le 4 a^{2K}\sum_{i\in F}u^{s_i}
                            \le 8m u a^{2K}.
~~~

At the unit use $\Xi_F(z)\le\Xi_F(u)$. At the prime, (8) now uses $z/u=a$ as the paid factor per occupied site. It gives
$\Xi_{F,p}(z)\le (1-a^{4K})^{-m}\Xi_F(u)$, by the same Gaussian estimate.

Finally the total weight of possible words put aside in the preceding proof is at most

~~~math
   4m\sum_{\substack{1\le b,c\lt K\\ b+c\ge K}}
               (C_0 K^3/H)^{b-1} B_0^c z^{b+c}
          \le C m H\sum_{s\ge K} s (B_0 z)^s
          \le C m H a^{2K}.
~~~

This bounds the log of their product of factors $1+z^s$. Combining the bounds and absorbing absolute factors by increasing the final $C$ proves (9).

For example (9) gives $\ln Y_{J,K}(z)\le m 2^{-K}$ for $K$ of order $(H/z)^{1/5}$ with a sufficiently small constant of proportionality, whenever this is at least two and the projection hypothesis holds. This version allows the order to increase as the activity decreases relative to $H$.
