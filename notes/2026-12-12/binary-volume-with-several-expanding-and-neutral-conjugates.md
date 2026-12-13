# Binary volume with several expanding and neutral conjugates

Let $\beta$ be a fixed nontorsion algebraic unit. Write $H=\log M(\beta)$ and let $r,u$ be the real dimensions of the expanding and unit-circle embeddings respectively, counting complex pairs twice. For the neutral coordinates let $U$ be diagonal multiplication by one complex representative from each conjugate pair. On the expanding coordinates let $B$ be diagonal multiplication by the expanding conjugates, using real blocks for complex places. Let $e$ denote the projection of the field element one in either set of coordinates.

Suppose that for some integer $q\ge3$ the expanding attractor
```math
                 E=\left\{\sum_{i\ge1} a_i B^{-qi}e:a_i\in\{-1,1\}\right\}
```
has nonempty interior. Then the number $Y_n$ of distinct ordinary binary sums of $1,\beta,\ldots,\beta^{n-1}$ satisfies
```math
                 Y_n\asymp_\beta e^{nH}n^u .
```
The count also gives $\log P_n\gg_\beta n/\log n$ for the largest multiplicative fiber on these ordinary endpoints. The order of growth holds after reduction to any sufficiently large degree-one prime at natural width if $2H<\log2$. [Divisibility across consecutive blocks](ordinary-binary-products-from-divisibility-in-consecutive-blocks.md)

One sufficient test is $qrH\le\log2$ together with the expanding powers $(\sigma\beta)^q$ remaining pairwise distinct over the full list including each complex conjugate. Distinctness makes $e$ cyclic over the reals, and the real determinant of $B^{-q}$ has modulus $e^{-qH}$. Neutral powers may coincide and may satisfy arbitrary multiplicative relations. [Hare and Sidorov, Theorem 1.1](https://arxiv.org/abs/1506.08714)

In particular $3rH\le\log2$ alone suffices for the volume conclusion. On replacing the source by its cube, let $s=[\mathbb Q(\beta):\mathbb Q(\beta^3)]$. Each conjugate of the new source has exactly $s$ preimages among the old conjugates. Hence its expanding dimension, neutral dimension and log measure are $r/s,u/s,3H/s$. Whenever $s\ge2$, the product of expanding dimension and log measure decreases by the factor $3/s^2\le3/4$. Continue cubing until the field degree is preserved, which must occur after finitely many strict degree drops. Then cubing leaves the expanding powers distinct and the preceding sufficient test applies. To lift back one step, take $s$ independent lanes indexed by $3i+j$, $0\le j<s$. The first $s$ powers of $\beta$ are independent over $\mathbb Q(\beta^3)$, so $Y_{3m}(\beta)\ge Y_m(\beta^3)^s$. The full volume bound for the cube gives the assertion for the original source by the three parameter identities and monotonicity.

## Choosing the expanding digits with the other lanes prescribed

Put $T=B^q$. Fix a ball $B(c,r_0)\subset E$ and a positive $A$ such that $B^l E\subset B(0,A)$ for every $0\le l<q$. Every $y\in E$ has, for every integer $L\ge1$, a signed block and a remainder satisfying
```math
               T^L y-\sum_{i=0}^{L-1}a_i T^i e\in E.
```
All norms here may be Euclidean in the real coordinates, for which $`\|T^{-j}\|\to0`$ exponentially.

Split the digit index $i$ in positions $qi+l$ into blocks of $L$ successive indices, and give the blocks high-lane labels $h=0,1,\ldots,q-1$ cyclically in increasing index order. The high lane in a block uses positions $qi+M_h$ with $M_h=qK+h$ and a fixed positive integer $K$. All other lanes use the usual positions $qi+l$, $l\ne h$. In addition to the $L$ high digits, reserve the first $L_0$ bits on a correcting lane of residue $b$ distinct from $h$ and the high label of the preceding lower block; $q\ge3$ suffices. Exclude the first $K$ sites in the residue of that lower high label from the unshifted lanes. These positions fall in the preceding block's shifted lane. Thus no two digit locations coincide when $L\ge\max(K,L_0)$. All bits outside the reserved and excluded positions are free for neutral steering. The choices at the outermost blocks may follow the same periodic rule.

Use the state ball $S_h=B(B^{M_h}c,A)$ for input to a block of high label $h$. For any prescribed assignment of its free signs and any $y\in S_h$, its reserved signs can be chosen so that $T^L y$ minus the full expanding block, relative to the bottom of the block, belongs to the state ball $S_{h'}$ for the next lower block. To prove this, let $D$ be $T^{-L}$ times the contribution of the assigned digits. Its norm is bounded independently of $K,L,L_0$ by geometric summation over all the unshifted lanes. Choose $K$ so large that for all choices of labels and all $L\ge L_0$,
```math
            B^{-M_h}(y-D-T^{L_0-L}B^b c)\in B(c,r_0).
```
This follows from $`\|B^{-M_h}\|\to0`$, the definition of $S_h$ and $`\|T^{L_0-L}\|\le1`$. Decode this point with the $L$ high signs. The remaining raw expanding value is $T^{L_0}B^b c+B^{M_h}e'$ for some $e'\in E$. Write $s'=B^{M_{h'}}c$. Choose $L_0$ large enough, after $K$, that $c+T^{-L_0} B^{-b}(B^{M_h}e'-s')\in B(c,r_0)$ for all $e'\in E$ and all the finitely many label choices. Decoding with the bottom $L_0$ bits of lane $b$ leaves a remainder in $s'+B^b E\subset S_{h'}$. These choices work for every sufficiently large $L$.

## Steering the unit-circle coordinates

Assume $u>0$, since volume comparison for the expanding attractor proves the result for $u=0$ using the full ordinary attractor (which contains $E$ up to shifting and sign translation). Put $G_q=\overline{\langle U^q\rangle}$. For one lane of length $L$ with offset $l$, the continuous neutral sums with digits in $[-1,1]$ form a zonotope. Divided by $L$, it converges to the origin-symmetric convex set $Z_l$ with support function
```math
                   h_l(f)=\int_{G_q} |f(U^l g e)|\,dg
```
at each real linear functional $f$. Indeed the support function of the finite normalized set is the average of $|f(U^{qi+l}e)|$. Character orthogonality and the finite geometric series give convergence of these averages for trigonometric polynomials on $G_q$, then uniform approximation gives the assertion for continuous functions. Convergence is uniform for unit $f$ by equicontinuity on the compact unit sphere. Translation of the starting index $i$ by an integer rotates the finite sets by a power of $U^q$. The limit $Z_l$ is invariant under every such rotation, so the convergence is uniform over the starting index. A high lane of offset $qK+h$ has the same limit $Z_h$.

Let $Z=\sum_{l=0}^{q-1} Z_l$. Every real functional vanishing on $Z$ vanishes on every $U^je$, by the continuity and nonnegativity of each integrand and full support of Haar measure in $G_q$. Vandermonde independence at the distinct original neutral conjugates makes these orbit vectors span the neutral space. Thus $Z$ has interior and its gauge is a norm.

Now treat $q$ consecutive blocks as one group. Every label is the high label exactly once. The aggregate continuous zonotope of all freely assignable sites divided by $L$ converges to $(q-1)Z$: each lane supplies $q-1$ unshifted blocks, omitting only $O_q(K+L_0)$ sites. The aggregate zonotope of all reserved bits divided by $L$ converges to $Z$, since there is one complete high lane of every label and only $qL_0$ correcting bits. All statements hold uniformly over the group's starting index by the rotation observation. Use $L$ sufficiently large so the free zonotope contains $7L Z/4$ and all possible reserved contributions are in $9L Z/8$. These inclusions follow from convergence of support functions and the interior of $Z$ even if individual $Z_l$ have empty interior.

Every target in the continuous control zonotope can be approximated in the $Z$ norm within a constant $J$ by sign choices on the same positions. Indeed take an extreme point of the box of continuous digit choices satisfying the vector equation. At most $u$ entries lie strictly between endpoints, by linear dependence of more than $u$ free columns. Rounding to signs changes the vector by at most $`u\sup_j\|U^je\|_Z`$. Enlarge $L$ so $J\le L/16$.

For $m=bqL$ indices and any desired global neutral value $v\in (m/(4q))Z$, process the $b$ groups from high to low. In each group set all its free signs to approximate $v/b$ plus the residual error from all earlier groups. Then decode the reserved bits for the expanding state in descending block order. Their combined neutral cost and the rounding leave an error of norm at most $J+9L/8$ in the new group total relative to its control target. This maintains the induction because
```math
                   L/4+J+9L/8<7L/4 .
```
Simultaneously every expanding target in $T^m S_h$, for the top block's high label $h$, is tracked to bounded error. A residual in $T^{a+L}S_h$ at the top of a block starting at $a$ leaves a value in $T^a S_{h'}$ at its bottom. At the end the residual belongs to a fixed bounded state ball.

## Counting the ordinary endpoints

The signed sums therefore approximate the entire product $T^m S_h\times(m/(4q))Z$ with bounded absolute errors independent of $m$. Its volume in the expanding and neutral projections is a fixed positive constant times $e^{qmH}m^u$. A set providing that cover at fixed accuracy must have at least a constant times this many elements. All the signed digit positions used were fixed before specifying the target. Adding their full sum and dividing by two gives a bijection of these signed values with ordinary binary values on the same positions. They fit in width $qm+qK+q$. Taking the largest allowed multiple $m$ of the fixed $qL$ gives the lower estimate at every large width. For the upper estimate all native order points lie in the ordinary word's archimedean box, of volume $O_\beta(e^{nH}(1+n)^u)$. Packing by the nonzero integral norm of differences bounds their number by the same order.
