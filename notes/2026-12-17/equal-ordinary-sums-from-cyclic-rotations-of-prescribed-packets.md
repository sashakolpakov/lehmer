# Equal ordinary sums from cyclic rotations of prescribed packets

Let $`p`$ be prime, let $`x\in\mathbb F_p^\times`$, and let $`Y`$ be the number of distinct ordinary subset sums of $`1,x,\ldots,x^{n-1}`$. Fix $`m`$ disjoint ordered packets of $`r\ge2`$ sites each, chosen anywhere in the word. Denote the list of powers in packet $`i`$ by $`(b_{i,0},\ldots,b_{i,r-1})`$. The ordering can differ between packets and can be chosen after seeing the multiplier.

Call a set of packets $`I`$ feasible if there are offsets $`t_i\in\mathbb Z/r\mathbb Z`$ for which the following $`r`$ ordinary sums are all equal:

~~~math
                  \sum_{i\in I} b_{i,t_i+j},\qquad j=0,\ldots,r-1 .
~~~

Every chosen packet supplies one site to each sum, in its prescribed cyclic order. Every unchosen packet is omitted in its entirety. The empty mask is feasible.

**Theorem.** Every mask $`J\subseteq\{1,\ldots,m\}`$ contains a feasible $`I`$ satisfying

~~~math
              |J\setminus I|\le D,\qquad
              D=\frac{(r-1)\ln Y}{\ln(r/(r-1))}.                       \tag{1}
~~~

In particular, if every feasible mask misses at least $`t`$ packets from the full list, then $`\ln Y\ge t\ln(r/(r-1))/(r-1)`$. This is a bound at the original multiplier and prime, without an order condition. Earlier near-complete partitions allowed individual sites to move freely between the equal-sum parts. Here both the packets and their cyclic orderings are prescribed. [Near-complete partitions with individual-site choices](../2026-12-15/near-complete-equal-partitions-of-sampled-power-positions.md) · [The cyclic shift rank argument for disjoint parts](../2026-12-09/how-many-disjoint-positive-representations-can-share-one-value.md#a-cyclic-shift-matrix-for-genuinely-disjoint-representations)

## The rank argument on a prescribed set of packets

Use $`d`$ packets on which only the empty mask is feasible. For $`t\in(\mathbb Z/r\mathbb Z)^d`$, let $`F(t)\in\mathbb F_p^r`$ record all $`r`$ sums, using all $`d`$ packets and the offsets $`t`$. Every coordinate takes at most $`Y`$ values, and the sum of the coordinates is fixed, so there are at most $`Y^{r-1}`$ records.

Let $`S`$ be the real $`r`$-by-$`r`$ cyclic permutation matrix with row $`a`$ supported on column $`a+1`$. The matrix $`M=(I_r-S)^{\otimes d}`$ has rank $`(r-1)^d`$. In an off-diagonal nonzero entry $`(t,u)`$, each $`u_i`$ is either $`t_i`$ or $`t_i+1`$, and the set $`B`$ of changed packets is nonempty. If $`F(t)=F(u)`$, discarding the unchanged packets shows that the $`r`$ sums on $`B`$ are equal to their successive cyclic shifts. This would make $`B`$ feasible. Thus on each record fiber the principal submatrix of $`M`$ is the identity. Its size is at most $`(r-1)^d`$. Counting all $`r^d`$ offset vectors gives $`r^d\le Y^{r-1}(r-1)^d`$.

Feasible assignments on disjoint packet masks can be combined, since each new row sum is the sum of their common values. Choose inside $`J`$ a feasible mask of maximum size. Its complement in $`J`$ admits only the empty feasible mask, so the preceding bound on $`d`$ proves (1).

There is also a rank-sensitive constant. Let $`v_i=(b_{i,0},\dots,b_{i,r-1})`$ and let $`U`$ rotate its coordinates. Put $`\rho=\dim_{\mathbb F_p}\mathop{\mathrm{span}}\{U^a(U-I_r)v_i:1\le i\le m,\ 0\le a<r\}`$. The records on any sublist lie in a translate of this space. Some $`\rho`$ coordinate entries determine a vector in that translate, so their number is at most $`Y^\rho`$. One can replace $`r-1`$ in the numerator of (1) by $`\rho`$, also when $`\rho=0`$.

## How many masks a slow multiplier must realize

Let $`\mathcal M`$ be the family of feasible masks and put $`D_0=\min(m,\lfloor D\rfloor)`$. Every mask is obtained from a member by adding at most $`D_0`$ elements. Consequently

~~~math
 |\mathcal M|\sum_{j=0}^{D_0}\binom mj\ge 2^m,\qquad
 \#\{I\in\mathcal M:k-D_0\le |I|\le k\}
     \sum_{j=0}^{D_0}\binom mj\ge\binom mk.                            \tag{2}
~~~

For example, if $`D_0\le m/2`$ the logarithm of the sum is at most $`m h(D_0/m)`$ for binary entropy $`h(t)=-t\ln t-(1-t)\ln(1-t)`$, by the binomial theorem. If $`m=\lfloor n/r\rfloor\to\infty`$, $`g=(\ln Y)/n`$, and $`r^3g\to0`$, then $`D_0=o(m)`$ by $`\ln(r/(r-1))\ge1/r`$. **Every** ordered partition at these parameters therefore has $`2^{m-o(m)}`$ feasible masks. At any fixed $`0<u<1`$, it has at least $`\exp(m h(u)-o(m))`$ with sizes between $`\lfloor um\rfloor-D_0`$ and $`\lfloor um\rfloor`$. In particular, for fixed $`r`$, an exponential deficit in this total mask count at even one prescribed partition forces a positive ordinary growth exponent.

## Tests in the original prime field and one quadratic extension

Let $`B_i(Z)=\sum_{j=0}^{r-1}b_{i,j}Z^j`$ and $`J_r(Z)=1+Z+\cdots+Z^{r-1}`$. A mask $`I`$ is feasible exactly when there are offsets $`u_i`$ such that

~~~math
         \sum_{i\in I} Z^{u_i} B_i(Z)=0
                       \quad\text{in }\mathbb F_p[Z]/(J_r(Z)).           \tag{3}
~~~

Indeed modulo $`Z^r-1`$ the coefficient vector is the vector of row sums, using $`t_i=-u_i`$. It is constant precisely when the element is a scalar multiple of $`J_r`$, and the multiples of $`J_r`$ in this cyclic ring are exactly those scalar multiples. This also treats $`p\mid r`$.

When $`r=3`$ and $`p\equiv2\pmod3`$, take a nontrivial cube root of unity $`\omega\in\mathbb F_{p^2}`$. For an ordered triple $`(a_i,b_i,c_i)`$ of **powers in the prime field**, put $`z_i=a_i+\omega b_i+\omega^2 c_i`$. Criterion (3) becomes the single equation $`\sum_{i\in I}\omega^{u_i}z_i=0`$ in $`\mathbb F_{p^2}`$. Thus (1) and (2) apply to masks admitting a zero after one of three allowed phase choices on each selected triple.

For $`r=2`$ and odd $`p`$, put $`z_i=b_{i,0}-b_{i,1}`$. A mask is feasible precisely when the number of distinct subset sums of its $`z_i`$ is odd. Reflection of that support in its midpoint pairs every point except the fixed point $`\tfrac12\sum_{i\in I}z_i`$. The midpoint belongs to the support precisely when a signed sum of all selected differences vanishes. Thus the two-site conclusion reads the parity of ordinary supports of matched differences for an arbitrary prescribed matching.

## A converse on the one layout of consecutive packets

Put $`m=\lfloor n/r\rfloor`$ and give packet $`i`$, for $`0\le i<m`$, the consecutive exponents $`ri,ri+1,\ldots,ri+r-1`$ in that order. Let $`M`$ be the maximum size of a packet mask whose only feasible submask is empty. Equivalently, $`M`$ is the maximum, over all masks, of the minimum number of deletions needed for feasibility: the residue after a maximal packing has no feasible nonempty submask, and a mask attaining $`M`$ requires deletion of all its packets. For $`x^r\ne1`$,

~~~math
 \frac{\ln(r/(r-1))}{r-1}M\le\ln Y
        \le (n-rm)\ln2+r\ln\left(\sum_{j=0}^M\binom mj\right).          \tag{4}
~~~

The left inequality is (1) on the mask attaining $`M`$. For the right one, each packet polynomial from (3) is $`x^{ri}V(Z)`$, where $`V(Z)=\sum_{j=0}^{r-1}(xZ)^j`$. Since $`(1-xZ)V(Z)=1-x^r`$ modulo $`J_r(Z)`$, this factor $`V`$ is invertible. Thus a mask is feasible exactly when **all** of its seed elements $`x^{ri}`$ can be partitioned into $`r`$ groups of the same sum. The groups may have different sizes. Any dissociated set of seed elements admits only the empty feasible submask, because no two different subsets of a dissociated list have equal sums.

Let $`b`$ be the greatest size of a dissociated seed sublist, so $`b\le M`$. Choosing the lexicographically first representative of every seed sum gives a binary family whose shattered sets are all dissociated: in a shattered set, any lexicographically larger of two equal-sum patterns could be replaced by the smaller one in a word realizing it. Sauer–Shelah therefore bounds the number of seed sums by $`\sum_{j=0}^b\binom mj`$. Each of the $`r`$ lanes of the first $`rm`$ sites has the same support size as the seed list, by scaling. The last $`n-rm`$ sites contribute at most $`2^{n-rm}`$ possibilities, proving (4). [Subset sums and shattering](../2026-12-15/disjoint-equal-weight-subset-collisions-in-a-prime-cycle.md#the-lower-bound-for-every-list)

For fixed $`r\ge2`$ at eligible orders and large $`n`$, (4) proves that a uniform positive exponent is equivalent to $`M\ge c_r m`$ uniformly for this fixed layout. Obtaining this linear bound for the actual powers at every eligible multiplier remains open.
