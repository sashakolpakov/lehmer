# Limiting curves of powers with coalescing expanding conjugates

Select a fixed number of distinct expanding conjugates of each of a sequence of algebraic numbers. Use one real coordinate for each real conjugate and two for each chosen nonreal pair, taking one representative from each pair. Write $D$ for the resulting real dimension, $A$ for coordinatewise multiplication by the selected conjugates, and $v$ for the vector with entry one at each selected place. The simultaneous values of an original power are $A^k v$. Put $h=\max_i\ln|z_i|$ for the selected conjugates $z_i$, and suppose $h\downarrow0$. After passage to a subsequence group the coordinates for which $\ln|z_i|/h$ has the same limit $c$. Retain the groups with $c>0$ and write $d_c$ for their real dimensions. In what follows $D$ is the sum of these retained dimensions.

There are real linear changes of coordinates separately within each group, allowed to vary with the source, with the following properties along a further subsequence.

* In the new coordinates the orbit on bounded nonnegative intervals of rescaled time $hk$ approximates $D$ smooth arcs whose tangent vectors at their centers are linearly independent. One real linear functional is strictly positive on all the arcs after restricting their lengths.
* In a group of dimension $d_c$, letting $s_c=\min_{i\text{ in group}}\ln|z_i|$, the normalized multiplication map $M_c$ satisfies, for every integer $b\ge0$,
  ```math
  \|M_c^{-b}\|\le C_D(1+hb)^{d_c-1}e^{-b s_c}.
  ```
  On every bounded interval $|hk|\le R$ both $M_c^k$ and its inverse have norm bounded by $C_{D,R}$.

In the first assertion, choose any finite number of points on the arcs, including several on the same arc. When their rescaled times are distinct, these points can be approximated simultaneously by distinct original exponents for every sufficiently far member of the subsequence. No condition on the arguments of the conjugates enters these statements. The arcs supply continuously adjustable directions for selecting a block of exponents. The backward estimate controls earlier blocks at the scale of the current block.

## Normalizing a group of coordinates

Suppress the group index and set $d=d_c$, $N=\lceil1/h\rceil$. The first $d$ orbit vectors in this group span it: their real coordinate matrix is an invertible change of rows of a complex Vandermonde matrix on the distinct eigenvalues (including both members of every nonreal pair). Among the first $dN$ vectors choose $d$ maximizing the absolute determinant. Send these vectors to the standard basis by a real linear isomorphism $S$. With $M=SAS^{-1}$ and $u=Sv$ in this group one has
```math
 \|M^k u\|_\infty\le1\quad(0\le k\lt dN).
```
Indeed each coordinate is a ratio of determinants bounded by maximality. Every standard basis vector occurs among these normalized samples.

Write $B=M^N$ and $\sigma=Ns_c$. Its $d$ complex eigenvalues have moduli between $e^\sigma$ and $e^2$ for small $h$. For each $r\ge0$, $B^{-r}$ has an expression as a polynomial in $B$ of degree below $d$ whose coefficients have absolute values at most
```math
                      C_d(1+r)^{d-1}e^{-\sigma r}.                         \tag{1}
```
To see this, put $Y=B^{-1}$. In $(I-tY)^{-1}$ the scalar denominator is $\prod_i(1-t\lambda_i)$, where the $\lambda_i$ are the eigenvalues of $Y$. The coefficient of $t^j$ in the reciprocal denominator has absolute value at most $\binom{j+d-1}{d-1}e^{-j\sigma}$ by expanding the $d$ geometric series. Multiplying the denominator by $\sum_{j\ge0}Y^jt^j$ gives a matrix polynomial of degree below $d$ by Cayley–Hamilton. Its coefficients are combinations of $I,Y,\ldots,Y^{d-1}$ with scalar coefficients bounded in terms of $d$. This gives (1) first in powers of $Y$, allowing a factor $e^{(d-1)\sigma}\le e^{2d}$. The characteristic polynomial of $B$ has bounded coefficients and constant term of absolute value at least one. Cayley–Hamilton therefore expresses $Y$ and its first $d-1$ powers in the basis $I,B,\ldots,B^{d-1}$ with uniformly bounded coefficients, proving (1).

For a sample exponent $0\le k<dN$, write $k-b=i+jN$ with $0\le i<N$. If $j\ge0$, then $j<d$ and the shifted vector is already bounded. If $j<0$, use (1) on $M^i u$. All the vectors $B^\ell M^iu$, $0\le\ell<d$, lie in the initial normalized window. As $|j+b/N|\le d$, this proves the stated backward estimate on every chosen basis vector, hence in operator norm after changing the constant. For $|hb|\le R$, forward shifts use at most $O_{d,R}(1)$ further steps of the recurrence of $B$. Its bounded characteristic coefficients give the forward bound.

## The limiting matrix group

Make these choices in all groups, with $M$ block diagonal and $u$ the joint normalized vector. Pass to a subsequence on which $u$ converges to $u_\infty$. Inside $`\mathbb R\times\prod_c\mathop{\mathrm{GL}}(d_c,\mathbb R)`$ consider the closed abelian subgroups
```math
                         \{(hk,M^k):k\in\mathbb Z\}.
```
On each fixed closed time interval $[-R,R]$ both the matrices and inverses remain in a common bounded set by the estimates just proved. The restricted sets thus lie in a compact space. By compactness of its nonempty compact subsets in the Hausdorff metric, and a diagonal subsequence over integral $R$, they converge locally to a closed abelian subgroup $G$. Explicitly, take the union of the nested limits on $[-R,R]$. In the interior of a smaller time window the limits agree, which gives closedness. Each member is approximated along the entire selected subsequence. Products, inverses and commutation pass to the limit using a sufficiently large time window. Rounding $t/h$ to an integer and extracting a limit of the bounded matrices shows that the time projection of $G$ is all of $\mathbb R$.

By the closed subgroup theorem $G$ is a finite-dimensional Lie group. The differential of its time projection is nonzero. Otherwise the homomorphism would be locally constant, hence constant on each connected component; the second-countable manifold $G$ has only countably many components. Choose a Lie algebra element projecting to one. Its one-parameter subgroup is $(t,e^{tF})\in G$ for a block diagonal real matrix $F$. Any group element at time $t$ has in its $c$ block only eigenvalues of modulus $e^{ct}$. This follows by continuity of roots of the characteristic polynomial and the corresponding moduli $|z_i|^k$ before passage to the limit. In particular $F$ is invertible, since the eigenvalues of $e^F$ all have modulus greater than one. [Closed subgroup theorem, MIT Lie Groups and Lie Algebras I](https://ocw.mit.edu/courses/18-745-lie-groups-and-lie-algebras-i-fall-2020/mit18_745_f20_lec_full.pdf#page=25)

Let $V$ be the span of the vectors $g u_\infty$ over $(t,g)\in G$. Its projection onto each group of coordinates is surjective. Each of that group's standard basis vectors was reached at an exponent $k<d_cN$, and a subsequential limit of the joint matrices at those bounded times still realizes this vector in the projection. The subspace $V$ is invariant under $e^F$. The characteristic polynomials of its ambient diagonal blocks are pairwise coprime because the eigenvalue moduli $e^c$ are distinct for different groups. By the polynomial Chinese remainder theorem, projection onto each individual block is a polynomial in $e^F$. Those projections preserve $V$. Surjectivity on each block now gives $V=\mathbb R^D$.

Choose $(t_i,g_i)\in G$, $1\le i\le D$, with $g_i u_\infty$ linearly independent. Translating all these elements by a common $(T,e^{TF})$ allows all their times to be positive. The arcs
```math
                       s\longmapsto e^{sF} g_i u_\infty
```
are realized in the limit at times $t_i+s$, on short intervals about $s=0$. Their tangent vectors there are the independent vectors $Fg_i u_\infty$. A real linear functional sending each of the independent centers to one remains positive on short arcs about all of them. For finitely many samples with distinct limiting times, use the simultaneous Hausdorff approximation in a common time window. Disjoint small neighborhoods of the times ensure distinct exponents.

## Tail estimate at unequal radial rates

Suppose a fixed finite block uses $m$ sites in a bounded interval of rescaled time. All its individual digits have norm $O(1)$ in the normalized coordinates of each group. Repeat the block with period $g$ exponents, and divide the original embeddings by the power at the current block start before changing coordinates. Then, within group $c$, the total norm from all earlier blocks is at most
```math
          C m\sum_{\ell\ge1}(1+\ell hg)^{d_c-1}e^{-\ell g s_c}.
```
For fixed large $T$, let $hg\to T$ as the source varies. Since $s_c/h\to c$, eventually $g s_c\ge cT-1$. The sum is then at most $C' m(1+T)^{d_c-1}e^{-cT}$, with constants depending on the limiting rates, dimension and original bounded time window. In particular, for a volume parameter $U\asymp m$ and desired coordinate errors $e^{-cU}$, a period with $hg\to U+C''\ln(2m)$ makes all earlier contributions smaller than $e^{-cU}/4$ in every group for sufficiently large fixed $m$, followed by sufficiently small $h$. The rates may coincide within arbitrarily ill-conditioned clusters in the original embeddings.
