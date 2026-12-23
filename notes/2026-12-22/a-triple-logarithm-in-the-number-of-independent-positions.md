# A triple logarithm in the number of independent positions

Let $p$ be prime, $`n=\lceil\log_2 p\rceil`$ and let $x$ have order at least $n$ modulo $p$. Denote by $S$ the natural logarithm of the number of distinct subset sums of $1,x,\ldots,x^{n-1}$, and by $R$ the largest number of positions on which all subset sums are distinct. For sufficiently large $n$,

~~~math
 \boxed{\displaystyle
     R\gg \frac{S}{\min\{1+\ln(n/S),\ 1+\ln\ln\ln n\}} .}          \tag{1}
~~~

The constants are absolute. The [iterated interior layer argument](../2026-12-19/removing-cyclotomic-factors-by-iterating-the-cheapest-interior-layer.md#statement) already gives the triple logarithm. Here we use a parameter from the single lifted field, and prove a separate two-sided estimate for the rank sum below. The estimate follows by applying the [power saving for a collision polynomial](a-power-saving-in-the-degree-of-a-collision-polynomial.md) at **one fixed threshold** on a short prefix. This improves the [earlier prefix estimate](a-short-prefix-at-large-thresholds-and-the-size-of-a-dissociated-set.md) when its loss grows faster than the triple logarithm.

## A version using only the lifted unit

Use $v=\ln\sqrt2$. Let $`B_t(w)`$ be the minimum of log covolume plus $t$ times codimension over sublattices of the integer relations on the first $w$ powers. Write $`k_t(w)`$ for the codimension of a greatest-rank minimizer. Put

~~~math
            B=B_v(n),\qquad b=B/n,\qquad L=\ln(1/b).
~~~

The [binary comparison and exact lift (1)–(4)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) give $S\le 2B\le96 S$. When $b$ is sufficiently small there is a nontorsion algebraic unit $\alpha$ of log Mahler measure $H(\alpha)\le b$ and degree at most $n$ giving exactly the same minimizing lattices at $v$ for every prefix through $n$.

Write the minimal polynomial as $P(X^e)$ with $e$ maximal. Then $\gamma=\alpha^e$ has minimal polynomial $P$ and $H(\gamma)=H(\alpha)$ by substitution. Put

~~~math
 \begin{aligned}
     h&=\min\{H(\beta):\beta\in\mathbb Q(\gamma), \ \beta^a=\gamma^c\text{ for some positive integers }a,c\},
     \\ T&=1+\ln(1/h),\qquad J=1+\ln T .
 \end{aligned}
~~~

This minimum is positive since the units in question have bounded degree and we may restrict to bounded measure. In particular $T\ge 1+L$. We will prove

~~~math
                 R\gg B/\min\{1+L,J\}.                             \tag{2}
~~~

Every candidate for $h$ has degree at most $\deg\gamma\le n$. The [degree lower bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md) and finiteness at bounded degree give $T\ll1+\ln\ln n$. This yields (1) from (2) when $b$ is small. For $b$ bounded below the ordinary binary shattering bound gives $R\gg n$ directly.

## The degree at a fixed threshold

First take a nontorsion unit with minimal polynomial of exponent gcd one. Use the same notation for the lattice profile at that unit. Suppose $`B_v(w)\le Z`$ and $\lambda=\ln(w/Z)$ is sufficiently large. Let $h$ be defined as above for this unit. There is an absolute $\delta>0$ such that

~~~math
      \ln(1/h)\le e^{\delta\lambda}
          \quad\Longrightarrow\quad
      k_v(w)\ll Z e^{-\delta\lambda}/\lambda .                     \tag{3}
~~~

In fact the cost is nondecreasing in width, so throughout $[w/2,w]$ codimension is at most $Z/v=o(w)$. By the [consecutive width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) it is nonincreasing there, with an equal pair at $a,a+1$. At width $a$ the minimizing lattice consists of all fitting shifts and their integer combinations for a primitive integral polynomial $G$ with nonzero end coefficients, by saturation for a torsion-free target. Write

~~~math
          D=\deg G=k_v(a)\ge k_v(w),\qquad m=a-D\asymp w .
~~~

In particular $G$ vanishes at the chosen unit. Let $`H_F=\ln M(F)`$ and $`E_F(j)`$ be the log volume of $j$ shifts of $F$ minus $`jH_F`$. The successive orthogonal lengths of the shifts are nonincreasing by translation, and at least $`e^{H_F}`$ by Jensen applied to the orthogonalized polynomial with monic multiplier. Thus $`E_F`$ is nondecreasing and concave from zero. Since

~~~math
                  mH_G+E_G(m)+vD\le Z ,
~~~

we have $`H_G\le Z/m=o(1)`$ and may normalize $G$ to be monic with unit constant term. The [disjoint block bound (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) gives $D\ln\lfloor a/D\rfloor\le 2Z$, hence $D\ll Z/\lambda$.

For a monic integral divisor $F$ of $G$ vanishing at the same unit put $j=D-\deg F$. A trial with its $m+j$ shifts gives

~~~math
   E_F(m+j)\ge E_G(m)+m(H_G-H_F)+j(v-H_F)\ge E_G(m).
~~~

By concavity $`E_F(m)\ge mE_G(m)/(m+j)\ge E_G(m)-DZ/m`$. Using the [capped comparison (3)](many-dense-cuts-at-a-small-binary-rate.md#estimates-for-any-divisor) at $m$ shifts gives

~~~math
        \mathcal L_F(m)\ge \mathcal L_G(m)-D/2-DZ/m.
~~~

Apply the [power saving (2)](a-power-saving-in-the-degree-of-a-collision-polynomial.md#the-estimate) at $m$ shifts with $t=Z/m$, $X=Z$. Its log ratio is at most $\ln(1/h)$ as $`H_G<1`$. Since $\ln(1/t)=\lambda+O(1)$, the ratio condition follows from the hypothesis in (3) by taking $\delta$ smaller than the absolute exponent in that theorem. Its $O(D)$ slack is absorbed by $D\ln(1/t)$ on the left. This proves (3).

Return to the prime and its lift. For any $w\le n$ with $\lambda=\ln(w/B)$ sufficiently large, (3) holds with $Z=B$ and the local $h$ in (2), decreasing $\delta$ if necessary. Indeed $e\le\deg\alpha\le B/v$ since the lifted kernel has a nonzero relation at $n$. At width $w$ the [orthogonal splitting by residue class](../2026-12-21/the-lattice-cost-of-ordinary-sums-below-the-square-root-of-the-degree-bound.md#when-the-marked-polynomial-is-a-substitution) adds the costs and codimensions at $\gamma$ on $e$ prefixes of lengths $`w_i`$ differing by at most one. Their costs sum to at most $B$, and each is at most $2B/e$ by monotonicity and subadditivity. Apply (3) on each with $`Z_i=2B/e`$ and $`\ln(w_i/Z_i)=\lambda+O(1)`$, then sum.

## Comparing with the full cost

On any prefix of length $a$, the [binary shattering inequality](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#a-weighted-bound) and the binary comparison give

~~~math
              B_v(a)\ll R\big(1+\ln(1+a/R)\big).
~~~

Taking $a=n$ and absorbing $\ln(1+B/R)$ gives $R\gg B/(1+L)$. Thus, for a sufficiently large absolute $A$, we can assume $L>2AJ$. Take

~~~math
           w=\lceil B e^{AJ}\rceil,\qquad
                v_*=v+\tfrac12\ln(n/w).
~~~

We have $`8192R\le w<n`$ since $R\ln2\le S\le2B$. The [dual sampling bound (9)](../2026-12-19/a-linear-error-on-the-initial-block-by-dual-sampling.md#comparing-every-longer-initial-block) gives $`B\le B_{v_*}(w)+O(R)`$. The minimizer at $v$ is a trial at $`v_*`$. Thus with $\lambda=\ln(w/B)\ge AJ$, (3) gives

~~~math
      B\le B_v(w)+O(R)+O\left(B\, L e^{-\delta AJ}/(AJ)\right).
~~~

Indeed $`\ln(1/h)<T\le e^{\delta AJ}`$ for $\delta A\ge1$. Since $L\le T$, the last error is at most $B/2$ for $A$ sufficiently large. Shattering on the shorter prefix gives $B\ll R(J+\ln(1+B/R))$. Absorb the logarithm to obtain (2).

## Two samples and one prescribed distance

Put $`D_0=\min\{1+\ln(n/S),1+\ln\ln\ln n\}`$, or take $`D_0=\min\{1+L,J\}`$ when the lift applies. For a uniform $j$-set of positions let $`a_j`$ be the mean negative log collision probability of its fair binary sums. The [split estimate (13)](a-short-prefix-at-large-thresholds-and-the-size-of-a-dissociated-set.md#a-split-controls-every-dissociated-set) gives, for a sufficiently small absolute $c>0$,

~~~math
        a_{2m}-a_m\gg m\qquad (1\le m\le cS/D_0).
~~~

Indeed an increase smaller than a fixed multiple of $m$ forces $R\ll m$. Both split margins $`\Gamma_N,\Gamma_M`$ defined in that note are also $\gg m$ on this range, by the same comparison after (13).

For a binary word $X$ write $[X]$ for its sum. Let $`d_j(X,y)`$ be the fraction of $j$-subsets whose flips in $X$ give target $y$. Put $`d_j=\mathbb E_X d_j(X,[X])`$ with $X$ uniform and

~~~math
    F(s)=\sum_{j=0}^n\binom nj s^j(1-s)^{n-j}d_j,\qquad
           u=-\ln F(1/2),\qquad A_k=-\ln F(k/n).
~~~

We have $S\asymp u$ by the binary comparison. For $k\to\infty$, $k=o(n)$, the [Tauberian bound (9) and the estimate following it](inverting-the-average-over-bit-flips-at-the-prescribed-distance.md#the-range-of-the-inversion-in-terms-of-distinct-sums) yield

~~~math
    \boxed{\displaystyle
       \min\{A_k,-\ln\max_{X,y}d_k(X,y)\}
                        \gg \min\{k,u/D_0\}.}                         \tag{4}
~~~

In fact $`A_k\gg\min(k,R)`$ and the second entry is at least $`A_k/2-O(\ln(k+1))`$. The logarithmic error is negligible by $u\gg n/(\ln n)^3$ from the [all-prime bound (1)](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime). For $k\asymp u$ and $\ln(n/u)\asymp\ln\ln n$ this improves the lower bound to order at least $u/\ln\ln\ln n$. The estimate $R\gg u$ without any logarithmic loss remains open.

## A comparison over all widths with one error budget

Here is a separate way to use degree bounds that vary with the width. It applies to any list of $n$ successive images of a nonzero element under an automorphism of an abelian group. Keep $`R,v,B_v,k_v`$ as above. Suppose $`M=8192R\le W<n`$, where $W$ is an integer. Put

~~~math
                       I_W=\sum_{j=W}^{n-1}\frac{k_v(j)}j .
~~~

Then

~~~math
 \boxed{\displaystyle
      B_v(n)\le B_v(W)+\frac{k_v(W)}2\ln(W/M)
                     +\frac{I_W}2+O\left(R\ln(2+I_W/R)\right).}        \tag{5}
~~~

In particular $`B_v(n)\le I_M/2+O(R\ln(2+I_M/R))`$ since $`B_v(M)\le vM`$. Hence $`I_M\ll R`$ would give $R\gg S$ in the prime problem, for example if $`k_v(j)\ll R/(1+\ln(j/M))^{1+\epsilon}`$ for some fixed $\epsilon>0$ at every $j\ge M$. The point is to avoid paying an error of order $R$ afresh on each interval of widths.

Write $`\Lambda_i`$ for the kernel of integer relations on the first $i$ sites. We use the [dual sampling weights (2) and their consequence (5)](../2026-12-19/a-linear-error-on-the-initial-block-by-dual-sampling.md#extending-by-one-relation-at-a-time). There are nonnegative $`a_j`$ with $`\sum_{j=1}^n a_j\le M`$. For each $i>M$ there are a sublattice $`K\subseteq M_v(i-1)`$ of the greatest-rank minimizer and a relation $`e_i+b_i\in\Lambda_i`$ with $`b_i`$ supported on the preceding coordinates such that

~~~math
         |\langle x,b_i\rangle|^2\le\sum_{j\lt i}a_j x_j^2
                       \qquad(x\in\mathbb R^{i-1},\ x\perp K).
~~~

These weights and relations are chosen before the scales below.

Take any positive nonincreasing scales $`m_i`$, equal to one for $i\le W$. Put $`p_j=m_j+a_j`$. At length $i$ use the diagonal map

~~~math
             D_i=\mathop{\mathrm{diag}}\big(\sqrt{m_i/p_j}:j\le i\big).
~~~

Every entry is at most one since $`p_j\ge m_j\ge m_i`$. Let $`L_i`$ be the greatest-rank minimizer at $v$ on $`D_i\Lambda_i`$, and set

~~~math
      F_i=v\mathop{\mathrm{codim}}L_i+\ln\det L_i+
                              \tfrac12\sum_{j\le i}\ln(p_j/m_i).
~~~

The correction is $`-\ln\det D_i`$. On any subspace the volume factor of $`D_i`$ lies between $`\det D_i`$ and one by the minors formula. Thus $`F_n\ge B_v(n)`$ and $`F_W\le B_v(W)+\tfrac12\sum_{j\le W}a_j`$, using the original minimizer as trial at $W$.

At a step $i>W$ first replace $`D_{i-1}`$ on the old sites by $`D'=\sqrt{m_i/m_{i-1}}D_{i-1}`$. Using the rescaled $`L_{i-1}`$ as a trial increases the corrected minimum by at most

~~~math
      \tfrac12\mathop{\mathrm{codim}} L_{i-1}\ln(m_{i-1}/m_i)
            \le\tfrac12 k_v(i-1)\ln(m_{i-1}/m_i).
~~~

The inequality uses [inclusion under contractions](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#lattice-comparisons), which places $`D_{i-1} M_v(i-1)`$ in $`L_{i-1}`$. Now let $L'$ minimize at the new scale on the old sites with greatest rank. The same inclusion gives $D'K\subseteq L'$. For any unit $y\perp D'K$ apply the dual inequality to $x=D'y$ to get

~~~math
       |\langle y,D'b_i\rangle|^2\le m_i\sum_{j\lt i}(a_j/p_j)y_j^2
                                   \le m_i .
~~~

In particular no upper bound on the individual $`a_j`$ is needed. Adjoining $`D_i(e_i+b_i)`$ to the padded $L'$ therefore adds one dimension with orthogonal length at most $`\sqrt{m_i/p_i+m_i}`$. Including the new correction costs at most $`\tfrac12\ln(1+p_i)\le p_i/2`$. Summing gives the general estimate

~~~math
  B_v(n)\le B_v(W)+\tfrac12\left(M+\sum_{i>W}m_i\right)
                  +\tfrac12\sum_{j=W}^{n-1} k_v(j)\ln(m_j/m_{j+1}).   \tag{6}
~~~

Take $`m_i=M/(i(1+\ln(i/W))^2)`$ for $i>W$. By integral comparison their sum is at most $M$. For $j\ge W$,

~~~math
        \ln(m_j/m_{j+1})\le
            \mathbf1_{j=W}\ln(W/M)+1/j+2/(j(1+\ln(j/W))).
~~~

We have $`k_v(j)\ll R`$ for every prefix by the [projection and shattering bound after (4)](../2026-12-19/the-entropy-of-a-short-block-of-larger-digits.md#a-lower-bound-on-the-negative-log-peak). Indeed select $`k_v(j)`$ sites with independent projections off the minimizing span. Their minimizer is zero by inclusion, so their cost $`v k_v(j)`$ is $`O(R(1+\ln(1+k_v(j)/R)))`$. Finally, in the sum with the last weight split at $`\ln(j/W)=I_W/R`$. Up to the split, integral comparison and $`k_v(j)\ll R`$ give $`O(R\ln(2+I_W/R))`$. Beyond it the sum is at most $`2I_W/(1+I_W/R)`$. This proves (5).

## A lower bound from the two halves

For the same automorphism and all $`M\le W<n`$,

~~~math
       B_v(n)\ge B_v(W)+\tfrac12 I_W-O(R).                            \tag{7}
~~~

In particular at $W=M$ the two comparisons give
$`B_v(n)=I_M/2+O(R\ln(2+I_M/R))`$. We also keep track of the loss from unequal contributions of the two halves.

For $s\ge M$ the minimizing lattice at $s$ is nonzero. Indeed $`B_v(s)\le48R(1+\ln(1+s/R))<vs`$ by [shattering (4)](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#a-weighted-bound), using $M=8192R$. Thus $`k_v(s)`$ is nonincreasing on this interval. Both paddings of the minimizing lattice at $s$ belong to the minimizer at $s+1$, and the shifted vector of largest final position adds a new dimension.

Take $2s\le n$ with $s\ge M$, and put $`A=M_v(2s)`$ and $`k=k_v(2s)`$. Let $U$ be a $2s$-by-$`k`$ matrix of orthonormal columns spanning the perpendicular space of $A$. For either half $J$ put $`Q_J=U_J^{\mathsf T}U_J`$, where $`U_J`$ consists of the rows on $J$. Each $`Q_J`$ is positive definite. If a minimizing lattice misses the first coordinate, shifting the whole lattice back by one preserves the relation property by invertibility and preserves all lengths. Inclusion places the shifted lattice in the original one, which contradicts the least used position. The other endpoint follows by shifting forward. An integer combination in $`M_v(s)`$ then uses both endpoints. All translates of this vector in the $2s$ sites belong to $A$ by inclusion under padding. The resulting recurrence determines a vector perpendicular to $A$ from either half, solving successively forward or backward. This proves positive definiteness.

Let $`K_J=A\cap\mathbb R^J`$ with zero padding. Projection from the real span of $A$ to the outside half is surjective since no nonzero vector in the perpendicular space is supported there. Thus $`K_J`$ has codimension $k$ in its half. The orthogonal quotient by $`K_J`$ projects onto a full rank integer lattice in the outside coordinates. Its squared volume factor under this projection is

~~~math
     \det(I_s-U_{J^c}U_{J^c}^{\mathsf T})
       =\det(I_k-U_{J^c}^{\mathsf T}U_{J^c})=\det Q_J .
~~~

Indeed the projection times its adjoint is the restriction to the outside coordinates of the orthogonal projector onto the span of $A$, since the removed kernel has zero outside coordinates. The image has covolume at least one. As $`K_J`$ is a trial lattice at $s$, we obtain

~~~math
       B_v(2s)\ge B_v(s)-\tfrac12\ln\det Q_J .
~~~

With $J$ the first half and $`\lambda_1,\ldots,\lambda_k`$ the eigenvalues of $`Q_J`$, the other half has matrix $`I_k-Q_J`$. Averaging gives

~~~math
   B_v(2s)-B_v(s)\ge\tfrac12 k\ln2+
       \tfrac14\sum_{i=1}^k\ln\frac1{4\lambda_i(1-\lambda_i)}.        \tag{8}
~~~

An empty determinant is one and the sum is zero for $k=0$.

Sum over $s=W,2W,4W,\ldots$ with $2s\le n$. In each complete interval $[s,2s)$, the contribution to $`I_W`$ is at most $`k_v(s)(\ln2+1/s)`$. Replacing $`k_v(s)`$ in the main term by $`k_v(2s)`$ costs a total at most $`k_v(W)\ln2=O(R)`$ by telescoping. The $1/s$ errors and the final incomplete interval together cost $O(R)$ as well. Dropping the nonnegative sums in (8) proves (7).

At $W=M$, retaining these sums and using (5) also gives

~~~math
  \sum_{s=M,2M,4M,\ldots\ ,\ 2s\le n}
     \left\|U_{[s]}^{\mathsf T}U_{[s]}-\tfrac12 I_{k_v(2s)}\right\|_{\rm F}^2
        \ll R\ln(2+I_M/R) .                                         \tag{9}
~~~

Here the frame at each term belongs to its own width $2s$, $[s]$ denotes its first half and the norm is Frobenius. This follows from $-\ln(1-z)\ge z$ at $`z=(2\lambda_i-1)^2`$. In particular if $`R=o(B_v(n))`$, the average squared distance of an eigenvalue from $1/2$ over all these lists tends to zero. Indeed the total number of eigenvalues is $`I_M/\ln2+O(R)`$ by the same dyadic comparison and monotonicity.
