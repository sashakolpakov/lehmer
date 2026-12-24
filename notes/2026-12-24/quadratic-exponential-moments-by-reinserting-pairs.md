# Quadratic exponential moments by reinserting pairs

Let $\beta$ be a nontorsion algebraic unit of log Mahler measure $`0<H\le1/10`$. Let $\chi$ be a Haar character of the additive group $\mathbb Z[\beta]$. For any nonempty finite $J\subset\mathbb Z$ and complex coefficients $`b_j`$, put $`t=\max_j|b_j|`$ and $`V=\sum_j |b_j|^2`$.

**Theorem.** There are absolute $`c,C>0`$ such that for $t\le c H$,

~~~math
 \boxed{\displaystyle
     \ln\mathbb E\exp\left(\Re\sum_{j\in J} b_j\chi(\beta^j)\right)
                          \le C V .}                                    \tag{1}
~~~

This removes the logarithmic loss in the activity range of the [earlier quadratic bound](../2026-12-19/gaussian-deviations-on-arbitrary-masks-of-powers.md#exponential-moments-at-arbitrary-shifts). In particular there is no condition on the angular distribution of the contracting conjugates. The [leading coefficient](#the-leading-coefficient-on-a-fixed-fraction-of-the-interval) for equal positive coefficients is $1/4$, with error $O(t^3)$ per site. The [prime version](#transfer-to-the-original-prime) uses the same activity scale. The constant fraction of $H$ here can be small.

We use the [simultaneous choice of scalar product](../2026-12-20/short-primitive-relations-on-random-sets-of-almost-linear-size.md#a-scalar-product-for-short-signed-sums), with new weights, to sum the cost of [integration by parts](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#projection-identities-at-arbitrary-multiplicity) over repeated deletions and insertions. A term resulting from differentiation can be put back into the integral as a new cosine. Its position in the ordering is allowed to precede the site just deleted.

## A finite family of expressions

By translation take $J\subset[0,n)$ for some $n$. Fix an integer cutoff $K\ge2$. A shape of size $`s<K`$ is an expression for a signed sum of $s$ powers with exponents in $[0,n)$, including exponent zero. The singleton is the power at zero. A larger shape $f$ is given by two ordered child shapes $g,h$, a relative sign $\epsilon=\pm1$ and integer offsets $i,j\ge0$ with $\min(i,j)=0$. Its value is

~~~math
           f(\beta)=\beta^i g(\beta)+\epsilon\beta^j h(\beta).
~~~

Keep it only if all exponents before cancellation lie in $[0,n)$ and its value is nonzero. Keep **each expression separately**, including the order of its two children. Repeated sites and opposite signs at a common site are allowed. The size always counts leaves, including repetitions. These families are finite by induction on size.

A placement $v=(f,k)$ has label $`\xi_v=\beta^k f(\beta)`$. For the integral we use only placements with every leaf in $J$. The scalar product estimates can use all integer translates.

## A bound in both time directions

Write $U(y)$ for the real vector of embeddings of $y\in\mathbb Q(\beta)$ at the strictly contracting conjugates, keeping real and imaginary parts for one of each complex pair. Then $U(\beta y)=A U(y)$ with $`|\det A|=e^{-H}`$, and every nonzero $y$ gives a cyclic vector since the eigenvalues are distinct and all conjugates of $y$ are nonzero.

Use the scalar product with matrix $M^{-1}$ for a positive definite matrix $M$ with trace one and $M-AMA^\top\succ0$. All singular values of $A$ in this metric lie in $[e^{-H},1)$. For each shape $f$ put $`w_{f,l}=A^l U(f(\beta))`$. Linearly interpolate $`\ln\|w_{f,l}\|`$ between integer indices to find its unique zero $`l_*(f)`$, and set $`p_f(l)=(1-|l-l_*(f)|)_+`$. These continuous weights sum to one, with at most two nonzero entries and $`e^{-H}\le\|w_{f,l}\|\le e^H`$ on their support.

For placement $(f,k)$ with index $l$, use head $`w_{f,l}`$ and time $k-l$. Given two such placements, with earlier head $u$, later head $w$ and time difference $j\ge0$, put $`R=|\langle u,A^j w\rangle|`$. At a tie this is symmetric. For the singleton set $`\theta_f=1`$. At an internal node with the offsets above define

~~~math
   \theta_f=\theta_g\theta_h
       \sum_{l,r}p_g(l)p_h(r)R((g,i,l),(h,j,r))^2,
                 \qquad N_s=\sum_{|f|=s}\theta_f .                     \tag{2}
~~~

All these quantities are continuous in $M$. We claim that for a suitable $M$, writing $`A^*`$ for the adjoint in its metric and $`ww^*`$ for the outer product in that metric,

~~~math
 L=\sum_{s\lt K}\sum_{|f|=s}\frac{\theta_f}{s^2(1+N_s)}
               \sum_l p_f(l) w_{f,l}w_{f,l}^*
                   \preceq \frac{C}{H}(I-AA^*).                      \tag{3}
~~~

Here and below sizes are positive. To verify the fixed point step, let $`L_0`$ denote the same sum using ordinary transposes, and set

~~~math
     F(M)=\sum_{j\ge0} A^j L_0 (A^\top)^j,\qquad
     G=\sum_{j\ge0} A^j (A^\top)^j.
~~~

The Euclidean lengths of contributing heads are at most $e^H$ by the trace normalization. Thus $`\mathop{\mathrm{tr}}F(M)\le C_0`$ for some finite $`C_0`$ at this $A$, and the map is continuous. For $`\tau>0`$ normalize $F(M)+\tau G$ by its trace. This maps into itself the compact convex set of positive semidefinite matrices of trace one satisfying

~~~math
                M-AMA^\top\succeq
                    \frac{\tau}{C_0+\tau\mathop{\mathrm{tr}}G}I .
~~~

The set contains $`G/\mathop{\mathrm{tr}}G`$ and all members are positive definite. By Brouwer there is a fixed point $`c_M M=F(M)+\tau G`$. Subtraction gives $`L_0+\tau I=c_M(M-AMA^\top)`$.

Take a convergent subsequence of fixed points as $\tau\to0$. If the limit is singular, its image is a proper $A$-invariant subspace containing no $`w_{f,l}`$ by cyclicity. For each fixed $f,l$ the metric norm of that vector therefore tends to infinity, by testing against a vector in the kernel of the limit. Thus $`l_*(f)\to+\infty`$, and all contributing heads tend to zero in Euclidean norm. The family is finite at fixed $n,K$, so $`c_M\to0`$. If the limit is invertible, trace the subtraction identity against $M^{-1}$ to get

~~~math
 c_M(1-e^{-2H})\le c_M\mathop{\mathrm{tr}}(I-AA^*)
                  \le e^{2H}\sum_{s\ge1}s^{-2}+\tau\mathop{\mathrm{tr}}M^{-1}.
~~~

The first inequality uses the product of squared singular values. Either case gives a fixed point with $`c_M\le C/H`$, proving (3) in orthonormal coordinates for the metric.

The useful consequence is

~~~math
      \sum_{j\ge0} A^j L (A^*)^j\preceq (C/H) I,\qquad
      \sum_{j\ge0} (A^*)^j L A^j\preceq (C/H)e^{2H} I .                \tag{4}
~~~

For the second bound use $`I-AA^*\preceq (AA^*)^{-1}-I`$. Conjugating the right side by $`(A^*)^j`$ and $A^j$ telescopes starting at $`(AA^*)^{-1}`$. The first bound telescopes directly.

## Summing shapes

For a fixed placement with any supported index, sum $R^2$ against all placements of size $b$ with weights $`\theta_h p_h(l)`$. By (4), summing over both orders in time, this is at most $`C b^2(1+N_b)/H`$. The estimate includes simultaneous times. Each integer relative placement occurs once at fixed indices.

Consequently, with $`S_s=1+N_s`$,

~~~math
           S_s\le \frac{C}{H}\sum_{a+b=s}\min(a,b)^2 S_a S_b
                            \qquad(s\ge2).                             \tag{5}
~~~

Indeed use the preceding bound on the smaller child, summing the other child's weights afterwards. At fixed child shapes, the relative placement and the sign determine the parent. Both signs cost a factor two, and the extra one in $`S_s`$ is absorbed by increasing $C$. Since $`\sum_{a+b=s}\min(a,b)^2/(a^4 b^4)\ll s^{-4}`$, induction from $`S_1=2`$ gives

~~~math
                    S_s\le 2(C_1/H)^{s-1}/s^4.                         \tag{6}
~~~

Fix one index $`l_f`$ with $`p_f(l_f)\ge1/2`$ at each shape and use these choices from now on. In particular $`\theta_f\ge \theta_g\theta_h R^2/4`$ for every parent in (2). For every placement $v$,

~~~math
            \sum_{w=(h,j),\,|h|=b} \theta_h R(v,w)^2
                          \le C b^2 S_b/H .                            \tag{7}
~~~

This bound includes **earlier** placements $w$. It will control how much new weight is put back on a later site that stays in the integral.

## Deleting a cosine and inserting the new terms

Put $`\chi(\xi_v)=e^{\mathrm i y_v}`$ and

~~~math
             F(q)=\mathbb E\exp\left(\sum_v q_v\cos y_v\right),
                                 \qquad q_v\ge0 .
~~~

Every mixed derivative is nonnegative by Fourier expansion. We write $`F_\xi`$ for the derivative in the direction of an added cosine of label $\xi$, including $`F_0=F`$.

Choose an earliest placement $v$ among those of positive weight, set $`a=q_v`$, and let $q^-$ be obtained by setting $`q_v`$ to zero. Taylor's formula and $`\cos^2 y_v\le1`$ give

~~~math
            F(q)\le F(q^-)+a F_{\xi_v}(q^-)+\tfrac12 a^2 F(q).
~~~

If $v$ has head $u$ and time $k$, use the additive functional

~~~math
              D(y)=\langle u,A^{-k}U(y)\rangle/\|u\|^2 .
~~~

It gives one at $`\xi_v`$ and readings $`d_w=D(\xi_w)`$ with $`|d_w|\le e^{2H}R(v,w)`$ on every other active placement. Twice integrating by parts in this direction gives

~~~math
 F_{\xi_v}(q^-)\le\sum_w q_w^- d_w^2
       \left(F_{\xi_w}+\tfrac12F_{\xi_v+\xi_w}
                             +\tfrac12F_{\xi_v-\xi_w}\right)(q^-).    \tag{8}
~~~

Indeed the second directional derivative of the density divided by the density equals a square minus $`\sum_w q_w^- d_w^2\cos y_w`$. The integral of the square against the density equals the integral of that sum. Against $`-\cos y_v`$ the square contributes at most the same quantity. On the remaining term use the cosine product identity.

For every $w$ put $`r_w=a q_w^- d_w^2`$. Starting from $q^-$, add $`r_w`$ to $w$ and $`r_w/2`$ to each ordered parent $(v,w,\pm)$, using the least leaf exponent to normalize its offsets. When the parent has label zero or size at least $K$, omit it and record the omitted amount in a total $E$ for this step. Each retained parent is an available placement, possibly earlier in time than $v$. For the resulting $q'$,

~~~math
                (1-a^2/2)F(q)\le(1+E)F(q').                          \tag{9}
~~~

Indeed all retained first derivatives times their added weights are covered by the Taylor expansion of $F(q')$ at $q^-$. Omitted derivatives cost at most $F(q^-)\le F(q')$ each.

## Cumulative bounds for the iteration

Start with $`q_{(\mathrm{singleton},j)}=t_j=|b_j|`$ and all other weights zero. Define for each placement $v=(f,k)$ of size $s$ the budget

~~~math
         B_v=2D_0^{s-1}\theta_f\prod_{\text{leaves at }j}t_j,
~~~

using a sufficiently large absolute constant $`D_0`$. Repetitions count in the product. By (6) and (7), if $t\le cH$ with $c$ sufficiently small,

~~~math
 \begin{aligned}
       &\sum_{v=(f,k)} B_v R(v,w)^2\le C t/H &&\text{for every }w,
       \\ &\sum_{s\lt K}\sum_{|f|=s}2D_0^{s-1}\theta_f t^s\le C t .
 \end{aligned}                                                        \tag{10}
~~~

The first sum is over all placements in the integral. The second is over shapes alone.

At any finite stage the total amount ever assigned to each $v$, including its initial amount and all additions before or after any deletion, is at most $`B_v`$. To see this, suppose the bound holds through the previous stage. All removals up to and including the current step then total at most the previous assignments at each placement. For an unchanged placement $w$, the cumulative additions in its role as $w$ in (8) are at most

~~~math
           e^{4H} B_w\sum_v B_v R(v,w)^2\le B_w/4
~~~

by (10) after decreasing $c$. A given parent placement $u$ has a unique ordered pair of child placements $v,w$ and relative sign. Its cumulative additions as parent are at most

~~~math
           \tfrac12 e^{4H} B_v B_w R(v,w)^2
                          \le (4e^{4H}/D_0) B_u\le B_u/4 .
~~~

Here we used (2) at the selected indices. Initial assignments cost at most $`B_u/2`$, proving the induction. Terms with zero budget never acquire weight.

The only new placements that can become active arise as parents. Their sizes strictly exceed both child sizes. A singleton can be deleted at most once since additions in its own role as $w$ require it to be active. Inductively each parent can be newly activated only at deletions of its designated first child, which occur finitely often. Thus every placement is deleted only finitely often. The family is finite, so the iteration in fact terminates with all weights zero.

## Paying the omitted terms

All $`B_v\le Ct`$ by (10), so $`a<1/2`$. The cumulative Taylor cost $\sum a^2$ is bounded by $`\sum_v B_v^2\ll V`$. Indeed for any fixed shape of size $s$, summing the squared leaf products over translations gives at most $t^{2s-2}V$ by keeping just one leaf. Sum over shapes by (6) and $`\sum_{|f|=s}\theta_f^2\le N_s^2`$.

For a zero parent, given its two shapes there is at most one relative placement making the two labels equal up to sign. This uses nontorsion and the nonzero values of both shapes. The costs are bounded by $`C B_v B_w`$ per pair of placements, summing over all steps at which $v$ is removed. For fixed shapes of sizes $s,b$ and the given relative position, the sum of the leaf products over all common translations is at most $t^{s+b-2} V$ by retaining one leaf in each and applying Cauchy–Schwarz. Thus (6) bounds the total zero cost by

~~~math
            C V\left(\sum_{s\lt K}D_0^{s-1} N_s t^{s-1}\right)^2
                        \ll V .
~~~

Finally the cost of parents of size at least $K$ is at most

~~~math
       C |J|^2 t^2\sum_{s+b\ge K}(D_0 C_1 t/H)^{s+b-2}=o(1)
                                 \qquad(K\to\infty)
~~~

for fixed $J,t,H$, since each shape has at most $`|J|`$ placements. Multiply (9) through termination, take logarithms and then let $K\to\infty$. This proves (1) for nonnegative coefficients. General phases only decrease the upper bound by absolute values in the Fourier expansion.

## The leading coefficient on a fixed fraction of the interval

There is a sharper result at the same scale, after reducing the absolute constant $c$ if needed. For any nonempty finite $J$ of size $m$ and $0\le t\le cH$,

~~~math
   \boxed{\displaystyle
   \ln\mathbb E\exp\left(t\Re\sum_{j\in J}\chi(\beta^j)\right)
                      =m\left(\frac{t^2}{4}+O(t^3)\right).}           \tag{11}
~~~

All implied constants are absolute. The lower bound follows from Fourier positivity by keeping the constant coefficient of each factor. We prove the upper bound by eliminating the terms of (8) that put new weight directly back on $w$.

### A derivative of order eight

At a deletion write $`U_0=\sum_w q_w^-\cos y_w`$, $`L_1=D U_0`$ and $`W=D^2 U_0`$, where $D$ now denotes differentiation in the direction specified above. Use expectation under the normalized density $`\exp(U_0)`$ and put $`G=\exp(\mathrm i y_v)`$. Integration by parts gives

~~~math
 \mathbb E[G L_1^k]
        =\mathrm i\mathbb E[G L_1^{k+1}]
                    +\mathrm i k\mathbb E[G L_1^{k-1}W] .
~~~

Iterate on the first term from $k=0$ through $k=7$. In the terms containing $W$ eliminate **all** powers of $`L_1`$ by the identity

~~~math
 \mathbb E[G L_1^b T]=-\mathbb E\left[
 G\left(\mathrm i L_1^{b-1} T+(b-1)L_1^{b-2}W T
                               +L_1^{b-1} D T\right)\right]
                         \qquad(b\ge1),
~~~

omitting terms of coefficient zero. Here $T$ is a product of derivatives $`D^j U_0`$ with $j\ge2$. The sum of their derivative orders plus the exponent of $`L_1`$ never increases. Thus the remaining terms are constant multiples of $\mathbb E[G T]$ with one to four factors in $T$ and total derivative order at most eight.

The last term involving eight copies of $`L_1`$ is bounded in modulus by

~~~math
       \mathbb E L_1^8=-7\mathbb E[L_1^6 W]
                   \le 7(\mathbb E L_1^8)^{3/4}(\mathbb E W^4)^{1/4},
              \qquad \mathbb E L_1^8\le 7^4\mathbb E W^4 .
~~~

Here the equality uses integration by parts without $G$. Expanding the factors into characters, every derivative $`D^j U_0`$ with $2\le j\le8$ contributes coefficients bounded by $`C q_w^- R(v,w)^2`$, since $R\le e^{2H}$ and $`|d_w|\le e^{2H}R`$. Character means are nonnegative. Undoing normalization proves that $`a F_{\xi_v}(q^-)`$ is bounded by the sum of

~~~math
       C a \prod_{\ell=1}^r\left(q^-_{w_\ell} R(v,w_\ell)^2\right)
           F_{e\xi_v+\sum_\ell \epsilon_\ell\xi_{w_\ell}}(q^-)         \tag{12}
~~~

over ordered lists of active placements in $q^-$, repetitions allowed, and all signs $`\epsilon_\ell=\pm1`$. There are just two kinds of terms.

* $e=1$ and $1\le r\le4$.
* $e=0$ and $r=4$.

In particular every term has a new parent, and the only case that can omit the deleted label has four other labels.

### The modified expressions and budgets

Run the same construction with ordered expressions having a center $v$ and $r$ other children $`w_\ell`$, with the values in (12). This includes $e=0$, in which case the center still counts for size, offsets and leaf positions. Count every leaf of the center even if its coefficient in the expression is zero. As before, only the final value at each node must be nonzero. Offsets are normalized by the minimum leaf and signs are part of the expression.

In (2) now take the product of all child weights, including the center, times the average of $`\prod_\ell R(v,w_\ell)^2`$ over independent supported indices for all the children. A single index is used for the center throughout this average. The fixed point proof is unchanged, as it only uses finiteness, continuity and normalization by $`1+N_s`$.

Here are details ensuring the shape counts still hold. At fixed sizes $`s_0,\ldots,s_r`$ summing to $s$, first fix one child of largest size as well as its index and relative origin. Sum the other children from the ends of the star towards this fixed child, using (4) to sum their relative offsets and weights with one squared reading. Each edge can be traversed in either direction. Normalizing the minimum offset to zero leaves only these $r$ relative offsets. Thus for a maximizing index $a$ the bound for this contribution to $`N_s`$ is

~~~math
         C^r S_{s_a}\prod_{j\ne a}\frac{s_j^2 S_{s_j}}{H}.
~~~

This includes the bounded number of signs and choices of $e$. Since $`s_a\ge s/5`$, substitution of the inductive bounds (6) gives a constant times

~~~math
      s^{-4}(C_1/H)^{s-1}(C/C_1)^r \prod_{j\ne a} s_j^{-2}.
~~~

Sum the other sizes freely and choose $`C_1`$ large. This proves (6), absorbing the one in $`S_s`$. We still have (7). Moreover $`\theta_f\le C^s`$, since every edge contributes at most $e^{4H}$ and the entire tree has $s-1$ edges.

Choose the same indices of weight at least $1/2$. The product of child weights times the product of the selected squared readings is at most $`2^{r+1}\theta_f`$ for a given parent $f$. Insert the weights (12) directly into the corresponding parents or charge them as omissions. There is no addition to $w$ itself. Use the previous budgets with $`t_j=t`$. The cumulative bound holds since a fixed parent receives at most

~~~math
          C B_v\prod_{\ell=1}^r \big(B_{w_\ell}R(v,w_\ell)^2\big)
                   \le C' D_0^{-r} B_{\rm parent}
~~~

by the previous assignments, with $C'$ absolute. This also works for repeated children. Termination again follows by induction on size, as each addition requires deletion of the designated center. The total size-cutoff cost goes to zero for fixed $J,t,H$ by (6), even allowing $m^{r+1}$ translations at fixed child shapes and summing over $r\le4$.

### Taylor costs

A nonsingleton now occurs in the squared Taylor error at total cost bounded by

~~~math
          \sum_{v\,\mathrm{nonsingleton}} B_v^2
               \le C m\sum_{s\ge2} C^s t^{2s} (C_1/H)^{s-1}
               \ll m t^4/H\ll m t^3 .
~~~

Here we used $`\sum_{|f|=s}\theta_f^2\le C^s N_s`$. For a singleton use Taylor's formula through the second derivative at $q^-$, with remainder at most $t^3 F(q)/6$. The second-order term is

~~~math
          \frac{t^2}{4}\left(F(q^-)+F_{2\xi_v}(q^-)\right).
~~~

Throughout this process, every nonzero label $\zeta$ has $`F_\zeta(q^-)/F(q^-)\ll t`$. We give the justification because the integral has acquired many new labels. For each shape $f$ fill every translate in a long interval to the common coupling $`b_f=2D_0^{|f|-1}\theta_f t^{|f|}`$. Their sum over shapes is $O(t)$ by (6). Form this integral on $[0,N)$ and let $g(s)$ be its log after adding coupling $s$ at all $\beta^j\zeta$ for $`0\le j<N`$. The [monotonicity of cosine means](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character) gives

~~~math
       (N-O_{J,n,K}(1)) F_\zeta(q^-)/F(q^-)
                       \le g'(0)\le g(t)/t .
~~~

Indeed the translated original couplings are contained for all interior $j$, and $g(0)\ge0$. Hölder applied to the different shapes and to $\zeta$ bounds $g(t)$ by the log integral over ordinary powers at coupling $`t+\sum b_f\ll t`$, since every nonzero multiplier preserves Haar law by injectivity on $\mathbb Z[\beta]$. By (1) this is $O(N t^2)$ after decreasing $c$. Take $N\to\infty$. This proves the claim for $`t>0`$, which suffices.

Thus the singleton version of (9) reads

~~~math
      (1-t^3/6)F(q)\le(1+t^2/4+C t^3+E)F(q').
~~~

Every starting singleton is removed exactly once at weight $t$. The resulting total log cost is at most $m t^2/4+O(m t^3)$ apart from the omissions.

### Paying zero parents at third order

The [rank-one count for a single short equation](balanced-assignments-for-short-equations-and-half-matchings.md#counting-with-arbitrary-coefficients-and-varying-equations) gives an absolute bound for the relative offsets in a primitive zero sum of at most six labels $`c_i\beta^{j_i}`$, at any fixed nonzero coefficients $`c_i`$. Here primitive means no proper nonempty subsum vanishes. Divide by one chosen summand and apply that count to the other exponents. Nontorsion ensures each power determines its exponent.

For a zero term of (12), first suppose $r\ge2$. Keep the star of $l=r+1$ child placements with all $r$ edges. If $r=1$, a zero term with two singletons is impossible, since they are distinct placements and their labels cannot agree up to sign. Expand one nonsingleton child into its own immediate star. Append the other unexpanded child as an extra vertex and discard the outer edge, bounding its reading by $e^{2H}$. This gives $3\le l\le6$ child placements. In the latter case the expansion of the budget of the nonsingleton uses

~~~math
        \theta_f= \left(\prod \theta_{\rm child}\right)
                    \mathbb E_{\rm indices}\prod_{\rm edges} R^2 ,
~~~

by definition. Fixing these child placements determines the expanded parent's placement. In either case the active labels among the $l$ placements obey a signed zero equation. Only the center can be absent from this equation, and if absent it has four adjacent children. Any extra vertex is active.

For clarity, at sizes $`s_1,\ldots,s_l`$ with sum $s$, the total weight to bound is at most the sum of

~~~math
           C^s t^s \left(\prod_{i=1}^l \theta_{f_i}\right)
                            \prod_{\rm edges} R^2                      \tag{13}
~~~

over shapes and placements satisfying the equation, averaged over indices for the expanded star if applicable. This follows by summing (12) first over all removals of a given center and using the cumulative budgets for all other children. The finite choices of which child to expand, signs and types cost absolute factors.

Partition the active labels into primitive zero blocks. There are boundedly many possibilities and each block has at least two members. Hold the center fixed and choose one representative in every block that does not contain the center. Choose it **adjacent to the center**, which is possible because at most one extra vertex has lost its edge. If the number of representatives is $b$, then

~~~math
                 b\le l-3.
~~~

Indeed with the center active, $b\le\lfloor l/2\rfloor-1$ and $l\ge3$. With the center omitted, $l\ge5$ and $b\le\lfloor(l-1)/2\rfloor$.

For fixed shapes, the center and representative placements leave only a bounded number of possibilities for all remaining offsets by the rank-one count. Bound all squared readings except the representative edges by an absolute constant. Sum each representative's placements and shapes with that one squared reading, using (7) or the averaged version (4) at the fixed center index, at cost $`C s_i^2 S_{s_i}/H`$. Every other shape costs $`S_{s_i}`$, and there are at most $m$ center placements. Consequently (13) summed at these sizes costs at most

~~~math
                 m C^s t^s H^{-(s-l+b)}
                         \le m C^s t^s H^{-(s-3)}
~~~

by (6). Summing over size choices and $s\ge3$ yields $O(m t^3)$ for $t\le cH$ with $c$ absolute and sufficiently small. This completes the proof of (11).

### Unequal coefficients

In fact the upper bound in (1) improves to $V/4+O(t V)$. Use the original leaf products in the budgets in place of the uniform weights. The singleton Taylor terms cost $V/4+O(tV)$ since the bound on the mean at the doubled label uses only the maximum coupling. The nonsingleton square sum is $O(t^2 V/H)$ by retaining one squared leaf and summing over its translations, using $`\theta_f\le C^s`$ as before.

For (13), first fix all relative offsets with the center at zero. The readings and index weights are unchanged by common translation. Keep two leaves in the product, counting repetitions, and sum over the common translation by Cauchy–Schwarz at cost $t^{s-2}V$ in place of $m t^s$. With the center fixed, the same representative count proves a total zero cost $O(tV)$. Absolute values in the Fourier expansion again allow any phases.

## Transfer to the original prime

Let $p$ be an odd prime and $`n=\lceil\log_2 p\rceil`$. Take $x$ of order at least $n$ modulo $p$. Suppose some nonempty set of positions $I\subseteq[0,n)$ satisfies

~~~math
        |I|^{-1}\ln\left|\left\{\sum_{i\in I} e_i x^i:
                                e_i\in\{0,1\}\right\}\right|
                            \le (\ln 2)/68 .
~~~

Use the unit $\beta$ from the [common lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement) at this selection. It has degree at most $n/20$ and $`0<H=\ln M(\beta)<\tfrac12\ln(49/48)`$. For **every** nonempty $J\subseteq[0,n)$ of size $m$, put

~~~math
       X=\sum_{j\in J}\cos(2\pi \xi x^j/p)
~~~

for a uniform frequency $\xi\bmod p$. Write $`Z_J(z)`$ for the polynomial counting signed words on $J$ with digits $0,\pm1$ that vanish at $x$, by the number of nonzero digits. Use $`Z_J^\beta`$ for equality at the unit instead.

For an absolute $`c>0`$, uniformly for $0\le t\le c H$,

~~~math
   \boxed{\begin{aligned}
       \ln Z_J(t/2)&\ll m t^3,
       \\ \ln\mathbb E e^{tX}&=m\left(t^2/4+O(t^3)\right).
   \end{aligned}}                                                     \tag{14}
~~~

In particular one may use $t\le c\gamma$ where $\gamma$ is the smaller of $1/100$ and the least log measure among nontorsion units of degree at most $n/20$ reducing to $x$.

Indeed the [projection comparison (3)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#transferring-the-signed-series) gives $`\ln Z_J(t/2)\le\ln Z_J^\beta(t/2)+O(m t^3)`$, using $q=t/(1+t)$ there. Let $`I_0(s)`$ be the constant Fourier coefficient of $\exp(s\cos y)$. For $t$ small all Fourier coefficients of $`\exp(2t\cos y)/I_0(2t)`$ dominate the corresponding coefficients of $1+t\cos y$, because $`I_0(2t)\le2`$ and the first unnormalized coefficient is at least $t$. Thus

~~~math
     \ln Z_J^\beta(t/2)
          \le \ln\mathbb E\exp\left(2t\Re\sum_{j\in J}\chi(\beta^j)\right)
                                   -m\ln I_0(2t)\ll m t^3
~~~

by (11) at $2t$.

For completeness apply [the quadratic expansion](../2026-12-19/gaussian-deviations-on-arbitrary-masks-of-powers.md#the-coefficient-of-the-quadratic-term). The first bound already gives $\ln\mathbb E e^{tX}\ll m t^2$ by $e^{t y}\le(1+t y)e^{C t^2}$ for $`|y|\le1`$. Set $`c_j=\cos(2\pi \xi x^j/p)`$ and $`G=\prod_{j\in J}(1+t c_j)`$. Then

~~~math
            t X=\ln G+mt^2/4+(t^2/4)X(2\xi)+O(mt^3).
~~~

Use Hölder on $G$ and the exponential of the double-frequency term with exponents $b=1+t$ and $b'=1+1/t$ for $`t>0`$. Uniformly in $`|y|\le1`$, $b\ln(1+t y)=\ln(1+b t y)+O(t^3)$, so $`\ln\mathbb E G^b\le\ln Z_J(bt/2)+O(mt^3)\ll m t^3`$ after reducing $c$. Since doubling preserves the uniform law, the other contribution is at most $O(m(b't^2)^2/b')=O(m t^3)$. The lower bound follows by retaining the constant Fourier coefficients.

If no such $I$ exists, the ordinary subset sums already have a fixed positive log count per site on every mask. In that case [the dissociated partition estimate](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#when-all-masks-already-have-large-support) gives $\ln\mathbb E e^{tX}\ll m t^2$ at all real $t$. With the empty minimum taken as infinity in the definition of $\gamma$, this gives at every eligible prime

~~~math
       \Pr(|X|\ge m u)\le
                2\exp\big(-c m\min(u^2,\gamma u)\big)
                                      \qquad(0\lt u\le1).
~~~

Use the exponential Markov bound at a small absolute multiple of $\min(u,\gamma)$, and Fourier positivity for the opposite sign. There is still a factor $\gamma$ in the large-deviation bound. The argument does not show that this factor stays bounded below.
