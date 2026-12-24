# All fixed orders at a positive fraction of the log measure

Let $\beta$ be a nontorsion algebraic unit and assume $`0<H=\ln M(\beta)\le1/10`$. For a finite set $J$ of $m$ integer positions let $`Z_J(z)`$ count returns

~~~math
     \sum_{j\in J} e_j\beta^j=0,\qquad e_j\in\{0,1,-1\},
~~~

with weight $z$ per nonzero site. A part uses a nonempty subset of the nonzero sites with the inherited signs. A primitive return is nonempty and has no proper returning part.

Let $`Y_{J,A}`$ count returns having **no returning part of size less than $A$**, including the empty word. The whole nonempty word is one of its parts. Write $`Z_J^{(<A)}`$ for the sum over words admitting a partition into returning parts of size below $A$, counting each word once.

**Theorem.** For every fixed integer $A\ge3$ there are constants $`c_A,C_A>0`$ such that for all such units and all $J$,

~~~math
   \boxed{\begin{aligned}
       \ln Y_{J,A}(z)&\le C_A m z^A,
       \\ 0\le\ln Z_J(z)-\ln Z_J^{(\lt A)}(z)&\le C_A m z^A
                     \qquad(0\le z\le c_A H).
   \end{aligned}}                                                     \tag{1}
~~~

For the second line peel off short returning parts until none remain. The first line is stronger than a bound on the contribution of primitive words alone. It controls arbitrary unions that contain no short returning part.

The [earlier tail estimate (9)](../2026-12-20/a-tail-bound-for-primitive-returns-using-all-contracting-conjugates.md#an-activity-proportional-to-the-log-measure) had $m H (C A^5 z/H)^A$ on the right at the unit. Here the power of $H$ lost in the error is removed. The constant $`c_A`$ can decrease rapidly with $A$. We do not reach every fixed fraction of the transition or obtain a lower bound on $H$.

## Enforcing a larger minimum size

Translate $J$ into $[0,n)$ for some $n$. In the proof all constants may depend on $A$. Use

~~~math
          N=4A,\qquad d=1+N/2,\qquad B=d^{2A}+A .
~~~

We can replace $A$ by $B$ in the exclusion defining $Y$ while retaining the target error $`O_A(m z^A)`$. Indeed by the [short equation bound (3)](balanced-assignments-for-short-equations-and-half-matchings.md#counting-with-arbitrary-coefficients-and-varying-equations) the primitive returns of each fixed length comprise a bounded number of classes up to translation, uniformly in the unit. Peel off primitive parts of sizes $A$ through $B-1$. Their possible placements cost at most

~~~math
          \prod_{A\le |v|\lt B}(1+z^{|v|})
                            \le \exp(C_A m z^A)
~~~

over primitive words $v$ on $J$. Hence it suffices to treat $`Y_{J,B}`$.

On the integers join two distinct sites if they occur together in any primitive return of size less than $B$ with any signs. This graph is translation invariant and of degree bounded in terms of $A$. In particular there are at most $`C_A^s`$ connected sets of size $s$ containing a specified site, by walking around a spanning tree.

Split an occupied set into connected components. A collection of signed components gives a word without a short returning part exactly when each component separately has this property and the components are pairwise disjoint and nonadjacent. Indeed any forbidden part contains a primitive one, all of whose sites are pairwise joined.

First restrict to components of size below $B$. A particle is such a connected component with a choice of internally allowed signs up to overall reversal. It has nonzero value by the exclusion. Use the sign positive at its least exponent as representative. For a particle $v$ of size $`s_v`$ and value $`\xi_v`$, use coupling $`q_v=2z^{s_v}`$. For a Haar character $\chi$ of $\mathbb Z[\beta]$ write $`\chi(\xi)=\exp(\mathrm i y_\xi)`$. Use the polynomial

~~~math
       R_F(c)=\sum_{\substack{S\subseteq F\\S\text{ independent}}}
                         \prod_{v\in S} c_v,\qquad
       c_v=q_v\cos y_{\xi_v}.                                         \tag{2}
~~~

Here $F$ is the conflict graph, with edges for intersecting or adjacent supports. Independent sets are sets with no conflict. The Haar integral of (2) counts exactly the desired returns restricted to small components by expanding the cosines.

We will prove that these real polynomials are positive on arbitrary angles for all the induced graphs used in the proof. This also justifies discarding large components. Given the large signed components, the remaining integral has an extra character and only the compatible small particles remain. Positivity bounds its absolute value by the integral without that character. The integral weakly increases on restoring more particles by Fourier positivity. Summing the unrestricted choices of large components costs at most

~~~math
                 \exp\left(m\sum_{s\ge B}(C_A z)^s\right)
                          \le\exp(C'_A m z^B).
~~~

It remains to control (2) with the small particles.

## Expressions and the scalar product

We use the [construction with several children](quadratic-exponential-moments-by-reinserting-pairs.md#the-modified-expressions-and-budgets) with two changes. The leaves are particles, and a parent may only use children with pairwise compatible supports. It keeps the **entire union** as its support, even when some labels are omitted in its value.

A shape is a formal expression on sites in $[0,n)$ with minimum site zero, before translation. It is either a particle or a center child with $r$ ordered other children. Its value on a placement is

~~~math
             e\xi_v+\sum_{i=1}^r\epsilon_i\xi_{w_i},
      \qquad \epsilon_i\in\{1,-1\},\qquad
      \begin{cases}
       e=1,\ 1\le r\le N/2,\quad\text{or}
       \\ e=0,\ r=N/2 .
      \end{cases}                                                     \tag{3}
~~~

Here $v$ is the center, and the offsets of the children and all signs and choices of $e$ are part of the shape. Keep each expression separately. Retain only nonzero values at each node. The case of a zero value at the final operation will be estimated separately. These trees are finite in number because each operation increases the support size. The size $s$ counts occupied sites and the leaf count $l$ counts particles. All leaves contribute to both counts, even if omitted from the value. The integral uses only placements supported on $J$.

We give the details of the estimates needed from the [simultaneous scalar product](quadratic-exponential-moments-by-reinserting-pairs.md#a-bound-in-both-time-directions). Write $U(y)$ for the vector of contracting embeddings in real coordinates, with $U(\beta y)=T U(y)$ and $`|\det T|=e^{-H}`$. In a suitable scalar product $T$ strictly contracts, with least singular value at least $e^{-H}$. For the nonzero value of each shape $f$, interpolate the log norm of $`u_{f,h}=T^h U(f(\beta))`$ linearly in $h$ to locate its zero. Use the interpolation probabilities $`p_f(h)`$ on the two bracketing integers, so every contributing head has norm in $[e^{-H},e^H]$. The time of a placement at shift $i$ using $h$ is $i-h$. For two indexed placements with earlier head $u$ and later head $w$ and time gap $j\ge0$ put

~~~math
                        R(v,w)=|\langle u,T^j w\rangle|.
~~~

The notation for this reading has two placements as arguments, whereas the independence polynomial carries a graph subscript.

Set $`\theta_f=1`$ for particles. At every other shape set

~~~math
     \theta_f=\theta_v\prod_i\theta_{w_i}
                        \ \mathbb E_{\rm indices}\prod_i R(v,w_i)^2,
                  \qquad N_{s,l}=\sum_{f\text{ of type }(s,l)}\theta_f.
~~~

The indices are independent for the children, using one common index for the center. We suppress translations in writing $`\theta_v`$. For any fixed indexed placement $v$, summing over shapes of type $(s,l)$ and all their integer translates gives

~~~math
       \sum_w\theta_w\mathbb E_{h_w} R(v,w)^2
                       \le C s^4 (1+N_{s,l})/H .                       \tag{4}
~~~

Indeed in the fixed point proof of [the two operator bounds (3) and (4)](quadratic-exponential-moments-by-reinserting-pairs.md#a-bound-in-both-time-directions) use weight $`\theta_f/(s^4(1+N_{s,l}))`$ at each shape. The trace sum is bounded by $`e^{2H}\sum_s s/s^4`$ since $l\le s$. All shapes have cyclic nonzero embedding vectors and the weights are continuous in the metric. This gives exactly the same fixed point bound, with both directions in time, and hence (4). Fix one index of probability at least $1/2$ at each shape. Then (4) holds at the fixed indices with twice its constant, and the product of child weights times the product of selected squared readings is at most $`2^{r+1}\theta_f`$.

For some constants $`D_1,D_2`$ depending only on $A$,

~~~math
            S_{s,l}=1+N_{s,l}
                 \le D_1^s (D_2/H)^{l-1}/s^8.                         \tag{5}
~~~

The case $l=1$ follows by counting connected sets. Otherwise fix the child sizes $`s_j`$ and leaf counts $`l_j`$ with totals $s,l$. Choose a child $a$ of largest size, so $`s_a\ge s/d`$. Keeping its location fixed, sum relative positions and shapes from the ends of the star towards it. As in the [shape sum for several children](quadratic-exponential-moments-by-reinserting-pairs.md#the-modified-expressions-and-budgets), each edge in (4) can be traversed in either direction. This costs at most

~~~math
                   C_A S_{s_a,l_a}
                      \prod_{j\ne a}\frac{s_j^4 S_{s_j,l_j}}{H}.
~~~

After substitution the ratio to the right side of (5) is at most $`C_A D_2^{-r}\prod_{j\ne a}s_j^{-4}`$. Sum over the other child sizes and leaf counts using $`\sum_s s/s^4<\infty`$. The largest child's two counts are determined by the totals. Choose $`D_2`$ large enough for the induction, absorbing the additive one.

Give each placement $v$ of size $s$ a budget

~~~math
                    B_v=2D_3^{s-1}\theta_v z^s .                       \tag{6}
~~~

Here $`D_3`$ is a sufficiently large constant depending only on $A$ chosen before the small constant $`c_A`$. For $`z\le c_AH`$ we have

~~~math
 \begin{aligned}
       \max_i\sum_{v:\,i\in\mathop{\mathrm{supp}}v} e^{s_v} B_v
                                     &\le C_A z,
              \\ \sum_{w} e^{s_w}B_w R(v,w)^2
                                     &\le C_A z/H .
 \end{aligned}                                                        \tag{7}
~~~

For the first bound use (5) and at most $s$ translates of a shape through any given site. For the second use (4) as well. Both resulting series converge geometrically after decreasing $`c_A`$, since $l\le s$. It follows that $`\sum_v B_v\le C_A m z`$.

## Differentiating without creating overlaps

Let $F$ be any induced graph of placements with $`0\le q_i\le B_i`$ and $`c_i=q_i\cos y_i`$ for arbitrary angles. We assume $`z>0`$. The constants in (7) and the bounds below can be chosen independently of $`D_3\ge1`$ by imposing $`D_3 z/H`$ sufficiently small. This follows from the power $s-1$ of $`D_3`$ in (6).

The polynomial $`R_F`$ is positive at real angles. More precisely $`R_F(c+q u)`$ is nonzero for all complex $`|u_i|\le\rho/z`$ for a sufficiently small $`\rho>0`$ depending only on $A$, writing $q u$ for componentwise products. On this domain

~~~math
           |\partial_{u_i}\ln R_F(c+q u)|\le 2q_i e^{s_i} .           \tag{8}
~~~

To see this, all weights are bounded by $`b_i=(1+\rho/z)q_i`$. By the first part of (7), any one support of size $s$ meets or is adjacent to particles of total weight $`\sum e^{s_j} b_j\le C_A (z+\rho)s`$. This includes overlap with itself. For each individual $i$, applying (7) at just one of its sites gives $`b_i e^{s_i}\le C_A(z+\rho)`$. Take $z+\rho$ sufficiently small. Using the closed neighborhood $N[i]$, induction on induced subgraphs gives

~~~math
       \left|\frac{R_F}{R_{F-i}}-1\right|
          \le b_i\left|\frac{R_{F-N[i]}}{R_{F-i}}\right|
          \le b_i e^{s_i}<1/2 .
~~~

Indeed successive neighbor deletions cost at most $`\exp(2\sum e^{s_j}b_j)\le e^{s_i}`$ by the induction hypothesis. This proves nonvanishing, real positivity by continuity, and (8) by differentiation.

Suppose real numbers $`d_i`$ satisfy

~~~math
             |d_i|\le C,\qquad
             \sum_i q_i e^{s_i} d_i^2\le C_A .
~~~

Write $D$ for differentiation of the angles along this vector. For $`a_i=D c_i`$ or $`a_i=D^2 c_i`$, let

~~~math
   K_b(a)=\left.\frac{d^b}{dh^b}\ln R_F(c+h a)\right|_{h=0},\qquad
   P_b(a)=\frac1{R_F(c)}\left.\frac{d^b}{dh^b}R_F(c+h a)\right|_{h=0}.
~~~

Then $`|K_b(a)|\le C_A z^{b-1}`$ for $2\le b\le N$. Indeed on the half-sized polydisc the Hessian of the logarithm with respect to $u$ has absolute row sums at most $`C_A z q_i e^{s_i}`$ by Cauchy's estimate applied to (8) in a direction of phases aligning each row. By symmetry and $`2|u_i u_j|\le |u_i|^2+|u_j|^2`$, the second derivative along $a$ in the original weight variables is bounded by $`C_A z\sum_i q_i e^{s_i}d_i^2`$, since $`|a_i|\le C q_i |d_i|`$. Zero couplings can be omitted. The bound holds throughout $`|h|\le c'_A/z`$, so further Cauchy estimates give the claim.

By differentiating the exponential of the logarithm, for every positive even $b\le N$ we have

~~~math
              |P_b(a)-K_1(a)^b|
                   \le \tfrac12 |K_1(a)|^b+C_A z^{b/2}.               \tag{9}
~~~

Indeed terms with $b-j$ singleton factors and the rest in blocks of size at least two cost at most $`C_A |K_1(a)|^{b-j} z^{j/2}`$. Absorb a small multiple of the leading power in each by Young's inequality.

Now take the angles from Haar characters and $D$ from an additive functional on labels. Use expectation $`\mathbb E_R`$ under density proportional to $`R_F(c)`$. Let $`L=D\ln R_F`$, $`W=D^2\ln R_F`$. Then $`K_1(Dc)=L`$ and $`W=K_1(D^2 c)+K_2(Dc)`$. Integration by parts gives

~~~math
        \mathbb E_R L^N=-(N-1)\mathbb E_R L^{N-2}W
               \le (N-1)(\mathbb E_R L^N)^{1-2/N}
                                (\mathbb E_R |W|^{N/2})^{2/N}.
~~~

Since $N/2$ is even, (9) at $b=N,N/2$ and $`|K_2(Dc)|\ll_A z`$ give

~~~math
     \mathbb E_R |P_N(Dc)|\le
                 C_A\big(\mathbb E_R P_{N/2}(D^2 c)+C'_A z^{N/4}\big).
                                                                         \tag{10}
~~~

Importantly, the polynomial $`R_F(c)P_b(a)`$ is a sum over **distinct mutually compatible** placements. It is the sum over ordered lists of $b$ such placements of the product of their $`a_i`$ times the remaining independence polynomial after their closed neighborhoods have been deleted.

## A deletion that preserves compatibility

Delete an earliest active placement $v$ by the selected time indices. Write $F$ for the remaining graph after removing the **closed neighborhood** of $v$. The contribution containing $v$ is

~~~math
            q_v\int \exp(\mathrm i y_{\xi_v}) R_F(c),
~~~

where the sine part integrates to zero. If $v$ has selected head $u$ and time $k$, use the additive functional $`y\mapsto\langle u,T^{-k}U(y)\rangle/\|u\|^2`$. It has value one at $`\xi_v`$ and readings $`|d_i|\le e^{2H}R(v,i)`$ on $F$. These satisfy the preceding bounds by (7).

Put $`G=\exp(\mathrm i y_{\xi_v})`$. As $N$ is divisible by four, $`\int G R_F=\int G D^N R_F`$. In $`D^N R_F`$ the terms with every differentiated vertex hit just once sum to $`R_F P_N(Dc)`$. Apply (10) after taking absolute values against $G$. The resulting main term selects $N/2$ distinct compatible vertices carrying $`D^2 c_i`$ each, with no factor $G$. Its error costs $`C_A z^A\int R_F`$.

Here are details for the other terms. Group them by the ordered vertices differentiated at least twice and their derivative orders. After fixing these vertices and removing their closed neighborhoods, the remaining $b$ single differentiations give $`R_{F'} P_b(Dc)`$ on the remaining graph $F'$, up to a combinatorial constant. If $`b>0`$, write this as $`D^b R_{F'}`$ minus all terms with at least one multiple differentiation. In the first term integrate $D^b$ by parts onto $G$ and the already selected factors. Each such factor retains order at least two. In the subtracted terms there are fewer single differentiations and at least one additional vertex differentiated twice or more. Induction on $b$ thus removes all single differentiations. The total order on selected factors never exceeds $N$, and at least one such factor remains. In each term the remaining graph is precisely the graph with the closed neighborhoods of all selected vertices removed.

Expanding the remaining derivatives into characters, a derivative of order between two and $N$ at $w$ has coefficients bounded by $`C_A q_w R(v,w)^2`$. The integral of any character against an independence polynomial is nonnegative by Fourier expansion. Consequently the contribution containing $v$ is bounded above by

* $`C_A q_v z^A\int R_F`$, and
* the sum over (3) with compatible ordered $`w_i`$ in $F$ of the coefficient

~~~math
                 C_A q_v \prod_i q_{w_i} R(v,w_i)^2                    \tag{11}
~~~

times the integral of the character of (3) against the polynomial on $F$ with the closed neighborhoods of all $`w_i`$ removed.

If the new label is zero, charge (11) as a cost. Otherwise insert the new placement with that coupling, keeping its full support. In the original graph with just $v$ deleted, inserting this placement selects exactly the required remaining graph because conflicts are determined by the union of the child supports. The sum of these insertions gives an upper bound even when performed together, by nonnegative integrated Fourier coefficients. In fact every newly inserted placement at this step conflicts with every other one since they contain the sites of $v$. For zero labels and the error term use that all integrals without the extra character increase on restoring missing placements. Thus the log of the integral decreases by at most the sum of zero costs and $`C_A q_v z^A`$ at this step.

The budgets are respected. Each parent has a unique designated center and ordered children. A particle is deleted at most once, and inductively each placement can be created only once, at deletion of its center. Repeated formal copies of the same term of (11) are included in its constant. Using the selected-index bound following (4), the ratio of (11) to the parent budget is at most $`C_A D_3^{-r}`$. Choose $`D_3`$ large and then $`c_A`$ small. The process terminates since the family is finite, and all the $`C_A q_v z^A`$ errors together cost $`O_A(m z^{A+1})`$ by (7).

## Summing the zero costs

Consider an expression with zero value at its root and nonzero values at all other nodes. Its **visible** leaves are those with nonzero coefficient in the final signed sum. A center discarded by $e=0$ and all its leaves are invisible. By compatibility the visible leaves give an actual signed word with no short returning part. Thus their total number of sites is at least $B$.

Write $s,l$ for the total site and particle counts, including invisible leaves. For any fixed $s,l$, the sum of all zero costs is at most

~~~math
                   m C_A^s z^s H^{-(l-1)} .                           \tag{12}
~~~

Indeed bound (11) by the budgets, drop the zero constraint, and sum the star as in (5) with $m$ possible translates of its largest child. This estimate applies to the root even though it has no head of its own. It suffices when $s-l\ge A-1$, since $z/H$ is small. Otherwise at least $`B-(A-2)>d^{2A}`$ leaves are visible. The visible tree, of maximum arity $d$, has a path of length at least $2A$ from the root. Fix such a path down to depth $2A$, using only visible children.

### Relative translations along a path

Expose the children at each of these $2A$ successive operations. At each operation continue down the path through one child, keeping the other children intact as side expressions. The final path child is also kept intact. Call it the bottom expression. The side expressions and the bottom expression together partition all leaves. Here an intact expression is visible if its *value* occurs with nonzero coefficient after substitution along the exposed part of the path. Some leaves inside a visible expression may be invisible. Let $M$ be the number of visible side expressions and $h$ the number of invisible ones. At every operation at least one side expression is visible, so $M\ge2A$. At a given depth the only possible invisible side expression is the center. There are $1+M+h$ expressions altogether, a number bounded in terms of $A$.

In the weight obtained from (11) and (6), expand $\theta$ along this path only. Up to $`C_A^s z^s`$, this leaves the product of the weights of the intact expressions and the squared readings on all the exposed stars. Average over the interpolation indices in those stars below the root, retaining the selected indices at the root. The path child's head in any star is determined by the expression below it, with the prescribed index rule. In particular its head and time are independent of all choices at shallower levels once the deeper expressions and placements are fixed.

The $1+M$ visible values have a signed zero sum. Partition them into $b$ primitive zero blocks, so $b\le(1+M)/2$. For fixed shapes of these expressions each block has $`O_A(1)`$ possible tuples of relative offsets. Indeed the coefficients of the shifted powers are the nonzero values of the intact shapes with their inherited signs. Divide by one summand and use the [rank-one count for an equation with arbitrary coefficients](balanced-assignments-for-short-equations-and-half-matchings.md#counting-with-arbitrary-coefficients-and-varying-equations). The bound is uniform even for large shapes.

Use the bottom expression as the representative of its block and keep its translation fixed. For each other block choose a side expression at the **deepest** level occupied by that block. When the side center is among the candidates at that level choose it. Also treat each invisible side center as a separate representative without a constraint. There are $b-1+h$ free representative translations besides the bottom. Given all intact shapes and one of the boundedly many offset choices in each block, the other translations are determined. We can number the offset choices within each block using only the shapes in that block. The number of partitions and choices costs a factor depending only on $A$.

We claim that in summing this product of weights we can charge each free representative of type $(a,j)$ at most $`C a^4 S_{a,j}/H`$ for its shapes and translations together, and every other expression just $`S_{a,j}`$ for its shapes. The bottom gets at most $m$ choices of translation.

To verify this, retain one incident squared reading per free representative and bound all other exposed readings by $e^{4H}$. At a noncenter representative retain its edge to the center of that star. At a side center representative retain the edge to the path child. Sum the representatives from the top down, taking noncenters before the side center at the same depth.

* For a noncenter the opposite head is independent of this representative's shape and translation. The center is either the deeper path child or a different block, by the tie rule. No deeper expression contains a member of this block. Thus no remaining deeper reading depends on the choices being summed.
* For a side center representative the opposite head belongs to the deeper path child. It too is independent of this block. Every noncenter representative in the current star has already been summed.

These statements hold after relaxing site restrictions on the choices being summed. More explicitly, hold all the shapes and placements still needed below fixed. Discard restrictions involving already summed levels, keeping the internal validity of the path child until its own star is reached. Offsets of nonrepresentatives in the current block can simply be filled in from its numbered tuple. They do not enter a remaining reading since their levels are no deeper than the chosen representative's. Thus each free sum uses (4) against a fixed opposite head, or its selected-index version. When a center index is averaged, hold it fixed through the noncenter sums and average it afterwards. This proves the claim.

### The gain in the number of free shifts

The intact shapes together cost at most $`C_A^s H^{-(l-1-M-h)}`$ by (5). The free representatives cost the additional power $H^{-(b-1+h)}$. Polynomial factors in the sizes and the choices of sizes, leaf counts and path data are bounded by $`C_A^s`$. The gain therefore replaces (12) by

~~~math
                 m C_A^s z^s H^{-(l-M-2+b)}
                  \le m C_A^s z^s H^{-(s-A)},
~~~

since $M+2-b\ge A$. In both cases sum over $s\ge B$ and $l\le s$, reducing $`c_A`$ so the resulting geometric series converges. The total is $`O_A(m z^A)`$. Together with the deletion estimate and the initial removal of components, this proves (1).

## Short corrections at a prime

Take a prime, multiplier and unit as in [the transfer of the quadratic estimate](quadratic-exponential-moments-by-reinserting-pairs.md#transfer-to-the-original-prime), with a projection threshold $u$ as in the [projection comparison (3)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#transferring-the-signed-series). For any fixed $A\ge3$ assume

~~~math
                          e^{2u}/(32\pi\mathrm e)\ge A.
~~~

This holds for each fixed $A$ eventually if one selection has log binary count per site tending to zero by the [common lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement). Then on every nonempty mask of size $m$ in the original width,

~~~math
      0\le\ln Z_{J,p}(z)-\ln Z_{J,p}^{(\lt A)}(z)
                     \le C_A m z^A\qquad(0\le z\le c_A H).
~~~

Indeed, the projection comparison with $q=2z/(1+2z)$ bounds $`\ln Z_{J,p}-\ln Z_J`$ by $`O_A(m z^A)`$, while each partition into short returns at the unit survives reduction. This argument transfers the logarithmic comparison of the two full polynomials. It does not require that an arbitrary short part at the prime lift to the unit.
