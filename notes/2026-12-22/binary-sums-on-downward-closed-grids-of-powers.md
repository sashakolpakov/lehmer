# Binary sums on downward closed grids of powers

## Counting the whole grid

Let $`\alpha_1,\ldots,\alpha_r`$ be any fixed list of algebraic units. They may be conjugates or satisfy multiplicative relations. Assume that each individual log Mahler measure $`h_j`$ satisfies

~~~math
                      h_j<\tfrac12\ln(1+67/3200).                     \tag{1}
~~~

Use the common field $`K=\mathbb Q(\alpha_1,\ldots,\alpha_r)`$ of degree $D$. At a site $`a\in\mathbb Z_{\ge0}^r`$ the step is $`v_a=\prod_j\alpha_j^{a_j}`$. A finite set $E$ is downward closed if $`0\le b_j\le a_j`$ for every $j$ and $a\in E$ imply $b\in E$. Use one independent bit at each site even if some steps agree. Write

~~~math
       W(E)=\sum_{a\in E}\{0,v_a\},\qquad
       Z(E)=\sum_{a\in E}[-v_a,v_a].
~~~

The intervals are real segments in the real embedding space of $K$, with one plane per complex pair. Write $`W_p(E)`$ for the same binary sum after any simultaneous reduction to $`\mathbb F_p`$ from the ring of integers of $K$. All comparison constants below may depend on the fixed tuple unless stated otherwise.

**Theorem.** There is a fixed box $`Q=\prod_j\{0,\ldots,l_j-1\}`$ such that for every finite downward closed $E$,

~~~math
       |W(E)|\asymp V(E),\qquad
       V(E)=\frac{\mathrm{vol}(Z(E)+Z(Q))}{\mathrm{vol}(Z(Q))}.       \tag{2}
~~~

One can take the explicit lower constant $1601^{-D}$. When $Q\subseteq E$ we also have

~~~math
     \boxed{\displaystyle
       \frac{|W(E\setminus Q)+B|}{|B|}
           \ge 4992^{-D}
                       \frac{\mathrm{vol}(Z(E))}{\mathrm{vol}(Z(Q))}
                \quad(\varnothing\ne B\subseteq W(Q)).}              \tag{3}
~~~

Thus even an arbitrary restriction on the final box costs one factor exponential in $D$, independently of the number of sites and directions.

For a nonempty downward closed $A$ put $`E=A+\{0,\ldots,D-1\}^r`$ by addition of index sets. Define

~~~math
        R_\sigma(E)=\sum_{a\in E}|\sigma(v_a)|,\qquad
        P(E)=\prod_{\sigma:K\hookrightarrow\mathbb C} R_\sigma(E).
~~~

Both members of a complex pair occur in the product. At **every** simultaneous reduction,

~~~math
             \boxed{\displaystyle |W_p(E)|\asymp\min(p,P(E)).}        \tag{4}
~~~

This applies to all rectangular grids with each side length at least $D$. For arbitrary downward closed $E$, including thin parts, outside a set of primes of density zero one has simultaneously for all such $E$ and all reductions

~~~math
      \min\{p/(\ln p)^{D+1}, V(E)\}\ll |W_p(E)|\ll\min(p,V(E)).       \tag{5}
~~~

## A single rounding step for the entire grid

At each coordinate $j$ choose $`l_j\ge D`$ so that there is a real relation

~~~math
     \alpha_j^{l_j}=\sum_{s=1}^{l_j} c_{js}\alpha_j^{l_j-s}
             \quad\text{in every embedding},\qquad
                     \sum_s c_{js}^2\le 67/3200 .
~~~

Such lengths exist by (1). Indeed for the minimal polynomial take the log volume $f(k)$ of its first $k$ coefficient shifts. The increments decrease weakly to $`h_j`$. For the lower bound use Jensen and Parseval on a monic multiple. For the upper bound the [width estimate (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $`f(k)=kh_j+O_{\alpha_j}(\ln(2k))`$. Alternatively, complementary minors and the fixed embedding matrix bound the volume by $`\exp(kh_j)(2k)^{O_{\alpha_j}(1)}`$ up to a fixed factor. The monic residual after orthogonalizing the last shift has squared norm $\exp(2(f(k)-f(k-1)))$. Read off its coefficients below the leading term.

Index the sites of $E$ by decreasing total degree. For each $a$ outside $Q$ choose one $j$ with $`a_j\ge l_j`$. Use the column

~~~math
               e_a-\sum_{s=1}^{l_j}c_{js}e_{a-s\mathbf e_j},
~~~

where $`\mathbf e_j`$ is the $`j`$th axis in the index grid and $`e_a`$ is a coordinate vector in the word. Downward closure supplies every site. All lower terms are later in the chosen order. Inside $Q$ use the identity column. This defines a unit lower triangular matrix $L$. Under the reading map the columns outside $Q$ vanish. The same latter fact holds regardless of how many axes qualify at each site.

For any target in $Z(E)/32$ use a word $u$ with coordinates in $[-1/32,1/32]$ reading to that target. The [triangular rounding theorem (2)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) gives a sign word $s$ with $`\|L^{-1}(s-u)\|_\infty\le50`$. Writing $`A_\pm(E)`$ for the signed readings, we have proved

~~~math
                  Z(E)/32\subseteq A_\pm(E)+50Z(Q).                   \tag{6}
~~~

There is no accumulation of errors from different axes. Add $Z(Q)/32$ to both sides and compare volumes, noting $`|A_\pm(E)|=|W(E)|`$. This proves the lower bound of (2). For the upper bound, $Q$ contains a rational basis among its monomials by successive power bases. Thus $Z(Q)$ contains a fixed neighborhood of zero. Lattice cells of the ring of integers around the distinct readings are disjoint up to boundaries and contained in $Z(E)+C Z(Q)$ for some fixed $C$. This gives the upper bound.

## Keeping any part of the corner

Assume $Q\subseteq E$ and put $Y=Z(Q)$. Convert $B$ to the corresponding set $B'$ of signed readings, by doubling and subtracting the sum of the steps in $Q$. Write $`A=A_\pm(E\setminus Q)`$. Using zero target coordinates on $Q$ in (6) gives

~~~math
             C=Z(E\setminus Q)/32\subseteq A+51Y.
~~~

For each positive integer $t$ let $`U_t`$ be the set of points covered at least $t$ times by the translates $b+Y$ for $b\in B'$. Define $`V_t`$ the same way using $c+52Y$ for distinct $c\in A+B'$. Then $`U_t\subseteq2Y`$ and $`V_t\supseteq C+U_t`$, since one rounded value in $A$ works for all the witnesses at any point of $`U_t`$.

As in the [consecutive-block comparison](one-rounding-error-for-all-consecutive-blocks.md#superlevel-sets-of-the-count), integration of the convolution of the indicators of $`C+U_t`$ and $`Y-U_t`$ gives

~~~math
 \mathrm{vol}(C+Y)\mathrm{vol}(U_t)
              \le \mathrm{vol}(V_t)\mathrm{vol}(3Y).
~~~

Indeed at $c+y$ with $c\in C$ and $y\in Y$, the entire translate $`c+U_t`$ contributes. Since $C+Y$ contains $Z(E)/32$, summing over $t$ proves (3) with constant $(32\cdot3\cdot52)^{-D}$.

## Thickened grids at every prime

For $`E=A+\{0,\ldots,D-1\}^r`$ the body $Z(E)$ is comparable, by fixed dilations in both directions, to the product of centered intervals and disks of radii $`R_\sigma(E)`$. The upper inclusion is immediate. For the lower inclusion the fixed box of side $D$ contains a basis, so its zonotope contains a small product of unit intervals and disks. Translate the box in the index grid by each $a\in A$. This multiplies the radii by $`|\sigma(v_a)|`$. Every site occurs at most $D^r$ times. Hence the Minkowski sum of the translated bodies is contained in $D^r Z(E)$ and contains a product of radii proportional to $`R_\sigma(A)`$. Finally $`R_\sigma(E)\ll R_\sigma(A)`$ by summing over the fixed box.

All radii are at least one. Thus (2) gives $`|W(E)|\asymp P(E)`$. A nonzero difference between two readings reducing to the same residue has norm divisible by $p$. In coordinates divided by the radii, its maximum modulus is therefore at least $(p/P(E))^{1/D}$. The points lie in a fixed bounded box in these scaled coordinates. Packing gives at most $O(1+P(E)/p)$ readings per residue. This proves (4).

## One exceptional set for all downward closed grids

We first exhibit a fixed finite list of real directions such that every $Z(E)+Z(Q)$ is comparable to a sum of segments in those directions, with variable lengths. Group each site $a$ by the set $J$ of coordinates with $`a_j\ge D`$ and by the tuple $b$ of remaining coordinates, each less than $D$. The directions for a fixed group come from the embedded subfield $`K_J=\mathbb Q(\alpha_j:j\in J)`$ multiplied by the fixed monomial on $b$. Include real and imaginary directions for a complex coordinate of that subfield.

To verify comparability, for every site in the group include the backward box of side $D$ in the $J$ coordinates ending at that site. It lies in $E$. The backward monomials on the fixed box span $`K_J`$ since the inverse generators generate the same field. The individual translated box therefore contains, in the indicated subspace, a product of intervals and disks with radii a fixed multiple of the moduli of the monomial on the $J$ coordinates in each embedding of $`K_J`$. These products add by adding their radii. The group's original segments lie inside the corresponding upper product. The total multiplicity with which a site is used in all backward boxes is bounded in terms of $r,D$. This proves both comparisons, replacing disks by squares up to a fixed dilation. The case $J=\varnothing$ just uses a point of the index grid, giving one real segment.

Include the fixed box $Z(Q)$ and add a unit segment in each of the finitely many directions if needed, at bounded dilation cost. Thus all segment lengths can be taken at least one. From these scaled columns choose $D$ of largest absolute determinant. In that basis every other column has coefficients of magnitude at most one by Cramer's rule. Hence the whole body is comparable to a parallelepiped on one of finitely many fixed bases, each side multiplied by a variable scale at least one. The product of the scales is comparable to $V(E)$.

For primes in $(X,2X]$ set $Y=X/(\ln X)^{D+1}$. All the bodies with $V(E)\le Y$ can be covered individually by members of a list of $O((\ln X)^{D-1})$ centered parallelepipeds of volume $O(Y)$ and maximum radius $O(Y)$. Indeed round the scales up to powers of two, absorb the fixed dilation and increase one scale until the sum of the exponents has one prescribed value $`\lceil\log_2 Y\rceil+O(1)`$. Count weak compositions into $D$ parts. The boxes can be enlarged by a fixed factor to contain differences of readings as well.

Each such box contains $O(Y)$ algebraic integers by lattice packing since each scale is at least one. The log absolute norm of any nonzero one is $O(\ln X)$. Therefore at most

~~~math
                O(Y(\ln X)^{D-1})=O(X/(\ln X)^2)
~~~

primes in the interval divide any of these nonzero norms. The union over dyadic intervals has density zero among primes. At every remaining prime the readings for every $V(E)\le Y$ transfer without loss.

For $V(E)>Y$, append its sites one at a time in increasing total degree. At each step the volume in (2) increases by at most a fixed factor. Indeed a site with some coordinate at least $D$ is a fixed linear combination of earlier sites by the corresponding minimal polynomial. The finitely many other sites belong to $Q$. Thus a downward closed subset has volume ratio comparable to $Y$ from below. Its readings give the lower bound of (5) by inclusion. The upper bound always follows from (2).

## A rectangle and a triangle at the same pair

Let $x,y$ be reductions of two distinct conjugates $\alpha,\beta$ in the [simultaneous family](simultaneous-direct-sums-at-many-transverse-strides.md#a-tower-of-fields-with-the-exact-dimensions), with common log measure $h$, common degree $d$ and $B=[\mathbb Q(\alpha,\beta):\mathbb Q(\alpha)]$. Let $u$ be the number of unit-circle conjugates of $\alpha$. Use $D=dB$. For all $n,l\ge D$, (4) gives at once

~~~math
 \boxed{\displaystyle
    \left|\sum_{0\le i\lt n,\ 0\le j\lt l}\{0,x^i y^j\}\right|
        \asymp\min\big(p,\ e^{Bh(n+l)} (nl)^{Bu}\big).}              \tag{7}
~~~

Indeed the embedding radii factor into two geometric sums and each conjugate occurs $B$ times for each generator. This gives the transition to a positive proportion of the prime field even when both sides grow at different rates.

For a triangle take the sites $i,j\ge0$, $i+j\le n$. For each embedding $\sigma$ of the joint field list the three numbers

~~~math
              0,\quad\ln|\sigma\alpha|,\quad\ln|\sigma\beta|.
~~~

Let $`s_\sigma`$ be their maximum and $`t_\sigma`$ the number of times it occurs. The count on the triangle is comparable to

~~~math
      \min\left(p,
         \ \exp\left(n\sum_\sigma s_\sigma\right)
                (n+1)^{\sum_\sigma(t_\sigma-1)}\right).               \tag{8}
~~~

First thicken the triangle by adding the fixed box $`\{0,\ldots,D-1\}^2`$ in the index grid so that (4) applies. The extra box changes the embedding radii by bounded factors. For $n\ge 2D$ the original triangle lies between the thickened triangles at $n-2D$ and $n$, with estimates differing by a bounded factor. Smaller $n$ are absorbed in the constants. On the triangle, use three nonnegative indices summing to $n$, with the third index $n-i-j$. After taking out the largest exponential, the indices of smaller weights sum geometrically, and distributing the remaining degree over the tied maxima gives the stated power. Setting the smaller-weight indices to zero gives the matching lower bound.

The difference between the exponential rates of the square and the triangle before saturation is exactly

~~~math
            \sum_\sigma\min\{\ln^+|\sigma\alpha|,
                                    \ln^+|\sigma\beta|\}.
~~~

In particular for distinct noninverse Salem conjugates this difference vanishes since an embedding can send only one of them to the unique expanding root. There is a polynomial loss. At a place with one expanding root the second root is neutral, so the square contributes one neutral power and the triangle none. At a place with one contracting root and the other neutral both shapes contribute one. At a place with two neutral roots both contribute two. Thus the triangle loses exactly $2B$ powers of $n$ before saturation.

These grid estimates apply simultaneously to the slow family forced by a failure of the uniform prime bound. The comparison constants depend on the units and the estimates alone do not give a uniform lower bound on $h$.
