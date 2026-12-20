# Large primitive returns below the real root threshold

For a Salem number with small log measure, the signed series below the transition is determined to any fixed power of the activity by returns of **bounded weight**, uniformly in the span. The relative distance allowed from the transition tends to zero. We also bound the contribution of a growing interval of weights at the transition itself.

## Two tail estimates

Let $\alpha$ be an algebraic unit of degree $d$ with a real conjugate of modulus $e^g>1$. Suppose

~~~math
                         g\to0,\qquad d\ge g^{-2}.
~~~

This includes any hypothetical sequence of Salem numbers tending to one, with $g=\ln M(\alpha)$. Indeed the [Mahler measure bound of Dobrowolski recorded by Voutier](https://arxiv.org/pdf/1211.3110#page=2) gives $\ln M(\alpha)\gg(\ln\ln d/\ln d)^3$ at large degrees, and bounded degree leaves only finitely many polynomials of bounded measure by the elementary symmetric functions. The same degree condition follows when $g$ is at least a fixed positive fraction of the log measure.

A primitive return is a sum of distinct powers with signs in $`\{1,-1\}`$ equal to zero, with no proper nonempty vanishing subsum. Let $A_k$ count them at weight $k$ up to translation of the exponents and simultaneous sign reversal, as in the [real root tree estimate](primitive-returns-counted-at-one-expanding-conjugate.md). There is no restriction on the largest gap or total span.

**Theorem.** Fix $0\lt c<1/2$ and an integer $J\ge2$. At all sufficiently small $g$,

~~~math
 \boxed{\begin{aligned}
      \sum_{J\le k\le g^{-c}} A_k(g/2)^k
                &\ll_{c,J} g^J,
      \\ \sum_{k\ge J} A_k z^k
                &\ll_{c,J} z^J
                       \qquad\left(0\le z\le(1-g^c)g/2\right).
 \end{aligned}}                                                       \tag{1}
~~~

The first bound at $g/2$ would also hold at $(1+g^c)g/2$ by multiplying the summands by at most $\mathrm e$. The second bound controls the full infinite tail. The constants may depend on $J$.

For any finite set of integer sites $I$ write $Z_I(z)$ for the sum over all words in $`\{0,1,-1\}^I`$ vanishing at $\alpha$, weighted by $z$ per occupied site. Let $Z_I^{(\lt J)}$ count those words which admit a decomposition into disjoint primitive returns of sizes less than $J$, counting each word only once. Both series include the empty word. In the range of the second line,

~~~math
      0\le\ln Z_I(z)-\ln Z_I^{(\lt J)}(z)
                     \ll_{c,J}|I| z^J .                              \tag{2}
~~~

Indeed decompose a word into primitive returns, and retain the short parts as one word. The rest can be specified by a subset of placed oriented returns of weight at least $J$. For each shape there are at most $2|I|$ placements including orientations, by fixing the smallest exponent. Allowing all such subsets gives an upper bound after multiplication by the short series. Take logs and use (1).

## A restriction on the positions of siblings

Count at the real base $x=e^g$, absorbing the parity of the exponent into its sign for a negative conjugate. Conjugation and the sign change preserve all the relevant zero tests. The degree of $x$ is $d$.

Use the [tree of replacements](primitive-returns-counted-at-one-expanding-conjugate.md#replacing-small-partial-sums) with residual threshold $g$. Start with the individual leaves, sort the current blocks by decreasing absolute value of their signed sums, and replace the shortest prefix whose sum has absolute value at most $g$ times the magnitude of its final block by its sum. Repeat, sorting again. Only the last replacement can give zero. Each replacement gives an internal vertex of a plane tree with the merged blocks as its ordered children. Every internal vertex has at least two children.

At any one vertex let $y_1,\ldots,y_l$ be the signed values at its children, ordered as above. For $1\le i\lt l$,

~~~math
       g|y_i|<|y_1+\cdots+y_i|
          \le g|y_l|+\sum_{j=i+1}^l |y_j|\le k|y_{i+1}|.
~~~

Hence the logs of the magnitudes of **any two** children at the same vertex differ by at most $gW$ for

~~~math
                  W=\left\lceil k\ln(k/g)/g\right\rceil.             \tag{3}
~~~

In particular leaves attached directly to the same vertex have exponents within $W$ of each other. The locations of these short intervals relative to one another can be very large, because replacing a block can give an arbitrarily small nonzero value. We first bound how many different relative locations are needed.

## A finite covering of logarithms

For any $D\ge1$ real numbers $x_1,\ldots,x_D$, the logarithms of the absolute values of the nonzero sums $\sum_i b_i x_i$ with $`b_i\in\{0,\pm1\}`$ can be covered by at most $D$ intervals of length $O(D\ln(2D))$.

To prove this choose a maximal subset of those logarithms at pairwise distances greater than $L=\ln(2(D+1)D!)$. Representatives of these logarithms have linearly independent coefficient rows. Otherwise use a minimally dependent set of at most $D+1$ rows. Its relation coefficients can be taken to be nonzero integers of magnitude at most $D!$, by the signed minors on a maximal independent set of columns. Apply that relation to the corresponding sums. The largest absolute value dominates the other terms even with these coefficients, which is impossible. Intervals of radius $L$ about the chosen logarithms cover the list by maximality.

## Recording the relative positions

Fix a plane tree with $k\le g^{-c}$ leaves and $b$ internal vertices. Put $T=\ln(1/g)$. For sufficiently small $g$,

~~~math
       W\ll kT/g,\qquad 2W\lt d,\qquad k(2W+1)\le g^{-2}.              \tag{4}
~~~

The last two inequalities use $c<1/2$. At each internal vertex $v$ choose a reference exponent $a_v$. If it has any leaf children, use the exponent of its first leaf child. Otherwise use the reference exponent of its first child. For a leaf $v$ let $a_v$ be its exponent. Denote the signed value of the subtree at $v$ by $Y_v$. For every vertex except the root define

~~~math
                      t_v=\ln |x^{-a_v}Y_v| .
~~~

For a leaf this is zero.

**Claim.** Up to a common translation the differences $a_v-a_u$ on all edges from an internal parent $u$ to an internal child $v$ have at most $g^{-6(b-1)}$ joint possibilities.

Process vertices from the leaves up. When an internal vertex $v$ has all the differences strictly below it specified, the reference exponent of every internal descendant relative to $a_v$ is known. Every leaf in its subtree is within $W$ of the reference exponent of its own parent by (3). Thus all the possible exponents relative to $a_v$ are in a known union of intervals with at most $D=k(2W+1)$ integer positions. These positions may be negative, and distances between intervals are unrestricted. Apply the logarithm covering to the corresponding powers of $x$, using that actual leaves occupy distinct positions. Unless $v$ is the root we can specify an interval for $t_v$ among at most $D\le g^{-2}$ possibilities, each of length $O(D\ln(2D))$. Fix the covers deterministically for each union of positions.

To specify the edges down from $u$ when all its child intervals have been chosen, let $w$ be the reference child giving $a_u=a_w$. For each internal child $v$ we have

~~~math
               |g(a_v-a_u)+t_v-t_w|\le gW .
~~~

This follows from (3), with $t_w=0$ for a leaf. The number of possible integer differences per edge is at most

~~~math
            2W+O(D\ln(2D)/g)+2\le g^{-4}
~~~

eventually, using (4). If the reference child is itself internal the difference on its edge is zero. Thus the interval choices and the edge choices cost at most $g^{-2}g^{-4}$ per internal vertex other than the root. This proves the claim by induction, with no bound on the values of the integers encoded.

## Recovering a whole group of leaves

Normalize the root reference exponent to zero. The claim then specifies the positions of all the reference exponents of internal vertices. Write $q_v$ for the number of leaf children of $v$, and choose a vertex $v_0$ where $q=q_{v_0}$ is largest. We have $q\ge k/b$. Once the positions and signs of all leaves **except** the $q$ children of $v_0$ are specified, the remaining signed polynomial is unique if it exists. Indeed two choices with the same sum would give a vanishing difference supported on an interval of length $2W$ between its extreme exponents. After translation its degree is less than $d$ by (4). Hence every coefficient in the difference is zero. The ordering of the leaf children is determined by their distinct magnitudes.

At each other vertex there are at most $2^{q_v}\binom{2W+1}{q_v}$ choices, ignoring collisions with other vertices. Fix an integer $B\ge2$ and suppose $b\lt B$. The product of these bounds is at most

~~~math
       (C_B T)^k g^{-(k-q)} .
~~~

Indeed the binomial estimate gives $(C T k/(g q_v))^{q_v}$ at a positive $q_v$. The product of $(k/q_v)^{q_v}$ is at most $b^k$ by the entropy bound for the proportions $q_v/k$, including $v_0$ in this last product. There are at most $C^k$ plane trees, for instance by the depth-first edge traversal with fewer than $2k$ vertices. Thus the total contribution at weight $k$ of trees with $b\lt B$, multiplied by $(g/2)^k$, is at most

~~~math
          g^{-6B}(C'_B T)^k g^{k/B}
                     \le g^{-6B}g^{k/(2B)}                           \tag{5}
~~~

for sufficiently small $g$ depending on $B$. All these bounds allow overcounting of shapes.

## Summing over the trees

For trees with many internal vertices we use the [per-tree estimate (6)](primitive-returns-counted-at-one-expanding-conjugate.md#replacing-small-partial-sums). At threshold $g$ and with its integral parameter $\gamma=1-\sqrt g$, the count for a given tree with $b$ internal vertices is at most

~~~math
               C\left(\frac{2+C\sqrt g}{g}\right)^{k-2}(Cg)^{b-1}.
~~~

The number of plane trees for given $k,b$ is at most

~~~math
          \binom{k+b-1}{b-1}\binom{k-2}{b-1}\le(2k^2)^{b-1}
~~~

by choosing the internal vertices other than the root in preorder and the positive composition of $k-1$ given by their arities minus one, including the root. For $k\le g^{-c}$ the factor $(1+C\sqrt g)^k$ is bounded, and $Cg k^2\to0$ uniformly. Summing over $b\ge B$ and multiplying by $(g/2)^k$ gives at most

~~~math
                      Cg^2(Cg k^2)^{B-1} .
~~~

Summing over $2\le k\le g^{-c}$ gives $O_B(g^{2-c+(1-2c)(B-1)})$. Choose $B$ large enough in terms of $J,c$ that this is $O_{c,J}(g^J)$. For this fixed $B$, (5) gives the same bound for the trees with fewer than $B$ internal vertices after summing over $k\ge k_0$, where $k_0$ is any fixed integer larger than $2B(J+6B)$.

It remains to count $J\le k\lt k_0$. At each fixed $k$, $A_k=O_k(1)$ by the [unit equation theorem of Evertse, Schlickewei and Schmidt, Theorem 1.1](https://arxiv.org/pdf/math/0409604#page=2). Indeed translate the lowest exponent to zero and normalize its sign. Move this term to the other side. The other $k-1$ signed powers, ordered by exponent and with signs adjusted, form a tuple summing to one in a multiplicative group of rank at most $k-1$, the product of $k-1$ copies of the group generated by $x$ and $-1$. Primitivity excludes all nonempty vanishing subsums of this tuple, which recovers the normalized word since $x>1$. The single-variable case is immediate. Summing these finitely many bounds proves the first line of (1).

For the second line take $c\lt c'<1/2$. Apply the first line with $c'$ through weight $g^{-c'}$. For larger weights use the [unrestricted estimate (1)](primitive-returns-counted-at-one-expanding-conjugate.md). At $z_0=(1-g^c)g/2$ it gives

~~~math
    \sum_{k>g^{-c'}} A_k z_0^k
       \ll g^2\sum_{k>g^{-c'}} (1-g^c/2)^k
       \ll g^{2-c}\exp(-g^{c-c'}/2).
~~~

This is smaller than every fixed power of $g$. Since $z_0\asymp g$, the full tail at $z_0$ is $O_{c,J}(z_0^J)$. For $0\le z\le z_0$ multiply by at most $(z/z_0)^J$. This proves (1).

## The first nonzero term of the pressure

Suppose that there are no primitive returns of weight less than a fixed integer $l\ge2$. Let $N_l(I)$ count all placed oriented primitive returns of weight $l$ on $I$. In the subcritical range of (1),

~~~math
   \boxed{\displaystyle
        \ln Z_I(z)=N_l(I) z^l+O_{c,l}(|I|z^{l+1}).}                 \tag{6}
~~~

For the upper bound take $J=l+1$ in (2) and allow every subset of the weight-$`l`$ placements. For the lower bound form a graph on these placements, joining two if their supports intersect. Each site belongs to at most $2l A_l$ placements by anchoring at any of the $l$ terms, so the degree is $O_l(1)$ by the fixed-weight bound above. Connect also vertices of graph distance two, still with degree at most some $D_l=O_l(1)$.

A set of mutually nonadjacent vertices in the enlarged graph gives a signed return by taking the union. The map to words is injective. Any weight-$`l`$ placement present with its signs in that union must meet at most one of the chosen supports, since otherwise it would witness graph distance at most two. Thus it coincides with a chosen placement. The word recovers the entire chosen set.

For activity $w=z^l$ the sum of $w^{|A|}$ over the independent vertex sets $A$ in this graph is at least

~~~math
              \left(1+\frac{w}{(1+w)^{D_l}}\right)^{N_l(I)}.
~~~

Indeed on adjoining a new vertex the previous partition sum is at most $(1+w)^{D_l}$ times the sum with all its neighbors removed, by allowing arbitrary choices among those neighbors. Taking logs proves the required lower bound since $N_l(I)\le2|I| A_l$ and $2l\ge l+1$.

At fixed unit and $I=[0,n)\cap\mathbb Z$, the ratio $N_l(I)/n$ tends to $2A_l$, since there are just finitely many shapes. Thus the infinite-width signed pressure equals $2A_l z^l+O_{c,l}(z^{l+1})$ in the same range.

## Consequences for Salem numbers

For a Salem number $\alpha=e^g$ sufficiently close to one there are no returns of weights two through five. Indeed a vanishing signed polynomial of weight $k\le5$ on distinct sites has span at least $d$ and hence an interior gap of size $D\ge d/(k-1)$. Split at this gap. One side has at most two terms. Use the real root $\alpha$ if this is the upper side, or its conjugate $\alpha^{-1}$ if this is the lower side. Divide by the largest term in absolute value. The side of at most two terms has absolute value at least $1-e^{-g}$, whereas the other side contributes at most $k e^{-gD}$. This is impossible since $d\ge g^{-2}$.

In particular (6) gives $\ln Z_I(z)=N_6(I)z^6+O_c(|I|z^7)$, and always $\ln Z_I(z)\ll_c |I|z^6$, for $2z\le(1-g^c)g$. If the least weight tends to infinity, (2) instead gives every fixed power of $z$ for the full series per site.

One can obtain any prescribed fixed power on a fixed stride without any short-return hypothesis. Given $J$, choose the odd prime $q=q(J)$ in the [characteristic-zero exclusion argument](../2026-12-18/excluding-short-relations-at-a-power-of-the-original-slow-multiplier.md#an-odd-prime-removes-every-sparse-relation-in-characteristic-zero) with $K=J$. Its exponent-gcd assumption holds because a Salem number is the unique conjugate outside the unit disk. An irreducible polynomial in $X^m$ for $m>1$ would give a second such conjugate. Thus $\alpha^q$ has no return of weight at most $J$, at any span. It has degree $d$ since no other conjugate has the same $`q`$th power, and expanding log $qg$. Applying (2) to this power gives

~~~math
         \ln Z_I^{\alpha^q}(z)\ll_{c,J}|I|z^J
                    \qquad(0\le2z\le(1-(qg)^c)qg),
~~~

where the superscript specifies the base. This concerns sums on one progression of exponents with step $q$. It does not compare joint sums on different progressions. The count at the critical weight in (1) also leaves primitive returns above $g^{-c}$ uncontrolled there. None of these estimates excludes a Salem sequence with $g\to0$.

## Repeated sites and the exponential moment

Let $\widetilde A_k$ count primitive sums allowing repeated exponents, requiring that **all occurrences at a given exponent have the same sign**. The weight is now the sum of the absolute integer coefficients. A subsum may take some of the occurrences at a repeated exponent. Both tail estimates (1) hold unchanged with $\widetilde A_k$ in place of $A_k$.

Here are the details needed for this change.

* The tree argument permits gaps zero. The [discrete estimate with offsets](primitive-returns-counted-at-one-expanding-conjugate.md#a-discrete-estimate-allowing-arbitrary-offsets) already sums translated integer gaps on the closed half-line. A tie in the order of values can be broken arbitrarily, since we only require an upper bound. The tree and relative shifts still determine the multiset. The proof of the unrestricted estimate by summing over trees therefore works as well.
* In the logarithm covering use coefficients of magnitude at most $k$. The minor bound becomes $D!k^D$, with interval length $O(D\ln(2Dk))$. Under (4) the bound of $g^{-4}$ edge choices still holds. The bound for each group of $q_v$ leaf children becomes $2^{q_v}\binom{2W+q_v}{q_v}$ by selection with repetition, with the same estimate $(C T k/(g q_v))^{q_v}$ for $q_v>0$. At the largest group the recovered signed coefficients determine the multiset since opposite signs at one site are excluded.
* The fixed-weight unit equation bound is unchanged. Divide by one occurrence at the lowest exponent and remove it. The remaining signed powers recover all their multiplicities, including repeated occurrences of exponent zero. In the Salem case the exclusion through weight five still holds. The gap in that argument is between distinct exponents, and two occurrences at the same site on the shorter side have equal signs.

With Haar probability on the character torus of $\mathbb Z[\alpha]$, set

~~~math
    F_I(t)=\mathbb E\exp\left(t\sum_{i\in I}\Re\chi(\alpha^i)\right),
    \qquad D_b(t)=\frac1{2\pi}\int_0^{2\pi}
                            e^{t\cos y}e^{-\mathrm i by}\,dy.
~~~

If $\widetilde A_k=0$ for $k\lt J$, then uniformly for $0\le t\le(1-g^c)g$,

~~~math
 \boxed{\displaystyle
           0\le\ln F_I(t)-|I|\ln D_0(t)\ll_{c,J}|I| t^J.}           \tag{7}
~~~

In fact $0\le D_b(t)/D_0(t)\le (t/2)^{|b|}/|b|!$ by expanding the two exponential factors in $e^{\mathrm i y}$ and $e^{-\mathrm i y}$. The normalized integral sums the products of these ratios over integer coefficient vectors with zero reading. The zero vector gives the lower bound. For the upper bound decompose each nonzero vector into primitive sums, preserving the signs at each site. The decomposition is now a multiset of placed oriented primitives. Each multiset used this way determines its vector, and the weights are bounded by $(t/2)$ raised to the sum of the primitive weights. Summing over unrestricted multisets gives

~~~math
     \ln F_I(t)-|I|\ln D_0(t)
        \le 2|I|\sum_{k\ge J}\widetilde A_k
                           \big(-\ln(1-(t/2)^k)\big)
        \ll_{c,J}|I|t^J .
~~~

The second line of (1) for repeated sites justifies the infinite product by monotone convergence.

Thus (7) holds for $J=6$ at every sufficiently small Salem log measure. It also holds for any prescribed fixed $J$ at the power $\alpha^{q(J)}$ above, replacing $g$ by $q(J)g$, since the sparse exclusion applies to integer coefficients of magnitude up to $J^2$. In particular this gives the [Gaussian tail argument](arbitrary-powers-throughout-the-subcritical-interval.md#gaussian-deviations-and-random-masks) on arbitrary masks of Salem powers for deviations $0<u\le(1-\delta)g/2$ with fixed $0<\delta<1$ and $|I|u^2\to\infty$, with no flattening hypothesis on the contracting projection.
