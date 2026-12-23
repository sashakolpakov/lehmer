# Directional counts without restrictions on the primes

## Two estimates for an arbitrary prime list

As in the [directional count for simultaneous powers](a-directional-count-for-simultaneous-power-maps.md#counting-overlaps-of-conjugates), let $F$ be monic integral of degree $D$ and unit constant term, with no root of unity. Multiplicities are allowed. Let $h>0$ be a lower bound for the positive log Mahler measures of algebraic units of degree at most $D$. Write $`H_F=\ln M(F)`$ and $`M=H_F/h`$.

Let $\mathcal Q$ be **any** finite set of primes. For $I\subseteq\mathcal Q$ first delete the irreducible factors of $F$ which are full substitutions $`R_0(T^q)`$ for at least one $q\in I$. On the remaining roots take $s(I)$ to be the largest number of distinct roots with the same $`k`$th power for $`k=\prod_{q\in I}q`$. Use zero for an empty list of roots and write $s(q),s(q,r)$ for singletons and pairs.

**Lemma.** The following statements hold even when some $q$ divide $r-1$.

**Weighted fibers.** If all primes in $\mathcal Q$ exceed $p\ge2$, with $`L=\sum_{q\in\mathcal Q}1/q`$, then

~~~math
  \boxed{\displaystyle
     \sum_q\frac{s(q)}q+\sum_{q\lt r}\frac{s(q,r)}{qr}
             \ll (1+L+M/p)^2 .}                                      \tag{1}
~~~

**Product powers.** If all primes exceed $M$ and no factor of $F$ is a full substitution at any of them, we can discard at most $`M^2`$ primes and partition the rest into at most $1+\lfloor M\rfloor$ classes. In each class, powering by the product of its primes is injective on the distinct roots of $F$.

The first estimate controls the Fourier projections of polynomials whose height budget can grow with $p$. The second works for a fixed height budget.

## Galois action and the translation coordinates

Put $`N=\prod_{q\in\mathcal Q}q`$. Group the irreducible factors by the conjugacy class of the $`N`$th power of a root. For each group choose one representative $y$. Above $y$, label its $`N`$th roots by $`\prod_q\mathbb F_q`$ as in the [affine action on the labels](a-directional-count-for-simultaneous-power-maps.md#passing-to-sets-of-bounded-size). Two labels give the same $`k`$th power precisely when they agree outside $I$. Any fiber of interest can be conjugated into one of these groups above its representative.

The Galois image over $\mathbb Q(y)$ is a subgroup of $`\prod_q{\rm AGL}_1(\mathbb F_q)`$. Its pure translations form the full product of the additive groups on a set $U$ of coordinates, by coprimality. Every factor of this group of roots is a full substitution at all $q\in U$. In fact it contains all rotations of any of its roots by $`q`$th roots of unity, which forces divisibility of all its exponents by $q$. Thus for a tested $I$ meeting $U$ there is no contribution. For $I$ disjoint from $U$, the $U$ coordinates are fixed within a fiber and we can omit them.

The image on the remaining coordinates is abelian because it factors through the group of linear parts. On each coordinate it either acts by all translations or has a fixed point. Indeed if the image contains a nonidentity translation, every commuting affine map is a translation. Otherwise a map with multiplier different from one has a unique fixed point, fixed by the whole image. The trivial group also has a fixed point.

Write $T$ for the first set of coordinates and $V$ for the second, placing the fixed points at zero. All these sets may depend on $y$. Put

~~~math
                  B=\prod_{q\in T}\mathbb F_q .
~~~

The action translates onto all of $B$, since it surjects onto each additive coordinate of distinct prime order. On $V$ it acts by coordinatewise multiplication. Write $`\Gamma_y`$ for the set of $V$ labels of roots of $F$ above $y$ with $T$ label zero, ignoring $U$. The other $T$ slices are coordinatewise scalings of this one. Then

~~~math
                          \sum_y|\Gamma_y|\le M .                     \tag{2}
~~~

For the proof choose an $`N`$th root $\gamma$ of $y$ having all $V$ labels zero, whether or not it occurs in $F$. Its orbit over $\mathbb Q(y)$ has size $`\prod_{q\in U}q\cdot |B|`$, which divides the size of every orbit above $y$. An irreducible $R$ in the group gives one such orbit. The number of points it contributes to $`\Gamma_y`$ is $\deg R/\deg\gamma$. All $`N`$th roots have the same positive absolute logarithmic height, so this ratio equals $`H_R/H_\gamma`$, where $`H_\gamma`$ refers to its minimal polynomial. Since $\deg\gamma\le\deg R$, we have $`H_\gamma\ge h`$. Sum over the distinct factors.

## Quotients on a fixed set of nonzero coordinates

Partition $`\Gamma_y`$ by the set $S\subseteq V$ of nonzero coordinates. For every $S\subseteq V$, including $S=\varnothing$, put $`G_S=\prod_{r\in S}\mathbb F_r^\times`$. Let $`K_S\le G_S`$ be the group of scalings on $S$ arising from Galois elements with zero translation in $B$. For each nonempty part $`\Gamma_{y,S}`$, the set is a union of $`K_S`$ cosets and $`|K_S|\le|\Gamma_{y,S}|`$. Write $`\Delta_S`$ for its image in $`G_S/K_S`$.

There is a homomorphism

~~~math
                    \rho_S:B\longrightarrow G_S/K_S                  \tag{3}
~~~

given by taking the scaling class of any element translating by $t\in B$. In the slice at $t$, the set of classes is $`\rho_S(t)\Delta_S`$, with every coset taken in full. Each member of $`\Delta_S`$ corresponds to one irreducible factor above $y$ with this support, since the orbits within the zero slice are exactly $`K_S`$ cosets after omitting $U$.

For $q\in T$, if the restriction of $`\rho_S`$ to the $q$ coordinate is trivial, every such factor is a full substitution at $q$. Indeed the $q$ label can be translated arbitrarily with all other labels unchanged, using $`K_S`$ to undo the scaling and then correcting the omitted $U$ labels. The nontrivial images of the different coordinates are independent subgroups of orders $q$, by coprimality.

We also use this description after one coordinate $r\in V$ is omitted. For each remaining support $`S'\subseteq V\setminus\{r\}`$, take the projection of all points in $`\Gamma_y`$ having this remaining support. These again form a union of $`K_{S'}`$ cosets, with the same translation rule (3). This follows directly from the action, whether or not $r$ was originally zero.

## Counting fibers of the same type

We recall a counting fact for a finite set of $m$ points in a product of coordinate spaces. Let $`1+a_i`$ be the largest fiber size on forgetting coordinate $i$. Then $`\sum_i a_i\le m-1`$. Embed each coordinate alphabet as standard basis vectors in a separate real vector space. Differences from one point in a maximizing fiber are independent within that coordinate, and different coordinates give independent spaces. All these differences lie in dimension at most $m-1$. On forgetting two coordinates $i,j$, the maximum is at most $`1+a_i+a_j+c_{ij}`$, where $`c_{ij}`$ counts pairs differing in exactly these two coordinates. This follows by comparing each point to one point of the fiber. In particular $`\sum_{i\lt j}c_{ij}\le m^2/2`$.

For $V$ coordinates the count applies on $`\Gamma_y`$, since the $T$ labels are fixed and the scalings to other slices preserve all these fiber sizes. For $T$ coordinates the count applies on the sets $`\Delta_S`$. Indeed after the full substitutions are removed, the varying directions have independent order-$`q`$ images under (3). For fixed $V$ labels and all other $T$ labels fixed, the possible varying labels inject into the corresponding coset of the subgroup generated by these directions, intersected with $`\Delta_S`$. To use the counting fact, split the ambient quotient into cosets of the product of **all** nontrivial coordinate images and choose an origin in each.

The sizes of the sets for the $V$ count sum to at most $M$, and the same holds for the $T$ count. Thus the singleton contribution to (1) is at most $L+2M/p$ by summing the excesses $`a_i`$ over sets. Taking the maxima of the same-type pair bounds over groups likewise costs

~~~math
                    O\big(L^2+LM/p+M^2/p^2\big).
~~~

For later use write $`v_r`$ for one plus the sum of the $V$ excesses at $r$, with zero excess for groups in which $r\notin V$. Thus $`\sum_r(v_r-1)\le M`$.

## A translation and a scaling coordinate

Now fix $r$ and consider fibers in groups with $q\in T$, $r\in V$. In such a fiber the nonzero support $S'$ outside $r$ is fixed. At each value of the $q$ label there are at most $`v_r`$ choices of the $r$ label.

If the $q$ image under $`\rho_{S'}`$ is nontrivial, the number of possible $q$ labels is bounded by the one-coordinate count on the projected coset set described after (3). Thus we have a bound

~~~math
                         v_r(1+a_{q,r}),\qquad
                         \sum_q a_{q,r}\le M
~~~

for the maximum of these fibers at each pair. Indeed for this fixed $r$ all projected sets have total size at most $M$, and the nontrivial directions are independent in each quotient. The reciprocal-weighted sum of these bounds is at most $`(L+M/p)^2`$.

Suppose instead that the $q$ image becomes trivial on dropping $r$. A surviving root must have $r$ nonzero, since otherwise its factor would be a full substitution at $q$. For its actual support $`S=S'\cup\{r\}`$ the $q$ image under $`\rho_S`$ is nontrivial, but projects to the identity modulo $`K_{S'}`$. Therefore this order-$`q`$ subgroup has a generator represented by a vector supported only at $r$, meaning identity in all other coordinates. Indeed a scaling with trivial projection can be corrected by an element of $`K_S`$ since $`K_{S'}`$ is its projection. In particular $q\mid r-1$.

Call $(q,r)$ exceptional if such a generator exists for any group and support. For each fixed $q$ there are at most $M$ exceptional targets $r$. To see this, in one support choose a fixed generator of the $q$ image. If this generator has representatives on each of $k\ge1$ separate coordinates, divide the last $k-1$ representatives by the first. The resulting vectors belong to $`K_S`$ and generate a subgroup of size at least $`q^{k-1}`$, by projection to the last $k-1$ coordinates where each respective representative has order divisible by $q$. Thus $`k\le |K_S|\le |\Gamma_{y,S}|`$. Different generators give the same possible coordinates by taking powers. Now sum over the supports and groups.

For an exceptional pair use the bound $`qv_r`$. Write $`t_r`$ for the number of exceptional sources of $r$. The total weighted cost is bounded by

~~~math
           \sum_r \frac{t_r v_r}{r}
               =\sum_r\frac{t_r}{r}+\sum_r\frac{t_r(v_r-1)}{r}.
~~~

The second sum is at most $M/p$, since $`r\ge p^{t_r}`$ and $p\ge2$ give $`t_r/r\le1/p`$. For the first sum the case $`t_r=1`$ costs at most $L$. When $`t_r\ge2`$, any one source $q$ gives $`r\ge q p^{t_r-1}`$ because the product of the sources divides $r-1$. Thus $`t_r/r\le2/(p q)`$. Charging one source per such $r$, with at most $M$ targets per source, costs at most $2ML/p$. This proves (1).

## Injectivity for a bounded height budget

Now suppose every prime exceeds $M$ and there are no full substitutions. All $U$ are empty. For each $y$ we can write the entire set of root labels above $y$ in the form

~~~math
                  (t,\chi(t)x),\qquad t\in B,\quad x\in\Gamma_y,       \tag{4}
~~~

where $\chi$ is a homomorphism to the group of coordinatewise scalings on all $V$ coordinates used by at least one point. In fact retain just the action on these coordinates and on $B$. Its kernel over the translation group embeds into $`\prod_S K_S`$ over the supports present. Each $`|K_S|\le M`$, so the kernel has order coprime to $`|B|`$. The acting group is abelian, hence its subgroup of elements of orders supported on the primes in $T$ maps isomorphically onto $B$. Taking the scalings of this subgroup gives $\chi$.

We first discard primes so that labels with different base points $`x,x'\in\Gamma_y`$ cannot become equal after a product power of any remaining primes. For each pair discard one coordinate $r\in V$ at which they differ. If both values there are nonzero and the order of their ratio has a prime divisor $q\in T$, discard one such $q$ too. Indeed equality after powering requires agreement on every discarded coordinate. If one value is zero the two scaled values at $r$ still differ. Otherwise the ratio is nonidentity and cannot equal the scaling from a translation difference supported only on retained primes. Its order either has a discarded prime divisor or has no prime divisor from $T$. Over all groups this costs at most $`M^2`$ primes by (2).

For each $q\in T$ and each support present, the restriction of $\chi$ from the $q$ coordinate to that support is nontrivial by (3) and the absence of full substitutions. Choose one coordinate $r$ of that support on which it acts nontrivially, and draw an arrow $q\to r$. Necessarily $q\mid r-1$, so $q\lt r$. There are at most $\lfloor M\rfloor$ outgoing arrows at each prime over all groups and supports, by (2). Color the remaining primes in decreasing order, with different colors at the ends of each arrow. At most $1+\lfloor M\rfloor$ colors suffice.

For two labels with the same base point in (4) to collide under a color's product power, their translation difference must be supported on that color. If its $q$ component is nonzero, the witness $r$ for this point's support is outside that color. At $r$ the nonidentity scaling of order $q$ cannot be canceled by scalings of other prime orders. Hence the labels differ there, which rules out the collision. This proves the injectivity assertion.
