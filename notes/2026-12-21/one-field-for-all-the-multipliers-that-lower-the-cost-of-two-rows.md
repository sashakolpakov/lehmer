# One field for all the multipliers that lower the cost of two rows

## A finite statistic at the full width

For a labelled list $`A=(a_i)`$ in the additive group of a prime field use its lattice of integer relations and a cost at threshold $v\ge u=\ln\sqrt2$,

~~~math
 \Lambda_A=\{n\in\mathbb Z^A:\sum n_i a_i=0\},\qquad
 C_v(A)=\min_{M\subseteq\Lambda_A}
       \big((|A|-\mathop{\mathrm{rank}} M)v+\ln\det M\big).
~~~

Here $M$ ranges over sublattices, $\det$ denotes Euclidean covolume in the span and $\det 0=1$. These are finite tests. A candidate as good as the zero lattice has covolume at most $`e^{v|A|}`$, bounding all its integral maximal minors and its index in its saturation. At $v=u$ the cost is within absolute factors of the log count of ordinary binary sums by the [comparison for any list](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md).

Take an $m$-bit prime $p$, a multiplier $y$ of order at least $m$ and the list $A=(1,y,\ldots,y^{m-1})$. Concatenation keeps all labels distinct even at equal field values. Define

~~~math
   K=C_v(A),\qquad \delta(a)=C_v(A,aA)-K,\qquad
   R=\{a\in\mathbb F_p^\times:\delta(a)\lt K\}.
~~~

We have $0\le\delta(a)\le K$. Assume only

~~~math
                            K\le c_0 m                                \tag{1}
~~~

for a sufficiently small absolute constant $`c_0>0`$. In particular at $v=u$ it suffices that $`\ln|B_m|\le c_0m/48`$ for the set $`B_m`$ of ordinary binary sums of $A$. There is no shorter prefix test.

**Theorem.** For all sufficiently large $m$ there is a nontorsion algebraic unit $\beta$ of degree $d\le 2K/v$, reducing to $y$, and a map $\ell:R\to F^\times$ into $F=\mathbb Q(\beta)$, such that

~~~math
 \boxed{\displaystyle
      H=\ln M(\beta)\le K/m,\qquad
      \ell(a)\bmod\mathfrak p=a,\qquad
               d h(\ell(a))\le 2\delta(a)\quad(a\in R).}               \tag{2}
~~~

Here $h$ is the absolute logarithmic Weil height and $\mathfrak p$ is a single prime of $F$ over the reduction $\beta\mapsto y$. The residue field may contain $`\mathbb F_p`$ properly. For any list of at most 64 members of $R$ with signs, we have

~~~math
       \prod_i a_i^{\epsilon_i}=1
       \quad\Longleftrightarrow\quad
       \prod_i\ell(a_i)^{\epsilon_i}=1,\qquad
                              \epsilon_i\in\{-1,1\}.                 \tag{3}
~~~

The bound in (2) charges only the increase in cost when adding the second row. In particular there is no additive error of order $d\ln m$. The [consequences for Abel averages](the-abel-bound-for-two-rows-without-a-prefix-condition.md) use this even when $d\ln m$ could exceed $\ln p$.

## Lattice facts and enlarging the width

Use the [largest-rank minimizers and their inclusions](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) and [submodularity on labelled lists](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#lattice-comparisons). Recall why the rules apply here. If $M$ minimizes, every orthogonal quotient of rank $i$ by a primitive sublattice has covolume at most $e^{iv}$, by comparison with its kernel. Every positive rank-$`i`$ sublattice in the projection of the relation lattice off a largest-rank minimizer has covolume strictly above $e^{iv}$, by lifting and adjoining it. Thus padding a minimizer by zeros into a larger list carries it into the largest-rank minimizer there. This uses primitivity in the relation lattice. It also applies after rescaling an entire list by a nonzero field element. If the cost is below $\ln p$, each minimizer is saturated in the coordinate lattice since any nontrivial saturation index would be divisible by $p$.

Costs increase weakly under inclusion by intersecting a minimizer with a coordinate hyperplane. They are submodular by taking the intersection and sum of two padded lattices, using the determinant inequality from orthogonal projection. In particular the extra cost of adjoining a list decreases as the conditioning list grows.

Write $`A_w=(1,y,\ldots,y^{w-1})`$, and use $`K_w,\delta_w`$ for the costs at width $w$. For $m\le w\le 2m$,

~~~math
             K_w\le 2K,\qquad \delta_w(a)\le2\delta(a).              \tag{4}
~~~

Indeed cover each row by its first and last $m$ sites. Given the full first row, adding each block of the second costs at most $\delta(a)$, since the matching block of the first is already present. Overlaps can only decrease this upper bound.

For every $a\in R$ the two-row minimizing lattice at width $m$ contains a relation $(b,c)$ with
$b(y)+a c(y)=0$ and $c(y)\ne0$. Otherwise it lies in $`\Lambda_A\oplus\Lambda_A`$, whose least cost is $2K$. For the latter fact, take the first projection and the kernel of the projection on any sublattice. Their ranks add, and the product of their determinants is at most its determinant. Padding preserves this particular mixed relation at every larger width.

## Choosing a width for each multiplier

Fix $a\in R$. We can find $w\in[m,2m)$ where the codimensions of the single and the joint largest-rank minimizing lattices both stay constant from $w$ to $w+1$. The width can depend on $a$.

Indeed throughout $[m,2m]$ the costs are at most $2K$ and $4K$ respectively and below $\ln p$. Their codimensions are at most $2K/v$ and $4K/v$. In particular the single minimizing span is nonzero, and contains a vector using the last position. Otherwise shifting the whole minimizing lattice forward would give another minimizer at that width, contradicting uniqueness by iteration of the shift. Both row copies lie in the joint minimizer. Passing to the next width, padding and shifting therefore add at least one dimension in the single case and at least two in the joint case, by the new last positions. Both codimensions are nonincreasing. There are at most $`6K/v<m`$ strict decreases in total. Taking the first available $w$ gives $w-m\le 6K/v$.

At this pair of widths the single minimizing lattices consist of all fitting integral multiples of the same primitive polynomial $G$ with nonzero constant term, by the [consecutive-width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Indeed the shifted span together with the original one increases dimension by just one, and saturation gives all the integral multiples. Write $r=\deg G\le2K/v$. We have $G(y)=0$ and

~~~math
                   (w-r)\ln M(G)\le \ln\det M_w\le 2K ,
~~~

where $`M_w`$ is the single minimizer. This follows by Jensen and Parseval on orthogonalized shifts, keeping the leading coefficient. Hence $`M(G)<2`$ and $G$ can be taken monic with unit constant term.

Project the two joint minimizing spans over $\mathbb Q$, at $w$ and $w+1$, to $(\mathbb Q[X]/G)^2$ by reducing both rows. They contain the full kernels of these projections. Their images are nested and have equal dimension by the codimension equality. The common image is invariant under $X$ by inclusion of the shifted first span in the second. Thus the quotient $V$ by this image is a module with invertible operator $T$ given by $X$, generated by the two coordinate images $`u_1,u_2`$. Its dimension is at most $`4K/v<w`$. By saturation the joint minimizing lattice at $w$ consists of all integral pairs of degree below $w$ satisfying

~~~math
                        b(T)u_1+c(T)u_2=0.                            \tag{5}
~~~

Let $g\mid f$ be the monic invariant factors of $V$, allowing $g=1$. They are integral since $f\mid G$. The relation $(f,0)$ shows that $f(y)=0$. Every pair in (5) is divisible in each row by $g$, since the generators give a basis modulo $g(T)V$. By the mixed relation retained from width $m$, $g(y)\ne0$.

## A common factor for all the widths

Write $`V_t(F)`$ for the log covolume of all integral multiples of $F$ fitting in width $t$. By the [determinant lemma (1)](the-determinant-of-a-pair-of-cyclic-modules.md#the-height-left-after-subtracting-two-single-determinants),

~~~math
        V_m(f)\le V_w(f)\le \ln\det M_w^{(2)}\le 4K,                  \tag{6}
~~~

where $`M_w^{(2)}`$ is the joint minimizer. The first inequality holds because the additional shifts have Gram–Schmidt lengths at least one by their leading coefficients.

For each such $f$ consider the vector of multiplicities of its irreducible factors $P$ over $\mathbb Q$ with $P(y)=0\bmod p$, inserting zeros for absent factors. **All these vectors are totally ordered coordinatewise.** To prove this, take two polynomials $`f_1,f_2`$ from the construction and write $`f_1=DU,\ f_2=DW`$ with $D$ their monic gcd. If the vectors are incomparable, $U(y)=W(y)=0$ modulo $p$.

Let $`L_i`$ be the lattice of fitting multiples of $`f_i`$ at width $m$. The sum $`L_1+L_2`$ has full rank in the fitting multiples of $D$. Indeed their intersection consists of the fitting multiples of the lcm, whose degree is at most $`4K/v<m`$. On dividing by $D$ the sum lies in the kernel of evaluation at $y$ in width $m-\deg D$, a lattice of index $p$. Here division preserves the index in the respective ambient lattices by monic division, even if $D(y)=0$. We obtain

~~~math
             p\le\det(L_1+L_2)\le\det L_1\det L_2
                          \le e^{8K}\lt p .
~~~

The first inequality also uses that the fitting multiples of $D$ have covolume at least one. This proves the ordering without any squarefreeness condition modulo $p$.

The family is nonempty. In fact $1\in R$, since adjoining an identical row permits the lattice generated by the relations $`(e_i,-e_i)`$ and the first-row minimizer. Its log determinant is $`\ln\det M_m+\tfrac12 k\ln2`$ for $`k=\mathop{\mathrm{codim}} M_m`$, by projecting the latter lattice off these differences and scaling lengths by $1/\sqrt2$. Thus $`\delta(1)\le ku<K`$. For the strict inequality $`M_m`$ is nonzero and has determinant greater than one, since a nonzero integral lattice of determinant one would contain a coordinate vector.

Choose a positive coordinate of the least multiplicity vector. Its polynomial $P$ divides every $f$ and hence every associated $G$, and $P(y)=0$. Take $\beta$ a root of $P$. The map on $\mathbb Z[\beta]$ taking $\beta$ to $y$ extends to reduction at a prime $\mathfrak p$ of the ring of integers by lying over. We use just the induced map into the residue field.

## The height of a multiplier

The single minimizer at $m$ vanishes at $\beta$ by padding to $w$ and divisibility by $G$. All relations at $\beta$ reduce to relations at $y$, so the cost at $\beta$ equals $K$. Jensen on an echelon basis of any rank-$`j`$ lattice of relations at $\beta$ gives log determinant at least $jH$, as in [estimate (9)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#all-masked-strides-from-one-unit). Thus $K\ge m\min(v,H)$ and $H\le K/m$.

This unit is nontorsion. If its order were $r$, then $r\ge m$ by reduction. The [finite bound for high-order roots of unity](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md) on the first $\lfloor\epsilon m\rfloor$ powers, with $\epsilon>0$ a sufficiently small absolute constant, would give log support at least $c m$ there for some absolute $c>0$. The full log support at $\beta$ is at most $2K$ by the cost comparison at $u\le v$. Choose $`c_0<c/2`$.

For every $a\in R$ we have $P\mid f$ and $P\nmid g$. The quotient $V/P(T)V$ is one-dimensional over $F$. The two generator images there are both nonzero. They generate it, and the retained mixed relation has both coefficients nonzero modulo $P$, since their evaluations at $y$ are nonzero. The ratio of the second generator to the first is therefore

~~~math
                     \ell(a)=-b(\beta)/c(\beta).
~~~

In particular $\ell(a)$ is a unit locally at $\mathfrak p$ and reduces to $a$. Using the [height term in the determinant lemma](the-determinant-of-a-pair-of-cyclic-modules.md#one-integer-polynomial) gives

~~~math
 \begin{aligned}
     d h(\ell(a))
        &\le\ln\det M_w^{(2)}-V_w(f)-V_w(g)
        \\ &\le C_v(A_w,aA_w)-(\deg f\cdot v+V_w(f))
        \\ &\le C_v(A_w,aA_w)-K_w\le 2\delta(a).
 \end{aligned}
~~~

The second line uses $\dim V=\deg f+\deg g$. In the third, the fitting multiples of $f$ are admissible for the single row since $f(y)=0$. This proves (2).

A second bound will be useful when the cost at width $m$ is sublinear. As the common width of the two rows increases, the joint cost has nonincreasing increments. This follows from submodularity on overlapping translated intervals of pairs of sites, since translation scales both rows by $y$. Thus the joint cost increases by at most $2K(w-m)/m$ from $m$ to $w$. The single cost does not decrease. Consequently the same lift also satisfies

~~~math
                  d h(\ell(a))\le \delta(a)+12 K^2/(vm) .           \tag{7}
~~~

For (3) write $z$ for the signed product of the lifts. If it reduces to one but differs from one, then $z-1$ has a zero at a prime of norm at least $p$. By the product formula and the height triangle inequality,

~~~math
             \ln p\le d h(z-1)\le d\ln2+128K<\ln p .
~~~

Here $d\le2K/v$ and we may take $`c_0<10^{-4}`$ throughout. This proves (3), the reverse implication following by reduction. The same comparison shows uniqueness of a lift in $F$ at this prime with $d h\le 2K$ and the prescribed nonzero residue.
