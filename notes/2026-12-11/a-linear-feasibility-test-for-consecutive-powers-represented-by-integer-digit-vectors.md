# A linear feasibility test for consecutive powers represented by integer digit vectors

Let $`v_0,\ldots,v_{n-1}\in\mathbb Z^r`$ be digit vectors. A list $`c,cy,\ldots,cy^{n-1}`$ in $`\mathbb F_p^\times`$ represents their ordinary subset sums faithfully if two subsets have the same vector sum exactly when they have the same prime-field sum. Let $`A=[v_0,\ldots,v_{n-2}]`$ and $`B=[v_1,\ldots,v_{n-1}]`$. The same coefficient vector selects subsets in the two lists whose readings differ by the factor $`y`$.

## Rounding one fractional representation

Assume $`A`$ is totally unimodular, meaning that every square minor is zero or has absolute value one. Suppose the following conditions hold for one real vector $`x`$:

```math
 0\le x\le1,\qquad Ax=w\in\mathbb Z^r\setminus\{0\},\qquad
                      \|(B-A)x\|_\infty<1.                              \tag{1}
```

Then faithfulness forces $`y=1`$. In particular, (1) tests an arbitrary ordering and uses just its prefix and the change in each column when shifted. There is no bound on the order or on the sizes of the putative prime residues in this assertion.

Indeed the vertices of the nonempty bounded polytope $`\{u:Au=w,\ 0\le u\le1\}`$ are binary. At a vertex one can select a nonsingular system of tight equations from rows of $`A`$ and coordinate bounds. Expanding its determinant on unit rows gives a nonzero minor of $`A`$ up to sign, or a unit determinant outright. Cramer's rule gives the claimed integrality. Thus $`x`$ is a convex combination of binary words with the same vector endpoint $`w`$. They all have the same prime reading $`z\ne0`$, since the empty word has vector endpoint zero. Shifting those words multiplies their readings by $`y`$. Their shifted vector endpoints are consequently identical, so $`Bx`$ is that common integer vector. Condition (1) now gives $`Bx=w`$, whence $`yz=z`$.

If a single strictly positive linear functional $`\ell`$ takes the same value on every column, one can replace the last constraint in (1) by the one-sided constraint $`Bx<w+\mathbf1`$ coordinatewise. Indeed $`Bx`$ is integer, $`Bx\le w`$, and $`\ell(Bx)=\ell(Ax)`$. More generally the proof only uses integrality of the one fiber at $`w`$.

## A constraint on unions of intervals

Suppose every column is a zero-one vector. Let $`I`$ be a nonempty mask of prefix indices with nonzero vector sum, consisting of $`s`$ runs of consecutive indices. Then, for a faithful representation with $`y\ne1`$, the greatest common divisor of the entries of $`\sum_{i\in I}v_i`$ is at most $`s`$. In particular every nonzero interval sum in the prefix is primitive. Reversing the full list gives the same assertion for the suffix when that matrix is totally unimodular.

To see this, if a common divisor $`q>s`$ existed, take $`x=\mathbf1_I/q`$. Each run $`[a,b]`$ contributes $`(v_{b+1}-v_a)/q`$ to $`(B-A)x`$. Every coordinate of the sum therefore has absolute value at most $`s/q<1`$, giving (1).

There is also a convex version. Put $`s_j=\sum_{i=0}^{j-1}v_i`$ for $`0\le j<n`$ and $`P=\mathop{\mathrm{conv}}\{s_0,\ldots,s_{n-1}\}`$. For every $`0<t<1`$,

```math
                   (tP)\cap\mathbb Z^r=\{0\}.                             \tag{2}
```

In fact a point in $`tP`$ is a nonnegative linear combination of these prefix sums with the coefficients totaling $`t`$. It equals $`Ax`$ for the same combination of their indicator words, and $`(B-A)x`$ is the combination of $`v_j-v_0`$ for the nonempty prefixes. Every coordinate has absolute value at most $`t`$. Any nonzero lattice point would satisfy (1). The same argument works with interval sums of arbitrarily placed individual intervals in the prefix in place of prefix sums, because the difference for each interval still equals one end column minus one start column. Thus (2) holds even for the larger convex hull of **all** interval sums and zero. These claims apply inside every contiguous slice of the list.

## The cumulative sums form a lattice packing

Assume now that the **full** zero-one matrix $`V=[v_0,\ldots,v_{n-1}]`$ is totally unimodular. Keep $`P=\mathop{\mathrm{conv}}\{s_0,\ldots,s_{n-1}\}`$ for the cumulative prefix sums. Then

```math
         t(P-P)\cap\mathbb Z^r=\{0\}\qquad(0\lt t<1).                       \tag{7}
```

In particular, the lattice translates of $`P`$ have disjoint relative interiors in its span. Its volume, measured in units of a fundamental lattice cell in that span, is at most one.

To handle signed words we first construct two linear maps. Every integral column relation of a totally unimodular matrix is generated integrally by relations with coefficients in $`\{-1,0,1\}`$. Choose a maximal nonsingular minor, of determinant $`\pm1`$, from independent basis columns and rows. Cramer's rule expresses each other column in the basis with coefficients in $`\{-1,0,1\}`$. Subtract the resulting relations to eliminate each nonbasis entry of any integral relation. The same proof generates the real kernel over the reals. Hence faithfulness on the full list defines a homomorphism $`f`$ from its integer column lattice to $`\mathbb F_p`$ with $`f(v_i)=cy^i`$. Applying the kernel assertion to the prefix also gives a real linear map $`T`$ on its span with $`T(Au)=Bu`$. Indeed each signed basis relation equates two binary prefix readings, and their shifts still have equal readings. Thus $`T`$ takes the integer prefix lattice into the full integer column lattice and $`f(Tw)=y f(w)`$ there.

Every difference $`s_j-s_i`$ is a signed sum over one interval. The difference body $`P-P`$ is the convex hull of these differences. If $`w\in t(P-P)\cap\mathbb Z^r`$, write $`w=Ax`$ using a nonnegative combination of signed interval words whose coefficients total $`t`$. We have $`x\in[-1,1]^{n-1}`$, and from the end columns of each interval we get $`\|(B-A)x\|_\infty\le t<1`$. The prefix fiber with bounds $`-1\le u\le1`$ and $`Au=w`$ has an integral vertex $`u`$ by the same minor argument as before. Thus $`Tw=Bu`$ is integral and $`Tw-w=(B-A)x`$ forces $`Tw=w`$. Since $`y\ne1`$, this implies $`f(w)=0`$. The positive and negative parts of the ternary word $`u`$ are disjoint binary words of equal prime reading. Faithfulness makes their vector sums equal, giving $`w=0`$. This step explains why the full matrix was assumed totally unimodular for (7).

The relative interior of $`P-P`$ is the union of its dilates by factors less than one, since zero lies in its relative interior. Thus differences of points in the relative interior of $`P`$ contain no nonzero vector of the lattice $`\mathop{\mathrm{span}}_{\mathbb R}(P)\cap\mathbb Z^r`$. Projection into a fundamental cell is injective there up to its boundary, which gives the volume bound. More concretely, two masks whose total number of runs is less than $`q`$ have congruent vector sums modulo $`q`$ only when those sums are actually equal. Their difference divided by $`q`$ belongs to $`t(P-P)`$ with $`t<1`$. All masks here are on the prefix.

## Disjoint words and an explicit graph cut

For an arbitrary totally unimodular list $`U`$ and integer $`q\ge1`$, the vectors that have $`q`$ pairwise disjoint binary representations on $`U`$ are exactly

```math
           \{w\in\mathbb Z^r:qw\in U[0,1]^m\},
           \qquad m=\text{number of columns of }U.                        \tag{3}
```

Adding the $`q`$ representations proves necessity. For sufficiency, first round a point mapping to $`qw`$ to a binary word using vertex integrality as above. Its support has total vector $`qw`$. On that support, the constant choice $`1/q`$ maps to $`w`$. Round again and remove the resulting word. The remaining support has total $`(q-1)w`$, so induction gives all $`q`$ disjoint words.

For nonnegative columns of equal positive weighted size, let $`D=\sum_i v_i`$ and $`w=\lfloor D/q\rfloor\ne0`$, with floor taken coordinatewise. A faithful list with $`y\ne1`$ must fail the fractional feasibility test

```math
                     Au=qw,\qquad 0\le u\le1.                             \tag{4}
```

Indeed $`x=u/q`$ has $`Ax=w`$ and $`Bx\le D/q<w+\mathbf1`$, so the one-sided version of (1) applies. Without total unimodularity the same exclusion holds if $`q`$ disjoint actual words for $`w`$ avoid the last position. Their translates have equal endpoints bounded above by $`w`$ and of the same weighted size. This also explains the role of disjointness.

For a bipartite graph, take the unsigned vertex incidence vector of each edge. These columns are totally unimodular. Changing signs on one part turns them into oriented incidence columns. In any square submatrix, expand on a column with at most one nonzero entry, or observe that all its column sums are zero if each column has two nonzero entries. Induction proves the minor bound. The coordinate sum is two for every column. Write $`L,R`$ for the parts, $`H`$ for the graph with its last edge removed, and $`w(X)=\sum_{v\in X}w_v`$. If $`w(L)=w(R)`$, failure of (4) gives specific sets $`X\subseteq L`$ and $`Y\subseteq R`$ satisfying

```math
                 e_H(X,R\setminus Y)\lt q\bigl(w(X)-w(Y)\bigr).             \tag{5}
```

To verify the equivalence, attach a source to each left vertex with capacity $`qw_v`$ and each right vertex to a sink with capacity $`qw_v`$. Give each graph edge capacity one, directed from left to right. A flow of value $`qw(L)`$ is exactly a solution to (4). The cut whose source side contains the source and $`X\cup Y`$ has capacity $`qw(L\setminus X)+e_H(X,R\setminus Y)+qw(Y)`$. The max-flow min-cut theorem gives (5). Thus every nonzero balanced choice of these rounded degree demands forces an explicit cut for each end deletion of a faithful ordered graph.

## Irregular degree profiles and deletions

Suppose a nonnegative totally unimodular list of equal positive weighted column size has total $`D=d w`$ for some nonzero integer vector $`w`$, and let $`M=\max_j w_j`$. Delete any $`t`$ columns, then put the remaining columns in any order. If

```math
                             (t+1)(M+1)\lt d,                               \tag{6}
```

the remaining ordinary subset sums have no faithful power representation with $`y\ne1`$.

By (3) the full list can be partitioned into $`d`$ words with common endpoint $`w`$. This can also be done directly by successively rounding the uniform fractional choice on the remaining columns. Discard every class containing a deleted column or the final position, leaving at least $`q=d-t-1`$ whole classes. Their shifts have one common integer endpoint $`w'`$. For every coordinate $`j`$, condition (6) gives $`(t+1)(w_j+1)<d`$, or equivalently $`d w_j<q(w_j+1)`$. Disjointness therefore gives $`q w'_j\le d w_j<q(w_j+1)`$. The equal weighted sizes force $`w'=w`$ as before.

For example, $`K_{4,8}`$ has four vertices of degree eight and eight vertices of degree four. One can take $`d=4`$ and $`w`$ equal to two and one on the respective parts. The two parts have different sizes, so there is no spanning perfect matching, yet (6) still excludes every edge order. For $`K_{7,14}`$, the same argument allows one arbitrary edge deletion. For a regular bipartite graph it gives $`t+1<d/2`$, including every undeleted graph of degree at least three.

These tests exclude specific compact models for progression-free subset sums. The outstanding step for the finite-field Lehmer criterion is to control every geometric list in a single fixed positive rate band. No implication from slow growth alone to the existence of a totally unimodular digit model is used here. [Progression criterion and bound for general lists](https://github.com/1337isnot1337/solved-conjectures/pull/1334)
