# Adding the surplus over independent subsets on disjoint power masks

For a nontorsion algebraic unit $`\alpha`$ and a finite set $`D`$ of nonnegative exponents write $`Y(D)`$ for the number of distinct subset sums of the powers indexed by $`D`$. Let $`B(D)`$ count the subsets of those powers that are linearly independent over $`\mathbb Q`$, including the empty subset. For disjoint nonempty masks $`D_1,\ldots,D_q`$ with union $`U`$,

~~~math
              Y(U)-B(U)\ \ge\ \sum_{a=1}^q\big(Y(D_a)-B(D_a)\big). \tag{1}
~~~

Thus all independent subsets meeting at least two masks contribute on top of the observed counts of the individual masks. This applies to all Salem units and to units without a neutral conjugate. The usual independent-subset lower bound $`Y(U)\ge B(U)`$ also follows directly by deletion and projection. [The independent-subset bound](../../research/lehmer-mahler-measure/bounded-binary-doubling-recovers-every-native-quinary-relation.md)

An immediate consequence using only pairwise independence is

~~~math
           Y(U)\ge 1+\sum_{a=1}^q(Y(D_a)-1)
                                 +\sum_{a\lt b}|D_a||D_b| .           \tag{2}
~~~

For $`q\ge2`$ disjoint translates of an $`m`$-site mask of support $`Y_0`$, this gives $`qY_0-q+1+\binom q2 m^2`$. Formula (1) counts mixed independent sets of every size in addition to these pairs. The neutral-conjugate doubling test also applies to pairs of equal-size masks whose individual supports differ substantially. [Directional width and local doubling](local-doubling-from-zonotope-containment-at-a-marked-unit.md)

## Chambers and the full supports of the blocks

We prove (1) for any list of nonzero real vectors $`v_i`$ such that vectors belonging to different blocks are never parallel. For the application use the rational coordinates of $`\alpha^i`$ in a basis of $`\mathbb Q(\alpha)`$. The real and rational ranks then agree. Real proportionality of two such coordinate vectors would imply rational proportionality, making a nonzero power of $`\alpha`$ a rational unit $`\pm1`$. Hence any two powers at different positions are independent.

For a binary word $`w`$ set $`Vw=\sum_i w_iv_i`$. Given real coefficients $`b_i`$, draw the affine hyperplanes $`v_i\cdot u=b_i`$ in the space dual to the span of the list. For a point $`u`$ outside these hyperplanes the function

~~~math
                         \sum_i b_i w_i-u\cdot Vw
~~~

has a unique minimizing binary word, read from the strict signs. Each chamber gives a different word, because an intersection of open half-spaces is convex. The resulting endpoints $`Vw`$ are distinct. Indeed if two of the words had the same endpoint, optimality at the first slope would give strictly smaller scalar cost $`\sum b_i w_i`$ for the first word, and optimality at the other slope would give the reverse strict inequality.

For generic offsets $`b_i`$ the number of chambers is exactly the number of independent subsets. Choose the offsets so that every dependent sublist gives an inconsistent system of hyperplane equations. This excludes only finitely many proper linear subspaces in offset space. Upon inserting a hyperplane, the number of extra chambers is the number of regions cut on that hyperplane by the previous ones. In fact a previous chamber splits precisely when its intersection with the new hyperplane is relatively open and nonempty there. The intersections on that hyperplane are generic for the restricted normals, omitting empty restrictions. An independent sublist in the restriction is exactly a previous sublist that stays independent on adding the inserted normal, by taking the quotient by its span. This proves the chamber count by induction, with the empty arrangement contributing one. The same argument works for every individual block, regardless of whether it spans the ambient space.

Choose vectors $`u_a`$ and initial offsets $`h_i=u_a\cdot v_i`$ for $`i\in D_a`$. Choose them generically so that $`u_a\cdot v_i\ne h_i`$ whenever $`i\notin D_a`$. At slope $`u_a`$ all digits outside $`D_a`$ are fixed and all those in $`D_a`$ are free. The minimizing endpoints thus form a translate $`S_a`$ of the full support of $`D_a`$. Perturb the $`h_i`$ to generic $`b_i`$, so slightly that in every fiber of $`V`$ a minimizer of the perturbed cost is still a minimizer of the initial cost. This can be done simultaneously because there are finitely many words and hence finitely many strict scalar-cost comparisons. Denote the set of full chamber endpoints of this perturbed arrangement by $`C`$. We have proved $`|C|=B(U)`$.

If $`y\in S_a`$, every word in its fiber with minimal initial cost is optimal at slope $`u_a`$ since the slope term takes the same value throughout the fiber. Its digits outside $`D_a`$ are therefore prescribed. In particular any fine chamber word giving $`y`$ has those prescribed digits, and its restriction to $`D_a`$ is a chamber word for the block subarrangement. It follows that $`|C\cap S_a|\le B(D_a)`$.

Finally, if $`y\in S_a\cap S_b`$ for two distinct blocks, any initially optimal word in its fiber minimizes at both slopes $`u_a,u_b`$. For each coordinate at least one of those two minimizations prescribes a strict choice because the blocks are disjoint. Any two strict prescriptions on the same coordinate must agree. At the midpoint slope all digits are therefore prescribed strictly, so that word is the unique minimizer there. The perturbation can be taken small enough to preserve every such strict midpoint choice, since the set of pairs of blocks is finite. It follows that $`y\in C`$. Consequently the sets $`S_a\setminus C`$ are pairwise disjoint. Counting these endpoints together with the $`B(U)`$ members of $`C`$ proves (1). The proof in fact only needs the vectors to be nonzero; the nonparallel condition supplies (2).

## Quantitative gain for long disjoint blocks

Let $`d=[\mathbb Q(\alpha):\mathbb Q]`$. Suppose $`D_a`$ contains $`b_a`$ mutually disjoint sets of $`d`$ powers that each form a rational basis. Put $`b=\sum_a b_a`$. Then

~~~math
         Y(U)\ge\sum_{a=1}^qY(D_a)+(1+b)^d-\sum_{a=1}^q(1+b_a)^d . \tag{3}
~~~

To verify the mixed-subset count in (3), order all $`b`$ bases. Prescribe a profile of nonnegative integers $`r_1,\ldots,r_b`$ summing to at most $`d`$. If an independent partial choice has size $`R`$ before the next basis, one may choose $`d-R`$ vectors from that basis independent in the quotient by the partial span. There are at least $`\binom{d-R}{r_i}`$ ways to continue. Multiplying gives the multinomial count of ways to assign $`r_i`$ out of $`d`$ distinct labels to each basis, leaving other labels unassigned. The labels count choices and make no assumption about compatible coordinates among the bases. Summing over profiles involving at least two different masks gives

~~~math
              (1+b)^d-1-\sum_a((1+b_a)^d-1)
~~~

as a lower bound for the number of mixed independent subsets. The profiles use only sites in the designated bases. Formula (3) now follows from (1).

For example take $`q\ge2`$ disjoint intervals of common length $`m\ge d`$. Write $`Y_m`$ for the support on any such interval and $`b_0=\lfloor m/d\rfloor`$. Each consecutive block of length $`d`$ is a basis, so (3) gives

~~~math
              Y(U)\ge qY_m+(1+qb_0)^d-q(1+b_0)^d.                \tag{4}
~~~

As $`d\to\infty`$ the additive gain above $`qY_m`$ is at least $`(1-o(1))(1+qb_0)^d`$ uniformly in $`q\ge2`$ and $`m\ge d`$. Indeed $`q((1+b_0)/(1+qb_0))^d\le2(2/3)^d`$ for $`d\ge2`$, as the left side decreases in $`b_0\ge1`$ and then in $`q\ge2`$. In particular an observed factor $`Y(U)\le(q+1)Y_m`$ forces $`Y_m\ge(1-2(2/3)^d)(1+qb_0)^d`$. Conversely if $`Y_m\le((1+qb_0)/c)^d`$ for fixed $`c>1`$, then $`Y(U)/Y_m\ge q+(1-o(1))c^d`$. The bound uses actual supports on the input intervals, including when these exceed their independent-subset counts.

## What transfers to a finite prime cycle

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Define $`Y_x(D)`$ by evaluating at $`x`$. If the binary word partitions at $`x`$ and at a nontorsion unit $`\alpha`$ agree on $`U\subseteq\{0,\ldots,n-1\}`$, then all the preceding inequalities apply to $`Y_x`$ using the rank at $`\alpha`$. Equality partitions on $`U`$ restrict to every smaller mask by filling the other digits with zeros.

One unconditional source of this hypothesis consists of inputs with an early width $`j\to\infty`$, $`j^2=o(n)`$, and $`Y_x(\{0,\ldots,j-1\})\le e^{j/4}`$. For every sufficiently large such input there is a marked polynomial $`P`$ of degree $`d<j`$, with $`P(x)=0\bmod p`$, whose roots give faithful binary partitions through width $`n`$. Thus (4) holds simultaneously for every admissible choice of intervals. The degree $`d`$ can itself be read in the prime field as the longest injective prefix up to $`j`$ for digits from zero to $`\lceil e^{3j}\rceil`$. [Early lifting theorem and the observable degree](reading-the-local-modular-forms-from-membership-in-prime-field-digit-boxes.md#faithfulness-of-the-cyclic-counts)

Another source, for masks of total size at most $`e^{24}`$, is the fixed-scale marked unit under $`g=(\ln Y_x(\{0,\ldots,n-1\}))/n\le1/55`$. A binary difference on the union has coefficient two-norm at most $`e^{12}`$, so every modular equality lifts, and the marked polynomial reduces at $`x`$ in the other direction. Its powers are pairwise independent. In particular a violation of (2) in these masks proves $`Y_x(\{0,\ldots,n-1\})>e^{n/55}`$ at every eligible prime. The estimates give mixed-mask growth and leave the uniform positive exponent for unrestricted inputs open. [Fixed-scale lift](ordinary-subset-growth-from-the-rate-on-one-arithmetic-progression.md#one-algebraic-unit-for-every-mask)
