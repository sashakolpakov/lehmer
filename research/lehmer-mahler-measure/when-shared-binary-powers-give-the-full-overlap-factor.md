# How much do shared binary powers reduce the product count?

Let $`S_j(\alpha)`$ be the binary subset sums of the first $`j`$ nonnegative powers of a nonzero field element, and put $`s_j=|S_j(\alpha)|`$. For any $`a,b\ge k\ge1`$, the windows of lengths $`a`$ and $`b`$ inside the combined window of length $`a+b-k`$ share $`k`$ positions. We prove

```math
 2^k s_{a+b-k}\le s_a s_b
```

when the full vector configuration is unimodular and the shared positions are linearly independent. For arbitrary linearly independent shared positions in characteristic zero, we obtain a finite correction depending only on the observed growth of either outer block on adjoining the shared positions. In particular the full factor holds up to a relative error tending to zero whenever $`(3/2)^k k h\to0`$ in the entropy-rate bound below. The unrestricted exact inequality for independent shared powers remains open here.

## Counting independent extensions of the shared positions

Write $`\Sigma(L)`$ for the binary sums of a finite labelled list $`L`$ in a lattice $`\Lambda`$. A list is unimodular if every linearly independent sublist is an integral basis of the lattice in its real span. Let $`I(L)`$ count the independent subsets of positions, including the empty set.

For a unimodular list, $`|\Sigma(L)|=I(L)`$. Here is a short proof of this case of the lattice-zonotope counting formula. Each lattice point of $`Z(L)=\sum_{v\in L}[0,v]`$ has a binary representation. Take a vertex of the polytope of coefficients in $`[0,1]`$ giving that point. The columns indexed by its strictly fractional coordinates must be linearly independent, since a dependence gives a two-sided perturbation. After subtracting the columns with coefficient one, the remaining point lies in their lattice span, where its unique coefficients are integral. This proves the assertion about binary representations. [The lattice-zonotope formula](https://link.springer.com/article/10.1007/s00026-023-00673-z)

Delete a nonzero column $`v`$, leaving $`L'`$. In each occupied lattice coset of $`\mathbb Z v`$, the points of $`\Sigma(L')`$ form a consecutive interval by convexity of $`Z(L')`$ and the preceding identification. Adjoining $`v`$ contributes one new point per occupied coset. The projection of $`L'`$ to $`\Lambda/\mathbb Zv`$ is unimodular because $`v`$ together with lifts of each independent projected sublist spans a saturated sublattice. Binary sums therefore satisfy the same deletion and contraction recurrence as independent subsets. Zero columns can be deleted, and both counts are one for the empty list. This establishes the formula.

The independent-set inequality itself holds for arbitrary vector lists. Write $`L=(A,E,C)`$ with $`E`$ a linearly independent list of $`k`$ shared positions. We claim

```math
 2^k I(A,E,C)\le I(A,E)\,I(E,C).
```

Fix outer sublists $`U\subseteq A`$ and $`V\subseteq C`$ with independent union. Let $`J`$ be a uniform random subset of $`E`$. The event that $`U\cup J`$ is independent is increasing in the *unused* coordinates $`E\setminus J`$. In the coordinate system of $`\mathop{\mathrm{span}}E`$ with basis $`E`$, it says that projection onto those coordinates is injective on $`W_U=\mathop{\mathrm{span}}U\cap\mathop{\mathrm{span}}E`$. Define $`W_V`$ likewise. Their intersection is zero.

If $`U\cup V\cup J`$ is independent, projection onto the unused coordinates is injective on $`W_U\oplus W_V`$. Stack row bases of these two spaces and choose an invertible maximal minor supported on the unused coordinates. Laplace expansion along the first row block supplies two disjoint sets of columns supporting invertible minors for the respective row bases. Each set alone certifies the corresponding independence event, including the case of an empty row basis. The van den Berg–Kesten inequality for disjoint occurrence of increasing events gives

```math
 \mathbb P(U\cup V\cup J\ \text{independent})
 \le
 \mathbb P(U\cup J\ \text{independent})\,
 \mathbb P(V\cup J\ \text{independent}).
```

Sum over the outer choices, allowing all individually independent pairs on the right. Multiplication by $`2^{2k}`$ gives the claim. Under unimodularity it gives the stated cardinality bound. For consecutive powers, multiplication by a common power identifies the second window with its initial translate in the exponent indices. [Van den Berg and Kesten, Section 3](https://sites.math.northwestern.edu/~auffing/papers/vBK.pdf)

For a nontorsion example, take the real root $`\alpha>1`$ of $`X^3-X-1`$. Its first five power columns in the power basis are $`e_1,e_2,e_3,e_1+e_2,e_2+e_3`$. They are unimodular by the consecutive-ones property, or by checking their minors. The first four positions have $`1+4+6+3=14`$ independent subsets. The full five have $`1+5+10+8=24`$. Two length-four windows sharing three positions give $`8\cdot24=192\le196=14^2`$.

## A correction from the observed expansion of one block

Here $`A,C`$ are arbitrary nonempty finite outer sum sets, and $`B`$ is the binary cube of $`k`$ additively independent generators. Put $`N=2^k`$ and $`D_k=(3^k-2^k)/(2^k-1)`$. Then

```math
 N\,|A+B+C|\le |A+B|\,|C+B|
 \left[1+D_k\min\left\{
 1-\frac{|A|}{|A+B|},\;
 1-\frac{|C|}{|C+B|}
 \right\}\right].
```

Ruzsa's triangle inequality and the central symmetry of $`B`$ give $`N|A+B+C|\le |A+B|\,|C+2B|`$, where $`2B=B+B`$. To see the injection directly, choose one decomposition $`z=a+y`$ with $`a\in A`$ and $`y\in C+B`$ for each $`z\in A+B+C`$. The pair $`(a+t,y-t)`$ determines $`z`$ and then $`t\in B`$. The second coordinate belongs to a translate of $`C+2B`$.

We show $`|C+2B|-|C+B|\le D_k(|C+B|-|C|)`$. Work separately in each occupied coset of the subgroup generated by the shared positions. In its lattice coordinates let $`V(t)`$ be the volume of the union of axis-parallel cubes of side $`t`$ centered at the points of the slice. At $`t=1,2,3`$, summing the volumes over the slices gives respectively $`|C|,|C+B|,|C+2B|`$ by tiling with unit cubes.

In each slice partition space by a nearest center in the maximum norm, breaking equal distances by a fixed ordering of the centers. The cell assigned to a center is star-shaped about it. Along a segment toward that center its distance difference against any other center can only improve, by the triangle inequality, and every strict advantage stays strict. In radial coordinates the contribution along a ray is the smaller of its available cell volume along the ray and a constant multiple of $`t^k`$. Hence $`V(t)`$ is concave as a function of $`t^k`$. Comparing the slopes between $`1,2^k,3^k`$ proves the bound, with equality in the difference estimate for a singleton. Interchanging $`A`$ and $`C`$ finishes the proof.

For consecutive native powers let $`h=\lim_j j^{-1}\log s_j`$, $`q=e^h`$, and fix $`a\ge k`$ with its shared $`k`$ powers independent. Using the right outer block gives

```math
 2^k s_{a+b-k}\le s_a\bigl[s_b+D_k(s_b-s_{b-k})\bigr]
 \quad(b\ge k).
```

Multiply by $`z^b`$, sum over $`b\ge k`$, and let $`z\uparrow 1/q`$. The series $`\sum s_b z^b`$ diverges at its radius because submultiplicativity gives $`s_b\ge q^b`$. After division by this series, finite initial terms vanish and a shift by $`j`$ gives the limiting factor $`q^j`$. Thus

```math
 s_a\ge \frac{2^k q^{a-k}}{1+D_k(1-q^{-k})}.
```

For a sequence of sources and admissible $`k`$, the denominator tends to one if $`(3/2)^k k h\to0`$. Over an arbitrary abelian group with $`|B|=2^k`$, the same finite correction holds with $`D_k`$ replaced by $`2^k-1`$. Indeed $`C+2B`$ is obtained from $`C+B`$ by adding translates of $`(C+B)\setminus C`$ by the nonzero members of $`B`$. This latter argument also applies directly in a prime cycle.
