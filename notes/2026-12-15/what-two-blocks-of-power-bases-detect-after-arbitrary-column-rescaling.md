# What two blocks of power bases detect after arbitrary column rescaling

Let $`\alpha`$ be an algebraic unit of degree $`d`$, let $`P`$ be its minimal polynomial, and put $`H=\log M(P)`$. Write $`I=\{0,\ldots,d-1\}`$. For a set $`E`$ of $`d`$ indices let $`D(E)`$ be the absolute determinant of the powers indexed by $`E`$ in the integral power basis. It is a nonnegative integer. For $`m\ge d`$ consider just the $`2^d`$ choices of one position from each pair $`j,m+j`$ with $`j\in I`$. Their maximum determinant satisfies

~~~math
 A_m=\max_{J\subseteq I}D\big((I\setminus J)\cup(m+J)\big),\qquad
 2^{-d}e^{mH}\le A_m\le
 \frac{d^{d/2}e^{(m+d-1)H}}{\sqrt{|\mathrm{disc}(P)|}}.                 \tag{1}
~~~

Thus a uniform positive measure gap on the reciprocal degree list is equivalent to the existence of $`c>0`$ such that every sufficiently large degree on the list admits one of these choices with $`D(E)\ge e^{c d^2}`$ at $`m=d^2`$. The test uses $`2d`$ positions at that index. The existence of a uniform $`c`$ remains open. [Degree list and determinant reduction](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

To prove (1), let $`C`$ be multiplication by $`\alpha`$ in the power basis. Replacing columns $`j\in J`$ of the identity by the corresponding columns of $`C^m`$ gives the principal minor on $`J`$ as its determinant. These principal minors, including the empty minor, are the terms of $`\det(1+zC^m)`$ with weights $`z^{|J|}`$. On the unit circle the log mean of this polynomial is $`mH`$ by Jensen's formula on each eigenvalue factor. Its maximum modulus is consequently at least $`e^{mH}`$ and at most $`2^d A_m`$. For the upper bound evaluate the $`d`$ selected powers at the $`d`$ conjugates. At a conjugate $`u`$ the row norm is at most $`\sqrt d\max(1,|u|)^{m+d-1}`$. Dividing the resulting Hadamard bound by the absolute Vandermonde determinant proves (1).

## Arbitrary rescaling of the sites

For any finite site set $`S`$ containing a rational basis, multiply the column at $`j`$ by an arbitrary positive real scalar $`w_j`$. Let $`B(S)`$ be the infimum, over these choices, of the ratio of the largest to the smallest nonzero absolute basis determinant. In particular $`B(S)\ge1`$. A common invertible change of coordinates cancels out of the ratio.

For any basis $`E`$ such that the sum of index sets $`E+I`$ lies in $`S`$,

~~~math
                                  B(S)\ge D(E).                              \tag{2}
~~~

Indeed, compare the $`d`$ bases $`i+E`$ for $`i\in I`$ with the $`d`$ bases $`j+I`$ for $`j\in E`$. The products of all column weights in these two lists agree exactly, since each uses the site $`i+j`$ once for each pair $`(i,j)`$. Multiplication by $`\alpha`$ has determinant of magnitude one. Thus before rescaling the first collection has constant determinant magnitude $`D(E)`$ and the second has constant determinant magnitude one. Their geometric means have ratio $`D(E)`$ after every rescaling. This proves (2).

In particular, take the two intervals of length $`2d-1`$ starting at zero and $`m`$, writing $`S=(I+I)\cup(m+I+I)`$. Every transversal in (1) satisfies the hypothesis of (2). The unscaled determinants are integers, one consecutive basis has determinant one, and the same Hadamard estimate bounds the maximum determinant on $`S`$. Consequently

~~~math
 mH-d\log 2\le\log B(S)\le
 (m+2d-2)H+\tfrac d2\log d-\tfrac12\log|\mathrm{disc}(P)|.
~~~

At $`m=d^2`$ the log determinant ratio per $`d^2`$ thus differs from $`H`$ by $`O((H+\log(2d))/d)`$, uniformly in every signature. The estimate allows the weights in the two intervals to be chosen jointly and independently at each site.

## A four-point line in two short blocks

Use the rational vector matroid on $`S`$, whose independent sets are the rationally independent subsets of these powers. If it admits a representation over the two-element field, then $`B(S)=1`$. Thus whenever $`mH>d\log2`$, the two indicated blocks contain a minor isomorphic to $`U_{2,4}`$. In concrete terms a quotient by a span of some of the columns leaves four of the other columns on four distinct lines in a plane. By the explicit degree bound for nontorsion units, $`m=d^2`$ satisfies this condition for every sufficiently large degree, uniformly in $`P`$. [Tutte's characterization, Theorem 7.4](https://www.math.lsu.edu/~oxley/jobcc.pdf#page=23) · [Voutier's explicit bound](https://arxiv.org/abs/1211.3110)

Here is the rescaling argument. Normalize each field representation at the same rational basis to the form $`[1\mid A]`$. Exchanging one basis vector shows the support of the binary matrix is exactly the support of the rational one. Form the bipartite support graph of the nonidentity block. A chordless cycle gives a square minor with exactly two determinant terms. Its determinant vanishes over the binary field and hence over the rationals, since the minor tests a basis exchange. The absolute products on its two alternating halves agree. Splitting cycles along chords extends these multiplicative identities to every cycle. Thus row and column scalings make every nonzero entry of the rational nonidentity block equal to $`\pm1`$, by first scaling along a spanning forest. Compensate for the row scalings on the identity columns.

Every subsequent nonzero basis pivot still has entries in $`\{0,1,-1\}`$. The pivot is a unit, so a new entry has magnitude at most two. Reduction modulo two gives the binary pivot, whose support is again exactly the rational pivot support by basis exchange. This excludes every entry of magnitude two. Every basis is reachable by such pivots, proving that all full basis determinants after rescaling have magnitude one.

## A positive support bound on a binary matroid

If the rational matroid on an entire interval of $`n`$ consecutive powers is binary, then a nontorsion unit satisfies $`n-1<9d/2`$. One has $`n-1<3d`$ if the unit has a real conjugate or if cubing preserves its degree. Its ordinary binary subset sums include all $`2^{\min(n,d)}`$ choices on an initial independent segment. In particular their number is at least $`2^{2(n-1)/9}`$ under the binary matroid hypothesis.

For the additional rigidity needed here it suffices to consider $`n\ge2d`$. By the rescaling argument write the actual power columns as $`c_i L u_i`$ with $`c_i>0`$, one common invertible matrix $`L`$, and all nonzero full basis determinants of the list $`u_i`$ of magnitude one. Consecutive power bases have determinant magnitude one. Comparing adjacent such bases gives $`c_{i+d}=c_i`$ throughout the list. Write $`P=\sum_{j=0}^d p_j X^j`$. The translated recurrence beginning at $`i`$ has minimal support, since its first $`d`$ sites are independent. On the columns $`u_i`$ every minimal dependence has all its nonzero coefficient magnitudes equal, by extending all but one of its sites to a full basis and using Cramer's rule. It follows that $`|p_j|c_{i+j}=c_{i+d}`$ whenever $`p_j\ne0`$. Taking $`0\le i<d`$ and multiplying gives $`|p_j|=1`$.

Let $`g`$ be the gcd of the positive exponents with $`p_j\ne0`$. The same equalities show that the $`c_i`$ depend only on the residue of $`i`$ modulo $`g`$. Since $`P(X)=P_0(X^g)`$ and $`g\mid d`$, each such residue class of powers lies in the span of its own $`d/g`$ initial power-basis vectors. These subspaces are in direct sum, as is also seen by reducing powers with the recurrence. Every basis consequently contains exactly $`d/g`$ vectors of each class and has the same product of scales. All actual nonzero full basis determinants therefore have magnitude one. In power-basis coordinates every smaller nonzero minor extends to a full one using the complementary identity columns. The entire matrix is totally unimodular. The cubing theorem now gives the stated width bounds. [Cubing and the power-degree tower](../2026-12-11/cubing-bounds-the-length-of-a-totally-unimodular-model-of-irreducible-powers.md)

## Reading the hypothesis in one prime cyclic group

At a prime $`p`$ put $`l=\lceil\log_2 p\rceil`$, $`a=\lfloor\log_2 l\rfloor`$, and let $`x`$ have order at least $`l`$. Call a set of the first $`a`$ sites independent if it has no nonzero integer linear relation modulo $`p`$ with all coefficients of magnitude at most $`a^a`$. This is a finite test on the powers in the cyclic group. At every sufficiently large prime where these independent sets admit a binary vector representation, the number of distinct ordinary subset sums of the $`a`$ sites is at least $`2^{2(a-1)/9}`$.

If the binary words have no collision, there are $`2^a`$ sums. Otherwise short-width transfer provides a nontorsion unit with minimal polynomial $`P`$ vanishing at $`x`$ modulo $`p`$, of degree $`d<a`$ and measure at most $`\sqrt a`$. In this case the bounded-coefficient tests give exactly the rational vector matroid. Indeed a nonzero value at the unit of a polynomial of width $`a`$ and coefficients bounded by $`a^a`$ has absolute integral norm at most $`(a^{a+1})^d M(P)^{a-1}<p`$ for all sufficiently large $`p`$. Thus vanishing at the prime implies vanishing at the unit. Conversely, a rationally dependent set contains a circuit. Extend all but one of its columns to a basis using initial power columns. Its signed full-size minors give an integer relation supported on the circuit, by Cramer's rule. Each minor has magnitude at most $`d^{d/2} M(P)^{a-1}\le a^a`$ by the Vandermonde bound used in (1). This relation reduces at $`x`$. Applying the interval result and transferring the binary sums proves the claim. [Short-width transfer at every eligible prime](../2026-12-14/testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)
