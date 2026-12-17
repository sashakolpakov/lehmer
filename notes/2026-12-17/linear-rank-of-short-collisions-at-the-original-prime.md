# Linear rank of short collisions at the original prime

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y`$ for the number of distinct subset sums of $`1,x,\ldots,x^{n-1}`$. A circuit is an inclusion-minimal nonempty set of sites admitting a signing with sum zero. Fix an order on the sites. For a circuit of size $`w`$ whose last site is $`v`$, put $`e_1=v`$ and list its other sites in any order. Its row is

~~~math
                (1,x^{e_2-v},\ldots,x^{e_w-v})\in\mathbb F_p^w .
~~~

The last site refers to the fixed order, which can differ from the numerical order of the exponents. The other sites may be listed independently for each circuit.

**A sufficient rank bound for exponential growth.** Fix $`A>0`$, an integer $`K\ge0`$ and $`u,\eta\in(0,1]`$. On some set of at least $`un`$ original sites, suppose the following holds. At each site $`v`$ one may disregard all circuits meeting a private set of at most $`K`$ earlier sites. For each $`2\le w\le\eta n`$, all remaining $`w`$-site circuits ending there, restricted to the chosen sites, admit rows covered by at most $`e^{Aw}`$ linear subspaces, each of dimension $`r`$ satisfying

~~~math
                       r^5\ln(2r)\le Aw .
~~~

The subspaces may depend on $`p,x,v,w`$. Then $`Y\ge e^{c n}`$ for all sufficiently large $`n`$, with $`c>0`$ depending only on the four fixed parameters. The statement also holds if only the circuits with $`|S+S|>K_0|S|`$ require such covers, for any fixed $`K_0`$ and integer-exponent sums $`S+S`$. In that case $`c`$ can depend on $`K_0`$. [Independent selection for small doubling](avoiding-small-doubling-collision-supports-at-every-original-prime.md)

Conversely, along any sequence with $`g=(\ln Y)/n\to0`$ put $`L=\ln(1/g)`$. In any positive-density set of the original sites, for every ordering, all but $`o(n)`$ sites $`v`$ have the following property. Delete any $`\lfloor e^{L-2\sqrt L}\rfloor`$ earlier sites. For some integer

~~~math
          2\le w\le 2\left\lceil\frac{\ln Y}{\sqrt L}\right\rceil ,
~~~

covering the surviving $`w`$-site circuits ending at $`v`$ requires at least $`\exp(wL/2)`$ subspaces of dimension at most $`\lfloor c_0(wL/\ln(2wL))^{1/5}\rfloor`$, for an absolute $`c_0>0`$. This lower bound holds even if the listings are chosen to help the cover. The weight $`w`$ can depend on the site and the deletions.

## A rank bound for short multiplicative progressions

Let $`V\subseteq\mathbb F_p^k`$ be a linear subspace of dimension $`r\ge1`$. Coordinate $`i`$ ranges in $`a_i x^{[0,n)}`$, where the scalars $`a_i`$ are arbitrary and nonzero. Fix one coordinate to a prescribed nonzero value. Write $`y|_D`$ for the vector obtained by setting to zero the coordinates outside $`D`$. Count the rows $`y\in V`$ in these ranges for which $`y|_D\notin V`$ for every nonempty proper set $`D`$ of coordinates. For an absolute $`C`$ their number is at most

~~~math
                         \exp\big(Cr^5\ln(2r)\big).                    \tag{1}
~~~

In particular (1) applies to rows in a subspace annihilated by one linear equation for which the rows have no proper vanishing subsum. The bound is independent of the number of coordinates.

### One equation

For a fixed homogeneous linear equation in $`b\ge2`$ terms, the number of nondegenerate solution tuples in $`b`$ such progressions with one exponent anchored is $`\exp(O(b^5\ln(2b)))`$. The coefficients and starting points are arbitrary. Windows of length $`2n`$ cost at most an extra $`2^b`$ by dividing each in two.

To see this, partition the variable exponent windows into boxes of side $`D=\lfloor n/(32b^2\ln(2b))\rfloor`$. If $`D=0`$, count all tuples directly. Otherwise there are $`\exp(O(b\ln(2b)))`$ boxes. In one nonempty box write the matrix of all solution rows as monomials $`X^{v_{ij}}`$ with $`0\le v_{ij}<D`$ and anchor exponent zero. At $`X=x`$ its kernel contains a vector of nonzero coefficients incorporating the box starts and all the original scalars. Each row is nondegenerate for this vector. Let the rank there be $`s<b`$ and fix a nonvanishing pivot minor of size $`s`$. Every $`(s+1)`$-minor vanishes at $`x`$ and has degree at most $`bD`$ and coefficient one-norm at most $`b!`$.

If some such minor $`F`$ is nonzero as a polynomial, choose a primitive irreducible factor $`Q`$ with $`Q(x)=0`$ modulo $`p`$. Its existence follows from $`\|F\|_1<p`$. Its Mahler measure satisfies $`M(Q)\le M(F)\le b!`$. Every other nonzero $`(s+1)`$-minor $`G`$ is divisible by $`Q`$, since otherwise the nonzero resultant would be divisible by $`p`$ and of absolute value at most $`(b!)^{2bD}<p`$. The latter bound follows by evaluating $`G`$ at the roots of $`Q`$, including the leading coefficient factor. These strict estimates follow from the choice of $`D`$ and $`\ln p>(n-1)\ln2`$. Take $`\beta`$ a complex root of $`Q`$. If all the minors vanish identically, take $`\beta`$ transcendental. Evaluation $`\beta\mapsto x`$ induces a specialization on $`\mathbb Z[\beta]`$ and permits inversion of the pivot minor. The rank remains $`s`$. Lift the free coordinates of the kernel vector to integers and solve for the pivot coordinates. The lifted equation specializes to the given one for every row and every subsum. This preserves nondegeneracy.

If $`\beta`$ was chosen transcendental, its lifted coefficients are rational functions of $`\beta`$. The box is finite. Specialize $`\beta`$ to an integer greater than one off the finitely many zeros and poles of the nonzero coefficients and proper subsums. Distinct exponent tuples still give distinct power tuples. This also gives the required lift over a number field in this case. After division by the anchor term one obtains an equation in $`b-1`$ variables in the product of $`b-1`$ copies of $`\langle\beta\rangle`$, of rank at most $`b-1`$. The characteristic-zero unit-equation theorem gives the claimed bound, with the single-variable case immediate. In the marked algebraic case distinct original power tuples in the box give distinct lifted ones by specialization. [Short-box transfer at the original prime](../../research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#lifting-short-cells-with-arbitrary-relative-phases) · [Amoroso and Viada, *Small points on subvarieties of a torus*, Theorem 6.2](https://doi.org/10.1215/00127094-2009-056)

### Splitting the pivot coordinates

Choose $`r`$ pivot coordinates $`B`$ including the anchor, so restriction to them identifies $`V`$ with $`\mathbb F_p^r`$. This is possible whenever there is a row to count. Write each coordinate as $`y_j=\sum_{i\in B}c_{ji}y_i`$. Select once and for all a list $`J`$ whose vectors

~~~math
                   (c_{ji}c_{j\ell})_{i<\ell,\ i,\ell\in B}
~~~

form a basis of the span of all such vectors. The list has at most $`\binom r2`$ members. For any nontrivial cut $`S\subset B`$, let $`U_j`$ and $`W_j`$ be the portions of the linear form for $`y_j`$ on $`S`$ and its complement. For any row counted in (1), some $`j\in J`$ satisfies $`U_j(y)W_j(y)\ne0`$. Indeed, if these products vanished on the list, they would vanish on all coordinates by linearity in the displayed off-diagonal vectors. Since $`y_j`$ is nonzero, the vector with coordinates $`U_j(y)`$ would then be the restriction of $`y`$ to the coordinates with $`W_j(y)=0`$. This vector belongs to $`V`$ by construction. It keeps all pivots in $`S`$ and discards the other pivots, contradicting the assumption. Thus the same $`r+\binom r2`$ or fewer coordinates witness every cut of every counted row, including in characteristic two.

To count rows, start with separate pivot components. Within each component record all pivot ratios to a representative. While more than one component remains, choose one of them as $`S`$ by a fixed rule. Take a witness $`j\in J`$ from the cut test. In $`\sum_i c_{ji}y_i-y_j=0`$ replace the terms of each component by their sum, a known scalar times its representative. Remove the terms with zero scalar. The term for $`S`$ is nonzero, and the terms from the other components sum to the nonzero value $`W_j(y)`$. Partition the equation into minimal vanishing subsums. The part containing $`S`$ must contain at least one other pivot component. Otherwise the $`S`$ term would cancel $`-y_j`$ alone, and all the other terms would sum to zero.

Suppose this part contains $`t\ge2`$ pivot components and possibly the term $`-y_j`$. Record the witness index and the participating terms. Normalize by one representative. All ratios are a fixed scalar times powers whose exponents lie in an interval of length at most $`2n`$. The one-equation estimate gives $`\exp(O((t-1)^5\ln(2r)))`$ possible ratio tuples. Each tuple fixes the ratios inside the merged component. There are at most $`r-1`$ merges, and $`\sum(t-1)=r-1`$. The number of choices of witness indices and subsets costs at most $`\exp(O(r^2+r\ln(2r)))`$ over the whole procedure. The sum of the fifth powers is at most $`(r-1)^5`$. At the end the anchor fixes all pivots and hence the row. If $`r=1`$ the anchor already determines the row. This proves (1).

## From covering ranks to binary growth

Fix a site $`v`$, a weight $`w`$ and one subspace in the cover. For each of the at most $`2^w`$ sign vectors $`\epsilon`$ intersect this subspace with $`\epsilon^\perp`$. A circuit row with that signing has no nonempty proper zero subsum, so no proper nonempty restriction belongs to this intersection. Apply (1) there. The exponent intervals for the normalized rows have scalar $`x^{-v}`$, and the first coordinate is fixed at one. Each permitted row recovers the set of sites uniquely since the original $`n`$ powers are distinct. Even with independent relabeling, all the subspaces together therefore cover at most $`B_0^{w-1}`$ circuit supports, for a constant $`B_0=B_0(A)`$. No factorial for permutations is needed.

On the chosen set $`I`$ retain each site with probability $`q=1/(4(B_0+K+1))`$. Remove the last site of each selected pair joining a site to one of its private exclusions. Also remove the last site of each fully selected circuit counted by a cover. These removals have expected total cost at most

~~~math
              |I|\left(Kq^2+\sum_{w\ge2} B_0^{w-1}q^w\right).
~~~

Consequently at least $`q|I|/3`$ sites can be retained with all the required circuits excluded. If only large-doubling circuits were covered, apply the hereditary small-doubling selection on these survivors. This retains a further fixed positive fraction and leaves no circuit of weight at most $`\lfloor\eta n\rfloor`$. In either case a linear number of sites, capped at $`\lfloor\eta n\rfloor`$, now have all binary sums distinct. Any equality would give a nonzero signed difference and hence a circuit in those sites.

For example, a record specifying a signed support as $`b`$ fixed blocks allows independent translations of those blocks. Label the sites by their block and their location in the record, choosing which site is the anchor in at most $`w`$ ways. Every column of the collection of rows is a fixed scalar times the column of the starting power for its block, including after division by the anchor. The rank is at most $`b`$. Thus exponentially many records per weight suffice whenever $`b^5\ln(2b)=O(w)`$, even when the internal patterns have arbitrary diameter. The general rank criterion also allows linear combinations of several pivot columns for a dependent column. [Earlier block selection in characteristic zero](../2026-12-14/keeping-positions-when-polynomially-many-exponent-gaps-are-arbitrary.md)

## What a vanishing growth rate forces at individual sites

Put $`s=\ln Y`$, $`t=\lceil s/\sqrt L\rceil`$ and let $`a`$ be the largest size of a set containing no circuit of weight at most $`2t`$. Its $`t`$-element sums are pairwise distinct. Thus $`a\le t e^{s/t}`$, using $`\binom at\ge(a/t)^t`$ when $`a\ge t`$. Since $`Y\ge n`$, we have $`t\to\infty`$ and $`t=(1+o(1))ng/\sqrt L`$. For $`z=\lfloor e^{L-2\sqrt L}\rfloor`$ this gives $`az=O(ne^{-\sqrt L}/\sqrt L)=o(n)`$.

Call a site bad if some choice of at most $`z`$ earlier deletions leaves at most $`z^{w-1}`$ circuits ending there at every weight $`2\le w\le2t`$. Choose one such deletion set per bad site. Sample only bad sites with probability $`1/(8z)`$. The same pair and circuit removals as above leave at least a fixed fraction of the expected sample size with no circuit of weight at most $`2t`$. Hence there are $`O(az)=o(n)`$ bad sites. The bound is uniform in the initial site set and ordering. [Earlier-site selection with private deletions](../../research/lehmer-mahler-measure/how-many-minimal-signed-relations-small-dissociation-forces.md#earlier-sites-and-private-erasures)

For any other site, after any allowed deletions there is a weight $`w\le 2t`$ with more than $`z^{w-1}`$ surviving circuits. These weights tend to infinity uniformly, since applying (1) in dimension at most $`w`$, with the signs separated, gives a bound depending only on $`w`$ for all the circuits at that site. It follows that the count is at least $`\exp((1-o(1))wL)`$. Each proposed subspace of dimension $`r`$ captures at most $`2^w\exp(Cr^5\ln(2r))`$ of these circuits. For $`r\le\lfloor c_0(wL/\ln(2wL))^{1/5}\rfloor`$ and sufficiently small absolute $`c_0`$ this is at most $`\exp(wL/4)`$ for large $`L`$. Dividing the two bounds proves the claimed covering lower bound.

The open issue is whether the original powers force covers of the stated size on a fixed positive fraction of sites at the multipliers in the prime-density conjecture, or otherwise rule out the large families required at almost every site. The rank estimate itself holds at every prime. [Prime-density quantifiers for the target](avoiding-small-doubling-collision-supports-at-every-original-prime.md#a-smaller-family-of-collisions-suffices)
