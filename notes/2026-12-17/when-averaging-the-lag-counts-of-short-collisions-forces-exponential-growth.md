# When averaging the lag counts of short collisions forces exponential growth

Let $`p`$ be prime, $`n=\lceil\log_2 p\rceil`$, and $`x`$ have order at least $`n`$ in $`\mathbb F_p^\times`$. Write $`Y`$ for the number of distinct ordinary subset sums of the first $`n`$ powers starting with one. Take any nonempty finite collection of nonzero integer polynomials $`F_i`$ of degree below $`n`$ with $`F_i(x)=0\bmod p`$. Differences between two ordinary words with the same endpoint are examples. For $`F_i=\sum_j c_{ij}Z^j`$, put

~~~math
 b_{ik}=\sum_j c_{ij}c_{i,j+k}\quad(k\ge0),\qquad
 {\cal K}=\{a,2a,\ldots,ma\},
~~~

where $`a,m\ge1`$ are integers and the coefficients are continued by zero. Write $`v_i=(b_{ik})_{1\le k\lt n,\ k\notin{\cal K}}`$, let $`R`$ be the rank of these vectors over $`\mathbb Q`$, and let $`B=\max_i\|F_i\|_1`$.

**Theorem.** If $`\|F_i\|_2\le e^{12}`$ for every row and $`m\le550`$, either of the following certificates gives $`Y>e^{n/55}`$, at every eligible prime.

* There are nonnegative real weights summing to one with $`\sum_i w_i v_i=0`$.
* For $`R\ge1`$, there are such weights with $`\|\sum_i w_i v_i\|_2<B^{-2(R-1)}`$. At $`R=0`$ the first certificate always holds.

The conclusion is uniform in the stride $`a`$, the count of rows, and the degrees of the irreducible factors individual rows may have. For actual binary differences, $`b_{ik}`$ is the number of agreeing pairs of nonzero signs at distance $`k`$ minus the number of disagreeing pairs there. The rows can have quite different individual counts. It is their signed averages at the discarded distances that enter the test.

## An integer simplex bounds the required precision

For any finite nonempty set of integer vectors of rank $`R`$ and Euclidean length at most $`L`$, if its convex hull misses zero its distance from zero is at least $`(2L)^{-(R-1)}`$ when $`L\ge1`$ and $`R\ge1`$. Indeed the closest point $`y`$ is nonzero. Every vertex $`v`$ satisfies $`\langle v,y\rangle\ge\|y\|^2`$. The point $`y`$ is a convex combination of affinely independent vertices $`v_1,\ldots,v_s`$ with equality, by removing affine dependencies from a representation. The dimension of this supporting hyperplane inside the linear span is $`R-1`$, so $`s\le R`$. Since $`y`$ lies in their affine span and is perpendicular to its differences, the distance from zero to this affine span is $`\|y\|`$. For $`s=1`$ this is at least one. Otherwise the base-times-altitude identity gives

~~~math
 \|y\|=\frac{\|v_1\wedge\cdots\wedge v_s\|}
 {\|(v_2-v_1)\wedge\cdots\wedge(v_s-v_1)\|}
 \ \ge\ (2L)^{-(s-1)} .
~~~

The numerator is nonzero, since the affine span misses zero and the vertices are affinely independent. Its squared length is a sum of squared integer minors. The denominator bound follows from Hadamard's inequality. Here $`\|v_i\|_2\le\sum_{k>0}|b_{ik}|\le(\|F_i\|_1^2-b_{i0})/2\le B^2/2`$. If $`R\ge1`$ the maximum vector length is at least one. This proves that the second certificate implies the first. When the convex hull contains zero choose an affinely independent supporting list representing zero. Its uniquely determined barycentric coefficients are rational by linear algebra.

## Compressing the degree of a power

Suppose $`Y\le e^{n/55}`$. The full-width inverse provides a nontorsion algebraic unit $`\alpha`$ with $`H=\ln M(\alpha)<3/160`$ whose minimal polynomial divides every indicated short relation. In particular all the $`F_i`$ vanish at the **same** unit. The small widths are already excluded by the elementary bound on $`Y`$ in the inverse theorem. [Simultaneous lifting by Euclidean row norm](../2026-12-15/a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#a-common-integer-factor-for-short-modular-relations) · [Height of the same unit](ordinary-subset-growth-far-beyond-one-certified-score-width.md#the-degree-available-at-an-input-with-small-support)

Use the rational weights just constructed. The autocorrelation identity becomes

~~~math
 \sum_i w_i F_i(Z)F_i(Z^{-1})
 = B_0+\sum_{j=1}^m B_j(Z^{ja}+Z^{-ja}),
 \qquad B_0=\sum_i w_i b_{i0}>0 ,
~~~

with all $`B_j`$ rational. Multiplication by $`Z^{ma}`$ expresses the right side as $`P(Z^a)`$ for a nonzero polynomial of degree at most $`2m`$. As $`H<3/160`$, Smyth's bound makes $`\alpha`$ reciprocal. Each $`F_i`$ therefore vanishes at both $`\alpha`$ and $`\alpha^{-1}`$. Every product has a zero of multiplicity at least two at $`\alpha`$. Since the map $`Z\mapsto Z^a`$ has nonzero derivative there, the minimal polynomial of $`\alpha^a`$ divides $`P`$ at least twice. This gives $`[\mathbb Q(\alpha^a):\mathbb Q]\le m`$. Let $`E=[\mathbb Q(\alpha):\mathbb Q(\alpha^a)]`$. The relative norm $`\gamma`$ of $`\alpha`$ down to this subfield has $`\gamma^a=(\alpha^a)^E`$. It is a nontorsion algebraic unit of absolute logarithmic height $`E h(\alpha)`$, hence of log Mahler measure at most $`H`$. Its degree is at most $`m\le550`$. The fixed confluent-determinant estimate excludes all such degrees. Indeed descend further by relative norms to a power-stable unit of degree $`k\le550`$ and log measure $`H'\le H`$. The reciprocal census and nonreciprocal bound exclude $`k\le54`$, and the determinant excludes $`56\le k\le256`$ since $`H'<3/160`$. The remaining degrees satisfy $`H'>0.05343-0.005495\ln k\ge0.05343-0.005495\ln550>3/160`$, using $`\ln550<6.31`$. Degree 55 is odd and excluded by the nonreciprocal bound. This contradiction proves the theorem. [Smyth’s nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169) · [Confluent determinant and degree exclusions](ordinary-cyclic-subset-growth-through-three-hundred-thousand-positions.md#a-single-height-bound)

## A rank test with signed weights and cross-correlations

For each lag $`k`$ let $`b_k=(b_{ik})_i`$ be its column across the rows. If adjoining $`b_0`$ and the columns at the retained lags increases the rank over the rationals of the discarded-lag matrix, the same strict exponential bound holds. Indeed some rational functional on the row index space kills all discarded columns but has a nonzero value on one retained column. Its entries give signed weights $`w_i`$. The resulting Laurent polynomial is again nonzero and compresses to degree at most $`2m`$ in $`Z^a`$. The proof by relative norms applies verbatim. In particular, at a slow input **each** retained column, including the squared row lengths, is exactly a rational linear combination of at most $`R`$ discarded columns across all rows. This proves more than the existence of a strict separating functional.

The rank test also applies after replacing the row list by the unordered pairs $`(i,j)`$ and using the nonnegative-lag coefficients of the symmetric Laurent polynomials

~~~math
 F_i(Z)F_j(Z^{-1})+F_j(Z)F_i(Z^{-1}).
~~~

Both summands vanish at the common unit $`\alpha`$ since both $`F_i`$ and $`F_j`$ do. Every signed rational combination therefore vanishes there, and its coefficients at the negative lags equal those at the positive lags. Any rank increase produces the same nonzero compressed polynomial. In this test the longer products may have arbitrarily large coefficient norm. Only their individual input rows must satisfy the stated lifting bound.

The protected grid can grow with the order of the correlations. Fix $`k\ge1`$. Form products of $`k`$ of the original rows at $`Z`$ and $`k`$ at $`Z^{-1}`$, allowing repetition, and add the reflected Laurent polynomial to each product to make it symmetric. Consider their coefficient columns across any selection of products. If adjoining the retained columns increases rank and $`m\le550k`$, the same conclusion $`Y>e^{n/55}`$ holds. Every term vanishes to order at least $`2k`$ at the reciprocal marked unit. A nonzero compressed combination would force the minimal polynomial of $`\alpha^a`$ to the $`2k`$th power to divide a polynomial of degree at most $`2m`$, giving degree at most $`m/k\le550`$. The lifting cost applies once to the input rows, independently of $`k`$.

## A single signed test on the discarded lags

At a slow input, take the list of **all** nonzero integer returns of degree below $`n`$ and Euclidean norm at most $`e^{12}`$. If this list is nonempty and $`m\le550`$, there is one rational linear functional supported on at most $`R`$ discarded lags that is strictly positive on the lag vector of every return. To see this, project the vectors onto $`R`$ coordinates whose coordinate functionals form a basis on their rational span. This projection is injective on the span, so its convex hull still misses zero. The closest-point argument in the projected space gives a real strictly separating vector. A rational perturbation preserves all its finitely many strict signs.

In particular, every convex average of these projected counts has Euclidean norm at least $`B^{-2(R-1)}`$ for this same list of coordinates. The projection only reduces Euclidean lengths, so the integer simplex bound applies with the original $`B`$. The lag test is common to all endpoint fibers and permits a positive-growth certificate by exhibiting enough colliding pairs to rule out every such separator.

## Growing compressed degree and longer returns

For sufficiently large primes, allow span at most $`Kn`$ after shifting each row, $`K\ge1`$, and keep the same certificates for all positive lags outside $`\mathcal K`$. Put $`g=(\ln Y)/n`$. Then

~~~math
 g\gg \min\left\{\frac1K,\,
       \frac{\ln(2+\ln(2B))}{\ln(2B)},\,
       \left(\frac{\ln\ln(4m)}{\ln(4m)}\right)^3\right\}.
~~~

For sufficiently small $`g`$ the inverse supplies a marked unit with degree $`d\ll ng/\ln(1/g)`$ and log measure $`H\ll g`$. If $`g`$ is smaller than a sufficiently small absolute multiple of the first two entries, then $`d\ln B+KnH<\ln p`$. Any row with nonzero value at $`\alpha`$ would have nonzero integral norm divisible by $`p`$ and of absolute value at most $`B^d e^{KnH}`$. Thus all the rows lift. The relative norm just constructed has degree at most $`2m`$, so the effective degree-height inequality and bounded-degree finiteness give the last entry as a lower bound on $`H`$ up to an absolute constant. [Full-width inverse](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width) · [Effective degree-height inequality](https://arxiv.org/abs/1211.3110)

This criterion proves growth where the reported averages satisfy the residual test. Showing that unrestricted slow inputs admit such a family, or deriving exponential growth in the complementary case, remains open.
