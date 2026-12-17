# Reversing local powers in simultaneous ordinary subset-sum tests

For an odd prime $`p`$, put $`n=\lceil\log_2p\rceil`$. Let $`x\in\mathbb F_p^\times`$ have order at least $`n`$, and let $`Y_n(x)`$ count the distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$.

**Three-block criterion.** Use three unknown scales $`z_1,z_2,z_3\in\mathbb F_p^\times`$. Each test asks whether $`\sum_{j=1}^3 z_j A_j(x)=0`$, where each $`A_j`$ is zero or a sum of powers on one arithmetic progression of exponents in $`[0,n-1]`$, with an optional overall minus sign. Prescribe which tests must vanish and which must be nonzero. Count the triples of scales satisfying all prescriptions. Repeat with the same labels and prescriptions at $`x^{-1}`$. If the counts differ, then at every eligible prime

~~~math
                             Y_n(x)>\exp(n/55).
~~~

This includes a pattern admitting a realization in only one orientation. The number of tests is unrestricted, the scales can be any nonzero field elements, and a progression can occupy the whole window. For instance $`z_1 A+z_2 B-z_3 C=0`$ tests an equality between ordinary sums in three scaled blocks. Extra tests can require $`z_1=z_2`$.

**More blocks.** Fix $`r,b\ge1`$ integral and $`C>0`$. Allow $`r`$ scales and sums of at most $`b`$ signed progressions per entry, in $`[0,Cn]`$. Any count discrepancy implies $`Y_n(x)\ge e^{c_{r,b,C}n}`$ at all sufficiently large eligible primes, with $`c_{r,b,C}>0`$. This applies to the entire labeled partition of a family of words into equal endpoints, by testing differences of word pairs and budgeting for both words in each entry. The theorem compares numbers of scale vectors. It allows the vector realizing a given partition to change under reversal.

## All ranks at the original prime

If $`g=(\log Y_n(x))/n\le1/55`$ and $`n\ge256`$, the all-prime inverse gives a monic reciprocal minimal polynomial $`P`$ of a nontorsion unit $`\alpha`$, with $`P(x)=0\bmod p`$, $`d=\deg P\le(\log p)/12`$ and $`H=\log M(P)<3/160`$. Along any sequence with $`g\to0`$ one can choose $`d=o(n)`$ and $`H=o(1)`$. For integral $`F`$ with $`F(\alpha)\ne0`$, the absolute norm has logarithm at most $`d\log\|F\|_1+H\deg F`$. It is divisible by $`p`$ if $`F(x)=0`$. The same holds at the reciprocal orientation since $`\alpha^{-1}`$ is conjugate to $`\alpha`$. [Fixed constants](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [Varying growth rate](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

Take a $`k`$ by $`k`$ minor of the test matrix, $`k\le r`$, at window bound $`W`$. Each progression of length $`\ell\ge2`$, start $`a`$ and stride $`h>0`$ equals $`T^a(1-T^{\ell h})/(1-T^h)`$. Singletons are monomials. Multiply the determinant by all $`K\le bk^2`$ such denominators, one per occurrence. The resulting polynomial $`F`$ obeys

~~~math
               \deg F\le(k+K)W,\qquad
               \|F\|_1\le k!\,b^k\,2^K .
~~~

For the degree use the original determinant times the denominators. For the norm expand each permutation term into at most $`b^k`$ products. Each chosen denominator becomes a binomial numerator times a monomial, and each unused denominator contributes a binomial.

At $`W=n-1`$ every denominator is nonzero at both orientations. For three blocks and one progression the bounds are $`12n`$ and $`3072=6\cdot2^9`$. At the indicated fixed constants,

~~~math
 \frac{d\log3072+12nH}{\log p}
 \lt \frac{\log3072}{12}+\frac{12(3/160)}{11/16}<1 .
~~~

Here $`(\log p)/n>(1-1/n)\log2>11/16`$. Vanishing at $`x`$ therefore implies vanishing at $`\alpha`$, hence at $`\alpha^{-1}`$, hence at $`x^{-1}`$. The converse holds by the same argument, including identically zero minors. For $`n\le255`$ each added nonzero direction increases the sumset by at least one until saturation, giving $`Y_n(x)\ge\min(p,n+1)>e^{n/55}`$.

For fixed $`r,b,C`$ argue along any putative sequence of discrepant marks with $`g\to0`$. Their order eventually exceeds $`Cn`$, since otherwise $`T^{\mathrm{ord}_p(x)}-1`$ has a nonzero native norm divisible by $`p`$ with log size at most $`d\log2+CnH=o(n)`$. All denominators are again nonzero. The cost of the cleared determinant is $`o(n)`$, so the ranks agree for every sublist at both orientations.

Write $`J`$ for the rows required to vanish and $`B`$ for those required to be nonzero. Include the coordinate rows in $`B`$ to enforce nonzero scales. Inclusion–exclusion gives the exact number of scale vectors,

~~~math
          \sum_{I\subseteq B}(-1)^{|I|}p^{r-\mathrm{rank}(J\cup I)}.
~~~

Each term counts a linear nullspace. This proves simultaneous agreement even for lists longer than the field size.

## A sufficient class at windows of power size

Fix $`r\ge2`$, $`b\ge1`$, and $`L,K>0`$. Put

~~~math
 D=2br^2-2r+2,\qquad
 W(p)=\left\lfloor Lp^{1/D}/(\log p)^{br^2/D}\right\rfloor .
~~~

It suffices for the positive-gap conjecture to establish one positive exponent for $`Y_n(x)`$ on a relative-density-one set of primes, just for marks with

~~~math
                       K\sqrt p\lt\mathrm{ord}_p(x)\le(p-1)/2
~~~

that pass **every** count comparison with parameters $`r,b,W(p)`$. If only singletons and two-site progressions are tested, one can take $`W(p)=\lfloor Lp^{1/D}\rfloor`$. For two scales and one progression per entry the two windows are $`Lp^{1/6}/(\log p)^{2/3}`$ and $`Lp^{1/6}`$, respectively. The required exponential bound on the marks passing the comparisons remains open.

To count minors up to a monomial, draw the bipartite graph of the rows and columns of a $`k`$ by $`k`$ minor, joining a pair when that entry contains a progression. A nonzero determinant requires a perfect matching. Its components are therefore balanced, and permuting the rows and columns splits a disconnected determinant into square factors. It suffices to handle connected patterns for $`k\le r`$.

Fix the finite combinatorial data of occupied cells, signs and progression counts. For each of the $`J\le bk^2`$ progressions, the stride and length have $`O(W\log(2W))`$ possibilities since $`(\ell-1)h\le W`$ for length $`\ell\ge2`$. A singleton costs one shape. Choose a spanning tree, distinguish one progression on each tree edge and shift rows and columns by Laurent monomials until all $`2k-1`$ distinguished starts are zero. One solves for the shifts along the tree, each of magnitude $`O_k(W)`$. This only multiplies the determinant by a monomial, and leaves $`J-2k+1`$ starts with $`O_k(W)`$ choices each. Hence the number of connected representatives is

~~~math
              O_{r,b}\!\left(W^{2bk^2-2k+1}(\log(2W))^{bk^2}\right).
~~~

For lengths at most two there are only $`O(W)`$ shapes, eliminating the log factors. Before any denominator clearing the determinant has span at most $`kW`$ and coefficient norm at most $`k![b(W+1)]^k`$, by using the original unshifted representatives.

Suppose the gap fails. Take a nontorsion algebraic unit $`\gamma`$ of arbitrarily small positive log measure $`H`$ and degree $`d`$. It is reciprocal by Smyth's bound. Use $`\alpha=\gamma^2`$ in the field $`\mathbb Q(\gamma)`$ so its reductions are squares and inversion is still induced by a field automorphism. For a representative $`F`$ nonzero at $`\alpha`$, the sum of $`\log p`$ over degree-one prime ideals where it vanishes is at most

~~~math
                    2kWH+d\log\big(k![b(W+1)]^k\big).
~~~

Trim an initial Laurent monomial, which is a unit. Apply the bound at both $`\alpha`$ and $`\alpha^{-1}`$. A native zero holds at both orientations by conjugacy.

In a dyad $`X<p\le2X`$ use an upper window for all $`W(p)`$ there. The excluded prime ideals have total weight at most $`O_{r,b}(L^D H X)+o_{\gamma,L,r,b}(X)`$. Indeed the largest window exponent in the count is $`D-1`$, attained at $`k=r`$. The span term furnishes the extra power of $`W`$ and the log in the window cancels the shape-count loss. The coefficient norm costs only $`O_{r,b}(d\log(2W))`$ per representative, a lower-order total. The two-site version follows without the shape-count loss.

Exclude also the divisors of $`\alpha^j-1`$ with $`1\le j\le K\sqrt{2X}`$. Their total weight is $`O(K^2HX)+o_{\gamma,K}(X)`$, by summing $`d\log2+2jH`$. For the fixed field the degree-one prime ideals in the dyad have total weight $`(1+o(1))X`$ by the prime ideal theorem. Choose $`H`$ sufficiently small in terms of $`r,b,L,K`$ so a positive proportion remains. Each rational prime accounts for at most $`d`$ such ideals. Thus a positive proportion of rational primes in every sufficiently large dyad carry a qualifying mark. Counting ideals before projecting to rational primes keeps the leading exceptional bound independent of $`d`$. [Norm sieve for ordinary geometric sums](../2026-12-15/affine-lines-through-sums-of-two-original-powers.md) · [Degree-one prime ideals and norm estimates](../2026-12-15/when-three-points-on-a-line-force-exponential-cyclic-subset-growth.md#a-sufficient-restriction-on-a-power-of-the-prime)

At the surviving marks all ranks agree with the native ranks and every scale count agrees across orientations. The ordinary support is bounded above by the native one at $`\alpha`$, which is $`O_\gamma(n^d e^{2nH})`$ by the embedding box estimate. Given a proposed exponent $`c>0`$, choose also $`2H<c`$. The growth bound then fails on a positive proportion of primes in each sufficiently large dyad, contradicting a density-one assertion. Conversely a positive gap implies the desired growth on this restricted class by the finite-field theorem, since the specified orders eventually exceed its cutoff. [Breuillard and Varjú, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)
