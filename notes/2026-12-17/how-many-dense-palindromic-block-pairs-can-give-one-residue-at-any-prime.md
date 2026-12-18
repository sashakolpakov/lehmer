# How many dense palindromic block pairs can give one residue at any prime?

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Let $`Y`$ count the ordinary binary subset sums on the first $`n`$ powers of $`x`$, and put $`g=(\ln Y)/n`$. This note bounds the maximum number of different pairs of endpoint values giving one prescribed sum. The two binary blocks can be dense and can overlap.

Let $`\mathcal A,\mathcal B`$ be families of zero-one polynomials supported on $`[0,N)`$ with prescribed reflection laws

~~~math
 A(T^{-1})=\epsilon_A T^{-c_A} A(T),\qquad
 B(T^{-1})=\epsilon_B T^{-c_B} B(T).
~~~

The signs and integer centers are fixed within each family, and $`(\epsilon_A,c_A)\ne(\epsilon_B,c_B)`$. For binary palindromes the signs are positive and $`c`$ is twice the center of the block. A translated block is recorded at its actual exponents. Write $`R`$ for the maximum, over $`y\in\mathbb F_p`$, of the number of distinct ordered residue pairs $`(A(x),B(x))`$ whose sum is $`y`$.

* At every eligible prime, if $`N=n`$ and $`R>\exp(4\cdot10^{-7}n)`$ then $`Y>\exp(n/55)`$. For disjoint binary supports the same implication holds with $`10^{-7}`$.
* For every fixed $`a>1`$ there are constants $`c_a,s_a>0`$. At every sufficiently large eligible prime with $`g\le s_a`$, let $`K`$ be any positive integer satisfying $`K\le c_a/(g\ln(1/g))`$. Then at $`N=Kn`$,

~~~math
                              \ln R\le n g^a .                             \tag{1}
~~~

  Thus a single fiber exceeding the right side in log size at an allowed span forces $`g>s_a`$. The bound continues to hold for any fixed bound on the absolute coefficients of the two families, on decreasing $`s_a`$.
* The bound (1) also holds for arbitrary binary families whose pairs of evaluations $`(A(x),A(x^{-1}))`$ and $`(B(x),B(x^{-1}))`$ lie on two affine lines of distinct, finite slopes. These lines can be selected at the given prime. More generally, suppose these second evaluations are functions $`f(A(x))`$ and $`h(B(x))`$. If for a given sum $`y`$ every value of $`v\mapsto f(v)+h(y-v)`$ on the available pairs has at most $`D`$ preimages, then the multiplicity at $`y`$ is at most $`D\exp(ng^a)`$.

For a positive estimate directly on the original word, take $`N=Kn`$ with any positive integer $`K`$. If $`R\ge Y^\eta`$ for some $`0<\eta\le1`$, then at every sufficiently large eligible prime

~~~math
             \frac{\ln Y}{n}\ \gg\ \frac{1}{K\ln(2K/\eta)} .                  \tag{3}
~~~

The implied constant is absolute for the binary families. Both the lag and the two families may be selected at the given prime. A fixed positive power of the original endpoint count in a single fiber at bounded $`K`$ suffices for exponential growth on the original $`n`$ sites.

Earlier tests lift a single incompatible sparse or progression collision at every prime, and a single dense palindrome collision over long intervals on a density-one set of primes. Here all primes are retained and multiplicities are counted on a longer window than the word whose growth is asserted. [Progression and sparse tests](short-subset-sums-on-a-multiplicative-coset-at-the-original-prime.md) · [Density-one theorem](../2026-12-16/long-dilations-of-differences-of-symmetric-binary-blocks.md)

## Reading the same fiber at a reciprocal unit

We first establish the lift needed on a window of $`Kn`$ sites. Choose

~~~math
 w=\left\lfloor\frac1{16(K+2)g}\right\rfloor,\qquad
 k=\lfloor(\ln p)/w\rfloor .
~~~

Take $`c_a`$ small and then $`s_a`$ small. Uniformly for the allowed $`K`$ we may assume $`w\ge20\ln(16(K+2))`$, and also $`K e^{-w}=o(g^a)`$ as $`g\to0`$. Indeed $`K+2\le3K`$ and $`w\ge\ln(1/g)/(48c_a)-1`$. All estimates below are uniform under these restrictions.

At each integer $`t`$ from $`N`$ to $`N+k+1`$ use the evaluation kernel lattice of integer coefficient vectors at $`x`$. Minimize $`\log\det M-w\,\mathrm{rank}(M)`$ over primitive sublattices, choosing maximal rank among minimizers. Write $`V_t`$ for its span. The codimension is at most $`k`$. Every rank-$`j`$ sublattice in the projection of the kernel off $`V_t`$ has determinant greater than $`e^{wj}`$ for $`j>0`$. Padding on either side preserves the spans inclusively. These statements are the lattice comparisons in the variable-width argument. [Lattice comparisons and the plateau](../2026-12-15/when-three-sums-of-powers-force-exponential-growth-at-the-original-prime.md#a-lift-using-the-observed-largest-atom)

Here full dimension is impossible even when $`K`$ grows. Otherwise the covering bound gives representatives of all $`p`$ residues of one-norm at most $`2e^w t`$. With independent uniform digits on $`[0,Q)`$ for $`Q=2^{2w}`$, thickening the translates of a largest fiber then gives its negative log probability at least $`\ln p-4t\sqrt{e^w/Q}`$. This is the same volume bound in the cited argument, valid for any $`t`$. As $`t\le(K+1)n`$ for sufficiently large primes, the lower bound exceeds $`n/2`$, using $`\ln p/n\to\ln2`$ and $`\sqrt{e^w/Q}\le e^{-0.19w}`$. On the other hand these digits split into $`2w`$ binary planes, and each plane into at most $`K+1`$ consecutive blocks of width at most $`n`$. In every block some endpoint has probability at least $`1/Y`$. Independence gives an upper bound $`2w(K+1)ng\le n/8`$ on the negative log of the largest digit probability after summation. [Covering inequality, Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/abs/2610.29238)

Thus the codimensions are between one and $`k`$ and nonincreasing by the two padding inclusions, since a nonzero polynomial space together with its shift gains at least one dimension. At one unchanged codimension the earlier plateau proof gives $`V_t`$ consisting of the appropriate consecutive multiples of one primitive integer polynomial $`P_0`$ with $`P_0(x)=0`$. Indeed equality in the dimension increase forces this polynomial basis, and $`V_t\cap\mathbb Z^t`$ is contained in the modular kernel since the minimizing lattice has determinant strictly below $`p`$. [Plateau proof](../2026-12-15/a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#a-common-integer-factor-for-short-modular-relations)

In a single modular fiber take coefficient vectors from coordinate intervals of length at most $`L`$ on $`m`$ sites of $`[0,N)`$, keeping the remaining coordinates fixed. The vectors lie in a ball of radius $`L\sqrt m/2`$ and project into a single translate of the projected lattice. The Gaussian mass of any translate is bounded by the centered mass by Poisson summation. At squared Gaussian scale $`e^w`$, the rank and determinant estimates and the Gaussian bound give the following upper bound on the log number of distinct projections:

~~~math
 \frac{\pi L^2m}{4e^w}
       -k\ln\!\left(1-\exp[-e^w/(2e)]\right).                            \tag{2}
~~~

The centers of the coefficient intervals may be nonzero. Translation to the center of the ball just changes the lattice translate. [Gaussian fiber bound](../2026-12-15/when-three-sums-of-powers-force-exponential-growth-at-the-original-prime.md#a-lift-using-the-observed-largest-atom) · [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238v2#page=20)

Apply (2) first to the original binary word, so $`m=n`$ and $`L=1`$. The number of pairs of modular endpoints and projections within their fibers is at most $`\exp(n(g+O(e^{-w})))<2^n`$ for sufficiently small $`g`$. Thus $`P_0`$ divides a nonzero ordinary signed word difference. Every irreducible factor of $`P_0`$ marked at $`x\ne0`$ is a monic unit polynomial up to sign, by the extreme nonzero coefficients of this difference. Take such a factor $`P`$ and a complex root $`\alpha`$. Equal projections in a fiber imply equal values at $`\alpha`$. It follows that the native width-$`n`$ log support per site is at most $`g+O(e^{-w})`$. A cyclotomic factor is excluded by the lower bound $`1/5`$ for the log support rate on distinct roots of unity, since the native order is at least the reduced order. A nonreciprocal factor is excluded by the positive uniform native bound for nonreciprocal units. Therefore $`\alpha`$ is nontorsion and the field automorphism $`\iota(\alpha)=\alpha^{-1}`$ exists. [Cyclotomic and nonreciprocal exclusion](../2026-12-15/a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#a-common-integer-factor-for-short-modular-relations)

Return to $`m=N`$ with $`L`$ fixed. Equation (2) is $`O_L(Kne^{-w})\le ng^a`$. In each modular fiber the number of different values at $`\alpha`$ obeys the same bound after taking its logarithm. A single native value also determines the reading at $`x^{-1}`$ by applying $`\iota`$ and reducing at $`\alpha\mapsto x`$.

## Separating the two dense blocks

In a fiber of $`A(x)+B(x)`$, the coefficient vectors of $`A+B`$ lie in intervals of length at most two, including at overlaps. To see why its native value determines the pair, write $`u=A(\alpha)`$ and $`v=B(\alpha)`$. Knowing $`u+v`$ also gives

~~~math
                \iota(u+v)=\epsilon_A\alpha^{-c_A}u+
                              \epsilon_B\alpha^{-c_B}v.
~~~

The two coefficients are different because $`\alpha`$ is nontorsion. The two equations determine $`u,v`$, hence their reductions. This still works if the two coefficients become equal after reduction. For the modular line and function versions, each native value instead determines $`A(x^{-1})+B(x^{-1})=f(A(x))+h(y-A(x))`$. By hypothesis this leaves at most $`D`$ choices of the pair, with $`D=1`$ for distinct affine slopes. This proves (1) and its extensions.

To prove (3) for all $`K`$, use the same definition of $`w`$ without assuming the upper bound on $`K`$. If $`g`$ exceeds a fixed small absolute threshold, (3) follows directly. If $`w<20\ln(16(K+2))`$, its definition already gives $`g\gg 1/(K\ln(2K))`$. Otherwise the volume contradiction above applies. The width-$`n`$ error from (2) is at most an absolute constant times $`e^{-w}`$, tiny enough to exclude torsion and nonreciprocal factors at the stated lower bound on $`w`$. The binary box at $`N`$ has $`L=2`$, giving $`\ln R\le CKn e^{-w}`$. With $`u=1/((K+2)g)`$, the hypothesis implies $`\eta\le C'K(K+2)u e^{-u/16}\le C''K^2e^{-u/32}`$, as $`w\ge u/16-1`$. Taking logarithms proves (3).

For the numerical bound at $`N=n`$ use the existing plateau at $`w=12`$ for $`g\le1/55`$. The proof gives a reciprocal nontorsion marked $`\alpha`$ and bounds the log number of projections by $`10^{-7}n`$ for binary vectors in one residue. Its squared Gaussian scale is $`2^{24}`$. The radius term is multiplied by four when the coordinate intervals have length two, and its other term is unchanged and positive. This yields the claimed $`4\cdot10^{-7}n`$ bound, or the original $`10^{-7}n`$ for disjoint sites. The elementary estimate $`Y\ge n+1`$ covers $`n\le255`$. [Fixed-scale fiber calculation](../2026-12-15/a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#a-common-integer-factor-for-short-modular-relations)

A uniform positive exponent for every high-order multiplier would follow if all sufficiently slow inputs had a fiber violating one of these estimates. The existence of such a fiber remains open.
