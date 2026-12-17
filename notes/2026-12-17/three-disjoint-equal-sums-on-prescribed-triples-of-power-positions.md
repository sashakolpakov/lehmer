# Three disjoint equal sums on prescribed triples of power positions

Take $`n`$ labeled elements of any abelian group and let $`Y`$ count their ordinary binary subset sums. Group any $`3m`$ sites into $`m`$ ordered triples. At a prime these may be any triples of positions among $`1,x,\ldots,x^{n-1}`$.

**Theorem.** If $`m=\lfloor n/3\rfloor`$, $`n\ge200`$ and $`Y\le e^{n/55}`$, there are three pairwise disjoint subsets with equal sums and equal cardinality greater than $`m/20`$. Every occupied triple supplies one site to each subset. This holds for every choice of the triples. The three subsets come from three equal-endpoint choices in any specified largest fiber of the map choosing one site per triple, after their common sites have been removed.

If $`\ln Y=o(n)`$, the same three subsets can be made simultaneously balanced in every sufficiently long interval of any prescribed ordering of the triples. In particular they can each have $`(2/3+o(1))m`$ sites. The earlier two-subset estimate permits prescribed cardinalities and bounds the number of partners. The result here synchronizes three disjoint subsets with a prescribed partition of the original positions. [Two disjoint positive subsets of a prescribed size](../2026-12-09/how-many-disjoint-subsets-of-the-same-size-can-have-the-same-sum.md)

## A ternary line gives three equal positive sums

Label the three sites in each triple $`0,1,2`$. A point $`a\in\mathbb F_3^m`$ specifies one site in every triple. A line consists of $`a,a+h,a+2h`$ for $`h\ne0`$. If their group endpoints agree, remove the common site in every coordinate with $`h_i=0`$. In each remaining coordinate the line uses all three different sites, once each. Thus the reduced subsets are disjoint, have equal sums, and each has exactly $`|\mathop{\mathrm{supp}}h|`$ sites.

Set $`\kappa=(7/4)2^{2/3}`$ and $`\gamma=3/\kappa`$. A set in $`\mathbb F_3^k`$ containing no line has size at most $`\kappa^k`$. Indeed the cap-set bound gives at most three times the number of monomials with exponents in $`\{0,1,2\}`$ and total degree at most $`2k/3`$. Evaluating the counting polynomial at $`1/2`$ bounds the latter by $`\kappa^k`$. Cartesian powers of a line-free set stay line-free, so taking powers removes the prefactor three. [Ellenberg and Gijswijt, finite-field progression bound](https://arxiv.org/abs/1605.09223)

Let $`A`$ be any largest fiber of the ternary choice map. Its density in $`\mathbb F_3^m`$ is at least $`1/Y`$. For **every** $`k`$-dimensional ternary linear code $`V\subseteq\mathbb F_3^m`$, some coset has relative $`A`$-density at least $`1/Y`$. If $`Y<\gamma^k`$, that coset contains a line lying entirely in $`A`$. In particular its nonzero direction belongs to the prescribed code.

There is such a code of dimension $`k=\lfloor3m/4\rfloor`$ in which every nonzero word has weight greater than $`m/20`$. Take a random linear map from $`\mathbb F_3^k`$ to $`\mathbb F_3^m`$. Each fixed nonzero input is uniform at the output. The number of outputs of weight at most $`m/20`$ is at most

~~~math
 32^{m/20}(1+2/32)^m=(2^{1/4}\,17/16)^m<3^{m/4}.
~~~

The last inequality follows from $`2\cdot17^4<3\cdot16^4`$. The union bound over nonzero inputs is strictly less than one, which also ensures injectivity for a good map. Now $`\gamma^3=432/343`$, whence $`\ln\gamma>178/2325`$ by $`\ln u\ge2(u-1)/(u+1)`$ for $`u\ge1`$. For $`n\ge200`$ we have $`\lfloor3m/4\rfloor\ge n/4-2\ge 0.24n`$ and $`0.24(178/2325)>1/55`$. Thus $`Y\le e^{n/55}<\gamma^k`$, proving the theorem.

## One collision balanced on many prescribed sets at once

Let $`A`$ be any fiber of ternary density $`\rho>0`$. Let $`\mathcal I`$ be a nonempty collection of sets of triple indices, each with at least $`L`$ indices. Choose $`0<\varepsilon<1/9`$ and put $`k=\lceil\ln(4/\rho)/\ln\gamma\rceil`$. If

~~~math
      2\varepsilon^2 L\ge 2k\ln3+\ln(36|\mathcal I|),             \tag{1}
~~~

then $`A`$ contains an ordered line such that in every $`I\in\mathcal I`$ each of the nine ordered symbol pairs of its first two words has frequency within $`\varepsilon`$ of $`1/9`$. Each of the six unequal pairs determines a different permutation of the three symbols across the three words. Each equal pair marks an inactive triple. Thus within every $`I`$ the fraction of occupied triples is between $`2/3-6\varepsilon`$ and $`2/3+6\varepsilon`$, and each of the six possible assignments of their sites to the three subsets is separately controlled.

For the proof take a uniform random affine map $`T:\mathbb F_3^k\to\mathbb F_3^m`$, with independent uniform linear parts and translations in its output coordinates. For distinct inputs $`u,v`$, the output pair is uniform on $`(\mathbb F_3^m)^2`$. For any prescribed symbol pair and set $`I`$, its count over $`I`$ is binomial with parameter $`1/9`$. Hoeffding's inequality and a union bound over $`I`$, the nine pairs and fewer than $`3^{2k}`$ ordered distinct inputs show that the probability of violating the required frequencies is at most $`18|\mathcal I|3^{2k}e^{-2\varepsilon^2L}\le1/2`$. On the complementary event the map is injective, since distinct inputs realize an unequal pair somewhere.

The random size of $`T^{-1}(A)`$ has mean $`\mu=\rho3^k\ge4\kappa^k`$ and variance at most $`\mu`$, by the same pairwise independence. Chebyshev gives probability at most $`4/\mu<1/2`$ that it has size less than $`\mu/2`$. Thus some map passes both tests. Its preimage has more than $`\kappa^k`$ points and contains a line. Its injective affine image is the required line inside the specified fiber.

For ordered triples and a largest fiber one may take all intervals of length at least $`L`$, with $`|\mathcal I|\le m^2`$ and $`\rho\ge1/Y`$. For $`\ln Y=o(m)`$ one can choose $`\varepsilon\to0`$ and $`L=o(m)`$ satisfying (1), since $`\ln(2Y)+\ln(2m)=o(m)`$. In the other direction, if every equal-endpoint line fails the balance test on at least one prescribed set, (1) fails for $`k=\lceil\ln(4Y)/\ln\gamma\rceil`$. For example the absence of a line balanced on all intervals of length at least $`\delta m`$, with fixed $`\delta,\varepsilon>0`$ and $`\varepsilon<1/9`$, forces a positive exponential rate.

## Many independent directions in the same fiber

Every subset of $`\mathbb F_3^a`$ of density $`\rho>0`$ contains an affine subspace of dimension $`t\ge1`$ provided

~~~math
          t\le a/2,\qquad 28\cdot40^{t-1}(1+\ln(2/\rho))\le a.    \tag{2}
~~~

To prove this, let $`\lambda=1+\ln(2/\rho)`$ and $`k=\lceil\ln(2/\rho)/\ln\gamma\rceil\le14\lambda`$. When $`k\le a`$, a random $`k`$-dimensional affine section contains on average $`\rho3^k\ge2\kappa^k`$ points of the set. The probability of containing more than $`\kappa^k`$ points is at least $`\rho/2`$, since a section contains at most $`3^k`$ points. Each such section contains a full line of the set. There are at most $`3^{2k}`$ lines in a section, and a uniformly chosen line in a uniformly chosen section is a uniform ambient line by affine symmetry. The fraction of ambient lines wholly in the set is therefore at least $`\rho/(2\cdot3^{2k})`$.

Some nonzero direction consequently has at least that fraction of its parallel lines wholly in the set. In the quotient by this direction their images form a set of density $`\rho'\ge\rho/(2\cdot3^{2k})`$, with $`1+\ln(2/\rho')\le\lambda+\ln2+2k\ln3\le40\lambda`$. A flat of dimension $`j`$ in that quotient set lifts in full to a flat of dimension $`j+1`$ in the original set. Condition (2) allows $`t`$ iterations since at each stage the required section dimension is at most $`14\cdot40^{t-1}\lambda\le a/2`$, while the ambient dimension is at least $`a/2`$.

This also gives a flat in the original fiber in which **every** line satisfies the balance test. In the random-affine-map argument take any dimension $`a`$ with $`\rho3^a>8`$ and $`2a\ln3+\ln(36|\mathcal I|)\le2\varepsilon^2L`$. The same two probability estimates give an injective map for which all distinct input pairs pass the frequency test and the preimage of $`A`$ has density at least $`\rho/2`$. Apply (2) in that preimage with $`\rho/2`$. All $`3^t`$ output words have one endpoint; each line separately gives three disjoint equal positive sums after removal of its common sites. For a largest fiber with $`\ln Y=o(m)`$ the dimension $`t`$ can tend to infinity even while $`\varepsilon\to0`$ and $`L=o(m)`$ for all long intervals. For example, put $`z=(1+\ln(4Y)+\ln(36m^2))/m`$, take $`\varepsilon=z^{1/10}`$, $`L=\lceil m z^{1/5}\rceil`$, and $`a=\lfloor\varepsilon^2 L/(2\ln3)\rfloor`$. Then $`a/(1+\ln(4Y))\to\infty`$ and the required inequalities hold eventually.

## Independent disjoint trades spread through every long interval

Suppose the endpoint group has no element of order three, as in $`\mathbb F_p`$ for $`p\ne3`$. Parametrize an affine flat inside a fiber by $`v\in\mathbb F_3^t`$. Its choice at site triple $`i`$ is $`b_i+\ell_i(v)`$, with $`\ell_i`$ a linear functional. Group the nonconstant triples by the unordered pairs $`\{\ell_i,-\ell_i\}`$ in the dual space. **Each nonempty class supports a separate three-way equal-sum trade, and all these trades can be made independently inside the same fiber.**

Indeed for a representative $`\lambda\ne0`$ the contribution of its class is a function $`F_\lambda(s)`$ of $`s=\lambda(v)`$ alone. Sum the common endpoint on each hyperplane $`\lambda(v)=s`$. Each triple outside the class has either a constant choice or a functional independent of $`\lambda`$, whose values occur equally often on the hyperplane. Its total contribution is independent of $`s`$. The class itself contributes $`3^{t-1}F_\lambda(s)`$, proving that $`F_\lambda`$ is constant by cancellation. For $`t=1`$ the only other triples are constant. As $`s`$ runs through its three values, the three subsets on this class are disjoint and each contains one site per triple. Choosing any of the three options independently for every class, and keeping the constant choices, preserves the original endpoint.

For a balanced flat as above each class occurs with frequency within $`9\varepsilon`$ of $`2/3^t`$ on every $`I\in\mathcal I`$. To prove this, put mass $`1/(2|I|)`$ at each of $`\pm\ell_i`$ for $`i\in I`$, counting both masses at zero if necessary. At any nonzero Fourier index $`h\in\mathbb F_3^t`$ its transform is $`(3z_h-1)/2`$, where $`z_h`$ is the fraction of these coordinates with $`\ell_i(h)=0`$. Compare two flat words differing by $`h`$. The three equal symbol pairs each have frequency within $`\varepsilon`$ of $`1/9`$, so $`|z_h-1/3|\le3\varepsilon`$. Fourier inversion bounds each point mass within $`9\varepsilon/2`$ of $`3^{-t}`$. Doubling gives the class frequency.

For $`\ln Y=o(m)`$ one can take a more slowly growing $`t\to\infty`$ so that also $`3^t\varepsilon\to0`$. All $`(3^t-1)/2`$ classes then occur, each at frequency $`(2+o(1))/3^t`$ on **every** interval of length at least $`L=o(m)`$. Their independent choices give $`3^{(3^t-1)/2}`$ distinct words in the original largest ternary fiber. In particular the disjoint supports are interlaced across all those intervals.

## Independent choices on disjoint blocks

Take an integer $`b\le m`$ with $`Y<\gamma^{\lfloor3b/4\rfloor}`$ and divide the triples into $`t=\lfloor m/b\rfloor`$ disjoint blocks of size $`b`$. On each block the ternary choice map has at most $`Y`$ endpoints. The code argument gives three distinct disjoint subsets there, each of size greater than $`b/20`$ and of the same sum. Making one of the three choices independently on every block produces $`3^t`$ distinct ordinary words at a common endpoint. Every choice has the same cardinality, and the union of the possible sites covers more than $`3bt/20`$ positions. One can take $`b=O(1+\ln Y)`$ whenever that width fits. This supplies many independent collisions with a lower bound on the number of sites each collision changes.

For consecutive powers there is also an integral consequence. Assign the labels of triple $`i`$ to exponents $`i,i+m,i+2m`$, for $`0\le i<m`$. Suppose a monic integral polynomial $`P`$ divides all difference polynomials between the words of the chosen ternary fiber. For the active index set $`S`$ of any line above, summing its three disjoint word polynomials gives

~~~math
             (1+X^m+X^{2m})\sum_{i\in S}X^i .
~~~

The three word polynomials agree modulo $`P`$, so their sum is zero in $`\mathbb F_3[X]/(\overline P)`$. Since $`1+X^m+X^{2m}=(X^m-1)^2`$ in characteristic three, the polynomial $`Q=\overline P/\gcd(\overline P,(X^m-1)^2)`$ divides $`\sum_{i\in S}X^i`$ in $`\mathbb F_3[X]`$. For the direction space $`V`$ of a whole flat in that fiber this yields the simultaneous constraints

~~~math
             Q\ \bigm|\ \sum_{i=0}^{m-1}h_i h'_iX^i
                        \qquad(h,h'\in V).                         \tag{3}
~~~

Indeed $`h_i^2`$ indicates the nonzero coordinates in characteristic three. Apply the line condition to $`h+h'`$, $`h`$, and $`h'`$ and subtract, using invertibility of two. These constraints apply, for example, to native equalities at an algebraic unit. The direct finite-group bounds above require only the observed endpoints. A general obstruction to these disjoint three-way partitions at every eligible prime remains open.
