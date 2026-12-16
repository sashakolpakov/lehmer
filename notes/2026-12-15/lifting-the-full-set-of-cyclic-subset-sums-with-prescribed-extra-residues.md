# Lifting the full set of cyclic subset sums with prescribed extra residues

Let $`p`$ be prime, $`n=\lceil\log_2 p\rceil`$, and let $`S`$ consist of the sums of subsets of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$, for $`x\ne0`$. Write $`Y=|S|`$. A word means a binary polynomial of degree below $`n`$, including zero.

**Theorem.** Fix nonnegative $`s`$, a positive integer $`h`$, and $`\epsilon>0`$. There exists $`\delta>0`$ such that, apart from $`O_{s,h,\epsilon}(X^\epsilon)`$ primes $`p\le X`$, the following holds simultaneously for all $`x`$ with $`Y\le p^\delta`$ and all choices of $`s`$ additional residues $`y_1,\ldots,y_s`$. There exist a number field, a prime of that field over $`p`$, an algebraic unit $`\alpha`$ reducing to $`x`$, and elements $`\beta_i`$ integral at that prime reducing to the prescribed $`y_i`$, with both properties below.

* Every binary word represents the same labeled endpoint at $`x`$ as at $`\alpha`$, under a single bijection of the two endpoint sets.
* Replace any endpoints by their lifts and any $`y_i`$ by $`\beta_i`$. Every integer polynomial relation of total degree at most $`h`$ and sum of absolute coefficients at most $`h`$ holds in the field exactly when it holds modulo $`p`$. All these tests use the same lift. There is no bound on how many relations are tested.

No order condition is needed. The degree of the unit and the prime set may vary as in the statement. The additional residues can be chosen after seeing the entire endpoint set. The result gives a ring model for bounded tests on a structured set of size up to a small power of $`p`$. General rectification theorems for arbitrary subsets of a prime field use a bound on the size of the input set. [Grosu, *Fp is locally like C*](https://doi.org/10.1112/jlms/jdu007)

## Stopping at the first width with too many sums

Work on a dyad $`X<p<2X`$ with $`X`$ a power of two, so the width $`n`$ is fixed. Let $`B=(2X)^\delta`$ with $`0<\delta<1/2`$ and $`k=\lfloor\log_2 B\rfloor+1`$. For sufficiently large $`X`$ we have $`k\le n`$. Since $`2^k>B`$, every $`x`$ under consideration satisfies a nonzero signed relation on its first $`k`$ sites. Strip an initial monomial and fix the leading sign. The result is monic with constant coefficient $`\pm1`$. The total number of algebraic roots of all these polynomials is at most $`k3^k\ll kB^{\log_2 3}`$. Each root is an algebraic unit of degree at most $`k`$ and all its conjugates have magnitude at most two, by the geometric-series bound for a monic signed polynomial. At least one such root reduces to $`x`$. One can choose a prime of its number field over $`p`$ by lying over the reduction map from its monogenic order.

For each root $`\alpha`$ form the native sets $`S_j(\alpha)`$ of binary sums at widths $`j\le n`$. Stop at the first $`j`$ with $`|S_j(\alpha)|>B`$, or at $`n`$ if there is no such width. The set at the stopping width has at most $`2B`$ elements, since adding a site at most doubles the count. Exclude the primes dividing the nonzero absolute norms of differences of two distinct elements at this one width. There are at most $`4B^2`$ differences per root. At every embedding their magnitudes are at most $`2n2^n`$, so each nonzero norm has logarithm $`O(n^2)`$. Each therefore excludes at most $`O(n^2)`$ primes. The total cost is

~~~math
                      O\bigl(n^3 B^{2+\log_2 3}\bigr).
~~~

At any remaining prime, a root which crossed $`B`$ cannot reduce to a slow mark. Its distinct sums at that width inject into $`S`$. Every other root has at most $`B`$ native endpoints at the full width, and they inject into $`S`$ and cover it word by word. In the rest of the proof the retained catalogue consists only of these latter roots. Their endpoint counts are bounded before the choice of a prime or of the additional residues. [Earlier stopping argument for labeled word partitions](../../research/lehmer-mahler-measure/exact-word-relations-from-a-reflected-resultant-bound.md#exact-partitions-on-almost-all-primes-at-the-original-allowance)

## Keeping all equations at one prime

Fix a retained root. Regard the endpoints in $`E=S_n(\alpha)`$ as coefficients, and let $`Z=(Z_1,\ldots,Z_s)`$ stand for the additional residues. Substituting endpoints into the allowed integer polynomials gives a finite family $`\mathcal F`$ of polynomials in $`Z`$ of degree at most $`h`$ over $`\mathbb Z[\alpha]`$. A test uses at most $`h`$ monomials and at most $`h^2`$ individual endpoint occurrences. Thus $`|\mathcal F|\ll_{s,h}(1+B)^{h^2}`$. Each coefficient is an algebraic integer, and its magnitude at any embedding is bounded by $`h(n2^n)^h`$.

We give the details for realizing all equations at the specified residue point. We may exclude $`B^{O_{s,h}(1)}n^{O_{s,h}(1)}`$ primes per root. For a remaining prime of the root field, let $`R`$ be its local discrete valuation ring, with fraction field $`K=\mathbb Q(\alpha)`$ and residue field containing $`\mathbb F_p`$. Let $`\mathcal F_0`$ consist of the equations in the family vanishing at the given residue point $`y`$.

There are $`J=\binom{s+h}{s}`$ coefficient columns. Exclude the primes dividing norms of all nonzero minors of size at most $`J`$ of rows from $`\mathcal F`$. These exclusions work for every possible subfamily. A basis of the coefficient rows of $`\mathcal F_0`$ over $`K`$ now has a pivot minor invertible in $`R`$. By Cramer's rule these at most $`J`$ equations generate all the others by $`R`$-linear combinations.

For each possible list of at most $`J`$ basis equations, run Buchberger's algorithm over $`K`$ in a fixed graded monomial order, normalizing each nonzero remainder to leading coefficient one. Exclude the primes dividing the norms of the nonzero numerators and denominators used in its field arithmetic, expressing them as algebraic integers by ordinary fraction arithmetic from the input coefficients. There is a uniform bound depending only on $`s,h`$ for the number of field operations on each list. Indeed each newly adjoined leading monomial is indivisible by every earlier leading monomial. The degree of the next remainder is at most twice the previous maximum. The tree of possible sequences is finitely branching under these bounds and has no infinite branch by Dickson's lemma. Its depth is therefore bounded. With the degrees bounded, each polynomial division takes boundedly many steps by descent of the leading monomial. Processing each pair once gives the claimed uniform bound, including lists with no nonzero remainder.

There are at most $`(1+|\mathcal F|)^J`$ lists up to a factor depending only on $`J`$. Each integer numerator or denominator is obtained by boundedly many additions, subtractions and multiplications starting from the bounded input coefficients and one. Its nonzero absolute norm has logarithm $`O_{s,h}(n^2)`$. This proves the asserted bound on excluded primes independently of the residue tuple.

All nonzero divisors in the calculation are now units in $`R`$. The same divisions and reductions of pairs take place over $`R`$. They give a monic Gröbner basis of the ideal $`I`$ of the selected equations in $`R[Z]`$. In particular $`R[Z]/I`$ is free over $`R`$ on the standard monomials. Division gives spanning over $`R`$, and independence follows already over $`K`$. If the selected family is empty the polynomial ring itself has this property.

The affine $`R`$-scheme defined by $`I`$ is thus flat and of finite type. Its special fibre contains the specified point $`y`$. Flat going down gives a point of the generic fibre specializing to $`y`$. One can choose such a point closed in the generic fibre by the closed-point specialization lemma. Its residue field is a finite extension of $`K`$. A valuation ring witnessing the specialization gives a prime of that number field over the chosen prime of $`K`$, at which the coordinates $`\beta_i`$ are integral and reduce to $`y_i`$. In fact a valuation ring of a number field extending this nontrivial discrete valuation is the local ring at a prime over it. Every equation in $`\mathcal F_0`$ vanishes at this point, and each remaining test has nonzero reduction at $`y`$. This proves the simultaneous assertion, including the specified residues. [Going down for flat maps](https://stacks.math.columbia.edu/tag/00HS) · [Closed points in fibres, Lemma 37.52.4](https://stacks.math.columbia.edu/tag/053U) · [Valuations witnessing specialization](https://stacks.math.columbia.edu/tag/01J8)

Summing the exclusions over the catalogue costs $`n^{O_{s,h}(1)}B^{O_{s,h}(1)}`$ per dyad. Choosing $`\delta`$ sufficiently small and summing dyads proves the stated $`O(X^\epsilon)`$ exception count. This has the same order of exceptional-prime quantifiers as the ordinary binary-word formulation of the gap problem. That formulation additionally imposes a lower bound on the multiplicative order and asks for an exponential bound on $`Y`$. [Breuillard and Varjú, Theorem 4](https://doi.org/10.19086/da.8306)

## A product test at the original word width

There is an absolute $`c>0`$ such that, simultaneously for **all** shifts $`a,b\in\mathbb F_p`$ at every surviving slow mark,

~~~math
                        |(S+a)(S+b)|\ge cY^{5/4}.                      \tag{1}
~~~

For this conclusion alone the exceptional count in a dyad is at most $`O(n^{O(1)} B^{12+\log_2 3})`$, with absolute constants. In particular for every $`\epsilon>0`$ one can take any fixed $`0<\delta<\min(1/2,\epsilon/(12+\log_2 3))`$. If any pair of shifts violates (1), the ordinary subset sums themselves satisfy $`Y>p^\delta`$ outside $`O_\epsilon(X^\epsilon)`$ primes. For the two-factor cardinality bound itself, Zhi gives an exponent $`49/38-o(1)`$ directly over finite fields for sets of size at most the square root of the characteristic. Distinct shifts reduce to that result by translation and scaling. Equal shifts use the constant site as below. Here the lifting argument also preserves the entire labeled partition into equal products. [Zhi, §1.2(A)](https://arxiv.org/pdf/2611.24034#page=3)

To see the explicit cost, two translated products for endpoints $`u,v,u',v'`$ coincide precisely when

~~~math
                (v-v')a+(u-u')b+uv-u'v'=0 .
~~~

Preserve the ranks of the coefficient and augmented matrices of any collection of these rows. Their minors have size at most three, hence use at most twelve native endpoints. Each nonzero minor has log absolute norm $`O(n^2)`$ as above. Discarding the prime divisors for all such minors and all catalogue entries costs the indicated amount. At any surviving prime all the equations valid at $`(a,b)`$ can be solved over $`R`$ with lifts of these same shifts. Choose independent coefficient columns and pivot rows, lift free coordinates arbitrarily, and solve by the unit pivot minor. Equality of the augmented and coefficient ranks gives every remaining equation. Every false equation stays false by reduction. In the case $`a=b`$ one may add the row $`a-b=0`$ to impose equality on the lifts at the same cost. Even without this extra row the complex bound below holds for all lifts.

For a finite $`A\subset\mathbb C`$, put $`D=A(A+1)`$. For $`u\in A\setminus\{0\}`$ and $`v\in(A+1)\setminus\{0\}`$ take the line through the points $`(u(t+1),vt)`$ for $`t\in A`$. Both coordinates belong to $`D`$. Its intercept is $`-v`$ and its slope is $`v/u`$, so these lines are distinct and each has $`|A|`$ points. The complex Szemerédi–Trotter theorem gives

~~~math
 |A|^3\ll |D|^{4/3}|A|^{4/3}+|D|^2+|A|^2,
 \qquad |D|\gg |A|^{5/4}
~~~

for large $`|A|`$, with a reduced absolute constant covering nonempty small sets. For distinct complex shifts $`a,b`$ apply this to $`A=(E+a)/(b-a)`$. For equal shifts take $`A=a+E'`$ where $`E'`$ uses all sites except the constant bit. Then $`A,A+1\subseteq E+a`$ and $`|A|\ge |E|/2`$. The preserved product equalities give (1) back at the prime. [Tóth, point-line incidences in the complex plane](https://arxiv.org/abs/math/0305283)

More generally, for each fixed $`j\ge1`$ there is a constant $`c_j>0`$ such that on making $`\delta`$ sufficiently small in terms of $`j,\epsilon`$, all shifts $`a_1,\ldots,a_j`$ simultaneously satisfy

~~~math
              \left|\prod_{i=1}^j(S+a_i)\right|
                   \ge c_j Y^{3/2-2^{-j}}.                            \tag{2}
~~~

Use the full theorem with $`s=j`$ and $`h`$ large enough to compare any two expanded products. Over $`\mathbb C`$ let $`D_i`$ be the product set through factor $`i`$. For $`u,v\in D_{i-1}\setminus\{0\}`$ the points $`(u(t+a_i),v(t+a_i+1))`$ for $`t\in E'`$ lie in $`D_i^2`$. Their lines have distinct pairs of slopes and intercepts $`v/u,v`$. The same incidence bound now gives $`|D_i|\gg |D_{i-1}|^{1/2}Y^{3/4}`$: the point term alone would give $`|D_i|\gg |D_{i-1}|Y^{1/2}`$, which suffices since $`|D_{i-1}|\ge Y`$ by fixing nonzero values in the other factors. The line term is absorbed for large $`Y`$. Starting at $`|D_1|=Y`$ proves (2), with bounded sizes absorbed into $`c_j`$.

These estimates restrict what can happen at a multiplier with few ordinary sums. A uniform exponential lower bound for the sums at multipliers satisfying all the product estimates remains open.
