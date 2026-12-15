# The exact Mahler and determinant minima for five-term hosts

Let $`\lambda=1.1762808182\ldots`$ be the largest real root of

~~~math
 L(X)=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1.
~~~

**The smallest Mahler measure greater than one among all integer polynomials with at most five nonzero coefficients is $`\lambda`$.** In fact, the only measure in $`(1,6/5]`$ is $`\lambda`$. Up to overall sign, monomial factors, $`X\mapsto-X`$ and $`X\mapsto X^g`$ with $`g\ge1`$, the complete list in this interval consists of two polynomials,

~~~math
 X^{12}-X^7-X^6-X^5+1=\Phi_6(X)L(X),\qquad
 X^{14}-X^{11}-X^7-X^3+1=\Phi_{10}(X)L(X).
~~~

The generating function by degree of all monic hosts with nonzero constant coefficient, at most five terms and $`1<M\le6/5`$ is therefore

~~~math
 \frac{2z^{12}}{1-z^{12}}+\frac{2z^{14}}{1-z^{14}}.
~~~

In each of the two families the sign change in $`X`$ gives a second, distinct polynomial before every power substitution. The families remain disjoint because their normalized exponent sets differ. Counting instead the distinct admissible irreducible factors with such a cyclotomic multiple gives the polynomial $`2z^{10}`$.

Among **irreducible** integer polynomials with at most five terms, the smallest measure above one is $`1.20261674368860\ldots`$, the largest real root of $`X^{14}-X^{12}-X^7-X^2+1`$. Among the normalized hosts below $`61/50`$, the only irreducible candidates are this polynomial and $`X^{10}-X^6-X^5-X^4+1`$, together with their sign changes in $`X`$. Their measures lie on opposite sides of $`241/200`$, as certified below. A reducible polynomial stays reducible after power substitution.

There is also an exact minimum for the determinant problem. Let $`P`$ be monic, irreducible, reciprocal and noncyclotomic of degree $`d`$, with no root-of-unity quotient between distinct roots. Suppose some cyclotomic product $`C`$, possibly one, makes $`CP`$ have at most five terms. For the Gram determinant $`\Delta_k`$ of the coefficient vectors of $`P,XP,\dots,X^{k-1}P`$,

~~~math
 \min_P \frac{\Delta_{d^2}(P)}{\Delta_{d^2-1}(P)}
 =\frac{29968795561458211947615}{20148679502331732000352}
 =1.4873826127\ldots .
~~~

Equality occurs precisely at $`L(X)`$ and $`L(-X)`$. The cyclotomic cofactor hypothesis ensures $`M(CP)=M(P)`$. For a general cofactor the measure of the host can grow independently of that of the factor. [Gram determinant lower bound](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## Why the search is finite

For $`M(F)\le61/50`$ both endpoint coefficients of $`F`$, after removing a monomial, have magnitude one. By multiplicativity and Smyth's theorem every irreducible factor is reciprocal up to sign, because a nonreciprocal nontorsion factor has measure at least the real root of $`X^3-X-1`$, greater than $`61/50`$. Thus the host is reciprocal up to sign. A unit binomial is cyclotomic. A reciprocal trinomial has form $`X^{2g}+bX^g+1`$, with measure one or at least $`(3+\sqrt5)/2`$. The exact reciprocal quadrinomial minimum exceeds $`3/2`$ and covers both signs of reversal. A five-term host must have positive reversal sign because the central term is nonzero. Normalizing the leading sign, centering the frequencies and removing their common divisor gives

~~~math
 F_{u,v,a,b}=X^{2u}+aX^{u+v}+bX^u+aX^{u-v}+1,
 \qquad 0\lt v\lt u,\quad \gcd(u,v)=1,\quad ab\ne0.
~~~

Power substitution preserves Mahler measure. For the determinant problem a power substitution of exponent $`g>1`$ would force two distinct roots of $`P`$ whose quotient has order dividing $`g`$, since every nontorsion root of $`CP`$ belongs to $`P`$. Hence $`g=1`$ there. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169) · [Quadrinomial catalogue](../2026-12-14/the-degree-cutoff-for-reciprocal-polynomials-with-three-coefficient-runs.md)

At $`M\le6/5`$ we have $`|a|\le4`$, $`|b|\le7`$, and $`u\le69`$ for $`|a|=1`$ or $`u\le159`$ otherwise. At $`M\le61/50<5/4`$ we may use the larger box $`|a|\le5`$, $`|b|\le7`$, $`u\le224`$. These uniform degree bounds come from the specialization error of a two-variable logarithmic integral. [Five-term degree cutoff](a-degree-318-cutoff-for-five-term-reciprocal-polynomials-at-six-fifths.md)

## A certified product sieve

For dyadic $`q`$ let $`z`$ run through the $`q`$ roots of $`z^q=-1`$. Factoring $`F`$ over its roots $`\alpha`$ gives

~~~math
 \prod_{z^q=-1}|F(z)|=\prod_{F(\alpha)=0}|1+\alpha^q|\le 2^{2u}M(F)^q.
~~~

Each sampled value is the absolute value of $`b+2\cos(\pi uj/q)+2a\cos(\pi vj/q)`$ for odd $`j`$ modulo $`2q`$. Conjugation halves the grid. The verifier rounds $`2^{26}\cos(\pi i/q)`$ downward at 80-bit MPFR precision and takes the integer floor. Division of $`i`$ by $`q`$ is exact, and the total approximation error is less than two integer units. Subtracting $`2(1+|a|)`$ units from the approximate absolute value gives a lower bound at scale $`2^{25}`$. A nonpositive lower bound leaves the host for the next grid. For a positive bound, truncating the binary significand to ten bits and rounding its base-two logarithm down to a multiple of $`1/256`$ gives an integer lower bound on the logarithm in these units. The filter compares to $`68q+256(2u)`$ for $`6/5`$ and $`74q+256(2u)`$ for $`61/50`$. The two slopes are upper bounds because $`6^{256}<2^{68}5^{256}`$ and $`61^{256}<2^{74}50^{256}`$. [Executable sieve and exact comparisons](verify_reciprocal_five_term_census.cpp)

| Threshold | Initial | $`q=64`$ | $`256`$ | $`1024`$ | $`4096`$ | $`16384`$ | $`32768`$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $`6/5`$ | 691,376 | 602,936 | 61,122 | 3,000 | 28 | 28 | 28 |
| $`61/50`$ | 2,142,980 | 2,018,544 | 528,056 | 60,974 | 35,480 | 35 | 34 |

FLINT factors every survivor over the integers and identifies the cyclotomic factors. Each final list contains twenty fully cyclotomic hosts. Every other host has just one noncyclotomic factor, with multiplicity one. The table gives one representative per $`X\mapsto-X`$ pair in the larger list. The third column gives the degree of its noncyclotomic factor $`P`$. The last column is rounded for readability. The verifier computes each ratio as an exact fraction and compares it by integer arithmetic.

| $`(u,v)`$ | $`(a,b)`$ | $`d`$ | In the $`6/5`$ sieve's final list | $`R_{d^2}(P)`$ |
| --- | --- | ---: | --- | ---: |
| $`(5,1)`$ | $`(-1,-1)`$ | 10 | No | 1.59394204 |
| $`(6,1)`$ | $`(-1,-1)`$ | 10 | Yes | 1.48738261 |
| $`(7,4)`$ | $`(-1,-1)`$ | 10 | Yes | 1.48738261 |
| $`(7,5)`$ | $`(-1,-1)`$ | 14 | Yes | 1.53064544 |
| $`(9,1)`$ | $`(1,-1)`$ | 16 | No | 1.56718700 |
| $`(9,8)`$ | $`(-1,-1)`$ | 10 | No | 1.59394204 |
| $`(10,9)`$ | $`(-1,-1)`$ | 14 | Yes | 1.52580183 |

For each noncyclotomic survivor of the $`6/5`$ sieve write $`P(X)=X^{d/2}S(X+X^{-1})`$. Exact rational sign changes of $`S`$ bracket $`d/2-1`$ distinct roots in $`(-2,2)`$ and its final root in $`(2,3)`$ or $`(-3,-2)`$. Testing the sign at $`\pm61/30=\pm(6/5+5/6)`$ puts the final root inside that threshold precisely for $`(6,1)`$ and $`(7,4)`$ and their sign changes. The two degree-fourteen factors exceed $`6/5`$ even though one has measure $`1.2000265239\ldots`$. In the two qualifying rows the trace test also gives a unique root of largest modulus. Irreducibility then rules out a root-of-unity quotient between distinct conjugates, since an automorphism taking the first root to the largest would take the second to another root of the same modulus. This verifies admissibility of both minimizers. For the two irreducible rows of the larger list, the same trace test at $`\pm(241/200+200/241)`$ gives a smaller exterior modulus for $`(7,5)`$ and a larger one for $`(5,1)`$.

For the determinant comparison, the code constructs the exact autocorrelations of each factor and applies fraction-free symmetric Levinson recursion. Equivalently, a monic prediction polynomial of order $`k`$ is obtained by adding a multiple of the reversal of the previous prediction polynomial to its shift, choosing that multiple to make the result orthogonal to the constant. Its squared norm is the preceding norm times one minus the square of the multiplier. The squared norm at order $`k`$ is $`\Delta_{k+1}/\Delta_k`$ by the Gram projection formula. The code checks divisibility at every integer division. Since the reference ratio is strictly below $`(61/50)^2`$, all hosts above the larger threshold have strictly larger ratio when their cofactor is cyclotomic. The table and the degree cutoff complete the determinant minimum. In particular, every such $`P`$ of degree at least seventeen has $`M(P)>61/50`$ and $`R_{d^2}(P)>(61/50)^2`$.

At the determinant threshold $`s=(61/50)^2=3721/2500`$, let $`B_d`$ count the distinct admissible degree-$`d`$ polynomials in this class with $`R_{d^2}(P)\le s`$. Exactly the two degree-ten factors pass. Thus the ordinary degree generating function for the determinant test itself is

~~~math
                          \sum_{d\ge1} B_d z^d=2z^{10}.
~~~

To reproduce both lists with FLINT 3, MPFR 4.2 and GMP installed, run these commands from this directory. Supply the include and library paths of the installation if they are outside the compiler's search path.

~~~sh
c++ -O3 -std=c++17 verify_reciprocal_five_term_census.cpp -lflint -lmpfr -lgmpxx -lgmp -o /tmp/five-term-census
/tmp/five-term-census
/tmp/five-term-census extended
~~~
