# How many occupied coefficients a width-512 winner needs

For a monic integer polynomial $`P`$ of degree $`d`$ let $`P^{[k]}`$ have the $`k`$th powers of its roots, counted with multiplicity, and let $`L`$ denote coefficient one-norm. At width 512 the degree-ten Lehmer polynomial gives the integer score

~~~math
 W=2^{10}L(P_0^{[512]})=25153118460299486779910222583251224179712.
~~~

Every polynomial realizing an unrestricted minimum **strictly below $`W`$ has at least seven nonzero coefficients**, with arbitrary integer coefficient heights allowed. In height at most two it has at least eight. In height one it has at least twelve. A putative new minimizer is reciprocal, has exponent gcd one, and has even degree from 56 through 102 by the degree, norm and signature exclusions. The calculation below covers every degree in this interval. [Degree and signature bounds](verify_graeffe_512_degree_bounds.py) · [Power stability and the degree-ten benchmark](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

## Bounding all coefficients with six occupied sites

A competitor with $`2^dL(P^{[512]})\le W`$ satisfies $`M(P)\le(W/2^d)^{1/512}<9/8`$. The last inequality already holds at degree 56 by integer comparison. Number the occupied sites consecutively from zero. With $`s`$ occupied sites, the coefficient at site number $`j`$ has magnitude at most $`\binom{s-1}{j}M(P)`$, independently of the exponents. [Akhtari and Vaaler, Theorem 1.1](https://arxiv.org/pdf/1810.12413#page=2)

Besides the two unit end coefficients, a reciprocal polynomial with at most six sites has at most two interior mirror pairs. With two pairs its middle coefficient vanishes and the magnitudes of the two free coefficients are at most $`5`$ and $`11`$, respectively. With one pair, its free coefficient is at most $`4`$ and its middle coefficient has magnitude at most $`6`$. With zero pairs the middle coefficient has magnitude at most $`2`$. The [integer verifier](verify_sparse_graeffe_512.cpp) permits nonzero coefficients up to $`6`$ then $`12`$ for two pairs, up to $`6`$ for one pair, and all middle values from $`-6`$ to $`6`$ unless two pairs have been selected. It enumerates every placement and both signs independently.

The first three rows cover the 24 even degrees from 56 through 102. The last row covers degree 102. Each input contributes to its first applicable column. Overlapping families are counted separately.

| Coefficient family | Generated | Exponent gcd $`>1`$ | Root $`\pm1`$ | Trace bound | Graeffe bound or score | Remaining reducibles | Eligible survivors |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| At most six sites, arbitrary height | 5,299,656 | 1,452,288 | 293,734 | 3,502,472 | 50,416 | 746 | 0 |
| At most seven sites, height at most two | 1,450,600 | 257,920 | 188,640 | 799,126 | 204,168 | 746 | 0 |
| At most nine sites, height one | 5,796,816 | 498,616 | 1,047,120 | 2,899,070 | 1,350,136 | 1,874 | 0 |
| At most eleven sites, height one, degree 102 | 11,539,803 | 322,715 | 86,256 | 11,083,558 | 47,126 | 148 | 0 |

For height one the nine-site row independently recovers the relevant part of the low-length searches listed by Mossinghoff, Rhin and Wu. Their Table 5 gives coverage to degree 131 for lengths eight and nine, and to degree 101 for lengths ten and eleven. Those searches found no measure below the degree-ten measure. Any winning polynomial in the present degree band would have strictly smaller measure by the half-degree comparison. The degree-102 row closes the last possible degree for lengths ten and eleven at width 512. For lengths twelve and thirteen the published search runs through degree 75, so a height-one winner at a degree from 56 to 74 would need at least fourteen sites. [Mossinghoff, Rhin and Wu, Table 5](https://doi.org/10.1080/10586458.2008.10128872)

## Exact elimination

Put $`B=(W/2^d)^{1/512}`$. For each reciprocal pair, let $`R\ge1`$ be the greater modulus. The sum of absolute upper bounds on the paired $`k`$th powers is at most $`\sum(R^k+R^{-k})`$. For $`a,b\ge0`$, $`\cosh a+\cosh b\le1+\cosh(a+b)`$. Iteration gives

~~~math
    \left|\sum_i\alpha_i^k\right|
       \le d-2+M(P)^k+M(P)^{-k}\le d-1+B^k .
~~~

The verifier computes the power sums from the integer coefficients using Newton's identities at $`k=1,\ldots,256`$. An integer 512th root gives the exact floor of the last bound. For survivors, each even-degree Graeffe step sends $`A(Z^2)+ZB_1(Z^2)`$ to $`A^2-ZB_1^2`$. At an intermediate width $`q\mid512`$, put $`e=512/q`$. The necessary bound $`L(P^{[q]})\le2^dM(P)^q`$ implies

~~~math
                L(P^{[q]})^e\le 2^{d(e-1)}W.
~~~

Failure discards the input using an integer root. At width 512 the verifier compares $`2^dL(P^{[512]})`$ directly with $`W`$. Every remaining polynomial is tested for cyclotomicity and factored over the integers. The exclusion of a larger exponent gcd follows because a unit that generates a smaller field after taking a power has a nontorsion norm of lower degree and cannot win. [Proof of the norm exclusion](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#every-winner-improves-on-all-units-through-half-its-degree)

With C++17 and FLINT installed, compile the verifier with `c++ -O3 -std=c++17 verify_sparse_graeffe_512.cpp $(pkg-config --cflags --libs flint) -o verify_sparse`. Run `./verify_sparse 56 102 six`, `./verify_sparse 56 102 seven`, `./verify_sparse 56 102 nine` and `./verify_sparse 102 102 eleven` for the four rows. The general width-512 minimum still depends on polynomials outside these coefficient classes.

## An unbounded-width consequence of bounded support

Let $`G_n`$ denote the unrestricted minimum of $`2^d L(P^{[n]})`$ and $`H_*`$ the infimum of the log Mahler measures. The coefficient comparison gives $`\log G_n/n\to H_*`$. If some minimizer has at most $`s`$ occupied coefficients along an unbounded sequence of widths, then

~~~math
          e^{H_*}\ \ge\ 1+\frac{0.17}{2^{\lceil s/2\rceil}\lceil s/2\rceil!}.
~~~

Indeed the cited lower bound applies directly to each irreducible nontorsion minimizing polynomial, whose log measure lies between $`H_*`$ and $`\log G_n/n`$. More generally the lower bound $`e^{H_*}\ge1+0.31/(s!R)`$ follows if along such a subsequence a minimizing factor of degree $`d`$ divides an integer polynomial of at most $`s`$ terms and degree at most $`Rd`$, for fixed $`R`$. This uses the sparse-factor estimate, and covers factors with arbitrarily many terms themselves. Establishing either support condition on unboundedly many winning widths remains open. [Dobrowolski, Lemma 1 and Proposition 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3) · [Convergence of the finite scores](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#the-integer-minimum-and-its-binary-relation)
