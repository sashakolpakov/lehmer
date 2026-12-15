# Searching for the first dyadic score drop at width 512

For a monic irreducible integer unit polynomial $`P`$ with nontorsion roots, let $`P^{[w]}`$ be the monic polynomial whose roots are the $`w`$th powers of its roots, counted with multiplicity. Write $`L`$ for the sum of absolute coefficients and $`S_w(P)=2^{\deg P}L(P^{[w]})`$. The degree-ten polynomial $`P_0=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1`$ attains the unrestricted minimum at widths 64, 128 and 256. The question at the next doubling is whether a polynomial has score strictly below

~~~math
                 S_{512}(P_0)=25153118460299486779910222583251224179712 .
~~~

An improving winner must have even degree from 56 through 102. The mixed-signature bound applies to every polynomial, including those missing from the known small-measure catalogue. A tie in this degree range is impossible since the benchmark has 2-adic valuation ten. [Unrestricted degree and signature exclusions](how-far-a-winning-graeffe-degree-can-fall-at-later-widths.md) · [Earlier exact minima and persistence of a strict drop](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

## Every radius-two change to the catalogue half-coefficients

Use every row in the pinned Mossinghoff catalogue in the 24 remaining degrees. For a monic reciprocal polynomial of degree $`d=2h`$, take the independent half-vector $`(a_1,\ldots,a_h)`$, so that $`a_0=a_{2h}=1`$ and $`a_{2h-i}=a_i`$. At each of the 2,036 reference vectors, take **every** integer perturbation with $`\sum_{i=1}^h |\delta_i|\le2`$, including changes to the middle coefficient. There are $`1+2h(h+1)`$ choices per row and 6,940,000 visits in total. Neighborhoods may overlap. Reflecting $`X\mapsto-X`$ preserves both this distance and the scores at width 512. Completeness of the reference catalogue in these degrees is unnecessary for the stated neighborhood computation. [Catalogue at the pinned revision](https://github.com/mossinghoff/Mahler-Measure-Database/blob/598fbc5ba96de6094a67e9a928a6f48f4055e02c/AllSmallMeasures_200.txt)

The least score among the irreducible nontorsion polynomials in this family is $`3018797214295253649396301145469136232029681750110551345339564032`$. It occurs at $`X^{60}-X^{36}+X^{30}-X^{24}+1`$. All exponents are multiples of six. Every unrestricted minimizing polynomial has exponent gcd one by the proper-subfield norm argument.

Restricting to exponent gcd one, the least score in the same neighborhoods is

~~~math
       4180276751892037964439556626964876117960930785185107084994704048128 .
~~~

It occurs at $`X^{56}-X^{53}+X^{31}-X^{28}+X^{25}-X^3+1`$, and exceeds the degree-ten benchmark by a factor greater than $`10^{26}`$. The full-rank test for its powered roots gives rank 56 modulo 1,000,000,007. Consequently this is also the exact restricted minimum when every positive power must separate the roots. [Rank certificate and its proof](the-first-three-open-graeffe-widths-for-centered-cyclotomic-pairs.md#exact-enumeration)

Of the 6,940,000 visits, 108,499 have a linear factor and 6,821,115 are eliminated by the resultant comparison below. The remaining 10,386 visits give 3,590 distinct half-vectors for direct root squaring. Exactly 1,966 of those half-vectors have score at most the trial score before factoring.

## Certifying the comparison with one resultant

First compute the smallest exact score $`U`$ among the 2,036 centers by nine successive root squarings. A change giving $`P(1)P(-1)=0`$ is reducible. For each other change the identity

~~~math
  2^d L(P^{[512]})
     \ge 2^d|P^{[512]}(-1)|
     =2^d\prod_{\zeta^{512}=-1}|P(\zeta)|
~~~

gives an inexpensive lower bound for the score. One product comparison can eliminate the candidate before constructing its ninth root-squaring polynomial.

For $`\theta=(2j+1)\pi/512`$ the real number $`e^{-ih\theta}P(e^{i\theta})`$ equals $`a_h+\sum_{i<h}2a_i\cos((h-i)\theta)`$. Store each $`2\cos(2\pi k/1024)`$ multiplied by $`2^{40}`$ as an integer with certified absolute error below one. Every input after perturbation has coefficient magnitude at most nine. Subtracting $`9h`$ from the absolute value of the resulting integer evaluation gives a lower bound $`w`$ for $`2^{40}|P(e^{i\theta})|`$. If any $`w\le0`$, keep the candidate for exact arithmetic.

For $`w>0`$, let $`e=\lfloor\log_2w\rfloor`$ and $`v=\lfloor128w/2^e\rfloor`$. A lower bound for $`16\log_2|P(e^{i\theta})|`$ is the integer

~~~math
               16(e-40)+\lfloor\log_2(v^{16})\rfloor-112 .
~~~

Use conjugation to double the sum of these lower bounds over the 256 roots in the upper half-plane. Adding $`16d`$ gives an integer lower bound for $`16\log_2 S_{512}(P)`$. If it exceeds $`\lfloor\log_2 U^{16}\rfloor`$, the trial score is out of reach. The cosine intervals are certified with Arb. All subsequent comparisons use integer arithmetic. The scaled evaluations fit signed 64-bit integers since their magnitudes are bounded by $`(2h+1)9\cdot2^{40}`$.

For every half-vector passing this test compute $`S_{512}`$ exactly by iterating $`E(X)^2-XO(X)^2`$, where $`P(X)=E(X^2)+XO(X^2)`$. Process the resulting short list in increasing score order. Remove cyclotomic polynomials and reducible polynomials by exact integer factorization. As a separate check, the verifier can directly compute the score of every candidate discarded by the sieve around the first catalogue center in degrees 56, 78 and 102, apart from those with an explicit linear factor. [Reproduce the computation with the audit option](verify_width_512_neighbours.py) · [Integer resultant sieve](sieve_reciprocal_neighbours.cpp)

## Independent exclusions

A search over all sparse coefficient placements, using an explicit height bound at each occupied site, excludes every possible winner with at most six nonzero coefficients. At coefficient height at most two the exclusion reaches seven sites. For height one the published tables and a new degree-102 calculation together reach eleven sites. A separate census factors all 27,642 centered sums and differences of two cyclotomic polynomials in the specified degree range. Every eligible factor from those hosts scores above the benchmark at every positive width. More general reciprocal polynomials in the remaining degrees still require a comparison. [Sparse coefficient bounds and census](how-many-occupied-coefficients-a-width-512-winner-needs.md) · [Cyclotomic pairs and the exact restricted minima](the-first-three-open-graeffe-widths-for-centered-cyclotomic-pairs.md)
