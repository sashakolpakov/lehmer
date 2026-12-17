# One more Hecke digit at five on the dyadic coefficients

Let $`G_k`$ be the minimum of $`2^{\deg P}\|P^{[k]}\|_1`$ over minimal polynomials of nontorsion algebraic units. Here $`P^{[k]}`$ raises the roots to their $`k`$th powers with multiplicity, and the norm sums the absolute coefficients. For the sharp first-drop problem take $`c_m=(G_{64m^6}/1024)\bmod 2`$. Define the Lambert series and its positive Fourier coefficients by

~~~math
 L(q)=\frac54+\sum_{m\ge1}\frac{m c_m q^m}{1-q^m},
 \qquad a_n=\sum_{d\mid n}d c_d.
~~~

At every dyadic index $`m=2^j`$ the actual coefficients satisfy $`a_{5m}\equiv6a_m\pmod5`$. **The congruence modulo 25 holds at unboundedly many dyadic indices if and only if the degree-ten benchmark persists at every dyadic width from 64 onward.** If a first drop occurs, then for every sufficiently large $`j`$ the same nonzero difference occurs, and it has the form

~~~math
               6a_{2^j}-a_{5\cdot2^j}=5\cdot2^u h,
                   \qquad h\in\{1,3,7\},\quad u\ge0.                 \tag{1}
~~~

The coefficient identity uses the good-prime weight-two Hecke formula at five. In the persistence case $`L`$ itself equals $`(31E_2(31z)-E_2(z))/24`$, for $`q=e^{2\pi iz}`$, and has eigenvalue six. The argument below proves the dichotomy for the actual minimum before making any modularity assumption. [Level-31 series and score comparison](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval) · [Eisenstein series and their Hecke eigenvalues](https://wstein.org/books/modform/modform/eisenstein.html)

## Why the stabilized error has only three possible odd parts

Write $`I=\{m\ge1:31\nmid m\}`$. The argument works for any indicator $`c`$ with either full support $`I`$, or a first omitted $`M\in I`$, $`M\ge2`$, such that all eligible $`m<M`$ are present and none at $`m\ge bM`$ are present, for some $`1<b\le3/2`$. All multiples of 31 are excluded. In the sharp case one may take $`b=(17/6)^{1/6}<6/5`$. The cutoff implies $`c_{kd}\le c_d`$ for all integers $`k\ge2`$: if $`d`$ is an omitted eligible index then $`kd\ge2M`$, and multiples of 31 stay ineligible.

The divisors of $`5\cdot2^j`$ give the exact formula

~~~math
 D_j:=6a_{2^j}-a_{5\cdot2^j}
       =5\sum_{i=0}^j2^i(c_{2^i}-c_{5\cdot2^i}).
~~~

The two indicators are initial strings of ones as functions of $`i`$, and the second string is contained in the first. Thus the indices contributing to the sum form one consecutive interval. At any finite drop that interval is nonempty. Indeed the largest dyadic $`d<M`$ satisfies $`M/2\le d<M`$, so $`c_d=1`$ and $`5d\ge5M/2>bM`$. Any contributing $`d`$ satisfies $`M/5\le d<bM`$. The ratio of the endpoints of this range is $`5b<8`$, permitting at most three successive dyadics. Summing their powers of two proves (1), valid as soon as $`2^j\ge bM`$. Since $`5`$ divides none of $`1,3,7`$, the error at every such index has exactly one factor of five. At full support both strings agree forever and $`D_j=0`$ for every $`j`$.

## A positive-gap test using the same modulus

Fix $`0<\lambda<\log2`$ and take $`c_m=\mathbf1_{31\nmid m}\mathbf1_{G_{m^2}\ge e^{\lambda m^2}}`$. The same alternatives hold with $`b=\sqrt2`$. Indeed for a candidate of degree $`d`$ and measure $`\mu`$ the score at width $`s`$ is between $`2^d\mu^s`$ and $`4^d\mu^s`$. Every candidate has score above $`e^\lambda`$ at width one. At a first omission $`M`$, the winner has $`2^d\mu^{M^2}<e^{\lambda M^2}`$, so its upper score bound is strictly below $`e^{\lambda s}`$ for every $`s\ge2M^2`$. Finally, any unit of log measure less than $`\lambda`$ eventually falls below the threshold, and a lower bound of $`\lambda`$ for every unit keeps every eligible index. Hence a positive uniform gap is equivalent to the following statement about the actual coefficients at this square-width threshold:

> For some fixed $`\lambda>0`$ below $`\log2`$, there are unboundedly many $`j`$ with $`a_{5\cdot2^j}\equiv6a_{2^j}\pmod{25}`$.

The reduction requires a single lift from the automatic modulus five. It gives no bound on the first scale where the extra digit can fail. An independent proof of that digit for the minimizing scores is open.

## A whole interval at the prime three

The first lost digit also has a positive density of witnesses close to the first omission. For this result the weaker cutoff $`c_m=0`$ for $`m\ge2M`$ suffices, so it applies as well to the ordinary threshold $`G_m\ge e^{\lambda m}`$. For every $`n`$ with $`2M/3\le n<M`$ and $`\gcd(n,186)=1`$ one has the exact integer identity

~~~math
                       4a_n-a_{3n}=3n.
~~~

Indeed $`3\nmid n`$ gives $`4a_n-a_{3n}=3\sum_{d\mid n}d(c_d-c_{3d})`$. Every proper divisor of $`n`$ is at most $`n/5`$ since $`n`$ is prime to six. Thus $`d`$ and $`3d`$ are both eligible and below $`M`$, whereas $`c_n=1`$ and $`3n\ge2M`$. This proves the formula, including the case $`n=1`$ whenever it meets the hypotheses. The interval contains $`(10/93)M+O(1)`$ such indices by periodicity modulo 186. Each violates the Eisenstein relation modulo nine, while the congruence modulo three holds for every index prime to three under either alternative.
