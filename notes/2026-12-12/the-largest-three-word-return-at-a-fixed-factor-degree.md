# The largest three-word return at a fixed factor degree

Take three independent uniform binary polynomials $`U_0,U_1,U_2`$ on $`m`$ consecutive sites starting at zero. For a monic integral polynomial $`F`$ with degree $`d`$ and unit constant term, let $`p_m(F)`$ be the probability that all three words have the same remainder modulo $`F`$. Write
```math
 b_B=8^{-B}\sum_{k=0}^B\binom Bk^3 .
```

For $`m=Bd`$ with $`B\ge2`$ even, the exact maximum of $`p_m(F)`$ is $`b_B^d`$. Its only maximizers are $`T^d-1`$ and $`T^d+1`$. There is an absolute $`\delta>0`$ such that every other $`F`$ satisfies $`p_m(F)\le(1-\delta)b_B^d`$, uniformly in $`d,B`$.

As $`d\to\infty`$ and $`m/d\to\infty`$, the probability $`s_{m,d}`$ that the two differences have *some* such common integral factor of degree $`d`$ satisfies
```math
 \log s_{m,d}
    =d\log\left(\frac{2d}{\pi\sqrt3\,m}\right)+o(d).
```
The factors in this statement may be reducible or cyclotomic. At the widths $`m=\lceil d(\log(2d))^4\rceil`$ used for the isolated noncyclotomic factor test, a separate estimate below recovers the logarithmic measure of a hypothetical sequence of degree records from the triple probability, with its leading coefficient two. [The isolated-factor test](which-factor-two-ordinary-binary-collisions-recover.md)

## The exact extremum for a fixed factor

In the additive power basis of $`\mathbb Z[T]/(F)`$, let $`A`$ be the integral matrix of multiplication by $`T^d`$. Its determinant is a unit. Fourier inversion for the two differences on the $`2d`$-torus uses one real factor per site, with modulus
```math
 f(x,y)=|\cos(\pi x)\cos(\pi y)\cos(\pi(x+y))|.
```
The phases cancel because the common word contributes the negative sum of the two characters. Put $`L(x,y)=\prod_{i=1}^d f(x_i,y_i)`$ and $`S(x,y)=(A^t x,A^t y)`$. Consecutive full blocks have moduli $`L(S^j(x,y))`$. Haar measure is invariant under $`S`$. Dropping the sign, then using Hölder across the $`B`$ blocks, gives
```math
 p_{Bd}(F)\le\int\prod_{j=0}^{B-1}L(S^jz)\,dz
       \le\int L(z)^B\,dz=b_B^d .
```
For even $`B`$ the absolute values disappear in the last integral. Its single-coordinate value is the probability that three independent binomial $`(B,1/2)`$ variables agree. For $`F=T^d-1`$ each coordinate of a word is one such binomial variable, independently across the $`d`$ coordinates. For $`F=T^d+1`$, complementing the bits at negative signs changes the coordinate by a deterministic translation of the same binomial law. Both attain the bound.

Equality in Hölder forces $`L\circ S=L`$ almost everywhere and hence everywhere. Set $`y=0`$ and expand the products of squared cosines to quadratic order at the origin. This gives $`\|A^t x\|_2^2=\|x\|_2^2`$, so $`A`$ is an integral signed permutation matrix. Its first column says $`T^d=\pm T^k\pmod F`$ for $`0\le k<d`$. Since $`F(0)\ne0`$, $`F`$ divides $`T^{d-k}\mp1`$, which forces $`k=0`$ and $`F=T^d\mp1`$.

## A uniform deficit away from the two maximizers

Pair consecutive blocks before applying Hölder. With $`q(z)=L(z)^B/b_B^d`$ the resulting bound is
```math
 \frac{p_{Bd}(F)}{b_B^d}\le
       \int\sqrt{q(z)q(Sz)}\,dz.
```
The integral is the Hellinger affinity between the probability density $`q`$ and its image under $`S`$, by Haar invariance.

Under $`q`$ the pairs of torus coordinates are independent. The Fourier coefficients of the first entry in each pair are
```math
 a_B(t)=\frac{\sum_j \binom Bj^2 \binom B{j+t}}{\sum_j\binom Bj^3},
```
where a binomial coefficient vanishes off its support. This follows by expanding the three cosine powers. The coefficients are nonnegative, even in $`t`$, and decrease for $`t\ge0`$. Indeed the numerator is a convolution of two symmetric decreasing sequences after centering at $`B/2`$. Each is a nonnegative combination of indicators of centered intervals and the convolution of two such indicators decreases away from zero.

There is an absolute $`\epsilon>0`$ such that for every even $`B\ge2`$ some positive integer $`t`$ has $`\epsilon\le a_B(t)\le1-\epsilon`$. For large $`B`$ take $`t=\lfloor\sqrt B\rfloor`$. Scaling both torus coordinates around zero by $`B^{-1/2}`$, the density $`f^B`$ after normalization tends to the centered normal density proportional to
```math
 \exp[-\pi^2(u^2+v^2+(u+v)^2)/2] .
```
On the centered fundamental square the first two cosine factors give an integrable Gaussian majorant in the scaled variables. The first-coordinate characteristic function at the scaled frequency tends to $`e^{-4/3}`$. For the finitely many smaller $`B`$, the coefficient $`a_B(1)`$ is strictly between zero and one.

If $`A`$ is not a signed permutation, its unimodularity ensures that some column has at least two nonzero entries. At $`t`$ times the corresponding first-coordinate character, the expectation for $`q`$ is $`a=a_B(t)`$, and that for its image under $`S`$ is a product of coefficients with value at most $`a^2`$. Taking real parts bounds the total variation distance below by $`(a-a^2)/2`$. The Hellinger affinity is at most the square root of one minus the squared total variation distance, by Cauchy–Schwarz applied to the square roots of the densities. This supplies the stated absolute deficit.

## Summing over all common factors

For each fixed $`s>0`$ there are $`\exp(o(d))`$ monic integral polynomials of degree $`d`$ and logarithmic Mahler measure at most $`s`$, including repeated factors. Indeed the bounded-measure catalogue gives $`a_j\le\exp(O_s(j/\log(2j)))`$ possible irreducibles of degree $`j`$. For any fixed $`\eta>0`$ the product $`\prod_{j\ge1}(1-e^{-\eta j})^{-a_j}`$ converges. Bounding the degree-$`d`$ coefficient of the corresponding generating function by this product times $`e^{\eta d}`$, and then letting $`\eta\downarrow0`$, proves the count. [Bounded-measure catalogue](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

The first difference is zero with probability $`2^{-m}`$. Any nonzero first difference has $`\exp(o(m))`$ monic divisors with unit constant term, uniformly over the word pair. To see this, strip powers of $`T`$ and normalize the sign. The signed polynomial has logarithmic Mahler measure at most $`(\log m)/2`$ by Parseval and Jensen. With multiplicities, there are at most $`(\log m)/2`$ irreducible factors of logarithmic measure greater than one. Among the others, the factors of degree less than a fixed $`J`$ come from a finite list, each allowing at most $`m+1`$ multiplicity choices. The factors of degree at least $`J`$ have at most $`m/J`$ occurrences and hence at most $`2^{m/J}`$ divisor choices. First let $`m\to\infty`$ and then $`J\to\infty`$.

For each divisor of logarithmic measure above $`s`$, given the first two words, the last independent word must take a prescribed endpoint modulo that divisor. Its probability is at most $`\exp[-mI(s)]`$, where $`I(s)=v\mathop{\mathrm{arctanh}}v-s`$, $`v=\sqrt{1-e^{-2s}}`$. This estimate holds for reducible divisors as well. [Binary endpoint bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Put $`B_0=2\lfloor m/(2d)\rfloor`$. For large $`m/d`$, all further sites beyond $`B_0d`$ have Fourier modulus at most one. The preceding bounds yield
```math
 s_{m,d}\le e^{o(d)}b_{B_0}^{d}
           + e^{-m I(s)+o(m)}+2^{-m}.
```
The same two-dimensional Gaussian scaling gives $`b_B\sim 2/(\pi\sqrt3 B)`$ for even $`B`$. For odd $`B`$, the integral of the signed power gives the same asymptotic, since its sign is positive near zero and its absolute value has the same Gaussian majorant. If $`m=Bd+r`$, $`0\le r<d`$, the factor $`T^d-1`$ has collision probability exactly $`b_B^{d-r} b_{B+1}^{r}`$ by independent coordinates. Since $`d\log(m/d)=o(m)`$, the upper and lower bounds give the claimed formula for $`s_{m,d}`$.

## The rate for the isolated noncyclotomic statistic

Let $`h_d`$ be the least logarithmic measure of a monic reciprocal nontorsion irreducible unit polynomial of degree $`d`$, in degrees where such a polynomial exists. For a fixed such $`F`$, conditioning on $`U_0`$ gives two independent endpoint tests. Their joint probability is at most $`e^{-2mI(\log M(F))}`$. Split the factors at any fixed $`s>0`$. The irreducible catalogue and the high-measure estimate above show that the probability of even one common reciprocal noncyclotomic irreducible of degree $`d`$ is at most
```math
 e^{-2m I(h_d)+O_s(d/\log(2d))}
       + e^{-m I(s)+o(m)}+2^{-m}.
```
For this upper bound the $`o(m)`$ in the second term may even be replaced by $`\log m`$, since the first difference has at most $`m`$ irreducible factors.

Write $`r_{m,d}`$ for the probability that both differences are nonzero and their common noncyclotomic part consists of one simple reciprocal irreducible factor of degree $`d`$. Suppose a sequence of degree records as in the isolation result exists, with $`h_d\to0`$ and $`m=\lceil d(\log(2d))^4\rceil`$. Then
```math
 -\log r_{m,d}=(2+o(1))m h_d .
```
Indeed $`I(h_d)=h_d+O(h_d^2)`$, and Dobrowolski's lower bound gives $`d\log m=o(m h_d)`$. At these records the probability of a triple collision at the minimizing polynomial is at least $`(2m+1)^{-2d}e^{-2(m-1)h_d}`$, and conditionally on it the factor is isolated with probability $`1-o(1)`$. The two-sided rate follows. If one only requires a common reciprocal nontorsion irreducible of degree $`d`$, the same asymptotic holds along *every* sequence with $`h_d\to0`$, because the endpoint-count lower bound then needs no isolation. A uniform positive decay exponent for the isolated statistic remains open. [Record isolation and the endpoint-count lower bound](which-factor-two-ordinary-binary-collisions-recover.md)

## An exact check at width eight

Take $`d=2,B=4`$. Direct enumeration of the power-basis remainders of the 256 words gives the following ordered-triple counts, out of $`2^{24}`$.

| $`F`$ | Ordered triples |
| --- | ---: |
| $`T^2-1`$ | 119716 |
| $`T^2+1`$ | 119716 |
| $`T^2+T+1`$ | 90868 |
| $`T^2-T-1`$ | 3712 |
| $`T^2-3T+1`$ | 256 |

The two extremal values are $`(1+4^3+6^3+4^3+1)^2=346^2`$. To reproduce the counts, start with one copy of remainder zero. For $`j=0,\ldots,7`$ add to this multiset its translate by the power-basis remainder of $`T^j`$. Sum the cubes of the final multiplicities.
