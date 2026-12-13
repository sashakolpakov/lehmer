# The exact digit cutoff from Lehmer's degree-ten polynomial

Let $`4\le D\le5`$ be fixed, $`n=\lceil D\log p\rceil`$, and let $`A_n(x)`$ be the binary sums of $`1,x,\ldots,x^{n-1}`$ in the prime field. Write $`q(p,x)`$ for the least integer $`q`$ such that the ordinary sumset $`qA_n(x)`$ covers $`\mathbb F_p`$, and $`q_D(p)`$ for its maximum over multipliers of order at least $`(\log_2 p)^2`$. Put

```math
 \begin{aligned}
 P(T)&=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1,
 \\ H&=\log M(P),\qquad \lambda_*(D)=\frac{1-DH}{10}.
 \end{aligned}
```

Unconditionally the sharp upper scale, including the power of the logarithm, is

```math
 0\ \lt\ \limsup_{p\to\infty}\frac{q_D(p)(\log p)^{4/5}}{p^{\lambda_*(D)}}
     \ \lt\ \infty .                                                     \tag{1}
```

At every sufficiently large prime admitting an eligible root of $`P(T)P(-T)`$ the ratio in (1) is bounded above and below by positive constants. At all other sufficiently large primes it tends to zero with a power saving in $`p`$. The first set of primes has density **$`63/160`$**.

Equivalently take the digit allowance $`L=\lceil p^{\lambda_*(D)}(\log p)^{-b}\rceil`$. For every fixed $`b<4/5`$, every eligible multiplier at every sufficiently large prime covers the whole field. For every fixed $`b>4/5`$, the eligible multipliers missing at least one residue are exactly the eligible roots of $`P(T)P(-T)`$ at every sufficiently large prime. At $`b=4/5`$ the proof gives the two-sided constant bounds in (1). In particular the pure power $`\lceil p^{\lambda_*(D)}\rceil`$ is on the covering side. The proof uses the known complete bounded-degree computations and does not assume a global Mahler gap.

## Excluding every other algebraic source

With digit allowance $`\lceil p^\lambda\log(2n)\rceil`$, the eligible multipliers missing a residue at sufficiently large primes are exactly the eligible roots of the primitive irreducible nontorsion polynomials $`Q`$ satisfying $`D\log M(Q)+\lambda\deg Q<1`$. We use this finite list at some $`0<\lambda_0<\lambda_*(D)`$. [Exact full-coverage criterion](which-multipliers-miss-residues-at-logarithmic-width.md#a-finite-description-when-the-digit-allowance-is-a-fixed-power)

In fact at $`\lambda=\lambda_*(D)`$ only $`P(T)`$ and $`P(-T)`$ can have cost at most one, and both have cost exactly one. The lower bound $`\lambda_*(5)>1/56`$ follows from $`M(P)<1.176281`$. Hence degrees at least 56 are excluded. Any remaining polynomial of cost at most one must have $`M(Q)<\exp(1/4)<1.285`$, making it a reciprocal unit polynomial of even degree by Smyth's theorem. A polynomial in $`T^j`$, $`j>1`$, comes from an exponent-primitive irreducible at smaller degree with the same Mahler measure, so the degree tables apply after dividing all exponents by their gcd. Through degree 54 every such measure is at least $`M(P)`$. Consequently all degrees greater than ten have cost strictly greater than one. In degrees below ten the only exponent-primitive entry below 1.3, up to the sign of the variable, has degree eight and measure exceeding 1.28. Even at $`D=4`$ it satisfies $`D\log(1.28)+8\lambda_*(D)>1`$, and the left side increases with $`D`$. At degree ten the minimum is attained only by the two stated polynomials. [Mossinghoff, Rhin and Wu, Theorem 1 and complete classification through degree 44](https://doi.org/10.1080/10586458.2008.10128872) · [Small-measure table and its conventions](https://raw.githubusercontent.com/mossinghoff/Mahler-Measure-Database/main/AllSmallMeasures_200.txt) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

Choose $`\lambda_0`$ slightly smaller than $`\lambda_*(D)`$, still above $`1/56`$. The candidates of degree less than 56 and measure below 1.285 form a finite set, so the strict margins for the other polynomials persist. At every sufficiently large prime every eligible multiplier outside the two root sets therefore satisfies $`q(p,x)\le\lceil p^{\lambda_0}\log(2n)\rceil`$. For example, at $`D=4`$ one may take $`\lambda_0=0.03`$, whereas $`\lambda_*(4)=0.0350569551\ldots`$. Filtering the 459 exponent-primitive entries of degree at most 33 in the complete range of the table gives cost $`0.9494304480\ldots`$ at $`P`$ and next cost $`1.0835552857\ldots`$. Substituting $`T^j`$ into $`P`$ for $`j\ge2`$ costs at least $`1.2494304480\ldots`$.

## The logarithmic correction and the density

The degree-ten Salem polynomial has eight roots on the unit circle. At every simple residue root of $`P`$ the fixed-polynomial digit-covering theorem gives the least signed digit radius

```math
 \asymp_P 1+\left(\frac{p}{M(P)^n n^8}\right)^{1/10}
 \asymp_D \frac{p^{\lambda_*(D)}}{(\log p)^{4/5}}.
```

The same estimate holds for $`P(-T)`$. Translating a symmetric box of integer radius $`r`$ gives the alphabet $`0,\ldots,2r`$, so the estimate holds up to constant factors for $`q(p,x)`$ as defined here. Outside the two root sets the bound with $`\lambda_0<\lambda_*`$ is smaller than this by a power of $`p`$. This proves the pointwise alternatives and (1) as soon as a positive proportion of primes have an eligible root. [Fixed-polynomial covering estimate for every signature](digit-height-for-covering-geometric-powers-and-their-local-quotients.md)

The Galois group acts by the 1,920 even signed permutations on the five reciprocal pairs of $`P`$. A pair fixed pointwise gives two roots, and changing their signs gives two additional roots of $`P(-T)`$. The roots are distinct outside finitely many primes. Removing low-order roots costs density zero by the norm sieve for a fixed unit. For each permutation of the five pairs and each even flip set, count its fixed coordinates outside the flip set. Chebotarev gives the following distribution for the number of missing multipliers at the allowances with $`b>4/5`$. [Galois group and discriminant calculation](the-density-of-very-bad-primes-at-fixed-parameters.md#a-positive-density-obstruction-at-explicit-parameters)

| Number of eligible multipliers missing a residue | 0 | 4 | 8 | 12 | 16 | 20 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Number of group elements out of 1,920 | 1,164 | 585 | 140 | 30 | 0 | 1 |

The same table holds for $`D=4`$ at the fixed digit allowance $`\lceil p^{0.03}\log(2n)\rceil`$. Thus 756 group elements give at least one exception. With the short-power graph on exceptional multipliers the corresponding component counts are zero through five in the same order, and their mean is $`1/2`$. In fact the expanding Salem root has no other conjugate differing from it by a root of unity, since it is the unique root of modulus greater than one. All its positive powers therefore generate the full field. On a given multiplicative line the roots of $`P`$ are one reciprocal pair, and the two sign changes are on that same line. Outside the density-zero short-power norm exclusions this is exactly what the graph detects. [Power relations and counting the visible lines](counting-multiplicatively-unrelated-exceptions-in-a-prime-cycle.md)

## The single-use binary sums at the exceptional multipliers

At every large prime, every one of the exceptional roots above has single-use binary exponent exactly $`H+o(1)`$ at the original width $`N=\lceil\log p\rceil`$. Indeed the real Salem root $`\tau=M(P)<2`$ satisfies $`|A_N(\tau)|\ge\tau^N`$. The interval $`[0,1/(\tau-1)]`$ is the union of its two images under $`t\mapsto(t+i)/\tau`$, $`i=0,1`$. Iterating and scaling covers an interval of length $`\tau^N/(\tau-1)`$ by translates of the initial interval indexed by the distinct sums. Conversely norm packing gives $`|A_N(\tau)|\le(1+2N)^{10}\tau^{N-1}`$. Every nonzero signed-word difference at this root has absolute norm at most $`N^{10}\tau^{N-1}<p`$ for large $`p`$, so no additional equalities occur at any reduction. Complementing the odd-indexed digits shows that negating the multiplier preserves the count. Thus these multipliers satisfy the desired positive binary exponent even though they determine the largest required alphabet.

There is a general constraint at the same original width. Set $`\delta=\log|A_N(x)|/\log p`$, and let $`q_1(p,x)`$ be the least digit allowance covering the field at width $`N`$. Write $`c_0=(9/4)^{1/3}/3`$. For every fixed $`0<c<c_0`$, uniformly along any sequence of eligible multipliers with $`\delta\to0`$,

```math
         q_1(p,x)\le
             p^{\exp[-c\,\delta^{-1/3}\log(1/\delta)]}.                 \tag{2}
```

In the opposite direction the digit-box comparison gives $`q_1(p,x)+1\ge2^{1/\delta}`$ at every prime. In particular if the Mahler gap fails, the multipliers whose binary exponents tend to zero require a growing digit allowance, but the exponent of that allowance tends to zero faster than every fixed power of $`\delta`$. [Sharp comparison for ordinary sumsets of a binary box](sharp-comparison-of-digit-alphabets-for-subset-sums.md)

For the proof let $`A=\delta^{-1/3}\log(1/\delta)`$ and choose $`c<c'<c_0`$. The unconditional binary estimate gives $`\delta\ge(9/4-o(1))(\log\log N/\log N)^3`$. Consequently $`A\le(c_0^{-1}+o(1))\log N`$, and $`w=(\log p)e^{-c'A}`$ exceeds a fixed positive power of $`N`$. This uses the binary argument in the proof of the effective-degree estimate, which applies to $`A_N(x)`$ itself. [All-prime binary estimate using Louboutin's bound](effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#the-effective-degree-in-the-lower-bound)

If $`q_1(p,x)>p^{\exp(-cA)}`$, no prefix through width $`N`$ can have a full low lattice at cutoff $`w`$. Such a prefix would cover with digits of size $`O(e^w\sqrt{\log(2N)})<p^{\exp(-cA)}`$. The last consecutive pair of equal positive high codimensions therefore gives a width $`t\ge N-k`$, and a low subspace of polynomial multiples of a marked primitive polynomial. Its marked irreducible factor $`Q`$ has degree $`d\le k\le(\log p)/w=e^{c'A}`$. In fact $`k=o(N)`$ since $`w\to\infty`$. Every signed difference of width $`t`$ in a modular fiber has Euclidean norm at most $`\sqrt t<e^w`$, whereas every nonzero projection into the high quotient has norm greater than $`e^w`$. Thus each such difference is divisible by $`Q`$. Divisibility also implies equality at $`x`$, so the native binary partition is exact at this prefix. [Last equal pair and covering alternative](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair) · [Projection of binary differences](lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#how-many-algebraic-values-can-share-a-modular-sum)

Since $`2^t>p^\delta`$ there is a nonzero signed return. Its two extreme nonzero coefficients have absolute value one, so $`Q`$ is a unit polynomial and the order cutoff excludes roots of unity. The native binary atom bound gives $`tI(H(Q))\le\delta\log p`$ with $`I(s)/s\to1`$ as $`s\downarrow0`$ and $`I`$ strictly increasing. Hence $`H(Q)\le(1+o(1))\delta`$. By bounded-degree finiteness $`d\to\infty`$. Louboutin's inequality $`H(Q)\ge(9/4-o(1))(\log\log d/\log d)^3`$ now forces $`\log d\ge(c_0-o(1))A`$. Indeed its cube root gives $`(\log d)/\log\log d\ge((9/4)^{1/3}-o(1))\delta^{-1/3}`$, and this implies $`\log\log d\ge(\tfrac13-o(1))\log(1/\delta)`$. This contradicts $`d\le e^{c'A}`$ and proves (2). The estimate leaves open a uniform positive lower bound for $`\delta`$. [Native atom bound](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Louboutin's log-measure bound as stated by Dubickas and Konyagin, p. 325](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=1)
