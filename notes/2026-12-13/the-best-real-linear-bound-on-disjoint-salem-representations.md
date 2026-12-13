# The best real linear bound on disjoint Salem representations

Fix a Salem number $`\beta`$ with minimal polynomial $`P`$. Put $`r=\beta^{-1}`$ and $`A=1/(\beta-1)`$. Suppose $`k`$ signed representations of one use disjoint subsets of the exponents $`1,\ldots,N`$. Adding their coefficient vectors gives a polynomial $`\sum_{j=1}^N c_j T^j`$ equal to $`k`$ modulo $`P`$, with every $`c_j\in\{-1,0,1\}`$. Relax both the partition into rows and the integrality condition. The resulting real linear bound is
```math
 B_N=\max\{s:\ \textstyle\sum_{j=1}^N c_j T^j=s\bmod P,\quad -1\le c_j\le1\}.
```
The congruence here is over the reals, imposing equality at **all** conjugates simultaneously. Then, for some finite $`C_\beta`$ and all sufficiently large $`N`$,
```math
         A\,r^N\ \le\ A-B_N\ \le\ C_\beta r^N.                             \tag{1}
```
Thus imposing every conjugate in this relaxation has the same limiting bound $`A`$ as evaluation at the contracting conjugate alone. Since $`A`$ is irrational, at every sufficiently large width the rounded bound is exactly $`\lfloor A\rfloor`$. The rate in (1) is for a fixed Salem number. The integer packing studied in the [disjoint representation theorem](disjoint-one-sided-representations-of-one-in-a-slow-power-list.md) lies between $`\lceil\log 2/\log\beta\rceil-1`$ and $`A`$, with a strict upper inequality, when all widths are allowed.

## A finite real dual and its stable direction

Work in $`E=\mathbb R[T]/(P)`$, with $`t`$ the image of $`T`$. The segment sum $`\sum_{j=1}^N[-t^j,t^j]`$ is a symmetric compact convex set. When $`N\ge\deg P`$ it has interior since the consecutive powers starting at one form a basis. Its radius in the direction $`1`$ equals
```math
   B_N=\min_{\ell:E\to\mathbb R,\ \ell(1)=1}
                        \sum_{j=1}^N|\ell(t^j)|,                         \tag{2}
```
where $`\ell`$ runs over real linear functionals. This follows by separation at the last point of the segment in that direction. The minimizing functional exists by compactness on every finite objective sublevel, since its values on a basis are bounded there. Taking $`\ell`$ to be evaluation at $`r`$ gives $`B_N\le A(1-r^N)`$.

Write the values of a minimizing functional as
```math
 \ell(t^j)=a r^j+u_j,\qquad
 u_j=b\beta^j+\sum_{\zeta}d_\zeta\zeta^j,\qquad a+u_0=1 ,
```
where the sum runs over the unit-circle conjugates, with conjugate coefficients paired. This expansion follows by interpolation since the roots are simple. Uniformly in $`N\ge\deg P`$, the coefficients are bounded in terms of $`\beta`$. Indeed the first $`\deg P`$ values have sum of absolute values at most $`A`$, and the consecutive Vandermonde matrix on all the roots is invertible.

We claim there is a fixed integer $`L`$ such that for every $`N>L`$ and every choice of coefficients in $`u`$,
```math
 \sum_{j=N-L+1}^N|u_j|\ge A|u_0|+\left|\sum_{j=1}^{N-L}u_j\right| .   \tag{3}
```
Let $`h=\deg P-1`$, the number of roots appearing in $`u`$. Invertibility of their $`h`$-by-$`h`$ Vandermonde matrix gives, on each consecutive block of $`h`$ sites beginning at $`i`$,
```math
          \sum_{j=i}^{i+h-1}|u_j|
           \ge c_\beta\left(|b|\beta^i+\sum_\zeta|d_\zeta|\right)
```
for some $`c_\beta>0`$. On the right of (3), geometric summation bounds the expression by $`C'_\beta(|b|\beta^{N-L}+\sum_\zeta |d_\zeta|)`$, since all unit-circle roots differ from one. Take $`L`$ a multiple of $`h`$ and sum the block inequality. The last block alone supplies the coefficient $`c_\beta\beta^{L-h+1}`$ of $`|b|\beta^{N-L}`$, and all blocks together supply $`c_\beta L/h`$ of each $`|d_\zeta|`$. Both exceed $`C'_\beta`$ for a fixed sufficiently large $`L`$. This proves (3).

Use $`|\ell(t^j)|\ge a r^j+u_j`$ through $`N-L`$, and $`|\ell(t^j)|\ge |u_j|-|a|r^j`$ on the last $`L`$ sites. Equations (2) and (3) yield
```math
        B_N\ge aA + A|u_0|-2|a|A r^{N-L}
            \ge A-2|a|A r^{N-L}.
```
Here $`a+u_0=1`$ and $`a`$ is uniformly bounded for fixed $`\beta`$. Combining the two bounds proves (1).

## A finite certificate at Lehmer's number

For $`P=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1`$, at $`N=20`$ the relaxation is exactly $`7/2`$. For the lower bound use the following coefficient list, in exponent order starting at one and with all entries divided by two,
```math
 (2,2,2,2,2,2,2,-2,-2,1,2,-2,2,-1,-2,2,-1,1,-1,0).
```
Reducing the integer polynomial from the displayed list modulo $`P`$ gives the constant seven. For the upper bound assign $`\ell`$ the values $`(1,0,0,1/2,0,0,1/2,0,0,0)`$ on $`1,t,\ldots,t^9`$. The sum of $`|\ell(t^j)|`$ for $`1\le j\le20`$ is $`7/2`$ by the same recurrence. This rules out four disjoint signed rows of width twenty. The all-width existence theorem guarantees four somewhere for this number. A uniform upper bound for the actual integer packing across Salem numbers would settle the Salem gap.

## The circle-distance test at the prime itself

Write $`\|y\|=\min_{a\in\mathbb Z}|y-a|`$. For a fixed Salem number $`1<\beta<2`$, let $`p`$ run over primes where $`P`$ has a root and choose **any** such root $`x`$. Put $`n=\lceil\log_2p\rceil`$. Using all nontrivial characters of the prime cycle gives the exact limit
```math
    \lim_{p\to\infty}\ \min_{1\le h\lt p}
       \frac{\sum_{j=1}^{n-1}\|h x^j/p\|}{\|h/p\|}
                   =\frac1{\beta-1}.                                     \tag{4}
```
Each ratio bounds the integer packing by the triangle inequality, applied to each signed representation followed by disjointness. Thus this particular nonlinear test on the genuine finite group has the same limiting value as the real linear test.

For the lower bound, take all additive characters $`\chi`$ of $`O=\mathbb Z[\beta]`$ with values in $`\mathbb R/\mathbb Z`$ and $`\chi(1)\ne0`$. Every character pulled back from the prime cycle is among them. Consider characters on widths $`N\to\infty`$ with bounded ratios. Pass to a subsequence converging in the compact character torus. If $`\|\chi_N(1)\|\to0`$, all the centered phases through $`N`$ tend to zero uniformly by the ratio bound. They satisfy the $`P`$ recurrence modulo one, so all recurrence errors are integers of modulus less than one eventually. The phases then satisfy the real recurrence on the whole window. Dividing by the signed initial phase gives a candidate in (2), so the ratio is at least $`B_N`$.

In the other case the limiting character has nonzero initial phase and summable forward distances, by Fatou's lemma. Its centered phases tend to zero, hence satisfy the real recurrence on a tail. An exponential sum on the distinct conjugates can tend to zero only when all its terms with modulus at least one have zero coefficient, by Vandermonde inversion on consecutive blocks. The tail phases are therefore $`t r^j`$ for some real $`t`$. The constant term of $`P`$ is a unit, so the phases at all earlier indices equal $`t r^j`$ modulo one as well. For $`|t|\le1/2`$ their distance sum from index one onward equals $`A\|t\|`$. For $`|t|>1/2`$ let $`m`$ be the first positive index with $`|t| r^m\le1/2`$. The tail sum from $`m`$ is $`|t|r^m/(1-r)>r/[2(1-r)]\ge A\|t\|`$. This and (1) prove the lower limit in (4).

For the upper bound embed $`O`$ in the real embedding space using one real pair of coordinates for each complex place. Let $`I`$ be the kernel of reduction to the marked prime cycle and let $`S`$ scale just the expanding real coordinate by $`\beta^{-n}`$. The lattice $`\Lambda=S I`$ has covolume $`D=c_\beta p/\beta^n`$. Each nonzero member of $`I`$ has algebraic norm divisible by $`p`$, since multiplication by it on $`O/pO`$ has image inside the kernel of evaluation. Thus every nonzero vector of $`\Lambda`$ has Euclidean length at least $`c'_\beta D^{1/\deg P}`$, by bounding its scaled product of embedding moduli by a power of its length.

Its dual lattice has covering radius $`O_\beta(D^{-1/\deg P})`$. Indeed Minkowski's second theorem gives a full independent set in $`\Lambda`$ with all lengths $`O_\beta(D^{1/\deg P})`$. Its span over the integers has bounded index by the determinant bound. Its dual basis has lengths $`O_\beta(D^{-1/\deg P})`$ by the cofactor formula. Multiplying this basis by that bounded index gives a sublattice of the required dual and proves the covering assertion.

In scaled coordinates approximate the functional evaluating the contracting coordinate divided by four by a member of $`\Lambda^*`$. Composing with $`S`$ and reducing modulo one gives a character of $`O/I`$, hence a character $`h`$ of the prime cycle. Every $`S(\beta^j)`$ has bounded length for $`0\le j\le n`$, so the absolute phase error at each such power, modulo one, is $`O_\beta(D^{-1/\deg P})`$. The initial phase tends to $`1/4`$. Since $`\beta<2`$, the total error $`O_\beta(nD^{-1/\deg P})`$ tends to zero. The ratio tends to $`A`$, proving (4) for every choice of reducing root.

In fact for each fixed $`\beta`$ the infimum over the entire character torus at width $`N`$ equals $`B_N`$ for every sufficiently large $`N`$. Scaling a minimizing real functional in (2) to avoid wrapping gives the upper inequality at every width. For the reverse suppose infinitely many widths admit ratios strictly below $`B_N`$. The case of initial distances tending to zero already contradicts (2). In the other case choose a convergent subsequence as above, with limiting initial distance $`\delta>0`$. Since $`B_N\to A`$, the lower-limit proof forces equality throughout,
```math
 \sum_{j\ge1}\|t r^j\|=A\delta
     =\lim_{N\to\infty}\sum_{j=1}^N\|\chi_N(\beta^j)\|.
```
The strict crossing estimate excludes $`|t|>1/2`$. The centered phases for each $`j\ge1`$ therefore converge to $`t r^j`$, strictly inside the centered interval. Extend the finite sequences by zeros. Pointwise convergence together with convergence of their sums of absolute values gives convergence in $`\ell^1`$, by first discarding a small tail of the limit. In particular the centered phases are uniformly close to the real recurrence $`t r^j`$ throughout the moving window. At index zero choose a representative converging to $`t`$, including at an endpoint $`t=\pm1/2`$. Every recurrence error is now an integer tending uniformly to zero. They all vanish. The absolute value of the chosen initial representative is at least its circle distance, so normalizing by that representative and using (2) contradicts the proposed strict inequality.

This also makes the finite-prime error explicit. In the dual-lattice approximation above one may target a minimizing real functional from (2) multiplied by $`1/[4(A+1)]`$, since each of its unscaled values at positive indices has absolute value at most $`A`$. The covering-radius bound is uniform in the target. For all sufficiently large root primes the minimum in (4) lies in
```math
 \left[B_{n-1},\ B_{n-1}+O_\beta\!\left(n(\beta^n/p)^{1/\deg P}\right)\right].
```
Together with (1) this gives exponentially small error in $`n`$ for fixed $`\beta<2`$.

## Five disjoint integer representations at Lehmer's number

For the polynomial above the following table gives five exact signed sums equal to one, through exponent 45.

| Row | Positive exponents | Negative exponents |
| --- | --- | --- |
| 1 | 5, 6, 7, 15, 27 | 9, 28 |
| 2 | 4, 11, 12, 13, 19, 34 | 35 |
| 3 | 3, 10, 14, 18, 22, 29 | 32 |
| 4 | 1, 16, 20, 21, 36, 40 | 43 |
| 5 | 2, 8, 23, 45 | 25, 39, 42 |

The 35 listed exponents are distinct. For each row, form the sum of the indicated powers with signs and subtract one. Integer polynomial division by $`P`$ has zero remainder in all five cases. Also $`P(7/6)=-13481789/60466176<0`$, so the Salem root $`\beta`$ exceeds $`7/6`$ since $`P`$ is monic with a unique real root above one. The strict bound $`k<1/(\beta-1)<6`$ rules out six at any width. The maximal integer packing for this Salem number is exactly five, also at all sufficiently large reducing primes at logarithmic width.
