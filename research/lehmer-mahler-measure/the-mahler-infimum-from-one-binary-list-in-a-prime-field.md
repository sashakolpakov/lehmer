# The Mahler infimum from one binary list in a prime field

Let $`M_*`$ be the infimum of the Mahler measures of nontorsion algebraic units. For a prime $`p`$ of bit length $`L=\lfloor\log_2 p\rfloor+1`$, set

```math
 m=\lfloor\log_2 L\rfloor,\qquad a=\lceil(2m)^{1/3}\rceil,\qquad
 k=\lfloor m/a\rfloor,\qquad D=2^a-1 .
```

Use sufficiently large primes so that $`k\ge1`$. At $`x\in\mathbb F_p^\times`$ count the distinct subset sums of the **single binary list** $`2^j x^i`$, with $`0\le i<k`$ and $`0\le j<a`$. Write this count as $`B_p(x)`$. The list has $`ak\le m`$ sites. Binary notation identifies its subsets with all words $`\sum_{i<k} c_i x^i`$ having integer digits $`0\le c_i\le D`$. Then

```math
 \liminf_{p\to\infty}
 \min_{\substack{x\in\mathbb F_p^\times\\ \mathop{\mathrm{ord}}_p(x)>2a^2}}
       B_p(x)^{1/k}=M_* .                                             \tag{1}
```

In particular Lehmer's conjecture is equivalent to a uniform lower bound $`B_p(x)\ge(1+\epsilon)^k`$ for some $`\epsilon>0`$, all sufficiently large primes, and every indicated $`x`$. Nonzero nonunits and primitive nonmonic irreducible polynomials of measure greater than one have measure at least two. A second statistic recovers the number of primitive multiplicative lines below each fixed threshold. Both tests use only the prime field. [Comparison with the test on ordinary consecutive powers](a-polynomial-time-count-of-slow-subset-sum-families-in-a-prime-cycle.md)

## An integral rounding bound at every width

Let $`P`$ be the monic minimal polynomial of a nontorsion algebraic unit $`\alpha`$. Write $`R=\sum_i|P_i|`$, and let $`s_{t,D}(\alpha)`$ count its length-$`t`$ words with digits from zero to $`D`$. Whenever $`D\ge R`$,

```math
                         s_{t,D}(\alpha)\ge M(P)^t\qquad(t\ge1).      \tag{2}
```

For each $`v\ge1`$, multiplication by $`P`$ in the power basis of $`\mathbb Z[T]/(T^v-1)`$ is an integral circulant matrix $`C`$. Each row has sum of absolute entries at most $`R`$, including when coefficients wrap more than once. Its determinant has absolute value $`\prod_{P(\alpha_i)=0}|\alpha_i^v-1|>0`$. Given any $`w\in\mathbb Z^v`$, round each coordinate of $`C^{-1}w`$ to the nearest integer, giving $`z`$. The integer coordinates of $`w-Cz`$ lie between $`-R/2`$ and $`R/2`$. Adding $`\lfloor R/2\rfloor`$ to every coordinate puts them all in $`[0,D]`$ and translates all quotient classes by the same element. The digit box therefore covers the entire quotient by $`C\mathbb Z^v`$. This quotient is also $`\mathbb Z[\alpha]/(\alpha^v-1)`$, so its index bounds $`s_{v,D}(\alpha)`$ below.

There are arbitrarily large integers $`v_j-1`$ for which the corresponding powers of all the unit-circle conjugates simultaneously approach one, by recurrence of a rotation on a compact torus. This also follows by pigeonholing the orbit in arbitrarily small boxes and taking differences, with arbitrary multiples in the periodic case. Consequently $`\alpha_i^{v_j}-1\to\alpha_i-1\ne0`$ at these places. The remaining places give the limit $`v_j^{-1}\log|\det C|\to\log M(P)`$. Block concatenation makes $`\log s_{v,D}`$ subadditive for each fixed $`D,P`$, so its rate is the infimum over all widths. This proves (2). [Sharper coefficient thresholds for a fixed integral relation](the-sharp-digit-alphabet-from-one-integral-relation.md)

## Recovering the infimum

Suppose $`B_p(x)<2^k`$. The first $`k`$ ordinary binary powers are among the tested choices, hence some nonzero signed difference of width $`k`$ vanishes at $`x`$. Trim initial zeros and normalize the leading coefficient. At one fixed place of $`\overline{\mathbb Q}`$ above $`p`$, some root $`\alpha`$ reduces to $`x`$. Its minimal polynomial $`P`$ is a unit polynomial of degree $`d<k`$ and $`M(P)\le\sqrt{k}`$ by the Euclidean coefficient bound. For any difference $`F`$ of tested digit words with $`F(\alpha)\ne0`$,

```math
  \log|N_{\mathbb Q(\alpha)/\mathbb Q}F(\alpha)|
    \le d\log(kD)+(k-1)\log M(P)=O(m)=o(\log p).
```

Such a value cannot vanish at $`x`$. Every equality of the tested words thus lifts in both directions, giving $`B_p(x)=s_{k,D}(\alpha)`$. The first $`d`$ powers are independent over $`\mathbb Q`$, so $`2^{ad}=(D+1)^d\le B_p(x)<2^k`$. It follows that $`d<k/a\le a/2`$. A root of unity of degree $`d`$ has order at most $`2d^2`$ by the elementary bound $`\varphi(t)\ge\sqrt{t/2}`$. The order hypothesis excludes this case. The elementary symmetric coefficient bound gives

```math
 \sum_i|P_i|\le 2^d M(P)\le 2^{a/2}\sqrt{k}\le D
```

for all large $`m`$, since $`k\le a^2/2`$. Applying (2) proves $`B_p(x)\ge M(P)^k\ge M_*^k`$. If $`B_p(x)\ge2^k`$, the same lower bound follows from $`M_*<2`$, as witnessed by the golden ratio.

Conversely fix any nontorsion unit $`u`$ of degree $`d`$ and put $`H=\log M(u)`$. Its integer digit words in the embedding lattice of $`\mathbb Z[u]`$ occupy a box with radii at most $`kD\max(1,|\sigma u|^{k-1})`$. Enlarging by a fixed fundamental cell and dividing by its covolume gives

```math
          \log s_{k,D}(u)\le (k-1)H+d\log(kD)+O_u(1)=kH+o_u(k).
```

Here $`a\asymp m^{1/3}`$, $`k\asymp m^{2/3}`$, so $`\log(kD)=o(k)`$. Infinitely many primes have a reduced root $`x`$ of the minimal polynomial of $`u`$, by Schur's elementary theorem on prime divisors of polynomial values. Indeed if there were only finitely many such primes with product $`Q`$, the values $`P(Qj)\equiv P(0)=\pm1\bmod Q`$ would avoid all of them and have unbounded magnitude. For the order $`r`$ of any such root, $`p\le|N(u^r-1)|\le 2^d e^{rH}`$. Thus $`r>2a^2`$ for all large root primes of this fixed unit. Reduction only decreases the word count. Taking the infimum over $`u`$ proves (1).

## A finite test and its degree correction

Here is a form with one freely chosen integer $`t\ge3`$. Put $`k=t^2`$, $`D=4^t-1`$. For every prime $`p>2^{4t^3}`$ and every $`x\in\mathbb F_p^\times`$ of order greater than $`2t^2`$, let $`B_{t,p}(x)`$ count the distinct sums of the $`2t^3`$ binary entries $`2^jx^i`$ with $`0\le i<k`$ and $`0\le j<2t`$. If $`B_{t,p}(x)<2^k`$, the proof above gives a nontorsion unit polynomial $`P`$ of degree $`d<t/2`$ lifting its entire digit partition. Indeed the base-two logarithm of the absolute norm of every nonzero tested difference is at most $`2t^3+3t^2\log_2t<4t^3`$, even with the preliminary bounds $`d<k`$ and $`M(P)\le t`$. Independence of the first $`d`$ powers now gives $`4^{td}\le B_{t,p}(x)`$. Hence $`R=\sum|P_i|\le2^dt<D`$, and (2) applies. In particular
```math
 \lim_{t\to\infty}\;\min_{\substack{p>2^{4t^3}\\\mathop{\mathrm{ord}}_p(x)>2t^2}}
                  B_{t,p}(x)^{1/t^2}=M_* .                            \tag{3}
```
The minimum is over primes and their indicated multipliers. For the upper bound, each fixed unit polynomial has linear roots at arbitrarily large primes by the prime-divisor argument above. Only finitely many of those primes admit a root of order at most $`2t^2`$ for each fixed $`t`$. The alphabet satisfies $`\log(kD)=o(k)`$, so the fixed-unit bound proves (3).

One count also measures the logarithmic Mahler measure of its marked polynomial with a uniform finite-width error. The degree $`d`$ can be read in the prime field as the largest prefix length whose digit words are all distinct. The first $`d`$ powers are independent. At length $`d+1`$ the coefficients of $`P`$ provide a nonzero difference with all entries in $`[-D,D]`$. For all sufficiently large $`t`$ with $`B_{t,p}(x)<2^k`$, one has
```math
 \left|\frac{\log B_{t,p}(x)-d\,t\log4}{t^2}-\log M(P)\right|
       \ll \frac{d\log(2t)}{t^2}.                                    \tag{4}
```

To prove this, write $`C`$ for multiplication by $`\alpha`$ in the integral power basis of $`\mathbb Z[\alpha]`$, and $`Z`$ for the image of the centered unit cube in $`\mathbb R^k`$ under the linear map whose columns are the coordinates of $`1,\alpha,\ldots,\alpha^{k-1}`$ in that basis. Normalize volume so that the coordinate unit cube in $`\mathbb R^d`$ has volume one. For any $`k\ge2d`$ and $`D>R+2`$ there are uniform bounds
```math
 (D-R-2)^d\,M(P)^{k-d}
 \le (D-R-2)^d\,\mathrm{vol}(Z)
 \le s_{k,D}(\alpha)
 \le (D+1)^d\,\mathrm{vol}(Z).                                       \tag{5}
```

For the lower count, each integer point in $`(D-R-1)Z`$ has a real polynomial representative $`F`$ of degree less than $`k`$ and coefficient magnitudes at most $`(D-R-1)/2`$. Its integral representative $`g`$ of degree less than $`d`$ satisfies $`g-F=PQ`$ by polynomial division in power-basis coordinates. Rounding the coefficients of $`Q`$ changes those of $`PQ`$ by at most $`R/2`$. The integer word $`g-P\,\mathrm{round}(Q)`$ still represents the same point and has coefficients bounded by $`(D-1)/2`$. One fixed translation puts all such words in the digit box. Every point of $`(D-R-2)Z`$ rounds coordinatewise to one of the indicated integer points because $`Z`$ contains the coordinate unit cube, from its first $`d`$ powers. The unit cells have volume one. In the other direction the digit words lie in a translate of $`DZ`$, and their distinct lattice points have disjoint unit cells up to boundaries, all inside a translate of $`(D+1)Z`$.

The first and last $`d`$ power columns show that $`Z`$ contains the Minkowski sum of the unit cube and its image under $`C^{k-d}`$. The zonotope volume formula sums the absolute determinants of all selections of $`d`$ columns. For the last Minkowski sum these include, with one term for every choice of rows and columns, all the absolute minors of $`C^{k-d}`$. For each order $`j`$ their sum bounds the spectral radius of the $`j`$th exterior power of that matrix. Maximizing over $`0\le j\le d`$ gives the product of the eigenvalue moduli above one, namely $`M(P)^{k-d}`$. This proves (5).

An independent upper bound is $`s_{k,D}\le(1+2kD)^d M(P)^{k-1}`$. In the embedding coordinates, scale each radius by $`\max(1,|\sigma\alpha|^{k-1})^{-1}`$. The integer norm bounds the separation between distinct scaled word values below by $`M(P)^{-(k-1)/d}`$ in maximum norm. Comparing the disjoint balls of half this radius with the enlarged digit box proves the bound, using complex dimension with weight two. In the range of (4), $`R\le2^{t/2}t`$ and $`D+1=4^t`$, so (5) and this uniform upper bound give (4). [Embedding packing bound](the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#sharpness-on-a-positive-proportion-of-primes)

In particular let $`J_t`$ be the logarithm of the minimum in (3) before taking the limit, and take the infimum below over all nontorsion algebraic units. The finite test has the quantitative description
```math
 J_t=\left(1+O\!\left(\frac{\log(2t)}t\right)\right)
       \inf_\alpha\left(\log M(\alpha)+\frac{\deg(\alpha)\log4}{t}\right).
                                                                         \tag{6}
```
For the upper bound choose any fixed unit at this $`t`$ and take an eligible reduction at a sufficiently large prime. The uniform embedding estimate incurs an error $`O(\deg(\alpha)\log(2t)/t^2)`$, which is at most the indicated relative error times the degree term. For the lower bound, counts below $`2^k`$ obey (4) with the same relative control. Larger counts have normalized logarithm at least $`\log2`$, above the infimum on the right for large $`t`$ by the golden ratio. This identifies the degree cost that a finite test adds to the Mahler measure. Whether the infimum in (3) stays uniformly above one remains open.

## A prime mean that counts the primitive lines

Fix an integer $`b\ge16`$ and put $`\gamma=(\log2)/b`$. Use the same list to form a graph with vertices and edges

```math
 V=\{x\in\mathbb F_p^\times:\mathop{\mathrm{ord}}_p(x)\ge L^2,\quad
                    B_p(x)^b\le 2^{k-1}\},\qquad
 x\sim y\quad\Longleftrightarrow\quad x^s=y^{\pm t}
        \ \text{for some }1\le s,t\le m^2,\quad x\ne y.
```

Let $`R(p)`$ count its components, with zero for the empty graph. On each division line of nontorsion units sharing equal nonzero powers, the least positive log Mahler measure is attained by a primitive unit $`u`$ in the field $`K`$ generated by a sufficiently divisible power. The field $`K`$ is contained in the field of every unit on the line, and every positive power of $`u`$ generates $`K`$. Write $`N_b`$ for the number of rational Galois orbits of lines with this minimum strictly less than $`\gamma`$. Then in the extended nonnegative reals,

```math
   \lim_{X\to\infty}\frac{\sum_{X\lt p\le 2X} R(p)}{\pi(2X)-\pi(X)}
                     =\tfrac12 N_b.                                    \tag{7}
```

Every vertex has the lift from the proof of (1), and (2) gives $`H(\alpha)\le(1-1/k)\gamma<\gamma`$. Its primitive unit therefore qualifies. Fix the reduction place for all vertices. Every signed power comparison through $`m^2`$ lifts exactly, since the product of the nonzero differences over ordered conjugate pairs is an integer of log magnitude at most $`d_1d_2\log2+m^2(d_2H_1+d_1H_2)=o(\log p)`$. Taking both exponents one gives uniqueness among the short candidate lifts, even with their preliminary bounds $`d<k`$ and $`H\le\frac12\log k`$. Conversely the bounded-measure relation-length bound supplies a signed power equality with exponents $`O(k)`$ for any two lifts on the same line. Thus each represented line is one clique. [Ordered pair comparison and relation length](a-polynomial-time-count-of-slow-subset-sum-families-in-a-prime-cycle.md#why-the-shorter-test-suffices-at-every-prime) · [Primitive degrees and measures](counting-multiplicatively-unrelated-exceptions-in-a-prime-cycle.md#the-smallest-measure-and-degree-on-one-line)

For a fixed qualifying orbit, the box bound above makes all its primitive reductions pass the digit test at sufficiently large primes. On the dyad, primes dividing any $`N(u^j-1)`$ through $`j\le(\log_2(2X)+1)^2`$ number at most a polynomial in $`\log X`$. Outside them the order test also holds. Conversely a representing lift generates a field containing its primitive unit, and its polynomial discriminant is less than $`p`$ in absolute value by the bound $`d^d M(P)^{2d-2}`$. Thus Frobenius fixes that lift whenever it reduces into the prime field, and fixes its primitive unit. Smyth's nonreciprocal gap implies reciprocity here. Power stability and equality of conjugate heights leave precisely the two inverse conjugates on each line. The fixed-orbit contribution is therefore half the number of reduced linear roots of the primitive polynomial, outside a density-zero set, and is always bounded by its fixed degree. The prime mean of that linear-root count is one by Chebotarev and transitivity. If $`N_b`$ is finite these fixed-orbit means sum to (7). If it is infinite, taking arbitrarily large finite subcollections gives divergence. [Visibility, inverse pairs, and the fixed-field mean](counting-multiplicatively-unrelated-exceptions-in-a-prime-cycle.md#roots-visible-at-a-prime)

The vertices also pass the ordinary long binary test. Write $`n=\lceil\log p\rceil=qk+r`$, $`0\le r<k`$. Concatenation gives $`|S_n(x)|^b\le2^{q(k-1)+br}\le2^{n-1}`$ eventually, since $`q>(b-1)r`$. Hence $`|S_n(x)|<p^\gamma`$.

The graph can be counted deterministically in polynomial time in $`L`$. Use the nonzero signed differences of width $`k`$ to obtain a squarefree candidate polynomial by gcd with $`T^p-T`$. Remove zero and all roots of $`T^j-1`$ for $`1\le j<L^2`$. Split the remaining polynomial into cells by gcds with the differences having coefficients in $`[-D,D]`$. There are at most $`(2D+1)^k\le 2^{(a+1)k}\le L^2`$ such differences. On each cell the number of distinct remainders of the tested words equals $`B_p(x)`$ at each root, so the integer test selects entire cells. The signed-power incidence matrix on their union gives the component count by nullity. All these polynomial operations have degrees and bit costs polynomial in $`L`$. Formula (1) concerns the minimum value, while this procedure decides every fixed threshold in (7). [Gcd partition and incidence matrix](a-polynomial-time-count-of-slow-subset-sum-families-in-a-prime-cycle.md#computing-the-dimension-using-only-the-prime-field)
