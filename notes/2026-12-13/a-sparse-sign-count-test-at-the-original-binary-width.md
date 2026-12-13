# A sparse sign-count test at the original binary width

Put $`n=\lceil\log_2 p\rceil`$, $`s=\lfloor n/16\rfloor`$. At a multiplier $`x`$ in the prime cycle take any number $`k`$ of rows $`v_a\in\{-1,0,1\}^{n-1}`$ with at most $`s`$ occupied positions per row and $`\sum_{j=1}^{n-1}v_{aj}x^j=1`$ modulo $`p`$. Write
```math
     E_{n,s}(x)=\inf_{k,v}\ k^{-2}\sum_{j=1}^{n-1}
                      \left(\sum_{a=1}^k v_{aj}\right)^2 .
```
The infimum of the empty set is infinite. Repeated rows are permitted. The positions may range throughout the original logarithmic window.

**Lehmer's conjecture is equivalent to a uniform positive lower bound on this sign count** over all marks of order greater than $`(\ln p)^2`$ outside a density-zero set of primes. If the conjecture holds, one can take the exceptional set to contain at most $`X^{0.81+o(1)}`$ primes in $`[X,2X]`$. There is a direct finite-group implication for binary growth: a lower bound $`E_{n,s}(x)\ge b>0`$ gives
```math
        \ln |\Sigma_n(x)| \ge
          (s+1)\,J\!\left(\sqrt{b/(1+b)}\right),                           \tag{1}
```
where $`J(t)=((1+t)\ln(1+t)+(1-t)\ln(1-t))/2`$. The proof below also shows why allowing unrestricted rows at that same width invalidates the proposed uniform lower bound, even at the fast multiplier two.

## A common factor for the sparse rows

Let $`h(t)=-t\ln t-(1-t)\ln(1-t)`$. There are at most $`\exp(n[h(1/16)+(\ln2)/16]+O(\ln n))`$ signed rows under consideration. For every candidate anchor polynomial $`F=1-\sum_j v_jT^j`$, choose in turn each primitive irreducible factor $`P`$. For every candidate $`G`$ not divisible by $`P`$, exclude the prime divisors on this dyadic scale of the nonzero integer resultant of $`P`$ and $`G`$. The anchor is monic up to sign with constant one and its Mahler measure is at most $`\sqrt{n}`$. The same measure bound holds for every irreducible factor. The absolute resultant is bounded by $`n^{\deg P}M(P)^{\deg G}`$, so each pair of words costs at most polynomially many primes, including all possible factors. Summing gives at most
```math
  X^{\,2[h(1/16)+(\ln2)/16]/\ln2+o(1)}
                   \le X^{0.81+o(1)}
```
excluded primes per dyad. Outside this set, whenever there is one sparse row at $`x`$, each irreducible factor of its anchor vanishing at $`x`$ divides **every** sparse row polynomial there. At least one such factor exists. It defines an algebraic unit. It is nontorsion: for a cyclotomic factor of order $`q`$, the prime order divides $`q`$, while $`\varphi(q)\ge q/(1+\log_2 q)>n`$ at the stated order cutoff for sufficiently large primes. The totient inequality follows by listing the distinct prime factors in increasing order and bounding the $`j`$th factor by at least $`j+1`$. [Sparse resultant count](how-many-disjoint-signed-representations-lift-from-one-prime-cycle.md#one-anchor-suffices)

Write $`E(\alpha)`$ for the unrestricted infimum of the squared net sign count at an algebraic unit over all finite widths. The preceding argument gives $`E_{n,s}(x)\ge\inf_\alpha E(\alpha)`$ at every retained mark, where the infimum uses nontorsion units. Conversely, fix a native ensemble at one such unit. For sufficiently large primes every one of its finite rows fits at width $`n`$ with weight at most $`s`$. Completely split primes of its splitting field have positive density. Up to $`2X`$ the possible primes with a reducing root of order at most $`(\ln(2X))^2`$ divide one of the nonzero integers $`N(\alpha^j-1)`$ in that range of indices. The total log of their absolute product is $`O_\alpha((\ln X)^4)`$. Thus the ensemble occurs unchanged on a positive-density set of eligible primes, even after any density-zero deletion. In particular, on deleting the specific exceptional set above, the limit inferior of the minimum over eligible marks equals $`\inf_\alpha E(\alpha)`$. For $`H=\ln M(\alpha)\to0`$, the support-independent estimate is $`E(\alpha)=e^{2H}-1+O(H^3)`$, and $`E(\alpha)\ge e^{2H}-1`$ for every source. This proves the equivalence. [Signed integer construction and covariance bounds](one-sided-signed-representations-that-detect-the-full-mahler-measure.md)

For (1), the unrestricted rows on the first $`s+1`$ positions are among the admissible sparse rows at width $`n`$. Their infimum is therefore at least $`b`$. The finite binary information inequality in the preceding reference gives (1) on that prefix, whose sums all occur in the full window. The uniform positive sign-count bound remains open.

## A test with dense rows shared by a few marks

There is also an equivalent formulation at the same width that permits **all** ternary rows and has no exceptional-prime deletion. For each sufficiently large $`n`$, take any matrix of $`k`$ rows simultaneously representing one at more than $`\log_2 n`$ distinct eligible pairs $`(p,x)`$ with $`2^{n-1}<p\le2^n`$. Then the assertion that every such matrix has squared net sign count at least $`c k^2`$, for one absolute $`c>0`$, is equivalent to Lehmer's conjecture. A pair only requires order greater than $`(\ln p)^2`$. Different pairs may use the same prime.

Here the gcd argument is deterministic. Write $`m\le n-1`$ for the actual maximum degree of the row polynomials, and let $`D`$ be their monic rational gcd. Take their shifts fitting in degree below $`2m`$. These span the degree-below-$`2m`$ multiples of $`D`$ over the rationals: reduce the coefficients of a Bézout combination for a remainder modulo an anchor of degree $`m`$, or work in the degree-$`m`$ quotient by that anchor and then include all its fitting shifts. Let $`L`$ be the integer span of the shifts and $`L'`$ its saturation. A nonzero maximal minor of the coefficient matrix has absolute value at most $`n^m`$ by Hadamard, since its rank is at most $`2m`$ and each row has norm at most $`\sqrt n`$. Thus $`[L':L]\le n^m`$.

At each prime $`p`$, let $`r_p`$ count distinct common roots of the rows where $`D`$ does not vanish. All elements of $`L`$ vanish at them. The elements of $`L'=D\,\mathbb Z[T]_{<2m-\deg D}`$ realize arbitrary values at these roots by interpolation, since there are at most $`m`$ of them, and $`2m-\deg D\ge m`$. The Chinese remainder theorem lets one realize the assignments at all the primes simultaneously. Consequently $`\prod_p p^{r_p}\le[L':L]\le n^m`$. In this dyad at most $`\log_2 n`$ of the pairs can be unmarked by $`D`$. A remaining pair supplies a common nontorsion unit factor by the order cutoff. Jensen's inequality applied to the mean row gives the required lower bound under Lehmer. In the other direction, each fixed finite native ensemble occurs at a positive proportion of the primes in every sufficiently large dyad by splitting, with the order exceptions counted above. This supplies more than the required number of pairs. [Common-root count via a single integer minor](../2026-12-09/when-coefficient-congruences-force-a-power-to-drop-degree.md#an-exact-lift-for-binary-relations-shared-across-a-coset)

## What fails without the support constraint

There are arbitrarily large primes of order $`\mathop{\mathrm{ord}}_p(2)>(\ln p)^2`$ with $`|\Sigma_n(2)|=p`$, yet
```math
                 E_{n,n-1}(2)\asymp p^{-2}.                               \tag{2}
```
In fact (2) holds on a set of positive lower density among the primes. Take $`(5/8)2^n\le p\le(3/4)2^n`$; the prime number theorem gives a positive proportion on these dyadic scales. The primes failing the order cutoff have negligible count by the product of $`2^j-1`$ as above. The full binary words at two represent every integer from zero through $`2^n-1`$.

Write $`R=2^n-2-p`$, and choose a power of two $`L=2^l\le R`$ with $`L>R/2`$. For large primes on these scales $`l\ge1`$ and $`L\asymp p`$. Choose a binary word $`b_y`$ on the positive exponents through $`n-1`$ for each $`0\le y\le L`$: use the even integer $`y`$ itself when $`y`$ is even and the even integer $`p+y`$ otherwise. These all lie between zero and $`2^n-2`$. The successive differences $`b_{y+1}-b_y`$ are signed representations of one in the prime cycle, and their sum telescopes to $`b_L-b_0=e_l`$. Their squared mean cost is $`1/L^2`$.

For the lower bound, every row has integral weighted sum $`\sum_{j=1}^{n-1}2^jv_j\in\{1-p,1+p\}`$ by evenness and the available range. The top digit equals the sign of this sum: the lower sites have total magnitude at most $`2^{n-1}-2<p-1`$. Consequently all rows satisfy the exact real equation
```math
      \sum_{j=1}^{n-2}2^jv_j+(2^{n-1}-p)v_{n-1}=1.
```
Its coefficient norm is $`O(p)`$, so Cauchy–Schwarz gives squared norm at least $`c/p^2`$ for every mean row. This proves (2). The example concerns overlap and cancellation between rows. A bound for *disjoint* representations is a separate question.
