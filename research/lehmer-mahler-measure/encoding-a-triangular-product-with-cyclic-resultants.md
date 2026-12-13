# Encoding a triangular product with cyclic resultants

Let $`\alpha`$ be a nontorsion algebraic unit with monic minimal polynomial $`P`$, degree $`d`$, logarithmic Mahler measure $`H`$, and coefficient sum $`R=\sum_i|P_i|`$. Write $`s_{n,D}`$ for the number of distinct values at $`\alpha`$ of length-$`n`$ words with digits $`0,\ldots,D`$. For $`k=t^2`$ and $`D=4^t-1`$, the following construction fits a product of $`t`$ finite quotient sizes into **one** word of length $`k`$. Each digit is itself the sum of a subset of the $`2t`$ bits at its position. The stage lengths will be $`\ell_j=2j-1`$, so $`\sum_{j=1}^t\ell_j=k`$.

For a Salem generator $`1<\alpha<2`$, if $`d<t/4`$ and $`t`$ is sufficiently large, the construction gives at stage $`j`$ at least $`\exp(2jH)`$ choices. Every tuple produces a different word value. In particular
```math
                 s_{t^2,4^t-1}\ge \prod_{j=1}^t \exp(2jH)=\exp(Ht(t+1)).  \tag{1}
```
All the choices stay distinct in the prime field whenever reduction preserves the tested digit partition. This holds for every slow mark in the one-list test at $`p>2^{4t^3}`$, with its marked polynomial and a common reduction place. The construction uses translated coefficient boxes, so words for the different stages may contribute to the same digit position. A construction with disjoint, consecutive bit blocks is also available. [Prime-field partition transfer](the-mahler-infimum-from-one-binary-list-in-a-prime-field.md#a-finite-test-and-its-degree-correction) · [Disjoint triangular blocks](independent-triangular-blocks-in-one-prime-field-subset-sum-list.md)

## Separating the choices one stage at a time

Choose monic binomials $`f_j(T)=T^{\ell_j}+a`$, with $`a=2`$ or $`a=-1`$, and write $`G_0=1`$, $`G_j=\prod_{i=1}^j f_i`$. Suppose each $`f_j(\alpha)\ne0`$. In the order $`\mathcal O=\mathbb Z[\alpha]`$ choose one word $`W_j`$ from each residue class modulo $`f_j(\alpha)\mathcal O`$. There are
```math
              N_j=|N_{\mathbb Q(\alpha)/\mathbb Q}(f_j(\alpha))|
```
choices. Their existence with the coefficient bounds below follows by viewing the same quotient as $`\mathbb Z[T]/(f_j,P)`$. Set
```math
              W=\sum_{j=1}^t G_{j-1} W_j .                            \tag{2}
```
Two equal evaluations of (2) give identical first choices upon reduction modulo $`f_1(\alpha)\mathcal O`$. Cancel their difference, divide by $`f_1(\alpha)\ne0`$, and repeat. This recovers every choice successively, with no coprimality requirement on the factors.

In the power basis of $`\mathbb Z[T]/f_j`$, multiplication by $`P`$ is an integral nonsingular matrix with determinant of absolute value $`N_j`$. For $`a=2`$ its maximum absolute row sum is at most $`R\,2^{\lceil d/\ell_j\rceil}`$. Indeed each multiplication by a monomial $`T^i`$ permutes the columns, adding a weight of magnitude at most $`2^{\lceil i/\ell_j\rceil}`$ when exponents wrap. For $`a=-1`$ the row sum is at most $`R`$. Rounding the coordinates of the inverse image of any integral vector to the nearest integers gives a representative of its lattice coset in the centered box of half this row-sum radius. A common integral translation gives representatives of degree less than $`\ell_j`$ with nonnegative digits bounded by the row-sum bound.

In (2), all exponents are below $`\sum\ell_j`$. The diameter of the possible values of any coefficient of (2) is at most
```math
       R\sum_{j=1}^t (1+|a|)^{j-1}
          \begin{cases}2^{\lceil d/\ell_j\rceil},&a=2,\\1,&a=-1.\end{cases}       \tag{3}
```
Subtracting the minimum in each coordinate translates the whole family into the ordinary nonnegative digit box when (3) is at most $`D`$.

For the Salem assertion use $`a=2`$. The bound $`R\le2^d M(P)<2^{d+1}`$ and the split at $`j=\lfloor t/2\rfloor`$ bound (3) by $`O(2^{2d}3^{t/2}+2^d3^t)`$, which is less than $`4^t-1`$ for all sufficiently large $`t`$ when $`d<t/4`$. At a unit-circle conjugate, $`|2+\sigma(\alpha)^{\ell_j}|\ge1`$. At the expanding and contracting real places the product is greater than $`2\alpha^{2j-1}\ge\alpha^{2j}`$. This proves the individual estimates and (1).

For a finite example, take the golden ratio, the radices $`T+2,T^3+2,T^5+2`$, and the prime $`p=2^{61}-1`$. The three absolute norms are $`5,11,25`$. For each stage of length $`l`$, choose the lexicographically first coefficient tuple in $`\{0,\ldots,5\}^l`$ representing each quotient class, ordering the constant coefficient first. Direct enumeration gives $`5\cdot11\cdot25=1375`$ distinct totals at the root $`x=1975947453787198142`$ of $`T^2-T-1`$ modulo $`p`$. The maxima in the nine digit positions are $`4,4,11,21,24,8,8,12,4`$, respectively. Thus all totals are subset sums of one list with six bits at each of its nine power sites.

## What this product can certify in other signatures

For an arbitrary unit use $`a=-1`$ and lengths $`\ell_j=j`$. Formula (2) realizes
```math
                   \prod_{j=1}^t |N(\alpha^j-1)|
```
in just $`t(t+1)/2`$ power positions, with coefficient diameter at most $`R(2^t-1)`$. If $`d<t/2`$ and $`M(P)\le2`$, this fits the same $`4^t-1`$ alphabet for large $`t`$. For $`t\ge2d`$, its logarithm is
```math
          \frac{t(t+1)}2 H+O\big(dt(1+H)\big).                        \tag{4}
```
The upper bound is immediate from $`|N(\alpha^j-1)|\le 2^d e^{jH}`$. For the lower bound, apply the dyadic cyclic-resultant estimate to successive intervals $`[X,2X-1]`$ down to $`X\asymp d`$. Starting from the largest remaining index $`b`$ take $`X=\lfloor(b+1)/2\rfloor`$ and continue below $`X`$. On an even endpoint this omits at most one term whose expected contribution is $`bH`$. Their total cost is $`O(tH)`$. The initial indices below $`2d`$ cost $`O(d^2H)`$ since each norm is a positive integer. The interval errors sum to $`O(dt(1+H))`$. [Degree-uniform estimate (DA1)](degree-uniform-average-of-cyclic-resultants.md)

There is also a way to make **every** factor exponentially large in its own index in all signatures. Assume $`0<H\le\log2`$, $`d<t/2`$, and $`t`$ sufficiently large. There is an absolute $`c_0>0`$ for which stage $`j`$ can have at least $`\exp(c_0 jH)`$ choices. Each stage uses either the integer radix $`2`$ or a binomial $`T^m-1`$ with $`j\le m\le2j-1`$.

Fix an absolute $`K\ge2`$ sufficiently large for the error constant in (DA1). If $`jH>Kd`$, then $`j\ge d`$ and (DA1) supplies an $`m\in[j,2j-1]`$ with
```math
 \log |N(\alpha^m-1)|\ge (3j-1)H/2-Cd(1+H)\ge jH/2 .
```
Otherwise use the radix $`2`$. Binary words on the first $`v=\min(d,2j-1)`$ powers are all distinct modulo $`2\mathcal O`$ because the first $`d`$ powers are an integral basis of the order. If $`v=d`$ these choices have log size at least $`(\log2)jH/K`$. If $`v=2j-1`$ their log size is at least $`jH`$. Thus one may use $`c_0=\min(1/2,(\log2)/K)`$ throughout.

Both radices have coefficient sum two, and each representative has digits between zero and $`R`$ and degree below $`2j-1`$. Formula (2), using the selected radices, therefore fits into $`t^2`$ positions and a coefficient interval of diameter at most $`R(2^t-1)\le4^t-1`$. Reduction successively modulo the chosen elements proves injectivity as before. This gives $`\exp(c_0 Ht(t+1)/2)`$ independent choices in one digit box.

There is an upper bound on the gain available from any selection of integral polynomial factors $`f_j`$. If their degrees sum to $`N`$ and $`L_j`$ is the sum of absolute coefficients of $`f_j`$, then
```math
       \sum_j \log\left|N(f_j(\alpha))\right| \le NH+d\sum_j\log L_j .
```
when the norms are nonzero. This follows by bounding each value at each conjugate by $`L_j\max(1,|\sigma\alpha|)^{\deg f_j}`$. In particular with $`N=t^2`$, $`\sum_j\log L_j=O(t)`$, and $`d=o(t)`$, the logarithm divided by $`t^2`$ is at most $`H+o(1)`$. The Salem construction attains this scale inside one scalar subset-sum set. A positive constant valid as the source varies remains the open requirement.
