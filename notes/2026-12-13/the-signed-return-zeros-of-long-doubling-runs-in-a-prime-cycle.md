# The signed-return zeros of long doubling runs in a prime cycle

There are explicit lists in every sufficiently large prime cycle with the same limiting signed-return polynomial pressure and the same local complex zero density predicted for a sequence of Salem numbers tending to one. These lists satisfy the doubling recurrence on arbitrarily long rows and have a sublinear number of breaks. Their number of breaks is asymptotically optimal for the growth rate attained. The new feature beyond the earlier broken-list examples is the signed-return law at vanishing activity. [Earlier construction for ordinary subset sums](../2026-12-09/how-few-breaks-in-a-power-list-permit-subexponential-prime-subset-sums.md) · [Conditional Salem law and its zero count](sparse-signed-returns-at-a-near-one-salem-number.md)

## The integer list and its reduction

Put $`n=\lceil\log_2p\rceil`$. Choose $`k\to\infty`$ with $`k^2\ln k=o(n)`$, for instance $`k=\lfloor n^{1/3}\rfloor`$. Set $`m=\lfloor n/k\rfloor`$, $`r=n-km`$, $`h=(\ln2)/k`$, $`v=k^3`$ and let $`u`$ be the nearest integer to $`v2^{1/k}`$. Use the following positive steps, read first by row $`i`$ and then by increasing $`j`$:
```math
       a_{ij}=2^j v^{k-1-i}u^i,\qquad
       0\le i\lt k,\qquad 0\le j\lt m+\mathbf1_{i\lt r}.              \tag{1}
```
For large $`k`$, the rational $`g=u/v`$ lies strictly between one and two and is multiplicatively independent of two. Indeed a rational number whose positive power is a power of two must itself be an integer power of two, by prime valuations. All the steps are distinct. Their sum $`B`$ satisfies
```math
       \ln(2B+1)\le m\ln2+O(k\ln k+\ln n)=(1+o(1))nh.
```
In particular even $`B^2\lt p`$ for large $`n`$. All signed zero relations and all products of two steps can be checked as ordinary integer equalities. The number of binary sums is at least $`2^m`$ by any complete row and is at most $`B+1`$. Its logarithm is therefore $`(1+o(1))nh=o(n)`$. The product set contains all $`(2k-1)(2m-1)`$ products on the complete rectangle and has at most $`(2k-1)(2m+1)`$ elements. Its size divided by $`n`$ tends to four.

Exactly $`k-1`$ joins break the recurrence of multiplication by two: within each row the recurrence is exact, and a join would require $`g`$ to be a positive integral power of two. More generally, with $`b`$ breaks in a length-$`n`$ list of nonzero terms following this same recurrence, one row has length $`L\ge n/(b+1)`$. Its subset sums alone number $`\min(2^L,p)`$, by binary expansion and dilation. At the rate $`\ln|\Sigma|=(1+o(1))nh=o(n)`$ this implies $`b+1\ge(1-o(1))(\ln2)/h`$, attained by (1). The order of two also exceeds $`p^{1/3}`$ outside a set of primes of relative density zero. On a dyad $`X<p\le2X`$, all exceptions divide the product of $`2^l-1`$ for $`1\le l\le(2X)^{1/3}`$, whose logarithm is $`O(X^{2/3})`$.

## The return law at small activity

Let $`Z(z)`$ count zero-sum signed words on (1), with weight $`z`$ per nonzero digit. Write $`N=nh`$ and $`P(t)=Z(ht/2)`$. Then
```math
       N^{-1}\ln P(t)\longrightarrow (t-1)_+
                           \qquad(t\ge0),                              \tag{2}
```
uniformly on compact real intervals. Here reordering the list preserves both the subset sums and the entire polynomial. In increasing order of magnitude the index is $`l=jk+i`$, including the initial $`r`$ entries in the last layer. At this index
```math
     \ln a_{ij}=(k-1)\ln v+lh+i(\ln g-h),\qquad |\ln g-h|=O(k^{-3}).
```
Thus the discrepancy from a uniform grid in log magnitude is $`O(k^{-2})=o(h)`$ uniformly, and consecutive log gaps are $`h+O(k^{-2})`$. This also verifies the claimed ordering. A single multiplier in this order would have to be $`g`$ modulo $`p`$, and a complete layer would give $`g^k=2`$ modulo $`p`$. The nonzero integer $`u^k-2v^k`$ has absolute value less than $`p`$, ruling this out.

For independent signed digits with activation probability $`\rho/h\to\lambda>0`$ and equal signs, the block estimate for one expanding conjugate applies to this ordered list and gives
```math
 \sup_y\Pr\left\{\sum_{ij}\epsilon_{ij}a_{ij}=y\right\}
                 \le\exp[-(\min(\lambda,1)-o(1))N].                  \tag{3}
```
Here are the changes needed in the block estimate. Use blocks of scaled length $`D'\sim D=\min(\sqrt{\ln(1/h)},\sqrt{N})`$ and bins of scaled length $`\theta\sim D^{-1/2}`$, reading in decreasing magnitude. Normalizing at the top of a block, the magnitudes at scaled distance $`w`$ are $`e^{-w+O(k^{-2})}`$, and neighboring candidates in a bin beginning at $`w`$ are separated by at least $`c h e^{-w}`$. Thus conditioning on a first bin with exactly one active sign and revealing all other digits leaves the same upper bound $`C(h+R e^w)/\theta`$ on hitting an interval of radius $`R`$. Conditional on at most $`AD`$ active sites per good block, the tail of all later good blocks has magnitude at most $`e^{O(k^{-2})}AD e^{-D'}/(1-e^{-D'})`$. These are the two magnitude estimates in the proof. The binomial bounds, averaging over frozen bad blocks and multiplication over good blocks are identical, with $`R=C_A D e^{-D'}`$. Equation (3) follows. [Full block estimate](sparse-signed-returns-at-a-near-one-salem-number.md#a-finite-bound-from-one-expanding-conjugate)

The characteristic function of each digit is nonnegative when $`\rho\le1/2`$. Fourier inversion makes zero an atom of maximal mass. The lower bounds on this atom are $`(1-\rho)^n`$ and $`1/(2B+1)`$. Combining them with (3), and taking $`\rho=ht/(1+ht)`$ in the identity $`\Pr(0)=(1-\rho)^n Z(\rho/(2(1-\rho)))`$, gives (2). Monotonicity in $`t`$ and continuity of the limit give uniform convergence on compact sets.

At two rows of length ten, the construction gives row starts 8 and 11. At the 20-bit prime 524309, exact enumeration gives 19368 distinct binary sums and 65957 returning signed words, counting each word once. Enumerating the signed sums over the integers and modulo the prime gives the same coefficient at each weight.

## Counting the zeros

Let $`e_n`$ be the uniform error in (2) for $`1/2\le t\le3/2`$. For any $`r_n\downarrow0`$ with $`e_n=o(r_n)`$ and $`Nr_n\to\infty`$, the zeros in the variable $`w=(t-1)/r_n`$, with multiplicities and divided in mass by $`Nr_n`$, converge locally to $`dy/(2\pi)`$ on $`w=iy`$. In particular
```math
 \#\{P(t)=0:\ a r_n<|t-1|\le b r_n\}
     =\big((b-a)/\pi+o(1)\big)Nr_n,\qquad 0\le a\lt b.
```
The regularized sum also has the same limit,
```math
             \frac1N\sum_{P(t)=0}\frac{r_n}{|t-1|^2+r_n^2}
                        \longrightarrow\frac12 .
```
Both facts follow from (2), coefficient positivity, the constant term one and the upper bound $`P(t)\le(1+ht)^n`$ for $`t\ge0`$. These are precisely the inputs to the subharmonic and Jensen arguments for the local law. Thus zeros approach the positive axis at activity $`z\sim h/2\to0`$ even in prime cycles with a high-order common multiplier on every row. A zero exclusion for the Lehmer problem must exploit a property that the exact consecutive powers possess and that these joined rows lack. [Proof of the annular count and regularized limit](sparse-signed-returns-at-a-near-one-salem-number.md#counting-complex-zeros-near-the-critical-weight)
