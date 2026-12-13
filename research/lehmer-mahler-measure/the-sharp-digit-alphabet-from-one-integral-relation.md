# The sharp digit alphabet from one integral relation

Let $`\alpha`$ be an algebraic unit of degree $`d`$, let $`H=\log M(\alpha)`$, and write $`A_n(\alpha)`$ for the binary subset sums of $`1,\alpha,\ldots,\alpha^{n-1}`$. Its $`q`$-fold sumset $`qA_n(\alpha)`$ uses all integer digits from zero through $`q`$. Suppose $`F(\alpha)=0`$ for an integer polynomial of degree $`r`$ with nonzero constant term and sum of absolute coefficients $`s=\sum_i|F_i|\ge3`$. Then for $`q=s-2`$,

```math
       |qA_n(\alpha)|\ge e^{nH}\quad(n\ge1),\qquad
       \lim_{n\to\infty}\frac{\log|qA_n(\alpha)|}{n}=H.                \tag{1}
```

In particular, a relation on three distinct powers with coefficients $`\pm1`$ gives the exact binary rate $`H`$. The alphabet in (1) is sharp for each $`s\ge3`$. Take $`a=s-2`$ and the positive root $`\lambda`$ of $`T^2-aT-1`$. This unit has $`M(\lambda)=\lambda>a`$. Digits from zero through $`a-1`$ give at most $`a^n`$ words.

## Rounding a word at its two ends

Assume $`H>0`$ and $`n\ge2r`$. Put $`c=q/2`$. Give a real polynomial $`a(T)`$ of width $`n`$ the coefficient $`c`$ at all positions except the last $`r`$, whose coefficients vary independently in $`(c-1,c+1)`$. Divide $`a=R+FC`$ with $`\deg R<r`$. The last $`r`$ coefficients of the quotient $`C`$ are invertible triangular functions of the free coefficients, with diagonal $`1/F_r`$. For each lower coefficient, the equation at the corresponding fixed position replaces an $`r`$-tuple of quotient coefficients by the preceding $`r`$-tuple. This affine map is invertible because $`F_0F_r\ne0`$. Thus every coefficient of $`C`$ is a nonconstant affine function of the free parameters. Off a union of hyperplanes we can round each to an integer with error strictly less than $`1/2`$.

Write $`a'=R+F\widetilde C`$ for the word with the rounded quotient. It agrees with $`a`$ at every conjugate of $`\alpha`$, and its coefficients change from those of $`a`$ by strictly less than $`s/2`$. At positions $`r\le i<n-r`$ its digits are integers in $`(-1,q+1)`$. At the last $`r`$ positions they are integers from $`-1`$ through $`q+1`$. Two translates of the ordinary digit interval cover these integers, namely $`[-1,q-1]`$ and $`[1,q+1]`$. At the first $`r`$ positions the coefficients are real numbers in $`(-1,q+1)`$, so each can be replaced by an allowed integer with error at most one.

Use the expanding embeddings of $`\mathbb Q(\alpha)`$, with one complex coordinate, counted as two real coordinates, for each nonreal conjugate pair of modulus greater than one. In this real vector space let $`Z`$ be the image of $`[-1,1]^r`$ under evaluation on the first $`r`$ powers. It has positive volume since $`r\ge d`$ and the first $`d`$ powers span the full real embedding space. The target evaluations of $`a`$ have closure a translate of $`\alpha^{n-r}Z`$. The rounded words cover the dense set of generic targets by at most $`2^r|qA_n(\alpha)|`$ translates of $`Z`$. The factor $`2^r`$ accounts for the choices of terminal digit intervals, and $`Z`$ absorbs all initial errors. The translates are closed, so they cover the entire target. The real volume multiplier of $`\alpha^{n-r}`$ on these embeddings is $`M(\alpha)^{n-r}`$. Consequently

```math
                     |qA_n(\alpha)|\ge 2^{-r}e^{(n-r)H}.
```

Concatenation makes $`\log |qA_n(\alpha)|`$ subadditive. Its limiting rate is its infimum over all widths, so the last lower bound gives the first inequality of (1) at every width. For the upper bound, at embedding $`\sigma`$ the modulus of each word is at most $`qn\max(1,|\sigma\alpha|^{n-1})`$. Partition the real embedding coordinates into intervals of length $`1/2`$, taking real and imaginary parts separately. Distinct algebraic integers in one cell would have a nonzero difference with absolute norm less than one. Counting cells gives

```math
                  \log|qA_n(\alpha)|\le (n-1)H+d\log(10qn).            \tag{2}
```

This also proves (1) for $`H=0`$.

## A sparse relation at a prime

Suppose $`x\in\mathbb F_p^\times`$ is a root modulo $`p`$ of the minimal polynomial of $`\alpha`$, and retain $`q=s-2`$. At every prime and every width,

```math
     \left|\log|qA_n(x)|-\min(nH,\log p)\right|\le d\log(10qn).       \tag{3}
```

The upper bound follows from reduction, (2), and the field size. Put $`E=d\log(10qn)`$. For $`H>0`$ and $`\log p>E`$ take $`m=\min(n,1+\lfloor(\log p-E)/H\rfloor)`$. The norm of a nonzero difference of native $`q`$-digit words of width $`m`$ is at most $`(qm)^d e^{(m-1)H}<p`$. A collision under reduction would make this norm divisible by $`p`$, since the minimal polynomial and the word difference would share the root $`x`$ modulo $`p`$. Thus (1) supplies at least $`e^{mH}`$ distinct residues and $`mH\ge\min(nH,\log p-E)`$. The remaining cases have a trivial lower bound.

In particular, suppose a signed word with $`s`$ nonzero coefficients, nonzero ends and degree $`r`$ vanishes at $`x`$. Its two end coefficients are units, so it has a monic unit factor over the integers vanishing at $`x`$ modulo $`p`$. Any such factor supplies $`\alpha`$ in (3). If $`n=\lceil C\log p\rceil`$, $`C>0`$ fixed, and $`r\log(10qn)=o(\log p)`$, the error is $`o(\log p)`$ uniformly. For a signed trinomial every noncyclotomic factor is nonreciprocal. Indeed, subtract the reciprocal trinomial with sign chosen to cancel both end terms. The surviving binomial or monomial has only roots of unity among its nonzero roots. If the subtraction vanishes identically, the original polynomial is $`\pm(T^{2j}\pm T^j+1)`$ and all its roots are roots of unity. Hence any noncyclotomic marked factor gives the binary exponent $`\min(CH,1)+o(1)`$ with $`H\ge\log\vartheta`$, where $`\vartheta^3=\vartheta+1`$ and $`\vartheta>1`$. [Smyth's nonreciprocal measure bound](https://doi.org/10.1112/blms/3.2.169).

The order condition $`\varphi(\mathrm{ord}(x))>r`$ ensures that every marked factor is noncyclotomic. A cyclotomic factor $`\Phi_l`$ would give $`\mathrm{ord}(x)\mid l`$ and hence $`\varphi(\mathrm{ord}(x))\le\deg\Phi_l\le r`$. For a longer signed return, (3) still bounds the binary rate when one measures its doubling $`K=|2A_n(x)|/|A_n(x)|`$. For $`q\ge2`$, Plünnecke's inequality $`|qA_n(x)|\le K^q|A_n(x)|`$ gives

```math
     \log|A_n(x)|\ge\min(nH,\log p)-d\log(10qn)-q\log K.
```

For $`q=2`$, the definition of $`K`$ improves the final cost to $`\log K`$. [Sumset bounds for larger digit alphabets](sharp-comparison-of-digit-alphabets-for-subset-sums.md).

## How binary growth constrains ordinary doubling

For any algebraic unit of degree $`d`$, independently of any chosen relation, put $`B=A_n(\alpha)`$ and $`k=\lfloor n/d\rfloor\ge1`$. For every integer $`q\ge2`$,

```math
            \frac{|qB|}{|B|}\ge
                 \left(1+(q-1)|B|^{-1/(dk)}\right)^d .                \tag{4}
```

Choose the lexicographically first representative of each sum in $`B`$ and sample these representatives uniformly. Write $`h_i`$ for the conditional entropy of bit $`i`$ given all earlier bits, so $`\sum_i h_i=\log|B|`$. On any retained mask $`U`$, the restricted word is first for its own partial sum, since replacing it by an earlier word would improve the full representative. The restricted entropy is therefore at most $`\log|A_U|`$, where $`A_U`$ denotes the binary sums on $`U`$. The entropy chain rule gives $`\log|A_U|\ge\sum_{i\in U}h_i`$. [Restriction of binary representatives](binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation).

Partition the first $`kd`$ positions into $`k`$ consecutive blocks of size $`d`$. Choose a block $`I`$ with $`\sum_{i\in I}h_i\le(\log|B|)/k`$. Its powers are an integral basis of $`\mathbb Z[\alpha]`$, because multiplication by the unit $`\alpha`$ preserves that order in both directions. Prescribe residues $`0,\ldots,q-1`$ on $`I`$, and let $`J`$ be the sites with nonzero prescribed residue. Freeze these digits, and use either zero or $`q`$ on every other site. This gives $`|A_{[0,n)\setminus J}|`$ points of $`qB`$ in one residue class modulo $`q\mathbb Z[\alpha]`$. Different prescriptions give disjoint classes by the basis property. Summation gives

```math
  \frac{|qB|}{|B|}\ge
     \sum_{J\subseteq I}(q-1)^{|J|}
                      \exp\left(-\sum_{i\in J}h_i\right)
     =\prod_{i\in I}(1+(q-1)e^{-h_i}).
```

The logarithm of each factor is convex and decreasing in $`h_i`$, proving (4). For example, if $`K=|2B|/|B|`$ and $`K^{1/d}\le2-\varepsilon`$ for $`0<\varepsilon<1`$, then $`n^{-1}\log|B|\ge(dk/n)\log(1/(1-\varepsilon))`$. At $`n=d`$ both sides of (4) equal $`((q+1)/2)^d`$.
