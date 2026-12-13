# Which conjugates two ordinary subset-sum counts can detect

Let $`p`$ be a prime, $`n=\lfloor\log_2p\rfloor`$, $`m=\lfloor n/2\rfloor`$, and take $`y`$ of multiplicative order greater than $`p^{1/3}`$. Write $`S_j`$ for the ordinary subset sums of $`1,y,\ldots,y^{j-1}`$, $`K_j=|S_j|`$, and $`D_j=|S_j+S_j|/K_j`$. Measure both quantities at $`j=m,n`$ and put $`T=1+\max(\ln D_m,\ln D_n)`$. Fix $`\epsilon>0`$ and suppose $`K_n\le p^{1-\epsilon}`$. If $`T\ln n\le c_\epsilon n`$ for a sufficiently small constant, the binary and doubled supports at both widths transfer to one nontorsion algebraic unit $`\alpha`$ of degree $`d\ll T`$ and bounded log Mahler measure $`H`$. Let $`u`$ count its conjugates on the unit circle, including both members of a complex conjugate pair. At both widths
```math
               |\ln K_j-jH-u\ln j|\le C T\ln(2+T),\qquad j=m,n .         \tag{1}
```
The constant is absolute at sufficiently large primes depending on $`\epsilon`$. Therefore whenever $`T\ln(2+T)=o(\ln n)`$, the observed counts recover the integer $`u`$ exactly, including when the units and their degrees vary:
```math
        u=\mathrm{round}\left(\frac{n\ln K_m-m\ln K_n}
                                       {n\ln m-m\ln n}\right),\qquad
        H=\frac{\ln K_n-\ln K_m-u\ln(n/m)}{n-m}
                   +O\left(\frac{T\ln(2+T)}{n}\right).                 \tag{2}
```
Each observed cardinality uses digits from zero through one or zero through two.

## Why the whole unit-circle contribution can be separated

The all-prime inverse theorem at width $`n`$ gives an irreducible marked polynomial preserving both partitions in the full window. Zero padding gives the same at $`m`$. The recovered degree satisfies $`d\le\ln D_n/\ln(3/2)`$, and $`H\le(1+o(1))(\ln p)/n`$. Since $`K_n<2^n`$ there is a signed collision. Trimming the ends makes it monic up to sign with unit constant coefficient, so its irreducible marked factor is a unit polynomial. High order excludes every cyclotomic possibility. [All-prime inverse and transfer](../../solved-conjectures/research/lehmer-mahler-measure/an-all-prime-inverse-for-binary-power-supports-with-growing-doubling.md)

For $`U_j(t)=1+t+\cdots+t^{j-1}`$ and $`\rho_\sigma=|\sigma\alpha|`$, the native binary radial estimate gives
```math
      \ln K_j=\sum_\sigma\ln U_j(\rho_\sigma)
                    +O((d+\ln D_j)\ln(2d))
```
as soon as $`j\ge d`$. This holds here since $`d\ll T`$ and $`m\asymp n`$. We need a uniform estimate for the contribution of nonneutral roots arbitrarily close to the circle. [Native radial estimate and proof](what-a-small-fourth-power-loss-forces-on-the-conjugate-moduli.md)

Form the squarefree reciprocal closure $`F`$ of the minimal polynomial $`P`$. This is $`P`$ if reciprocal and otherwise its product with its normalized reciprocal. Write $`k=\deg F\le2d`$. Its measure is bounded and its roots are closed under $`z\mapsto1/\overline z`$. Pair each outer root $`z`$ of modulus $`r>1`$ with its inner partner $`v=1/\overline z`$. In the Vandermonde matrix replace the row at $`z`$ by the difference of the rows at $`z`$ and $`v`$, divided by $`z-v`$. Its Euclidean length is at most $`k^{3/2}r^{k-1}`$ by the finite geometric-sum formula. Each unchanged row has length at most $`\sqrt k`$. The original determinant has absolute value at least one by the nonzero integral discriminant. Hadamard's bound for the transformed determinant therefore bounds $`\prod_{(z,v)}|z-v|^{-1}`$ by $`\exp(O(d\ln(2d)))`$, with the product of all outer powers bounded by $`M(F)^{k-1}`$. Since $`|z-v|=(r+1)(1-1/r)`$ and $`\prod_{r>1}(r+1)\le2^k M(F)`$, this proves
```math
   \sum_{\rho_\sigma\ne1}\ln\frac1{1-\min(\rho_\sigma,\rho_\sigma^{-1})}
                         \ll d\ln(2d).
```
Each pair contributes at most twice to this sum. For an outer root, $`U_j(r)=r^{j-1}U_j(1/r)`$, and a neutral root contributes precisely $`\ln j`$. The radial sum thus differs from $`jH+u\ln j`$ by at most $`O(d\ln(2d))`$. This proves (1). The coefficient $`n\ln m-m\ln n`$ in (2) is asymptotic to $`n\ln n/2`$, so the error before rounding is $`O(T\ln(2+T)/\ln n)`$. Subtraction of the two width estimates now gives the log measure.

## When the counts identify an exact algebraic value

In the smaller range $`T=o(\ln\ln n)`$, the measure estimate determines the algebraic number $`M(\alpha)`$ itself. Indeed a candidate measure is, up to sign, a product of conjugates of a bounded-measure unit of degree $`d\ll T`$. The product is an algebraic integer of degree at most $`2^d`$ because its conjugates are indexed by subsets of the roots. Each has absolute value at most the original measure. For two different candidates the nonzero algebraic integer difference has integral norm of absolute value at least one. The compositum has degree at most $`2^{d_1+d_2}`$, so the two values differ by at least $`\exp(-\exp(O(T)))`$. This exceeds the error $`O(T\ln(2+T)/n)`$ when $`T=o(\ln\ln n)`$. The candidates form a finite list by the degree and measure bounds. Distinct units may give the same measure.

The original small-doubling hypothesis is substantive. If an algebraic unit has a limiting binary support exponent strictly below its log Mahler measure, the native radial estimate forces its binary doubling ratio to grow exponentially with the width. The general Lehmer question still includes those sources.
