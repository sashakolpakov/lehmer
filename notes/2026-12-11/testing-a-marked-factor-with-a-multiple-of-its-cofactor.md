# Testing a marked factor with a multiple of its cofactor

Let $`D=PR`$ be a monic integral unit polynomial, where $`P`$ is irreducible of degree $`d`$ and $`R`$ has degree $`r`$. For a monic polynomial $`F`$ of degree $`e`$ write $`A_{F,l}`$ for the matrix of the first $`l\ge e`$ powers in the power basis modulo $`F`$, and $`W_F(l)=\det(A_{F,l}A_{F,l}^*)^{1/2}`$. Write $`G_j(F)`$ for the Gram determinant of the first $`j`$ coefficient shifts of $`F`$. Complementary minors give $`W_F(l)^2=G_{l-e}(F)`$.

For any nonzero real or complex polynomial $`A`$ coprime to $`P`$ over the complex numbers, put $`J=RA`$ and $`m=\deg J`$. At every $`n\ge d+r`$,

```math
 W_P(n)\sqrt{G_d(R)}\,|\mathrm{Res}(P,A)|
                \le W_D(n+m)\,\|J\|_\infty^d .                          \tag{1}
```

The norm is the supremum on the unit circle. Over the integers, both factors multiplying $`W_P(n)`$ on the left are at least one. For $`R=1`$ use $`G_d(1)=1`$.

In fact multiplication by $`R`$ embeds the coefficient space modulo $`P`$ into the one modulo $`D`$. The embedding has columns $`R,XR,\ldots,X^{d-1}R`$, which all have degree below $`d+r`$. Multiplication by $`J`$ gives the composition $`E_J`$ of this embedding with multiplication by $`A`$ modulo $`P`$. The latter has determinant $`\mathrm{Res}(P,A)`$. Hence the $`d`$-dimensional volume factor of $`E_J`$ is exactly $`\sqrt{G_d(R)}|\mathrm{Res}(P,A)|`$. Let $`C_J`$ multiply an ordinary coefficient polynomial of length $`n`$ by $`J`$ without truncation. The power matrices satisfy

```math
              E_J A_{P,n}= A_{D,n+m} C_J .
```

Parseval bounds $`\|C_J\|\le\|J\|_\infty`$. Taking the operator norm on the $`d`$th exterior power gives the left side of (1) exactly, since $`A_{P,n}`$ maps onto a space of dimension $`d`$. All singular values of $`A_{D,n+m}`$ are at least one because its first $`d+r`$ columns form the identity. The product of its largest $`d`$ singular values is therefore at most $`W_D(n+m)`$. This proves (1), including when $`P`$ divides $`R`$.

## Consequences at a sparse finite-field band

Use the collision polynomial $`D`$ at the original width $`n=\lfloor\log_2 p\rfloor`$. Let $`h`$ be the negative log fair collision probability divided by $`n+1`$ at width $`n+1`$, assume $`h\to0`$, and put $`b=\ln(1/h)`$. Then $`d+r=o(n)`$ and $`\ln W_D(n)\ll n/b`$. The logarithm of the shift Gram determinant is concave in the number of shifts and starts at zero. Thus

```math
               \ln W_D(n+m)\le \frac{n+m-d-r}{n-d-r}\ln W_D(n)
                               \ll (n+m)/b .
```

At any fixed $`c,\delta>0`$ with $`c+\delta\le1`$, let $`h_0=n^{-1}\ln|S_n(y)|\to0`$, $`b_0=\ln(1/h_0)`$ and $`s=\exp[-c b_0\ln b_0/h_0]`$. Suppose the order of $`y`$ is at least $`\kappa n`$ for fixed $`\kappa>0`$ and the Fourier band counts zero. If $`N_n(s)\le p^{1-c-\delta}`$, the marked nontorsion factor $`P`$ satisfies $`\ln W_P(n)\ge(\delta\ln2-o(1))n`$. Therefore every filter in (1) satisfies

```math
 d\ln\|RA\|_\infty-\ln|\mathrm{Res}(P,A)|-\tfrac12\ln G_d(R)
       +O((n+\deg(RA))/b)\ge(\delta\ln2-o(1))n .                        \tag{2}
```

This compares the contribution of the marked factor with the shape of its cofactor. The filter need only satisfy the polynomial conditions in (1), including for primes dividing its evaluation resultant. [Whole-polynomial volume estimate](when-the-regularized-scattering-integral-is-small-for-the-original-binary-word.md#counting-wide-native-digits-at-the-lattice-smoothing-scale) · [Finite-field scattering lower bound](a-log-log-gain-in-ordinary-binary-growth-from-a-sparse-fourier-band.md#the-scattering-spectrum-required-by-a-sparse-band)

For example suppose $`R`$ divides $`\prod_{j=1}^v(X^{u_j}-1)`$ for positive integers $`u_j`$. Take this product for $`J`$. Its quotient $`A=J/R`$ is integral and all its roots are roots of unity. Hence $`\mathrm{Res}(P,A)`$ is a nonzero integer, and $`\|J\|_\infty\le2^v`$. A failure of the indicated size requires

```math
             dv\ln2+O((n+\textstyle\sum_j u_j)/b)
                                      \ge(\delta\ln2-o(1))n .
```

In particular the predicted population $`N_n(s)\ge p^{1-c-o(1)}`$ holds if $`v=o(n/d)`$ and $`\sum_j u_j=o(nb)`$. The individual binomials can cover several cyclotomic factors at once. Repeated occurrences in the product cover multiplicities. A squarefree cofactor whose conductors divide a common $`u=o(nb)`$ needs just one binomial, regardless of its degree.

## The cofactor degree and its root multiplicities

Suppose $`r\ge1`$. List the distinct complex roots $`z_i`$ of $`R`$, with multiplicities $`m_i`$, and put $`T=\sum_i m_i^2`$. Every deficient band above must satisfy

```math
                       r\sqrt T\,\ln(2r)\gg_\delta n .                 \tag{3}
```

In particular a squarefree cofactor requires $`r^{3/2}\ln(2r)\gg_\delta n`$. Formula (3) applies to arbitrary mixtures of cyclotomic and nontorsion factors.

Fold the roots of each monic unit polynomial $`F`$ into the closed disk by replacing $`z`$ with $`1/\bar z`$ at roots outside it. With $`\beta`$ the folded roots including multiplicities, write $`f_{F,x}(z)=\prod_\beta(1-x\bar\beta z)`$. At radius $`x=e^{-1/r}`$ the finite Gram comparison gives

```math
 \ln G_r(P)\le 2rH(P)+d+\ln G_r(f_{P,x})
 \le d+\ln G_r(D)+2r\ln\|1/f_{R,x}\|_\infty .
```

For the second inequality use $`f_{P,x}=f_{D,x}/f_{R,x}`$ in the Gram integral on the circle. Increasing the radial parameter in the nonnegative finite Schur sum gives $`G_r(f_{D,x})\le e^{-2rH(D)}G_r(D)`$, and $`H(P)\le H(D)`$. Since $`d+r=o(n)`$, eventually $`r\le n-d-r`$ and hence $`\ln G_r(D)\le 2\ln W_D(n)\ll n/b`$. For a deficient band the short-section comparison gives $`\ln G_r(P)\ge(2\delta\ln2-o(1))n`$. [Finite Gram comparison and radial monotonicity](../../solved-conjectures/research/lehmer-mahler-measure/how-binary-occupancy-in-one-interval-controls-mahler-measure.md#finite-bounds-from-traces-of-roots) · [Comparison with the section of length equal to the cofactor degree](when-the-regularized-scattering-integral-is-small-for-the-original-binary-word.md#locating-the-scattering-mass-in-a-shorter-section)

For the folded roots $`\beta_i`$ of $`R`$ write $`S_j=\sum_i m_i\beta_i^j`$ and $`L_x=\ln(1/(1-x))`$. Expanding the logarithm of the regularized polynomial and applying Cauchy–Schwarz gives

```math
 \ln\|1/f_{R,x}\|_\infty
        \le \sqrt{L_x\sum_{j\ge1} x^j |S_j|^2/j}.
```

Here $`\prod_{i\lt j}|z_i-z_j|^{2m_i m_j}=\mathcal D`$ is a positive integer. Factoring $`R`$ over the rationals expresses it as a product of absolute discriminants and absolute resultants of distinct factors with positive integer exponents. In the logarithmic expansion of the energy, pairs from the same distinct root contribute at most $`T L_x`$. For unequal roots use

```math
 |1-x\beta_i\bar\beta_j|
    \ge\sqrt{x}\,|1-\beta_i\bar\beta_j|
    \ge\sqrt{x}\,|z_i-z_j|/(\max(1,|z_i|)\max(1,|z_j|)).
```

Thus the full energy is at most $`T L_x+r/2+2rH(R)-\ln\mathcal D`$. Since $`T\ge r`$, $`H(R)\le H(D)=o(1)`$ and $`L_x\ll\ln(2r)`$, the logarithm of the inverse norm is $`O(\sqrt T\ln(2r))`$. Substituting this in the short-section bound proves (3).
