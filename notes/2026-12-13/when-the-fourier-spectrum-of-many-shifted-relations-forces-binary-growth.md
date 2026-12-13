# When the Fourier spectrum of many shifted relations forces binary growth

Let $`p`$ be a prime, $`x\in\mathbb F_p^\times`$, and let $`Y`$ count sums of subsets of $`1,x,\ldots,x^{n-1}`$. Write $`b`$ for the largest number of these sites on which all binary sums are distinct. Let $`\mathcal F`$ be a nonempty finite family of nonzero integral polynomials of maximum degree $`m\ge1`$, all vanishing at $`x`$ modulo $`p`$, and suppose $`2m\le n`$. Say that a factor is marked if it is primitive, irreducible over the rationals and vanishes at $`x`$ modulo $`p`$. All circle integrals use normalized Lebesgue measure. Define
```math
   K(\mathcal F)=\max_{\lambda_F\ge0,\ \sum_F\lambda_F=1}
       \int\left(\sum_{F\in\mathcal F}\lambda_F|F(e^{it})|^2\right)^{1/2}\,dt/(2\pi).
```
If the family has no common marked factor, then, for an absolute constant $`c>0`$,
```math
  K(\mathcal F)\ge c\,\frac{(p/Y)^{1/b}}{\sqrt{\ln(e n/b)}} .                     \tag{1}
```
The same estimate holds using the support and rank on just the first $`2m`$ sites and replacing $`n`$ by $`2m`$. There is no dependence on the number of returns. Among immediate upper bounds for $`K`$ are the largest coefficient Euclidean norm and the integral of the pointwise maximum of the absolute values.

At $`n=\lceil\log_2p\rceil`$, write $`\rho=\log_pY`$. For $`0<\rho\le1/2`$, absence of a common marked factor implies
```math
                 K(\mathcal F)\ge c'\,\frac{2^{1/\rho}}{\sqrt{\ln(e/\rho)}} .                \tag{2}
```
In particular a fixed bound on this spectral integral forces exponential binary growth, uniformly over primes, multipliers, degrees and family sizes under the stated hypotheses. This conditional statement leaves open what happens if all returns of bounded spectral cost have a common marked factor.

## Integer lifts in an ellipsoid

Here is a finite-group statement giving both bounds. Let $`\pi:\mathbb Z^d\to C_p`$ be an additive map, let $`Y_d`$ and $`b_d\ge1`$ be its binary support and rank, and let $`v_j`$ be any finite list of integral vectors in its kernel. Suppose $`C`$ is a positive definite real matrix with every diagonal entry at most one and
```math
                     v_j^\mathsf{T}C^{-1}v_j\le L^2
                     \qquad\text{for every }j .
```
If the real span of the list contains an integral vector with nonzero image under $`\pi`$, then
```math
           \ln(p/Y_d)\le b_d\ln\!\left(C_1 L\sqrt{\ln(e d/b_d)}\right).     \tag{3}
```
Every nonzero integral column forces $`L\ge1`$ by coordinate Cauchy–Schwarz.

To prove this, take independent columns spanning the same space. For each residue choose an integral lift in that real span by scaling the assumed vector. Transform the lift and the columns by $`C^{-1/2}`$. Apply Gram–Schmidt to the transformed columns, obtaining orthogonal directions $`g_j`$ with norms at most $`L`$. Process these directions from last to first. In direction $`g_j`$ write the current orthogonal projection as $`a_jg_j`$ and subtract an integral multiple of the original transformed column, choosing the floor or ceiling of $`a_j`$ with conditional mean $`a_j`$. This leaves residual $`\xi_jg_j`$ in this direction with conditional mean zero and scalar range of length at most one. Subtraction at earlier indices preserves that residual. Transforming back gives an integral lift $`W`$ with the same residue. For each coordinate vector $`e_i`$ the squared ranges of its successive scalar errors sum to at most
```math
   \sum_j|\langle C^{1/2}e_i,g_j\rangle|^2
                  \le L^2\|C^{1/2}e_i\|^2\le L^2 .
```
The conditional bounded-variable exponential-moment inequality and iteration give $`\Pr(|W_i|\ge t)\le2\exp(-2t^2/L^2)`$. This holds for each residue and hence for their uniform mixture.

Take an odd integer $`q\ge3`$ and write $`W=A+qU`$, where each coordinate of $`A`$ is the centered residue modulo $`q`$. In nats, entropy subadditivity gives
```math
    \ln p\le H(\pi(A))+\sum_i H(U_i)\le\ln Y_d+b_d\ln(q-1)+\sum_iH(U_i).
```
The last bound uses binary face compression for a digit box of side $`q`$. [Digit-box bound, equation (2)](../../solved-conjectures/research/lehmer-mahler-measure/how-binary-dissociation-controls-the-size-of-every-wider-digit-box.md)

For $`u=q^2/(2L^2)\ge1`$ the rounding tail gives $`\Pr(|U_i|\ge j)\le2\exp(-u(2j-1)^2)`$ for $`j\ge1`$, hence $`\mathbb E|U_i|\le4e^{-u}`$. Comparing its law to the symmetric geometric distribution with weights $`\exp(-u|k|/2)`$ gives $`H(U_i)\le C_2e^{-u/2}`$ by nonnegativity of relative entropy. Taking the least odd $`q\ge4L\sqrt{\ln(ed/b_d)}`$ bounds the entropy sum by $`C_2b_d`$ and proves (3).

There is also a simultaneous integral lifting conclusion. If $`L`$ is below the threshold in (3), put $`V=\mathop{\mathrm{span}}_{\mathbb R}\{v_j\}`$. Then $`V\cap\mathbb Z^d\subseteq\ker\pi`$. The map to the prime cycle factors through the free abelian group $`\mathbb Z^d/(V\cap\mathbb Z^d)`$. Taking the list to include every kernel vector in the ellipsoid makes the zero tests in this free group and in the prime cycle agree for every integral test vector in that ellipsoid. This also applies to a list of sites without a multiplicative recurrence.

## All shifts with one Fourier weight

For an even nonnegative integrable weight $`w`$ of integral one, positive almost everywhere, let $`C`$ be the real Toeplitz matrix of its Fourier coefficients on $`0,\ldots,d-1`$. Its diagonal equals one and it is positive definite by integration against squared trigonometric polynomials. If $`v`$ is the coefficient column of $`T^jF`$ fitting inside this window, weighted Cauchy–Schwarz and Fourier orthogonality give
```math
  v^\mathsf{T}C^{-1}v
     =\sup_{a\ne0}\frac{|a^\mathsf{T}v|^2}{a^\mathsf{T}Ca}
     \le\int |F(e^{it})|^2/w(t)\,dt/(2\pi).
```
The estimate applies simultaneously to every fitting shift.

The optimal upper bound furnished by these circle weights is $`K(\mathcal F)^2`$. Indeed any probability weights $`\lambda`$ on the polynomials give $`S=\sum_F\lambda_F|F|^2`$. Cauchy–Schwarz gives $`(\int\sqrt S)^2\le\int S/w\le\max_F\int |F|^2/w`$. Conversely choose a maximizing $`\lambda`$, which exists by continuity. Write $`K=\int\sqrt S`$ and take $`w=\sqrt S/K`$, positive off a finite set. Moving $`\lambda`$ toward a point mass at each $`F`$ yields $`\int |F|^2/\sqrt S\le K`$. For detail, the difference quotients for $`\sqrt{(1-t)S+t|F|^2}`$ are bounded below by $`-\sqrt S`$. Their integrals are nonpositive at a maximizer, so Fatou's lemma gives the asserted inequality from their right derivative. This proves the optimal-weight claim.

Take $`d=2m`$. If the primitive rational gcd $`D`$ of the family is unmarked in the sense $`D(x)\ne0\bmod p`$, its coefficient vector is an integral lift of a nonzero residue in the real span of the fitting shifts. Indeed write $`D=\sum_F A_F F`$ over the rationals. Pick a member $`F_0`$ of degree $`m`$. Reduce each $`A_F`$ for $`F\ne F_0`$ modulo $`F_0`$ and absorb the excess into the coefficient of $`F_0`$. All products now have degree less than $`2m`$, since the product involving $`F_0`$ is the difference of $`D`$ and the other products. Thus (3) proves (1). The same proof with zero padding works directly at width $`n`$.

For (2), put $`a=\ln(p/Y)`$ and $`B=\log_2Y`$. The logarithmic derivative of $`e^{a/b}/\sqrt{\ln(en/b)}`$ is $`-a/b^2+1/[2b\ln(en/b)]`$, which is negative for $`1\le b\le B`$ when $`\rho\le1/2`$. Using $`b\le B`$ gives $`e^{a/B}=2^{1/\rho-1}`$ and $`n/B\le2/\rho`$. This proves (2).

For instance, for a family of sums of at most $`r`$ signed interval polynomials with common stride $`s\ge1`$ and individual lengths at most $`k`$, a single envelope is $`r\min(k,1/|\sin(st/2)|)`$. Its integral is $`O(r\ln(2k))`$. The bound applies directly at the original degree even when the coefficients overlap. When $`x^s\ne1`$ and there is enough spare width, multiplying by $`1-T^s`$ gives a separate sparse certificate for this example. The Fourier estimate works with any number of spectral peaks and requires neither extra degree nor an integral multiplier.
