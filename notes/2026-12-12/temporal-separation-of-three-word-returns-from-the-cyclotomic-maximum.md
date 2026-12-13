# Temporal separation of three-word returns from the cyclotomic maximum

For a monic integral unit-constant polynomial $`F`$ of degree $`d`$ with a nontorsion root, let $`p_{Bd}(F)`$ be the probability that three independent fair binary words of width $`Bd`$ have the same remainder modulo $`F`$. For even $`B\ge2`$ put $`b_B=8^{-B}\sum_k\binom Bk^3`$. There are absolute $`c,C>0`$ such that
```math
               p_{Bd}(F)\le C\,b_B^d\exp[-c\sqrt{B\log(2B)}].
```
The reference value $`b_B^d`$ is the exact cyclotomic maximum. This bound gives a relative loss tending to zero even when $`d`$ is fixed, with constants independent of the degree. At fixed $`F`$ there is also exponential decay in $`B`$ with a rate depending on its Mahler measure. [Exact cyclotomic maximum](the-largest-three-word-return-at-a-fixed-factor-degree.md) · [Gaussian estimate at a fixed factor](quadratic-excess-in-three-word-binary-collisions.md)

The proof uses a more precise bound. Set $`q=\lceil C_0\log(2dB)\rceil`$ for a sufficiently large absolute $`C_0`$. When $`q\le B/2`$, the relative probability is at most
```math
                  C B\exp[-c(B/q)\log q].
```
The time scale $`q`$ comes from bounded-frequency observations of separated block positions.

## Observations at separated block positions

Let $`A`$ be multiplication by $`T^d`$ in the integral power basis of $`\mathbb Z[T]/F`$ and let $`S(x,y)=(A^tx,A^ty)`$ on the double torus $`\mathbb T^{2d}`$. Put
```math
 f(u,v)=|\cos(\pi u)\cos(\pi v)\cos(\pi(u+v))|,\qquad
 L(x,y)=\prod_{i=1}^d f(x_i,y_i),\qquad \nu=L^B/b_B^d.
```
The function $`\nu`$ is a probability density. Its Fourier transform vanishes off the box of radius $`B`$ in the maximum norm. In fact, for even $`B`$, the absolute values disappear from $`f^B`$, and expanding all three cosine powers gives the asserted support. Fourier inversion for the actual triple return and removal of the signs give
```math
 \frac{p_{Bd}(F)}{b_B^d}
      \le \int_{\mathbb T^{2d}}\prod_{j=0}^{B-1}\nu(S^jz)^{1/B}\,dz .
```
Separate the indices by residue modulo $`q`$ and apply Hölder with weights $`K/B`$, where $`K`$ is the size of each residue class. The right side is bounded by the weighted geometric mean of integrals
```math
        H_K=\int\prod_{j=0}^{K-1}\nu(S^{qj}z)^{1/K}\,dz ,
        \qquad K\in\{\lfloor B/q\rfloor,\lceil B/q\rceil\}.
```
Haar invariance absorbs the initial offset of each class.

Observe the first coordinate pair of $`S^{qi}z`$ at each $`i=0,\ldots,K-1`$, adding independent torus noise to each entry. Use the density $`\kappa_B(u)=c_B\cos^{2B}(\pi u)`$, where $`c_B`$ normalizes it. All frequency indices of the noise lie in $`[-B,B]`$. For input density $`\nu(S^{qj}z)`$ the $`K`$ observed pairs are exactly independent. At position $`j`$ their density is the convolution $`h_B`$ of $`f^B/b_B`$ with $`\kappa_B\otimes\kappa_B`$. At every other position their density is one.

To prove this product assertion, let $`m_i`$ be the frequency on the first entry of the $`i`$th observation. Only $`|m_i|\le B`$ matter after smoothing; the same holds for the second entries. Applying $`S^{qj}`$ as a Haar change of variables, nonvanishing of a joint Fourier coefficient requires the coefficient vector of the power-basis remainder of the Laurent polynomial
```math
                     \sum_{i=0}^{K-1}m_i T^{dq(i-j)}
```
to have maximum norm at most $`B`$. Negative powers have integral remainders because $`F(0)=\pm1`$.

By the house theorem there are roots $`\beta_+,\beta_-`$ of $`F`$ with $`|\beta_+|^d\ge2^{1/4}`$ and $`|\beta_-|^{-d}\ge2^{1/4}`$. Apply the theorem to a nontorsion irreducible unit factor and its reciprocal. If any $`m_i\ne0`$ occurs above $`j`$, use the greatest such $`i`$ and evaluate at $`\beta_+`$. With $`\rho=|\beta_+|^d`$, the lower exponents together have size at most $`B/(\rho^q-1)`$ times the modulus of that highest power. Its coefficient has modulus at least one. A remainder with coefficients bounded by $`B`$ has modulus at most $`dB\rho`$. Our choice of $`q`$ ensures $`\rho^q>2dB\rho`$ and $`B/(\rho^q-1)<1/2`$, giving a contradiction. If there is no such index above $`j`$ but one below, evaluate the least exponent at $`\beta_-`$. The same geometric-series argument contradicts the remainder bound $`dB`$. Thus all frequencies off $`j`$ vanish, and the identical argument works for the second entries. At $`j`$ the original marginal is the normalized density $`f^B/b_B`$, proving the claim by Fourier inversion. [Dimitrov's house theorem](https://annals.math.princeton.edu/articles/22975)

## Multiplying the losses across observations

For probability densities $`u_1,\ldots,u_K`$, applying a common probability transition increases $`\int(\prod_i u_i)^{1/K}`$. Indeed Hölder over the input conditional on an output bounds the integral of the product by the product of the integrals, and one then integrates over the output. The transition here has a bounded smooth output kernel. Since the observed joint law at each time has only its own nonuniform marginal, this yields
```math
                   H_K\le\left(\int_{\mathbb T^2} h_B(w)^{1/K}\,dw\right)^K.
```
The elementary cosine bound and $`b_B\asymp B^{-1}`$ give $`f^B/b_B\le CB\exp[-cB(\|u\|^2+\|v\|^2)]`$, where $`\|\cdot\|`$ is distance to zero modulo one. The product noise has the same bound because $`c_B\ll\sqrt B`$. Convolution preserves this form with changed absolute constants. Indeed split off half of the exponents, use the torus triangle inequality on the other halves, and integrate the remaining Gaussian bound. Thus
```math
       \int h_B^{1/K}\le (CB)^{1/K}\,\frac{C K}{B},
       \qquad H_K\le CB(CK/B)^K .
```
For $`q\le B/2`$, the possible $`K`$ are comparable to $`B/q`$ and $`CK/B\le C'/q`$. Choosing the absolute constant in $`q`$ sufficiently large gives the stated temporal estimate.

Finally, if $`\log(2d)\ge\sqrt{B\log(2B)}`$, the independent degree estimate $`C d^{-1/10}(\log(2d))^{3/8}`$ for the relative return already bounds it by $`C'\exp[-c\sqrt{B\log(2B)}]`$. Otherwise $`q\le C'\sqrt{B\log(2B)}`$. For large $`B`$ one has $`q\le B/2`$, and $`(B/q)\log q\gg\sqrt{B\log(2B)}`$ by monotonicity of $`\log q/q`$. The polynomial prefactor is absorbed after decreasing $`c`$. Enlarging $`C`$ covers bounded $`B`$. [Degree-dependent separation](how-many-coordinate-changes-a-three-word-return-can-hide.md)

## Exponential separation for Salem polynomials and a range of reciprocal signatures

For every Salem minimal polynomial, uniformly in its degree and its Mahler measure,
```math
                        p_{Bd}(F)\le C b_B^d e^{-cB}.
```
More generally fix $`C_1>0`$. The same estimate, with constants allowed to depend on $`C_1`$, holds for every monic reciprocal irreducible nontorsion unit polynomial for which the number $`r`$ of roots outside the unit disk satisfies
```math
             r\le C_1 d\,\frac{(\log\log(3d))^3}{(\log(2d))^4}.
```
This improvement uses the distribution of the conjugate moduli in the separation of time indices.

Write $`H=\log M(F)`$ and $`R=d\log\max_\beta|\beta|`$. Reciprocity gives both an expanding and a contracting conjugate with extreme block modulus $`e^R`$ and $`e^{-R}`$. Since $`R\ge dH/r`$, Dobrowolski's lower bound and the signature hypothesis yield $`R\ge c_{C_1}\log(2d)`$ for all sufficiently large $`d`$. This includes the Salem case $`r=1`$. The proof using separated observations only required $`e^{(q-1)R}>2dB`$ and $`e^{qR}>2B+1`$. For $`B\le d`$ these inequalities hold with a sufficiently large *constant* $`q`$, independent of $`B,d`$. Increase $`q`$ further so that $`CK/B<1/2`$ in the affinity estimate when $`B\ge2q`$. It gives $`C B\,e^{-c B}`$ in this range. Adjusting the constants absorbs the prefactor and bounded $`B`$. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

For $`B>d`$ no signature condition is needed. The maximum probability of a single word remainder is at most $`e^{-Bd I(H)}`$, so $`p_{Bd}(F)\le e^{-2Bd I(H)}`$ by conditioning on the first word. The increasing Gaussian exponent $`I(H)`$ satisfies $`I(H)\gg\min(H,1)`$. Dobrowolski gives $`I(H)\gg w_d`$, where $`w_d=(\log\log(3d)/\log(2d))^3`$ for $`d\ge2`$. For large $`d`$, $`dw_d/\log(2d)\to\infty`$. Since $`B/\log(2B)`$ is increasing for $`B\ge2`$, one has $`BI(H)\ge 2\log(B/c_0)`$ for every $`B>d`$ and large $`d`$, where $`b_B\ge c_0/B`$. Consequently $`p_{Bd}(F)/b_B^d\le e^{-Bd I(H)}\le e^{-cB}`$. At bounded $`d`$, the same argument works for all large $`B`$ using the positive lower bound for $`I(H)`$ in those finitely many degrees. This completes the estimate. [Gaussian endpoint bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

A positive decay rate per *site* would require control at scale $`Bd`$. The exponential gain here is per block of $`d`$ sites.
