# A bound from the angular distribution after omitting one pair of conjugates

Let $`P`$ be a monic irreducible polynomial of even degree $`d\ge4`$ whose roots are nontorsion algebraic units. Put $`H=\ln M(P)`$. Select one pair of nonreal conjugate roots $`z,\bar z`$ with $`0\lt\phi=\arg(z)/(2\pi)\le1/12`$. A single angular comparison on the other $`d-2`$ roots implies $`H>1/6`$, above the log measure of the degree-ten benchmark. The comparison permits roots both on and off the unit circle. For a Salem polynomial the starting identity below specializes to the sine product in the constant of its Jacobi inversion formula. [Jacobi cusp formula](jacobi-inversion-at-the-real-cusp-of-a-salem-euler-product.md)

## The angular comparison

For each remaining root $`w`$ put $`\rho_w=\min(|w|,|w|^{-1})`$ and $`\psi_w=\arg(w)/(2\pi)`$. On the circle $`\mathbb R/\mathbb Z`$ take the probability measure whose density at $`v`$ is

~~~math
 \frac{1-\rho_w^2}{|1-\rho_w e^{2\pi i(v-\psi_w)}|^2}.
~~~

For $`\rho_w=1`$ use the point mass at $`\psi_w`$. Push the measure forward by distance to the nearest integer, giving a measure on $`[0,1/2]`$. Half the sum of these measures has total mass $`m=(d-2)/2`$. Split its quantiles in order into $`m`$ unit masses, splitting atoms when necessary. Let $`t_j`$ be the mean of the $`j`$th unit mass. Define

~~~math
 \beta_j=\frac{j-1/2}{2m},\qquad
 \omega_j=\frac{\pi}{2m}\cot(\pi\beta_j),\qquad
 D_l=2m\sum_{j=1}^l(t_j-\beta_j),\qquad \omega_{m+1}=0,
~~~

~~~math
 E=\sum_{l=1}^m(\omega_l-\omega_{l+1})D_l .
~~~

**Theorem.** If $`E\le1/5`$ for any selected pair, then $`H>1/6`$. In particular it suffices that $`\sum_{j=1}^l t_j\le l^2/(4m)`$ for every $`l`$. Individual angular displacements can have either sign. Even $`E\le0`$ is weaker as a test on angular measures than demanding the prefix inequalities. For $`m=2`$ take $`t_1=\beta_1+a`$ and $`t_2=\beta_2-a\omega_1/\omega_2`$ for sufficiently small $`a>0`$. These are the ordered means of two point masses. The first prefix inequality fails and $`E=0`$ by summation by parts.

## Proof

Write $`f(t)=\ln(2\sin\pi t)`$. Its integral against the folded probability measure for $`w`$ equals $`\ln|1-\rho_w e^{2\pi i\psi_w}|`$. For $`\rho_w<1`$ this follows by taking the Fourier series of $`\ln|1-se^{2\pi i v}|`$ for $`s<1`$ and applying the Poisson kernel, then letting $`s\uparrow1`$. The boundary logarithms converge in $`L^1`$ by dominated convergence, using $`|1-se^{2\pi iv}|^2=(1-s)^2+4s\sin^2\pi v`$. For $`\rho_w=1`$ the integral is a point evaluation away from zero. The irreducible nontorsion polynomial has no root equal to one.

Concavity bounds the integral of $`f`$ on the $`j`$th unit mass by $`f(t_j)`$. The tangent inequality at $`\beta_j`$ bounds $`f(t_j)-f(\beta_j)`$ by $`2m\omega_j(t_j-\beta_j)`$. The latter terms sum to $`E`$. The points $`e^{\pm2\pi i\beta_j}`$ are the roots of $`T^{2m}+1`$, so $`\sum_j f(\beta_j)=(\ln2)/2`$. Put $`h=|\ln|z||`$. Since the product of the root moduli is one, $`h\le H`$. The nonzero integer $`P(1)`$ therefore satisfies

~~~math
 1\le\sqrt{|P(1)|}
 \le \sqrt2\, e^{E+H/2}\,|1-e^{-h+2\pi i\phi}|.
~~~

Indeed each root contributes the log of its modulus outside the disk, when positive, plus its Poisson integral. Pair the contributions of $`z,\bar z`$ and take half the total.

To prove the theorem assume $`H\le1/6`$ and put $`b=2\sin(\pi/12)<13/25`$. The squared chord is convex in $`e^{-h}\in[e^{-H},1]`$. Evaluation at the two endpoints bounds $`e^{H/2}|1-e^{-h+2\pi i\phi}|`$ by

~~~math
 \max\{e^{1/12}b,\sqrt{4\sinh^2(1/12)+b^2}\}\le 156/275 .
~~~

Here $`e^{1/12}<12/11`$ and $`2\sinh(1/12)<1/5`$ by the power series. Since $`e^{1/5}=(e^{1/10})^2<100/81`$, the upper bound for $`\sqrt{|P(1)|}`$ would be at most $`\sqrt2(100/81)(156/275)<1`$, a contradiction.

## Consequences for the original subset sums

For a prime $`p`$ let $`x\in\mathbb F_p^\times`$ and fix a word length $`n`$. Suppose $`P`$ divides every integer polynomial $`\sum_{j=0}^{n-1}(u_j-v_j)T^j`$ for which binary words $`u,v`$ have the same value at $`x`$. Choosing any root $`\alpha`$ of $`P`$, evaluation at $`\alpha`$ defines a surjection from the residue endpoints onto the algebraic endpoints. The two-group Gaussian bound then gives, whenever the angular comparison holds,

~~~math
 \left|\left\{\sum_{j=0}^{n-1}u_j x^j:u_j\in\{0,1\}\right\}\right|
 \ge\left(\frac{\Theta(1/2)}{\Theta(e^{2/3}/2)}\right)^{n/2},
 \qquad \Theta(t)=\sum_{k\in\mathbb Z}e^{-t k^2}.
~~~

This applies at every prime under the stated common-divisor condition. For the slow marks on the established density-one prime set the catalogue supplies such a source, but whether one of its conjugate pairs satisfies the comparison remains open. [All-width Gaussian inequality](../2026-12-15/which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md#comparing-exponential-growth-with-an-explicit-remainder) · [Catalogue and endpoint bijection](three-ordinary-subset-sums-at-one-prescribed-stride.md#why-a-triple-at-a-large-stride-cannot-lift)

Along any sequence of degrees tending to infinity with $`H`$ bounded, $`(1/12+o(1))d`$ pairs qualify for the angular test. Indeed the absolute logarithmic height is $`H/d\to0`$ and Bilu's theorem makes the arguments equidistribute on the circle. Count just the upper-sector roots of argument in $`(0,\pi/6]`$, one per pair. The sector endpoints have Haar measure zero. For any such sequence with $`H\le1/6`$, every one of these pairs has $`E>1/5`$. Equidistribution alone gives the sector count. It gives no such upper bound on the angular statistic. [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)
