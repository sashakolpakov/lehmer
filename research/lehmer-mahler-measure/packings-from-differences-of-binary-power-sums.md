# Packings from differences of binary power sums

A mixed collision is an equality of two binary power sums for which at least one residue class of exponents gives different partial sums. The signed differences within each class determine whether a mixed collision exists. They can certify a collision even when the product of the binary class sizes fits in the prime field. For real quadratic units between two and three, the resulting packing bound has exponential rate equal to the logarithmic Mahler measure. [Residue-class splitting criterion](when-binary-power-sums-separate-by-residue-class.md)

## Packing the signed differences

Write $`A_j(z)=\{\sum_{h=0}^{j-1}\epsilon_h z^h:\epsilon_h\in\{0,1\}\}`$ and $`D_j(z)=A_j(z)-A_j(z)`$. In $`\mathbb F_p`$, fix $`x\ne0`$, a stride $`1\le b\le n`$, and $`z=x^b`$. Class $`i`$ contains $`m_i=1+\lfloor(n-1-i)/b\rfloor`$ exponents for $`0\le i<b`$. Splitting means that $`(a_i)\mapsto\sum_i x^i a_i`$ is injective on $`\prod_i A_{m_i}(z)`$. Equivalently,

```math
 d_i\in D_{m_i}(z),\qquad \sum_i x^i d_i=0
 \quad\Longrightarrow\quad d_i=0\ \text{for every }i.
```

Call a finite set $`K`$ a clique for $`D`$ if $`K-K\subset D`$. Under splitting the same sum map is injective on the product of **any** cliques $`K_i`$ for $`D_{m_i}(z)`$. In particular $`p\ge\prod_i|K_i|`$.

There is also a Fourier bound. For a symmetric set $`D`$ containing zero, let $`\mathcal T(D)`$ be the supremum of $`\sum_t f(t)/f(0)`$ over real even functions supported on $`D`$ with $`f(0)>0`$ and nonnegative Fourier transform. Use the unnormalized transform $`\widehat f(\xi)=\sum_t f(t)e^{2\pi i\xi t/p}`$. Then splitting implies

```math
                         p\ge\prod_{i=0}^{b-1}\mathcal T(D_{m_i}(z)).
```

Indeed, orthogonality and the absence of nonzero zero tuples give
```math
 \prod_i f_i(0)
 =\sum_{\sum_i x^i d_i=0}\prod_i f_i(d_i)
 =\frac1p\sum_{\xi\in\mathbb F_p}\prod_i\widehat f_i(x^i\xi)
 \ge \frac1p\prod_i\widehat f_i(0).
```
For a clique, $`f(t)=|K\cap(K+t)|`$ has quotient $`|K|`$. The optimization is the Turán extremal problem for a positive definite function of prescribed support. [Kolountzakis and Révész](https://doi.org/10.1112/S0024610706023234)

On the additive lattice $`\mathbb Z[\alpha]`$ of an algebraic integer use the same definition, requiring the Fourier transform to be nonnegative on all characters. A fixed finite clique reduces to one of the same size at all degree-one reductions outside the primes dividing norms of nonzero clique differences. A fixed Fourier certificate also transfers if its support meets the reduction kernel only at zero. Summing its coefficients over the reduction fibers keeps its total and its value at zero, and the reduced transform is the restriction of the original transform.

## A Salem quartic at seven digits

Let $`\alpha>1`$ be the largest root of $`T^4-T^3-T^2-T+1`$. The trace $`u=\alpha+\alpha^{-1}`$ satisfies $`u^2-u-3=0`$. One trace conjugate exceeds two and the other lies strictly between minus two and two. Thus $`u^2-4`$ is negative under one real embedding and cannot be a square in the trace field. This proves irreducibility and gives a reciprocal pair of real roots and two unit-circle roots.

In the basis $`1,\alpha,\alpha^2,\alpha^3`$, set
```math
 A=A_7(\alpha),\qquad
 v=(-2,1,4,5),\qquad w=(-1,2,2,3),\qquad K=A\cup\{v,w\}.
```
Exact enumeration gives $`|A|=116`$, $`|A-A|=1267`$, $`|K|=118`$ and $`K-K=A-A`$. Consequently at width $`7b`$, for reductions preserving these clique points, splitting requires $`p\ge118^b`$. The bound from the binary class sizes alone is $`p\ge116^b`$.

At $`p=13751`$, take $`x=3250`$ of odd order $`6875`$. Its square $`z=1732`$ is a root of the quartic. The binary set and the enlarged clique retain all $`116`$ and $`118`$ points respectively. Since $`116^2\le13751<118^2`$, the clique proves a mixed even–odd collision, while the cardinality of the binary product permits an injection. One such collision is $`1+x^4+x^5+x^6+x^{11}=x`$, whose even-index contribution is $`5684`$. Direct enumeration gives $`|A_{14}(x)|=9157`$. [Exact verifier](verify_difference_packings_of_binary_power_sums.py)

## The Mahler rate for real quadratic units between two and three

Suppose $`2<\lambda<3`$ is a real quadratic algebraic unit, and write $`\lambda'`$ for its conjugate. Its Mahler measure is $`\lambda`$ and $`|\lambda'|=\lambda^{-1}`$. The largest power in any nonzero signed word dominates the sum of all earlier powers, so $`|A_j(\lambda)|=2^j`$. In contrast, if $`\omega(D)`$ denotes the maximum clique size, then
```math
 \omega(D_j(\lambda))\asymp_\lambda
 \mathcal T(D_j(\lambda))\asymp_\lambda \lambda^j.
```

Put $`c=2-(1-|\lambda'|)^{-1}>0`$. Every $`y\in\mathbb Z[\lambda]`$ with $`|y|\le\lambda^j/2`$ and $`|y'|<c`$ is in $`D_j(\lambda)`$. To see this, start at $`i=j-1`$ and round the current residual divided by $`\lambda^i`$ to the nearest integer. At each step the quotient has absolute value at most $`\lambda/2<3/2`$, so the chosen digit belongs to $`\{-1,0,1\}`$ and the new residual has absolute value at most $`\lambda^i/2`$. After the last step the residual $`v`$ satisfies $`|v|\le1/2`$ and $`|v'|<c+(1-|\lambda'|)^{-1}=2`$. Its integral norm has absolute value less than one, forcing $`v=0`$.

The lattice points defined by $`|y|\le\lambda^j/4`$ and $`|y'|\le c/4`$ therefore form a clique $`K_j`$. There are $`\gg_\lambda\lambda^j`$ points in this rectangle. Indeed, choose a fixed $`t`$ so large that the centered fundamental parallelogram of the basis $`\lambda^t,\lambda^{t+1}`$ has conjugate half-width less than $`c/8`$. This is a basis because $`\lambda`$ is a unit. Shrink the rectangle in both directions by the corresponding half-widths. Each point of the smaller rectangle is in a cell centered at a point of $`K_j`$. Its area is $`\gg_\lambda\lambda^j`$ for large $`j`$, and each cell has fixed area. Conversely, all of $`D_j`$ has real coordinate of size $`O_\lambda(\lambda^j)`$ and conjugate coordinate of size $`O_\lambda(1)`$. Thickening that rectangle by one fixed cell gives $`|D_j|\ll_\lambda\lambda^j`$. Positive definiteness implies $`|f(y)|\le f(0)`$, so $`\omega(D_j)\le\mathcal T(D_j)\le |D_j|`$ proves both estimates.

At **every** prime and every reduced root $`z`$ of the quadratic polynomial, $`D_j(z)`$ has a clique of size $`\gg_\lambda\min(p,\lambda^j)`$. For $`\lambda^j\le p`$, a nonzero difference of two points of $`K_j`$ has absolute norm at most $`(\lambda^j/2)(c/2)<p`$ and thus remains nonzero. For larger $`j`$ use the clique at width $`\lfloor\log p/\log\lambda\rfloor`$, using the fact that signed difference sets increase with the width.

In particular, let $`n=\lceil C\log p\rceil`$, $`2\le b=o(\log p)`$, and $`x^b=z`$. If $`C\log\lambda>1`$, a mixed collision occurs for every sufficiently large such prime. Indeed, the logarithm of the product of the clique sizes is at least
```math
 \sum_i\min(m_i\log\lambda,\log p)-O_\lambda(b)
 \ge \min(n\log\lambda,b\log p)-O_\lambda(b),
```
since the lengths differ by at most one. This exceeds $`\log p`$. The conclusion includes the range $`1/\log\lambda<C<1/\log 2`$, where even all $`2^n`$ binary words could fit in the field.

For $`\lambda=1+\sqrt2`$ and $`b=2`$, this width coefficient is sharp away from the endpoint. The unit $`\lambda`$ has norm $`-1`$ and so cannot be a square in $`\mathbb Q(\sqrt2)`$. Thus $`\beta=\sqrt\lambda`$ has degree four. Even and odd blocks are independent over $`\mathbb Q(\lambda)`$ and each is binary-injective, so every nonzero signed word $`F`$ of width $`n`$ has $`F(\beta)\ne0`$. As $`M(\beta)=\lambda`$, its nonzero integral norm has absolute value at most $`n^4\lambda^{n-1}`$. If $`C\log\lambda<1`$, this is below $`p`$ for large $`p`$. All binary words then remain distinct at every reduction of $`\beta`$ to $`\mathbb F_p`$.

There is also an exact limitation at short widths. When the first $`j`$ native powers are linearly independent over $`\mathbb Q`$, their signed differences identify with $`\{-1,0,1\}^j`$ in the lattice they generate. Averaging the Fourier transform of any admissible $`f`$ over the $`2^j`$ sign characters gives $`f(0)`$, because no other point of the support is even in every coordinate. The trivial character contributes $`2^{-j}\sum_t f(t)`$. Thus $`\mathcal T(D_j)=2^j`$ there, with equality attained by the binary autocorrelation. Using the generated lattice gives the same positivity test, since its characters extend to the ambient lattice. At these widths the binary cube already attains the optimum.

For all widths, a native conjugate of modulus at least four forces $`\omega(D_j)=2^j`$. At that conjugate the leading term dominates all earlier terms in every nonzero word with coefficients of absolute value at most three. Translate a clique to contain zero and choose a signed digit string for each of its points. Each difference of two chosen strings equals a third signed string in the lattice. Subtracting the third gives a word of height at most three, so equality holds coordinate by coordinate. At most two consecutive digits occur at each coordinate, giving the upper bound. For the Fourier certificate, the universal bound $`\mathcal T(D_j)\le|D_j|\le3^j`$ also excludes attaining the full Mahler rate whenever $`M(\alpha)>3`$.

## The optimum over correlated Fourier tests

For finite abelian groups, or free abelian lattices, with finite symmetric sets $`D_i`$ containing zero, the exact product rule is
```math
             \mathcal T(D_1\times\cdots\times D_b)
                   =\prod_{i=1}^{b}\mathcal T(D_i).
```
Here an admissible function on the product has nonnegative Fourier transform at **every** character of the product group. Products of one-coordinate functions give the lower bound. For the reverse inequality take two groups and a real even admissible $`f`$ on their product. The function $`g(x)=\sum_y f(x,y)`$ has nonnegative transform by restriction to characters trivial in the second coordinate. The slice $`y\mapsto f(0,y)`$ also has nonnegative transform, by averaging the full transform over the dual of the first coordinate with Haar probability. The two support bounds therefore give
```math
       \sum_{x,y}f(x,y)\le \mathcal T(D_1)g(0)
              \le \mathcal T(D_1)\mathcal T(D_2)f(0,0).
```
If $`g(0)=0`$, positive definiteness makes $`g`$ identically zero. Iteration proves the rule for every finite number of coordinates. Thus allowing the coefficients of a positive-definite packing test to depend jointly on all the blocks leaves its optimum exactly at the product above. The assertion uses positivity on the full dual. Requiring positivity only on the characters of one specified quotient is a different constraint.

## Convergence at every reduction of a fixed block alphabet

Fix an algebraic integer $`\alpha`$ of degree $`d`$, and let $`z\in\mathbb F_p`$ be any root of its minimal polynomial modulo $`p`$. Write $`\mathcal T_{\mathrm{nat}}`$ for the constant of $`D_q(\alpha)`$ on $`\mathbb Z[\alpha]`$ and $`\mathcal T_p`$ for that of $`D_q(z)`$ on $`\mathbb F_p`$. Put $`R=\max(1,\max_\sigma|\sigma\alpha|)`$. For $`q\ge1`$ such that $`(2q)^d M(\alpha)^{q-1}<p`$,
```math
 0\le \mathcal T_p-\mathcal T_{\mathrm{nat}}
   \le C_\alpha p^{-2/d}q^2 3^q R^{2q}
                      (\mathcal T_{\mathrm{nat}}-1).                  \tag{1}
```
In particular the additive error is $`O_{\alpha,q}(p^{-2/d})`$ for any fixed block width. At $`d=q=1`$ (for instance $`\alpha=2`$), the native constant is two and the constant at an odd prime $`p\ge3`$ is $`1+1/\cos(\pi/p)`$. Indeed the transform of a normalized test on $`\{0,\pm1\}`$ is $`1+2c\cos\theta`$, and its least sampled cosine is $`-\cos(\pi/p)`$. The additive error is then of exact order $`p^{-2}`$. The hypothesis ensures that reduction is injective on the entire difference set because the norm of any nonzero difference of two of its elements is at most $`(2q)^d M(\alpha)^{q-1}`$. Divisibility of the norm by $`p`$ follows directly from the resultant when that difference reduces to zero.

Use the power basis to identify $`\mathbb Z[\alpha]`$ with $`\mathbb Z^d`$, with standard Euclidean norm. Let $`L`$ be the kernel of the evaluation $`(v_i)\mapsto\sum_{i<d}v_i z^i`$ modulo $`p`$. The reduced characters form $`L^*/\mathbb Z^d`$ inside the native torus $`\mathbb R^d/\mathbb Z^d`$, where the dual lattice is taken with respect to the standard dot product. Every point of the torus lies within $`O_\alpha(p^{-1/d})`$ of a reduced character. Indeed, for $`0\ne v\in L`$, the nonzero integer norm of $`\sum_{i<d}v_i\alpha^i`$ is divisible by $`p`$ and bounded by $`C_\alpha\|v\|_2^d`$. Thus the first successive minimum of $`L`$ is $`\gg_\alpha p^{1/d}`$. Since $`\det L=p`$, Minkowski's second theorem gives $`d`$ independent vectors of length $`O_\alpha(p^{1/d})`$ in $`L`$. Their lattice $`\Gamma`$ has index $`u=O_\alpha(1)`$ in $`L`$ by Hadamard. The adjugate formula gives a dual basis of $`\Gamma^*`$ of lengths $`O_\alpha(p^{-1/d})`$, since its denominator $`\det\Gamma`$ is at least $`p`$. The lattice $`u\Gamma^*\subset L^*`$ already has the claimed covering radius by coordinate rounding.

Reduction preserves a native test, its total and its value at zero, giving the lower bound in (1). In the other direction choose an optimal finite-field test with $`f(0)=1`$. The normalization implies $`|f(t)|\le1`$, so the admissible coefficient set is compact. Lift its coefficients to the unique native support points. Write $`v(t)`$ for the power-basis vector of such a point and $`Q`$ for the lifted Fourier transform. It is a real trigonometric polynomial and is nonnegative on $`L^*/\mathbb Z^d`$. Each $`\|v(t)\|_2\le C_\alpha qR^q`$, by bounding the values of the signed polynomial at all conjugates and applying the inverse of the fixed embedding matrix. The operator norm of the Hessian of $`Q`$ is at most $`4\pi^2\sum_t\|v(t)\|_2^2\ll_\alpha q^2 3^q R^{2q}`$. At a global minimum its gradient is zero. Taylor expansion to the nearest reduced character bounds the minimum below by $`-\eta`$, with $`\eta=C_\alpha p^{-2/d}q^2 3^q R^{2q}`$. Adding $`\eta`$ to the coefficient at zero gives a native test of total $`\mathcal T_p+\eta`$ and value $`1+\eta`$ at zero. This proves (1).

Consequently, for fixed $`\alpha`$, $`n=O(\log p)`$ and any stride $`b\to\infty`$ with $`b\le n`$, every block width $`m_i`$ is $`o(\log p)`$. At every degree-one reduction the product of the finite-field constants divided by the product of the corresponding native constants lies between one and $`1+O(b\,p^{-2/d+o(1)})`$. This also applies to the optimum over correlated full-dual tests by the product rule.

Finally $`\mathcal T_{\mathrm{nat}}\le|D_q(\alpha)|\le e^{q\log M(\alpha)}(2+q)^{O_\alpha(1)}`$. The last estimate counts the points of the fixed order lattice in an embedding box of radii $`q\max(1,|\sigma\alpha|^{q-1})`$, enlarged by one fixed fundamental cell. Thus even the optimized full-dual test has limiting upper log rate per digit at most $`\log M(\alpha)`$ as the compressed width grows. The constants in (1) depend on the fixed source.
