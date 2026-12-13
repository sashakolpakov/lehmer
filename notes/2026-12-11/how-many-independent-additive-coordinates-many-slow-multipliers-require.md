# How many independent additive coordinates many slow multipliers require

Fix $`0<\delta<1/2`$. At each odd prime let $`n=\lfloor\log_2p\rfloor`$ and retain every $`x`$ of order exceeding $`p^{1/3}`$ with $`K_n(x)\le p^\delta`$. Here $`K_n`$ counts the binary sums on the first $`n`$ powers starting at one. On a density-one prime set, each retained mark has a unique label in the native small-support catalogue. Its minimal polynomial is a nontorsion unit polynomial of degree at most $`n`$, and its logarithmic Mahler measure is at most $`H_0(\delta)`$. [Native catalogue and partition theorem](a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md#apply-the-count-to-a-single-cyclic-group)

There is $`c_\delta>0`$ with the following simultaneous prime-field estimate. From **any** subset $`A`$ of the retained marks form an integer matrix with one column per mark. Insert every row $`(a_x)_{x\in A}`$ satisfying $`\sum_{x\in A}a_xx=0\bmod p`$ whose number $`s`$ of nonzero entries and coefficient bound obey

```math
        1\le s\le c_\delta\ln(2n),\qquad
        \max_x|a_x|\le p^{c_\delta/s}.
```

Let $`r(A)`$ be the nullity of this matrix over the rationals. If $`N=|A|\ge1`$ and every assigned degree is at least $`D\ge2`$, then

```math
 \frac{N}{\sqrt{r(A)}}\le
      \sqrt{N\,\frac{p-1}{\varphi(p-1)}}+\eta_D N,\qquad
      \eta_D=C_\delta\frac{(\ln(3D))^2}{\sqrt D}.
 \tag{1}
```

In particular, whenever $`\sqrt{r(A)}\eta_D<1`$,

```math
    N\le \frac{r(A)}{(1-\sqrt{r(A)}\eta_D)^2}\,
                 \frac{p-1}{\varphi(p-1)}.
 \tag{2}
```

The same bounds apply if only some of the permitted rows are used. If $`A`$ has no two distinct elements whose ratio has **squarefree** order $`t`$ with $`\varphi(t)<B`$, the factor $`(p-1)/\varphi(p-1)`$ in (1) may be replaced by one, replacing $`\eta_D`$ there by $`\eta_D+1/B`$. The trivial order causes no issue for distinct elements.

One consequence concerns arbitrary binary cubes in the prime field. A translated binary cube on $`k`$ generators is a set $`b+\{\sum_{j=1}^k e_jv_j:e_j\in\{0,1\}\}`$ with arbitrary residues $`b,v_1,\ldots,v_k`$. There is no injectivity condition. Suppose $`k+2\le c_\delta\ln(2n)`$ and $`k(\ln(3D))^4/D=o(1)`$. On the common density-one prime set, **every** such cube contains at most

```math
       (1+o(1))(k+1)\frac{p-1}{\varphi(p-1)}
 \tag{3}
```

retained marks of degree at least $`D`$, uniformly over the cube. The factor $`k+1`$ becomes $`k`$ for an untranslated cube. The limiting upper prime mean of the maximum in (3), divided by $`k+1`$ on the good primes, is at most the finite constant $`\prod_q(1+(q-1)^{-2})`$. Both $`k`$ and $`D`$ can grow with the prime. Earlier bounds for prescribed small volumes gave a rank-dependent $`O(k\ln\ln(3k))`$ ceiling for fixed $`k`$ and sufficiently small rate depending on $`k`$. Here the fixed binary rate may be anywhere in $`\delta<1/2`$ and the high-degree floor is explicit. [Earlier adaptive progression bounds](../../solved-conjectures/research/lehmer-mahler-measure/adaptive-arithmetic-progressions-and-rational-dependence-of-small-binary-support-multipliers.md)

## Additive relations lift together

On $`X<p\le2X`$ the catalogue of possible roots, including conjugates for either possible width, has cardinality at most $`\exp(C_\delta n/\ln(2n))`$. For each ordered $`s`$-tuple of these roots $`\alpha_i`$ and each allowed coefficient list using $`(2X)^{c_\delta/s}`$, consider the nonzero integer norm of $`\sum_i a_i\alpha_i`$ when the sum is nonzero. The compositum has degree at most $`n^s`$ and all conjugates have modulus at most $`e^{H_0}`$. Each norm has at most $`n^{s}O_\delta(1+\ln(2s))`$ dyadic prime divisors. The catalogue tuples cost $`\exp(C_\delta s n/\ln(2n))`$, the lists cost $`3^s(2X)^{c_\delta}`$, and $`n^s=X^{o(1)}`$ throughout this range. Summing, a sufficiently small common $`c_\delta`$ excludes at most $`O_\delta(X^{2/3})`$ further primes. Choose catalogue lifts above any common place over a remaining prime. Each row of the observed matrix gives a rational dependence on the lifted numbers. Their rational span thus has dimension at most $`r(A)`$. [Bounded-measure catalogue size](counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

## The Gram estimate

For each lift $`\alpha_i`$ form the column of its complex conjugate values over all embeddings $`\sigma`$ of the common number field, using normalized counting measure. Normalize that column to norm one to get $`v_i`$. Let $`G_{ij}=\mathbb E_\sigma (v_i(\sigma)\overline{v_j(\sigma)})`$. The matrix is positive semidefinite, has trace $`N`$ and has complex rank at most the dimension of the rational span of the lifts. Dividing a column by its own scalar leaves its span over the complex numbers unchanged.

For a unit $`\gamma`$ of degree $`m`$ and absolute logarithmic Weil height $`h`$, the mean of the phases of its conjugates satisfies

```math
 \left|\mathbb E_\sigma
     \frac{\sigma(\gamma)}{|\sigma(\gamma)|}\right|
     \ll \sqrt{h+\ln(2m)/m}+h.
 \tag{4}
```

To see this, replace each conjugate $`\gamma_j`$ by $`z_j=\gamma_j`$ inside the unit disk and $`z_j=1/\overline{\gamma_j}`$ outside. The mean absolute error from its unit phase is at most $`\mathbb E|\ln|\sigma(\gamma)||=2h`$. For each $`i\ne j`$,

```math
 |1-z_i\overline{z_j}|\ge
 \frac{|\gamma_i-\gamma_j|}
      {\max(1,|\gamma_i|)\max(1,|\gamma_j|)}.
```

For two points in the disk use $`|1-z_i\overline{z_j}|^2-|z_i-z_j|^2=(1-|z_i|^2)(1-|z_j|^2)\ge0`$. For opposite sides the displayed inequality is equality, and reflection of two exterior conjugates reduces to the disk case. Take $`\rho=e^{-1/m}`$. For $`|z|\le1`$, $`|1-\rho^2 z|\ge \rho^2 |1-z|`$, by squaring. The discriminant of the unit polynomial is a nonzero integer. Consequently

```math
 \sum_{\nu\ge1}\frac{\rho^{2\nu}}{\nu}
       \left|\sum_i z_i^\nu\right|^2
 =-\sum_{i,j}\ln |1-\rho^2 z_i\overline{z_j}|
 \le 2m(m-1)h+O(m\ln(2m)).
```

The diagonal costs at most $`m\ln(1/(1-\rho^2))`$. Off the diagonal use the displayed product estimate and the discriminant. Taking just $`\nu=1`$ proves (4).

Write $`\gamma=\alpha_i/\alpha_j`$. It has $`h(\gamma)\le2H_0/D`$. If it is nontorsion, Dobrowolski's bound $`m h(\gamma)\gg(\ln(3m))^{-3}`$ implies either $`m>D`$ or $`m\gg_{H_0}D/(\ln(3D))^3`$. Equation (4) then bounds its mean phase by $`\eta_D`$ after adjusting $`C_\delta`$. If it is a root of unity of order $`t`$, its mean phase is exactly $`\mu(t)/\varphi(t)`$. The normalized Gram entry differs from the mean phase by $`O_{H_0}(1/D)`$ in both cases. Indeed every $`|\sigma(\alpha_i)|`$ lies between $`e^{-H_0}`$ and $`e^{H_0}`$. Its mean absolute deviation from one, and that of its square, are $`O_{H_0}(\mathbb E|\ln|\sigma(\alpha_i)||)=O_{H_0}(1/D)`$. Products of two such moduli have the same bound, and each column normalization differs from one by the same order. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

Let $`B_{ij}`$ be the exact Ramanujan mean for torsion quotients, zero otherwise. Every entry of $`G-B`$ has modulus at most $`\eta_D`$. A torsion quotient has $`\varphi(t)\le n^2`$, hence $`t\le2n^4<p`$. Reduction preserves its order. For fixed $`i,t`$ there are at most $`\varphi(t)`$ possible partners, and necessarily $`t\mid p-1`$. Therefore

```math
 \sum_{i,j}|B_{ij}|^2\le
      N\sum_{t\mid p-1}\frac{\mu(t)^2}{\varphi(t)}
      =N\frac{p-1}{\varphi(p-1)}.
```

Apply the triangle inequality for the Frobenius norm and the trace bound $`N\le\sqrt{r(A)}\|G\|_{\mathrm F}`$. This proves (1) and (2). When the stated squarefree orders are absent below $`B`$, all off-diagonal entries have modulus at most $`\eta_D+1/B`$, giving the asserted alternative by comparison with the identity matrix. In particular any $`s`$ points with $`s(\eta_D+1/B)<1`$ and this order exclusion lift to linearly independent numbers by strict diagonal dominance. This includes arbitrary coefficients in a native relation.

## Cube sections and the unrestricted set

For points of a translated cube, choose one representation per point and put the column $`(1,e_1,\ldots,e_k)`$ in its rational parameter matrix. Every minimal dependence among its columns has support at most $`k+2`$, with integral coefficients of modulus at most $`(k+1)^{(k+1)/2}`$ by minors and Hadamard. It gives a modular relation among the selected elements, and these coefficients fit the cutoff since $`k=O_\delta(\ln n)`$. Minimal dependences span the rational kernel, for instance by expressing each nonbasis column in a fixed basis. Thus the observed nullity is at most $`k+1`$. Omitting the first entry handles the untranslated cube. Apply (2). The same argument works for translated integer boxes with side lengths $`L_j`$ when the minor bound $`(k+1)^{(k+1)/2}\prod_j L_j`$ fits the stated coefficient cutoff.

For the arithmetic mean in (3), expand $`(p-1)/\varphi(p-1)=\sum_{t\mid p-1}\mu(t)^2/\varphi(t)`$. For fixed $`t`$ the limiting frequency is $`1/\varphi(t)`$. Up to $`t\le\sqrt X`$, Brun–Titchmarsh dominates the terms by $`O(1/\varphi(t)^2)`$, a summable series. For $`\sqrt X<t\le2X`$ the elementary integer count $`X/t+1`$ bounds their total mean contribution by $`O(\ln X\sum_{t>\sqrt X}1/(t\varphi(t)) +(\ln X/X)\sum_{t\le2X}1/\varphi(t))=o(1)`$. For instance use $`\varphi(t)\ge\sqrt{t/2}`$. These estimates give the stated Euler product and uniform integrability on the density-one set.

There are two consequences for the full set of ordinary slow marks.

* At a shrinking positive cutoff $`K_n(x)\le e^{un}`$, $`u\to0`$, all assigned nontorsion labels have $`H\ll u`$ by the native reflected Gaussian inequality and monotonicity. Dobrowolski then gives $`D\ge \exp(cu^{-1/3}\ln(1/u))`$ as a uniform lower degree bound for all large primes on the common good set. Equations (1)–(3) apply directly to every mark. [Small-rate native bound](how-close-the-quadratic-character-test-comes-to-the-exact-mahler-threshold.md#the-dependence-on-the-rate)
* At fixed $`\delta`$, no degree floor need be supplied for a weaker rank conclusion. If $`A`$ has $`N`$ slow elements, remove the labels through degree $`D=\lfloor c_\delta\ln(2N)\ln\ln(3N)\rfloor`$ with a sufficiently small positive constant. The catalogue bound, counting each polynomial's degree-many roots as well, discards at most $`\sqrt N`$ elements for large $`N`$. Apply (1) to the remaining embedding columns. Their span has dimension at most $`r(A)`$ by lifting all rows on $`A`$, even rows involving removed columns. For $`N`$ sufficiently large this yields

```math
 r(A)\gg_\delta \min\left\{\frac{N\varphi(p-1)}{p-1},
        \frac{\ln(2N)}{(\ln\ln(3N))^3}\right\}.
```

Thus a large collection of slow multipliers requires many independent coordinates in the rational model built from its own observed short additive relations. This controls additive concentration. It leaves the count of unrestricted slow multipliers open.
