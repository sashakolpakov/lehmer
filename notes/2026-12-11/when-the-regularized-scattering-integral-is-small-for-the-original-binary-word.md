# When the regularized scattering integral is small for the original binary word

Let $`N=\lceil\log_2 p\rceil`$, $`n=N-1`$, and $`y\in\mathbb F_p^\times`$ at an odd prime. Let $`E`$ be minus the log collision probability of $`N`$ independent fair bits summed on $`1,y,\ldots,y^{N-1}`$. Write $`h=E/N`$ and $`b=\ln(1/h)`$. All logarithms are natural. Consider a sequence with $`h\to0`$. The integral monic unit polynomial $`D`$ given by the consecutive equal codimensions in the [modular collision construction](../../solved-conjectures/research/lehmer-mahler-measure/what-many-simultaneous-power-relations-cost-in-one-binary-word.md#bounding-codimension-from-the-word-itself) satisfies

```math
              \ln\det(T_D^*T_D)\le Cn/b .                              \tag{1}
```

Here $`T_D`$ has as columns the coefficient vectors of the consecutive shifts of $`D`$ that fit in width $`n`$. The constant is absolute. In particular the regularized scattering integral $`I_{\rho,n-\deg D}(D)`$ at $`\rho=e^{-1/n}`$ is $`O(n/b)`$. This estimate holds for the whole polynomial $`D`$, including multiplicities. For each monic irreducible factor $`P`$ of $`D`$, write $`d=\deg P`$ and $`r=\deg D-d`$. For that factor one has

```math
  I_{\rho,n-d}(P)\le \ln\det(T_P^*T_P)
            \le Cn/b+2r\ln\|P\|_2 .                                   \tag{2}
```

The norm in (2) is the Euclidean norm of the coefficient vector. The matrix and integral use the original width $`n`$ throughout. The spectral integral is the difference of two eigenvalue counts integrated against $`dt/(1-t)`$, evaluated at a radius strictly below one. [Definition and Gram determinant comparison, (11)–(12)](../../solved-conjectures/research/lehmer-mahler-measure/how-binary-occupancy-in-one-interval-controls-mahler-measure.md#retaining-the-spectral-cancellation)

## Counting wide native digits at the lattice smoothing scale

Use the collision construction at slope $`w=(\ln2)(\ln p)/(8E)\asymp1/h`$. It supplies a saturated low lattice $`M`$ at a padded width $`t=N+O(E)`$, with every rank-$`j`$ quotient having covolume at most $`e^{wj}`$. At the equal-codimension step its real space has the form $`X^aD`$ times all real polynomials with degrees below its dimension. Discarding the forced zero coordinates at either end identifies $`M`$ isometrically with the entire lattice of multiples of $`D`$ in a width $`m`$. Indeed $`D`$ is monic after normalization, and the low lattice is saturated in the ambient integer space. At most $`O(E)`$ coordinates are discarded by the codimension bound, so $`m=N+O(E)`$ and $`d_D=\deg D=O(E)`$. The shifts of $`D`$ are an integral basis of this lattice.

The native peak exponent $`A`$ at width $`m`$ in the additive group of $`\mathbb Z[X]/(D)`$ satisfies $`A=O(E)`$. The full-mask comparison in the collision construction gives this bound at width $`N`$, since the largest atom is at least the collision probability. Deleting bits increases the largest atom, while appending a bit increases the negative log largest atom by at most $`\ln2`$. Multiplication by $`X`$ is invertible because $`D`$ has constant coefficient of absolute value one.

Take independent integer Gaussian digits with probabilities proportional to $`e^{-z^2/(2\sigma^2)}`$, at $`\sigma=e^{2w}`$. Their native sum at width $`m`$ has Shannon entropy at most $`Cn/b`$. To verify this, take an odd integer $`L\asymp C_0\sigma\sqrt b`$ with sufficiently large absolute $`C_0`$. Write each digit as a centered residue modulo $`L`$ plus $`L`$ times its carry. For each integer $`j\ge1`$ the carry $`J`$ has $`\Pr(|J|\ge j)\le Ce^{-4bj^2}`$ by the one-dimensional Gaussian tail. Comparing with the law proportional to $`e^{-b|j|}`$ gives $`H(J)=O(e^{-b})`$. All carries together therefore cost $`O(mh)`$ in entropy.

For completeness, let $`b'=\ln(m/A)`$ and $`m'=m-\lceil m/b'\rceil+1`$. At the first $`m'`$ sites, the translated-mask estimate bounds the largest number of sites with distinct sums on an alphabet of width $`1+\lceil e^{b'}\rceil`$ by $`O(A/b')`$. The wide-box comparison then gives at most

```math
          \exp\{O((A/b')\ln L+A(b')^2)\}
```

outputs on $`L`$ consecutive digits. Both estimates apply on the free abelian group $`\mathbb Z[X]/(D)`$: integrate over its dual torus, on which multiplication by the unit $`X`$ preserves Haar probability. The translated-mask moments, the digit comparisons, and the Fourier proof use only this invariance and exact character orthogonality. The Shannon entropy for the full $`m`$ independent identically distributed residues is at most $`m/m'`$ times this log count, since the entropy increments decrease under convolution by the subsequent digit. Now $`A/m=O(h)`$, $`\ln L=O(1/h)`$ and $`u\ln^2(1/u)`$ increases near zero. This gives the claimed $`Cn/b`$ entropy bound for the Gaussian sum after adding back the carries. [Translated masks, digit boxes and decreasing entropy increments](how-deep-a-band-of-fourier-frequencies-a-concentrated-binary-sum-forces.md)

All sublattices of the scaled dual $`e^w M^*`$ in its real span have covolume at least one: dualize the quotient bound, first saturating a given sublattice. Poisson summation on $`M`$ and the stable-lattice Gaussian bound give, for the zero probability $`g`$,

```math
 g=\frac{\sum_{v\in M}e^{-\|v\|^2/(2\sigma^2)}}
           {(\sum_{j\in\mathbb Z}e^{-j^2/(2\sigma^2)})^m}
 \le \frac{\exp\{O(m\exp[-c\sigma^2e^{-2w}])\}}
           {(\sqrt{2\pi}\sigma)^{d_D}\det M}.
```

The denominator of the first fraction is at least $`(\sqrt{2\pi}\sigma)^m`$ by one-dimensional Poisson summation. Every other output fiber is a translate of $`M`$ and has Gaussian mass at most the centered mass, by completing the square and using Poisson summation on the in-span shift. Thus $`-\ln g`$ is at most the Shannon entropy. The displayed error is $`o(n/b)`$ and yields $`\ln\det M\le C n/b`$. [Stable-lattice bound with the slope normalization](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#a-lattice-cutoff-from-the-measured-rank)

At width $`m`$ the Gram determinant in (1) is $`(\det M)^2`$. To change width, note that successive squared Gram–Schmidt lengths of shifts of $`D`$ decrease: translating the preceding best approximation gives an admissible approximation to the next shift. They are at least one, since each new monic shift has a fresh leading coordinate. The log determinant is therefore nondecreasing and concave in the number of shifts, starting at zero. Replacing $`m-d_D`$ by $`n-d_D`$ increases the upper bound by a factor at most $`\max(1,(n-d_D)/(m-d_D))=1+O(h)`$. This proves (1).

## What an exceptional finite-field band forces on the other factors

Write $`D=P R`$ with $`R`$ monic of degree $`r`$. To the shifts of $`D`$ in width $`n`$, adjoin $`P,XP,\ldots,X^{r-1}P`$. The combined columns are an integral basis of all width-$`n`$ multiples of $`P`$, by dividing each cofactor by $`R`$ with integral remainder. Adding each column multiplies the volume by at most $`\|P\|_2`$. This proves the second inequality of (2); the first follows from the finite Gram determinant comparison and $`\ln M(P)\ge0`$.

Suppose now $`y`$ has multiplicative order at least $`\kappa n`$ for fixed $`\kappa>0`$. Put $`h_0=n^{-1}\ln|S_n(y)|\to0`$ for the ordinary binary support, $`b_0=\ln(1/h_0)`$ and $`s=\exp[-c b_0\ln b_0/h_0]`$, where $`0\lt c\lt1`$ is fixed. Both $`h\to0`$ and $`b\to\infty`$ follow. At any fixed $`\delta>0`$, a failure $`N_n(s)\le p^{1-c-\delta}`$ of the predicted low-frequency count implies, for the marked factor $`P`$ in the [two-prime band estimate (7)](a-log-log-gain-in-ordinary-binary-growth-from-a-sparse-fourier-band.md#the-scattering-spectrum-required-by-a-sparse-band),

```math
 r\ln\|P\|_2\ge(\delta\ln2-o(1))n,\qquad
                  rd\ge (\delta-o(1))n.                                \tag{3}
```

Indeed that band estimate gives $`I_{e^{-1/n},n-d}(P)\ge(2\delta\ln2-o(1))n`$. Apply (2), then use $`\|P\|_2\le\|P\|_1\le 2^d M(P)`$ and $`\ln M(P)=O(h)`$. Consequently the population $`N_n(s)\ge p^{1-c-o(1)}`$ holds at this cutoff at every scale whenever $`r\ln\|P\|_2=o(n)`$. This includes irreducible $`D`$ and bounded $`r`$, since $`d=o(n)`$. It also includes $`\ln\|P\|_2=O(1/h)`$, since the collision construction gives $`r\le\deg D=O(nh/b)`$. Bounding the contribution of the other factors uniformly remains open.

## Locating the scattering mass in a shorter section

There is a sharper comparison before bounding the individual columns by their lengths. Let $`G_j(P)`$ be the Gram determinant of the first $`j`$ shifts, with $`G_0(P)=1`$. In the integral basis just used, the extra $`r`$ columns have Gram determinant $`G_r(P)`$ before projection. Orthogonal projection off the shifts of $`D`$ can only decrease their joint volume. Monotonicity of $`G_j(P)`$ and (1) therefore give

```math
       0\le \ln G_{n-d}(P)-\ln G_r(P)\le Cn/b.                         \tag{4}
```

Thus any failure of size $`\delta`$ in (3) already forces $`\ln G_r(P)\ge(2\delta\ln2-o(1))n`$. In particular $`r\ge1`$. Set $`k=\min(r,d)`$ and $`\rho_0=e^{-1/k}`$. The finite determinant comparison gives

```math
        I_{\rho_0,r}(P)\ge \ln G_r(P)-2r\ln M(P)-rd/k
                         \ge(2\delta\ln2-o(1))n .                       \tag{5}
```

Indeed $`rd/k=\max(r,d)=o(n)`$ and $`r\ln M(P)=o(n)`$. In the variable $`x=-\ln(1-t)`$ the integrand in (5) is the difference of the eigenvalue counts above $`1-e^{-x}`$ for the full scattering operator and its compression past the first $`r`$ coordinates. It lies between zero and $`k`$, by interlacing for a compression of codimension $`r`$ and the rank bound $`d`$. Hence at least $`(\delta\ln2-o(1))n`$ of this integral lies at $`x\ge(\delta\ln2)n/k`$. The full scattering operator at the radius $`e^{-1/k}`$ must have an eigenvalue at least $`1-\exp[-(2\delta\ln2-o(1))n/k]`$. This uses a section of size $`r`$ and a regularization radius determined by $`\min(r,d)`$; both $`r`$ and $`d`$ are $`o(n)`$. [Scattering integral and compression interlacing](../../solved-conjectures/research/lehmer-mahler-measure/how-binary-occupancy-in-one-interval-controls-mahler-measure.md#retaining-the-spectral-cancellation)

## Bounding the coefficient norm of the marked factor

The discriminant of the irreducible factor improves the degree condition in (3). Write $`H=\ln M(P)`$, $`\rho_1=e^{-1/d}`$ and $`L=\ln(1/(1-\rho_1^2))`$. Then

```math
 \ln\|P\|_2\le H+1+
 \sqrt{L\left(dL+d-1+2(d-1)H-\ln|\mathrm{disc}P|\right)}.       \tag{6}
```

To prove this, let $`\alpha_i`$ be the roots, put $`m_i=\max(1,|\alpha_i|)`$, and fold each root outside the unit disk to $`1/\overline{\alpha_i}`$. Denote the resulting points by $`\beta_i`$. For distinct indices one has

```math
 |1-\beta_i\overline{\beta_j}|\ge
                     |\alpha_i-\alpha_j|/(m_i m_j).
```

If precisely one root is outside the disk this is equality. For two points in the disk use $`|1-z\bar u|^2-|z-u|^2=(1-|z|^2)(1-|u|^2)\ge0`$. When both roots are outside, apply this inequality to their folded points. Also $`|1-\rho_1^2 z|\ge\rho_1|1-z|`$ throughout the unit disk.

Set $`S_j=\sum_i\beta_i^j`$. The absolutely convergent logarithmic series and the product formula for the discriminant give

```math
 \sum_{j\ge1}\rho_1^{2j}\frac{|S_j|^2}{j}
   =-\sum_{i,l}\ln|1-\rho_1^2\beta_i\overline{\beta_l}|
   \le dL+d-1+2(d-1)H-\ln|\mathrm{disc}P|.
```

The diagonal terms contribute at most $`dL`$. The radial comparison on the off-diagonal pairs costs at most $`-d(d-1)\ln\rho_1=d-1`$, and $`\sum_i\ln m_i=H`$. For $`|z|=1`$, the identity $`|P(z)|=e^H\prod_i|1-\beta_i\bar z|`$ and the same radial comparison yield

```math
 \ln|P(z)|\le H+1-\mathop{\mathrm{Re}}
              \sum_{j\ge1}\rho_1^{2j}S_j\bar z^j/j .
```

Cauchy–Schwarz bounds the last sum in absolute value by the square root in (6), since $`\sum_{j\ge1}\rho_1^{2j}/j=L`$. Parseval bounds the Euclidean coefficient norm by the supremum on the circle, proving (6).

Here $`|\mathrm{disc}P|\ge1`$ and $`H=O(h)`$, so (6) gives $`\ln\|P\|_2\ll\sqrt d\,\ln(2d)`$. Consequently every exceptional band in (3) forces

```math
                       r\sqrt d\,\ln(2d)\gg_\delta n .                 \tag{7}
```

In particular the predicted count $`N_n(s)\ge p^{1-c-o(1)}`$ holds whenever $`r\sqrt d\,\ln(2d)=o(n)`$.
