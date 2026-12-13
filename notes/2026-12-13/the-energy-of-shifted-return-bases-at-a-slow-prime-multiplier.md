# The energy of shifted return bases at a slow prime multiplier

Let $`p`$ be prime and $`a=(a_1,\ldots,a_n)`$ a nonzero list in $`\mathbb F_p^n`$. Write $`Y`$ for the number of its binary subset sums and $`b`$ for the largest number of sites on which all binary sums are distinct. A return is an integer coefficient vector $`v`$ with $`a\cdot v=0`$ in $`\mathbb F_p`$. Choose any ordered independent returns $`v_1,\ldots,v_k`$. Suppose their real span contains an integer $`u`$ with $`a\cdot u\ne0`$ in $`\mathbb F_p`$. Define $`v_i^*`$ by orthogonally projecting $`v_i`$ perpendicular to its predecessors. Put $`t=\ln(en/b)`$ and let $`L_b`$ be the mean of the largest $`b`$ numbers $`\|v_i^*\|_2^2`$, padding the list with zeros.

There is an absolute $`c>0`$ such that

```math
              1+16tL_b\ \ge\ e^{-8}(p/Y)^{2/b}.                              \tag{1}
```

In particular, if every chosen return has squared Euclidean norm at most $`B`$, put $`\rho=\ln Y/\ln p`$ and $`h=\ln Y/n`$. Then

```math
 B\ \ge\ c\max\left\{\frac{(p/Y)^{2/b}}{\ln(en/b)},
                  \frac{4^{1/\rho}}{\ln(e/h)}\right\}.                       \tag{2}
```

These bounds hold at the original prime. At a power list $`a=(1,x,\ldots,x^{n-1})`$, they test whether a family of modular relations has a common rational factor vanishing at $`x`$. For signed relations, $`B`$ is their maximum number of nonzero coefficients.

## Random rounding in the span

For each residue choose $`y=mu`$ evaluating to that residue. Starting from $`y`$, choose integers $`z_k,\ldots,z_1`$ backwards. At step $`i`$ let $`s_i`$ be the coefficient of the current residual along $`v_i^*`$, namely its inner product with $`v_i^*/\|v_i^*\|_2^2`$. Pick the floor or ceiling of $`s_i`$, with conditional mean $`s_i`$, and subtract $`z_iv_i`$. Earlier basis vectors are perpendicular to $`v_i^*`$. Consequently

```math
      W=y-\sum_i z_i v_i=\sum_i \xi_i v_i^*,\qquad \xi_i=s_i-z_i .
```

The vector $`W`$ is integral and evaluates to the chosen residue. Each $`\xi_i`$, conditional on the later choices, has mean zero and support in an interval of length one. The conditional log moment generating function has value and derivative zero at the origin. Its second derivative is a variance under exponential tilting, at most $`1/4`$ since tilting preserves that interval. Iterating the resulting conditional inequality gives, for every real $`w`$,

```math
     \mathbb E e^{\langle w,W\rangle}
     \le \exp\left(\frac18\sum_i\langle w,v_i^*\rangle^2\right).
```

Thus for $`d_j=\sum_i((v_i^*)_j)^2>0`$ we have $`\Pr(|W_j|\ge s)\le2e^{-2s^2/d_j}`$, while $`d_j=0`$ makes $`W_j=0`$. The numbers $`d_j`$ are the diagonal of $`\sum_i v_i^*(v_i^*)^{\mathsf T}`$. Orthogonality makes its nonzero eigenvalues exactly $`\|v_i^*\|_2^2`$.

## A box with few exceptional integer coordinates

Choose $`1\le z\le n`$ and put $`t_z=\ln(en/z)`$. Choose any integer widths $`q_j\ge\max(2,4\sqrt{d_jt_z})`$. Write $`W_j=q_j k_j+r_j`$, rounding to a nearest multiple with a fixed tie convention, so that the remainders form a fixed interval of $`q_j`$ integers about zero. For $`l\ge1`$ the event $`|k_j|\ge l`$ implies $`|W_j|\ge(l-1/2)q_j`$. Summing the coordinate tails gives

```math
     \mathbb E\sum_j|k_j|
      \le 2n\sum_{l\ge1} e^{-32(l-1/2)^2t_z}
      \le \frac{2n}{e^{8t_z}-1}\le z/t_z .
```

Each residue therefore has a representative with $`\sum_j|k_j|\le L=\lfloor z/t_z\rfloor`$. The number of such $`k`$ is at most $`2^L\binom{n+L}L`$, by recording absolute values and signs. For $`L=0`$ this is one. Otherwise its logarithm is at most $`L\ln(2e(n+L)/L)\le4z`$, using $`L\le z/t_z`$ and monotonicity in $`L`$. For each $`k`$ the images of the remainders are a translate of the image of the standard box with widths $`q_j`$.

There is a downset $`\mathcal D`$ of $`Y`$ sets of dissociated sites, independent of the widths, for which the box image has size at most $`\sum_{I\in\mathcal D}\prod_{j\in I}(q_j-1)`$. For common width $`q`$ it also has size at most $`Y^{\log_2 q}`$. Hence

```math
     p\le e^{4z}\sum_{I\in\mathcal D}\prod_{j\in I}(q_j-1).                 \tag{3}
```

This retains the individual coordinate variances, even when a few large eigenvalues point mostly away from dissociated sites. [Proof of the box bounds](../../solved-conjectures/research/lehmer-mahler-measure/how-binary-dissociation-controls-the-size-of-every-wider-digit-box.md#counting-the-binary-faces-of-a-representative-family)

Take $`z=b`$ and the smallest admissible widths. Then $`(q_j-1)^2\le 1+16t d_j`$. For any set $`J`$ of $`b`$ sites, writing $`e_i=v_i^*/\|v_i^*\|_2`$, we have

```math
  \sum_{j\in J}d_j
   =\sum_i \|v_i^*\|_2^2 \sum_{j\in J}(e_i)_j^2
   \le bL_b .
```

Indeed each inner sum is at most one, and the sum of the inner sums is at most $`b`$ by orthonormality. Enlarge each $`I`$ in (3) to $`b`$ sites and apply the arithmetic-geometric mean inequality. This gives (1). Since $`L_b\le B`$ and $`tB\ge1`$, it gives the first estimate in (2). For the other use $`z=\max(1,\ln Y)`$ and common width $`q=\max(2,\lceil4\sqrt{Bt_z}\rceil)`$. We have $`z\le n`$, $`z/\ln Y\le1/\ln2`$, and $`p\le e^{4z}Y^{\log_2q}`$. Thus $`q\ge c'2^{1/\rho}`$. Since $`q\le 6\sqrt{B\ln(e/h)}`$, the second estimate follows.

## Fitting the shifts of polynomials of unequal degrees

Let $`x\in\mathbb F_p^\times`$. Choose a primitive polynomial return $`F`$ of degree $`1\le f<n`$ and any finite family of other primitive polynomial returns $`G_i`$ of degrees at most $`n-f`$. Let $`D`$ be their common primitive gcd including $`F`$, and write $`g=\deg D`$. The $`n-f`$ shifts $`T^jF`$ of degree below $`n`$ span the multiples of $`F`$ in that window over $`\mathbb Q`$. In $`\mathbb Q[T]/(F)`$ the images of $`T^jG_i`$ for $`0\le j<f`$ span the ideal generated by the $`G_i`$. This ideal is $`(D)/(F)`$ and has dimension $`f-g`$. Select $`f-g`$ of the shifted probes with independent images. All selected shifts fit the window. Their union with the shifts of $`F`$ spans the multiples of $`D`$ of degree below $`n`$.

When $`D(x)\ne0`$ modulo $`p`$, take $`u=D`$. Equations (1)–(3) apply to this particular ordered basis, with the shifts of $`F`$ first. If $`w=\|F\|_2^2`$ and $`B'`$ bounds the squared norms of the selected probes **after projection** perpendicular to the shifts of $`F`$, then

```math
      L_b \le w+\frac{\min(b,f-g)}{b}\max(0,B'-w).                          \tag{4}
```

Each projected length can only decrease in subsequent orthogonalization. This permits a short anchor and wider probes of degree up to $`n-f`$. In particular, when all degrees are at most $`n/2`$ and every squared norm is less than the right side of (2), their gcd has a marked factor. For the empty probe family the gcd is the anchor itself. [Previous test using coefficient sums](../2026-12-09/which-multipliers-can-miss-a-residue-with-polynomially-large-digits.md#a-direct-test-on-the-ordinary-binary-support)

For a check on the diagonal dependence, take $`x=1`$, $`3\le n<p`$, $`F=T-1`$, and any integral $`G`$ of degree at most $`n-2`$ with $`G(1)=p`$ and primitive coefficients. Such a $`G`$ can be made by distributing $`p`$ as evenly as possible over $`n-1`$ coefficients. Each of the two consecutive coefficient values occurs since $`1<n-1<p`$. The gcd is one, $`b=1`$, and $`Y=n+1`$. The last orthogonalized vector is exactly $`(p/n)\mathbf1`$. Every $`d_j`$ is between $`(p/n)^2`$ and $`(p/n)^2+2`$ since each orthogonalized anchor shift has squared length at most two and they are mutually orthogonal. Thus its largest coordinate scale is of order $`p/Y`$, while its length is $`p/\sqrt n`$. At a high-order mark a uniform exponential bound would still require control of which modular returns occur, or of their projected lengths, in a window of logarithmic size.

## How quickly the shifted lengths reach the Mahler measure

For $`j\ge0`$ let $`s_j(F)`$ be the Euclidean distance of $`T^jF`$ from the real span of the first $`j`$ shifts. There is an absolute $`C`$ such that every nonconstant real polynomial of degree $`f`$ satisfies

```math
        M(F)\le s_j(F)\le M(F)\exp\left(\frac{Cf^2}{j+f}\right).             \tag{5}
```

In particular, for every integer $`r\ge0`$ the basis used in (4) satisfies

```math
 L_b\le M(F)^2 e^{2Cf^2/(r+f)}
             +\frac{\min(b,r)w+\min(b,f-g)B'}{b}.                             \tag{6}
```

Only the first $`r`$ anchor lengths can exceed the first term, and at most $`f-g`$ selected shifted probes can exceed it. For irreducible $`F`$ and any return $`G`$ coprime to it of degree at most $`n-f`$, one may put $`g=0`$, $`B'=\|G\|_2^2`$ in (6). Thus (1) gives a lower bound on the energy needed to leave this particular marked factor, with its contribution diluted by $`f/b`$ when $`f<b`$.

To prove (5), $`s_j(F)`$ is the minimum of $`\|FP\|_2`$ over monic real $`P`$ of degree $`j`$. Parseval and Jensen give $`\|FP\|_2\ge M(F)M(P)\ge M(F)`$. Reversing $`P`$ on the circle makes the minimization equivalent to multiplication by real polynomials $`Q`$ with $`Q(0)=1`$ and degree at most $`j`$. Complex coefficients give the same infimum, since the squared coefficient norm of $`FQ`$ dominates that of $`F\Re Q`$, with the real part taken coefficientwise.

For every integer $`m\ge2`$ there is a polynomial $`A_m`$ of degree at most $`m-2`$ and constant coefficient one with

```math
             \max_{|z|\le1}|(1-z)A_m(z)|\le \exp(C_0/m).                    \tag{7}
```

Indeed put $`K_m(t)=|m^{-1}\sum_{j=0}^{m-1}e^{ijt}|^2`$. The nonnegative trigonometric polynomial $`1-K_m`$ is $`|U_m(e^{it})|^2`$, where $`U_m`$ has degree at most $`m-1`$, no zeros in the open disk and $`U_m(0)>0`$. It vanishes at one. We have $`-\int_{-\pi}^{\pi}\ln(1-K_m(t))\,dt=O(1/m)`$. To see this, for $`|t|\le 2\pi/m`$ use

```math
        1-K_m(t)=\frac{2}{m^2}\sum_{l=1}^{m-1}(m-l)(1-\cos(lt))
                       \ \ge\ c m^2 t^2 .
```

The terms $`1\le l\le \lfloor m/4\rfloor`$ suffice for $`m\ge4`$, and the remaining two fixed values of $`m`$ satisfy the integrated estimate directly. On $`2\pi/m\le|t|\le\pi`$ the geometric-sum formula gives $`K_m(t)\le\pi^2/(m^2t^2)\le1/4`$, so the tail integral is also $`O(1/m)`$. Jensen's formula now gives $`U_m(0)\ge e^{-C_0/m}`$. Divide $`U_m`$ by $`U_m(0)(1-z)`$ to obtain (7) by the maximum principle. [Scalar Fejér–Riesz factorization](https://www.ams.org/tran/2005-357-11/S0002-9947-05-03814-6/S0002-9947-05-03814-6.pdf)

Reflecting roots across the unit circle gives $`|F(z)|=M(F)\prod_{i=1}^f|1-\theta_i z|`$ there, with $`|\theta_i|\le1`$. Set $`m=2+\lfloor j/f\rfloor`$ and take $`Q(z)=\prod_i A_m(\theta_i z)`$. This has the required constant coefficient and degree at most $`f(m-2)\le j`$. Its product with $`F`$ has modulus at most $`M(F)e^{C_0 f/m}`$ on the circle by (7). The coefficient norm is bounded by this supremum, and $`f/m\le f^2/(j+f)`$. This proves (5), including roots on the unit circle.

For $`F=(1-T)^f`$ the order $`f^2/(j+f)`$ in (5) is sharp throughout $`j+f\ge f^2`$. Put $`N=j+f`$. Every competing reversed product $`R=FQ`$ has $`R_0=1`$ and $`\sum_{k=0}^N R_k H(k)=0`$ for all polynomials $`H`$ of degree below $`f`$, by its $`f`$ vanishing derivatives at one. Take $`H(k)=K_f(\theta)`$ with $`\cos\theta=1-2k/N`$. This is a polynomial of degree at most $`f-1`$ in $`k`$ by the cosine expansion, has $`H(0)=1`$, and satisfies $`|H(k)|\le\min(1,N/(f^2k))`$ for $`k>0`$. Consequently $`\sum_{k=1}^N H(k)^2\le C_1N/f^2`$ when $`N\ge f^2`$. Cauchy–Schwarz in the vanishing identity gives $`\sum_{k=1}^N |R_k|^2\ge f^2/(C_1N)`$, proving $`\ln s_j(F)\ge c_1f^2/N`$.

## The cumulative cost for a squarefree integral anchor

Suppose $`F`$ is squarefree and integral, with leading coefficient $`a_f`$, roots $`\alpha`$ and discriminant $`\Delta\ne0`$. For $`k\ge1`$ put $`N=k+f`$, $`M=M(F)`$, and $`u_\alpha=\min(|\alpha|,|\alpha|^{-1})^2`$ with $`u_0=0`$. Then

```math
  0\le\sum_{j=0}^{k-1}\ln\frac{s_j(F)^2}{M^2}
  \le A_k:=\ln\left(\frac{M^{2(f-1)}}{|\Delta|}
                   \prod_\alpha\sum_{\ell=0}^{N-1}u_\alpha^\ell\right)
  \le f\ln N+2(f-1)\ln M-\ln|\Delta| .                                      \tag{8}
```

The lengths decrease since shifting the best approximation at one index gives an admissible approximation at the next. In particular $`2\ln(s_{k-1}/M)\le A_k/k`$. For squarefree integral anchors of bounded measure, the lengths are within a factor $`1+o(1)`$ of the measure whenever $`f\ln(k+f)=o(k)`$.

For the proof, put $`E=(\alpha^\ell)_{\alpha,\,0\le\ell\lt N}`$ and let $`X`$ have as its $`k`$ columns the shifts in this window. Its column space is the kernel of $`E`$. The first $`f`$ columns $`E_0`$ form a Vandermonde matrix, and the last $`k`$ rows of $`X`$ have triangular determinant $`a_f^k`$. The absolute maximal minors of $`X`$ are therefore those of $`E`$ on the complementary sites times $`|a_f|^k/|\det E_0|`$. This follows by reducing $`E`$ on its first $`f`$ sites to $`[I\mid H]`$ and $`X`$ on its last $`k`$ sites to the block column with top $`-H`$ and bottom $`I`$. Cauchy–Binet and $`|\det E_0|^2=|\Delta|/|a_f|^{2(f-1)}`$ now give

```math
        \prod_{j=0}^{k-1}s_j(F)^2
        =\det(X^{\mathsf T}X)=
          \frac{|a_f|^{2(N-1)}}{|\Delta|}\det(EE^*).
```

Hadamard bounds the last determinant by the product of the squared row norms. Each is $`\max(1,|\alpha|)^{2(N-1)}\sum_{\ell=0}^{N-1}u_\alpha^\ell`$, which proves (8). The earlier cyclotomic Gram bound uses complementary minors with confluent evaluation to treat repeated roots on the unit circle. [Cyclotomic shift determinants](../2026-12-09/the-gram-cost-of-dense-cyclotomic-end-coefficients.md)

For the full basis in (4) take $`k=\min(b,n-f)`$. Set $`J=(w-M^2)/\ln(w/M^2)`$, interpreted by continuity as $`M^2`$ at equality. Convexity of the exponential on $`[0,\ln(w/M^2)]`$ gives $`s_j^2-M^2\le J\ln(s_j^2/M^2)`$. Consequently

```math
 L_b\le M^2+\frac{J A_k}{b}
        +\frac{\min(b,f-g)}{b}(B'-M^2)_+ .                                  \tag{9}
```

Indeed the top $`b`$ orthogonalized lengths contain at most $`k`$ anchor lengths, and their total excess over $`M^2`$ is bounded by that of the first $`k`$. For example, suppose $`F`$ is squarefree, signed and of bounded measure, $`b\ge f\ge2`$, and $`b\le f^C`$ for a fixed $`C`$. Then $`w\le f+1`$, $`J=O(f/\ln(2f))`$ and $`A_k=O_C(f\ln(2f))`$. The contribution $`J A_k/b`$ is $`O_C(f^2/b)`$. Equation (9) bounds separately the energy of additional modular returns after projection away from this anchor.
