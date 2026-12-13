# A log-log gain in ordinary binary growth from a sparse Fourier band

Let $`n=\lfloor\log_2p\rfloor`$, $`Q=\ln p`$, and $`y\in\mathbb F_p^\times`$ have order $`q\ge\kappa n`$ for a fixed $`\kappa>0`$. This includes the high-order marks $`q>p^{1/3}`$. For $`0\lt s\le1`$, count all the frequencies in a low-energy band, including zero, by

```math
 N_n(s)=\#\left\{a\in\mathbb F_p:\frac1n\sum_{i\lt n}
                         \sin^2(\pi a y^i/p)\le s\right\}.
```

Write $`C_n`$ for the negative log collision probability and $`A_n`$ for the negative log largest atom of the ordinary fair binary sum on these $`n`$ powers. Fix $`\delta>0`$. Whenever $`\ln(2N_n(s))\le(1-\delta)Q`$, write $`t=\tfrac12\ln(1/s)`$ and $`W=t+\tfrac12\ln n`$. At every sufficiently large eligible prime,

```math
 \frac1n\ln |S_n(y)|\ \ge\ \frac{C_n}n\ \ge\ \frac{A_n}n\ \ge
 \left(\frac{Q-\ln(2N_n(s))}{2n\ln2}-o_\delta(1)\right)
                         \frac{\ln W\,\ln\ln W}{W}.                     \tag{1}
```

The error is uniform over marks and cutoffs in this range. At arbitrary order take the minimum of the rightmost bound and $`c\min(q/n,1)`$ for an absolute $`c>0`$. Thus the full sparse-band estimate also applies whenever $`qW/(n\ln W\,\ln\ln W)\to\infty`$. If $`\lambda_n`$ is the minimum over nonzero frequencies, set $`U=\ln(1/\lambda_n)`$ and take $`s=\lambda_n/2`$. Then

```math
   \frac{A_n}n\ge\big(1-o(1)\big)
          \frac{\ln(U+\ln n)\,\ln\ln(U+\ln n)}{U+\ln n}.           \tag{2}
```

In particular if $`U/\ln n\to\infty`$, this is $`(1-o(1))(\ln U)(\ln\ln U)/U`$. The leading lower estimate exceeds the single-basis peak bound by a factor growing as $`(\ln\ln U)/\ln2`$. [Single-basis peak bound on the finite group](the-sharp-peak-probability-bound-from-the-first-eigenvalue.md)

The Dobrowolski bound in terms of $`n/(1+U)`$ can give a stronger estimate when $`U`$ is large. [Other unconditional bounds at the first mode](which-recurrence-every-low-frequency-must-satisfy.md#a-binary-support-bound-sensitive-to-the-spectral-scale)

## A dimension lower bound from the band

Put $`N=n+1=\lceil\log_2p\rceil`$ and $`h=C_N/N`$. Both $`A_N-A_n`$ and $`C_N-C_n`$ lie in $`[0,\ln2]`$ by convolution with one more fair bit. Also $`A_N\le C_N\le2A_N`$. The desired right side in (1) tends uniformly to zero as $`W\ge\tfrac12\ln n\to\infty`$. It therefore suffices to consider sequences on which $`h\to0`$.

The scalar plateau construction gives a monic integral unit polynomial $`D`$ reducing to zero at $`y`$, of degree $`d_D\ll Nh/\ln(2+1/h)`$ and log measure $`\ll h`$. The native collision entropy at every irreducible factor of $`D`$ is at most $`C_N+C d_D\epsilon(h)`$, where $`\epsilon(h)=\exp(-c\exp(c'/h))`$. Choose a factor $`P`$ marked at $`y`$ and a complex root $`\alpha`$. Denote its degree by $`d`$ and log Mahler measure by $`H`$. The construction for a prescribed modular relation applies to $`T-y`$ for any nonzero mark. If $`P`$ is cyclotomic with conductor $`l`$, then $`l\ge q`$. On a prefix of length $`\lfloor\min(q,N)/A_0\rfloor`$ at this primitive root, the native largest atom has negative log at least $`c\min(q,N)`$ by the uniform cyclotomic prefix estimate with a large absolute $`A_0`$. Bounded values of $`\min(q,N)`$ follow by retaining just one bit. Conditioning on the other sites preserves the same bound. The peak comparison below then gives the stated all-order alternative and excludes this case along a slow sequence when $`q\ge\kappa n`$. At $`q>p^{1/3}`$ the elementary estimate $`\varphi(l)\ge\sqrt{l/2}>d_D`$ already excludes it. We work with a nontorsion factor and use $`H\ll h`$. [Prescribed modular factor and plateau construction](../../solved-conjectures/research/lehmer-mahler-measure/what-many-simultaneous-power-relations-cost-in-one-binary-word.md) · [Full-mask transfer with the degree error](../../solved-conjectures/research/lehmer-mahler-measure/how-much-an-added-block-reduces-collision-at-a-slow-prime-multiplier.md#paying-for-the-degree-of-the-selected-polynomial) · [Uniform native cyclotomic prefix estimate](../../solved-conjectures/research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md)

Use independent digits on $`[-L,L]`$, $`L=\lceil c_0e^t\rceil`$, with probabilities proportional to the squares of the first Dirichlet sine vector. After pushing their sum to the field, the square root of the resulting law has Dirichlet energy at most $`(1-\cos(\pi/(2L+2)))/2`$. For a sufficiently large absolute $`c_0`$, at least 99 percent of its squared Fourier norm lies in the band of energy at most $`s`$. Let $`X=\sum_{i\lt n}\xi_i\alpha^i`$ be the same sine-digit sum in the order. Use ordinary real and imaginary coordinates at the complex places. Divide each conjugate coordinate by $`\max(1,|\sigma\alpha|)^{n-1}`$, and denote this real linear normalization by $`T`$. Then $`|\det T|=e^{-(n-1)H}`$, and each normalized power has squared Euclidean norm at most $`d`$. The digits are centered, independent and bounded by $`L`$. Thus $`\mathbb E\|TX\|^2\le dnL^2`$. Retain all order points with $`\|Tz\|\le 10\sqrt{dn}L`$ and call their image in the field $`B`$. The square-root digit law has squared norm at least 99 percent on $`B`$. Its restriction to $`B`$ has projection norm at least $`\sqrt{0.99}-0.1\gt1/\sqrt2`$ on the Fourier band. The squared Hilbert–Schmidt norm of the band projection restricted to functions supported on $`B`$ equals $`N_n(s)|B|/p`$. Hence $`2N_n(s)|B|\ge p`$.

To count the retained order points, let $`Y=\sum_{j\lt d}\eta_j\alpha^j`$ with independent $`\eta_j`$ uniform on $`[-1/2,1/2]`$. This is uniform on a fundamental cell of the order. Its normalized second moment is at most $`d^2/12\le dn`$. For each retained $`z`$, half the cell at $`z`$ therefore lies within $`\|T(z+Y)\|\le 12\sqrt{dn}L`$. Distinct cells have disjoint interiors. The unnormalized covolume is $`2^{-r_2}\sqrt{|\mathrm{disc}(P)|}`$, where $`r_2`$ counts the complex pairs. Put $`R_P=|\mathrm{disc}(P)|^{1/d}`$, the root discriminant of the power order. A Euclidean ball of radius $`\sqrt d`$ has volume at most $`C^d`$, so the number of retained points is at most $`(C\sqrt{n/R_P} L)^d e^{(n-1)H}`$. This proves at every cutoff

```math
       Q-\ln(2N_n(s))\le (n-1)H+d\big(t+\tfrac12\ln(n/R_P)+O(1)\big).   \tag{3}
```

The concentration estimate is on the native word and allows coincidences upon reduction modulo $`p`$. [Sine-digit construction and the band projection](how-the-counts-above-the-first-fourier-mode-measure-binary-growth.md#two-comparisons-with-finite-digit-boxes)

## Comparing individual binary fibers

The padded plateau also compares the largest ordinary atom directly. Write $`Z`$ for the orthogonal projection of the shifted binary coefficient vector and $`m=\mathbb EZ`$. Equality of projected points implies equality at $`\alpha`$. If $`P_*`$ is the native largest atom at $`\alpha`$, every projected atom is therefore at most $`P_*`$. Hoeffding in direction $`z-m`$ gives a second upper bound $`e^{-2\|z-m\|^2}`$ for $`\Pr(Z=z)`$, since the sum of the squared coordinate ranges of the centered linear form is at most $`\|z-m\|^2`$. A fixed modular fiber projects into one translate of a lattice $`\Gamma`$ of rank at most $`d_D`$. Every rank-$`j`$ sublattice has determinant at least $`e^{wj}`$, with $`w=(\ln2)Q/(8C_N)\asymp1/h`$. Interpolate the two pointwise bounds with exponent $`\theta=e^{-w}`$ on Hoeffding. The Gaussian sum over this translate is at most the centered sum by Poisson summation. The weakly stable Gaussian estimate in the full-mask transfer gives

```math
 e^{-A_N}\le P_*^{1-\theta}
 \left(1-\exp[-\theta e^{2w}/(\pi\mathrm e)]\right)^{-d_D}.
```

It follows that the native negative log largest atom is at most $`(1+o(1))A_N`$, since $`d_D\ll C_N\le2A_N`$. This comparison works even when distinct native words in a modular fiber have unequal probabilities. [The projected coset, Hoeffding, and the weakly stable theta estimate](../../solved-conjectures/research/lehmer-mahler-measure/when-a-modular-binary-collision-is-already-an-algebraic-collision.md#decoding-the-native-value-of-an-ordinary-word)

## Paying for the measured dimension

At every nontorsion unit merging the dyadic and triadic power relations gives, with $`v=\ln(N/d)\to\infty`$,

```math
   A_N(\alpha)\ge \frac{d}{2\ln2}\,v(\ln v-\ln\ln v-O(1)).             \tag{4}
```

Here $`v\to\infty`$ since $`d\le d_D=o(N)`$. Set $`b=(Q-\ln(2N_n(s)))/n`$, which stays between a fixed positive constant and $`Q/n`$. Equation (3) gives $`d/n\ge (b-o(1))/(W+O(1))`$. For sufficiently small $`z>0`$, $`z\ln(1/z)[\ln\ln(1/z)-\ln\ln\ln(1/z)-C]`$ increases with $`z`$. Substituting the lower bound on $`d/n`$ in (4), and using $`A_N(\alpha)\le(1+o(1))A_N`$, gives (1). The last bit costs at most $`\ln2`$ in passing from $`A_N`$ to $`A_n`$, and (4) gives $`A_N\to\infty`$ directly. The inequalities $`\ln|S_n(y)|\ge C_n\ge A_n`$ follow from the elementary bounds for a probability mass function. [Two-prime native merger, (1)](merging-the-dyadic-and-triadic-relations-of-one-ordinary-binary-word.md)

At $`q>p^{1/3}`$ and $`U/\ln n\to\infty`$ there is also a direct proof of (2) that only uses exact partition transfer. The diameter inverse supplies a marked nontorsion unit with $`dU/2=Q-nH+O(d\ln n)`$ and the entire binary partition preserved at width $`n`$. Along a small-entropy sequence its native atom bound gives $`H=o(1)`$, hence $`d=(2\ln2+o(1))n/U`$. Apply (4) at this same width to get the coefficient $`1`$. [Diameter inverse and the full-window transfer](how-much-one-dilation-must-shorten-the-diameter-of-a-prime-cycle.md#the-two-diameters-also-estimate-a-marked-measure)

## How many frequencies a slow binary support forces

Write $`h_0=\ln|S_n(y)|/n`$ and $`b_0=\ln(1/h_0)`$. Along any sequence of marks of order at least $`\kappa n`$ with $`h_0\to0`$, for each fixed $`0\lt c\lt1`$ one has

```math
 N_n\!\left(\min\{1,n\exp[-c b_0\ln b_0/h_0]\}\right)
                            \ge p^{1-c-o(1)}.                            \tag{5}
```

When $`b_0\ln b_0/h_0\gg\ln n`$ with the ratio tending to infinity, the factor $`n`$ can be removed. In fact $`H=O(h_0)`$ and

```math
       \frac dn\le(2\ln2+o(1))\frac{h_0}{b_0\ln b_0}.
```

Indeed $`A_N(\alpha)\le (1+o(1))(nh_0+\ln2)`$, and $`nh_0\ge\ln(n+1)`$ since adding each nonzero site to a proper subset of the prime cycle increases its size. We already have $`d/n=O(h_0)`$, so $`v=\ln(N/d)\ge b_0-O(1)`$ in (4). This proves the degree estimate. If the cutoff in (5) equals one, every frequency qualifies. Otherwise insert $`t+\tfrac12\ln n=c b_0\ln b_0/(2h_0)`$ in (3), using $`Q=(\ln2+o(1))n`$. Omitting the factor $`n`$ adds $`d\ln n/2=o(n)`$ to the right side under the stated hypothesis.

For the chosen source, one may replace $`n`$ in (5) by $`\max(1,d/R_P)`$. Indeed

```math
 d\ln(n/R_P)=d\ln(d/R_P)+d\ln(n/d),\qquad d\ln(n/d)=o(n).
```

This absorbs the extra term at the same $`p^{o(1)}`$ precision. In particular, if $`\ln^+(d/R_P)=o(n/d)`$, the cutoff $`\exp[-c b_0\ln b_0/h_0]`$ works at every scale. This condition holds, for example, if the power-order root discriminant is at least a fixed positive multiple of $`d`$.

The first nonzero mode has the corresponding necessary condition. Write $`a=A_n/n\to0`$ and $`v_0=\ln(1/a)`$. The same degree estimate holds with $`a,v_0`$ in place of $`h_0,b_0`$, since the native peak transfers and $`C_N\le2A_N`$. Apply (3) at $`s=\lambda_n/2`$, for which $`N_n(s)=1`$. The terms $`nH+d\ln(n/d)/2+O(d)`$ together are $`o(n)`$. Therefore

```math
 U+\ln^+(d/R_P)\ \ge\ (2\ln2-o(1))n/d
       \ \ge\ (1-o(1))\frac{v_0\ln v_0}{a}.                           \tag{6}
```

Thus a sequence with $`U=O(v_0/a)`$ needs power-order root discriminant at most $`d\exp[-(1-o(1))v_0\ln v_0/a]`$. This uses the discriminant of the displayed generator, which can exceed the absolute field discriminant.

## The scattering spectrum required by a sparse band

Let $`P`$ be any marked monic unit polynomial irreducible over the rationals, of degree $`d\le n`$ and log Mahler measure $`H`$. Fold each root $`z`$ outside the unit disk to $`1/\bar z`$ and retain all other roots, obtaining $`b_1,\ldots,b_d`$. Put $`\rho=e^{-1/n}`$, $`k=n-d`$, and on the unit circle define

```math
 f_\rho(z)=\prod_{j=1}^d(1-\rho\overline b_j z),\qquad
 g_\rho(z)=\overline{f_\rho(z)}/f_\rho(z),\qquad
 \Gamma_\rho=(\widehat g_\rho(i+j+1))_{i,j\ge0}.
```

Write $`V=\Gamma_\rho\Gamma_\rho^*`$, let $`Q_k`$ project onto coordinates of index at least $`k`$, and set $`V_k=Q_kVQ_k`$. Both operators are positive contractions of rank at most $`d`$ and have norm strictly less than one. With $`N_V(t)`$ counting eigenvalues strictly above $`t`$, define

```math
 I_{\rho,k}=\int_0^1 \frac{N_V(t)-N_{V_k}(t)}{1-t}\,dt .
```

At every cutoff $`0\lt s\le1`$ the finite-field band obeys

```math
    Q-\ln(2N_n(s))\le \tfrac d2\ln(1/s)+(n-d)H
                                      +\tfrac12 I_{\rho,k}+O(d).         \tag{7}
```

For the packing argument, take the columns of $`A`$ to be the first $`n`$ powers of a root of $`P`$ in its integral power basis, and set $`B=AA^*`$. The first $`d`$ columns form the identity. The centered sine-digit word used for (3) satisfies $`\mathbb E\|B^{-1/2}X\|^2\le dL^2`$ since its covariance is at most $`L^2B`$. Retaining the order points of norm $`\|B^{-1/2}z\|\le10\sqrt d L`$ retains at least 99 percent of its mass. A uniform point $`u`$ of the centered unit cell has $`\mathbb E\|B^{-1/2}u\|^2=\mathrm{tr}(B^{-1})/12\le d/12`$. At least half of each retained cell therefore lies in the ellipsoid of radius $`12\sqrt d L`$ in this norm. Its volume bounds the number of retained points by $`(CL)^d\sqrt{\det B}`$. The Fourier projection estimate used in (3) bounds this count below by $`p/(2N_n(s))`$.

The power-matrix identity gives $`\det B=D_k(P)`$, the determinant of the convolution Gram for the first $`k`$ shifts of $`P`$ (value one for $`k=0`$). The regularized determinant comparison gives $`0\le \ln D_k(P)-2kH-I_{\rho,k}\le-kd\ln\rho\le d`$. Using $`\ln L=\tfrac12\ln(1/s)+O(1)`$ yields (7). [Power matrix and regularized scattering determinant, equations (11)–(12)](../../solved-conjectures/research/lehmer-mahler-measure/how-binary-occupancy-in-one-interval-controls-mahler-measure.md#retaining-the-spectral-cancellation)

Now take the marked factor selected above, along a sequence of order at least $`\kappa n`$ and support rate $`h_0\to0`$. Fix $`c,\delta>0`$ with $`c+\delta\le1`$, and suppose

```math
       s=\exp[-c b_0\ln b_0/h_0],\qquad N_n(s)\le p^{1-c-\delta}.
```

The degree estimate following (5) gives $`d\ln(1/s)/2\le(c\ln2+o(1))n`$. Since $`H=o(1)`$ and $`d=o(n)`$, (7) forces $`I_{\rho,k}\ge(2\delta\ln2-o(1))n`$. Substituting $`t=1-e^{-x}`$ removes the singular weight. By interlacing the resulting integrand is between zero and $`d`$. Its integral over $`0\le x\le x_0=\delta(\ln2)n/d`$ is at most $`\delta(\ln2)n`$. Consequently

```math
 \int_{x_0}^\infty
    [N_V(1-e^{-x})-N_{V_k}(1-e^{-x})]\,dx
                  \ge (\delta\ln2-o(1))n .
```

The integrand vanishes for $`x\ge-\ln(1-\|V\|)`$. Applying its bound $`d`$ to the whole integral therefore also gives an eigenvalue of $`V`$ at least $`1-\exp[-(2\delta\ln2-o(1))n/d]`$. This is a necessary spectral consequence at the cutoff without the factor $`n`$ in (5).

The scattering integral for the entire polynomial recovered from the collisions is sublinear in the original width. The possible excess for a marked irreducible factor can be located in a section of size equal to its cofactor degree. [Whole-polynomial bound and factor estimate](when-the-regularized-scattering-integral-is-small-for-the-original-binary-word.md)
