# The full Dirichlet spectrum of ordinary endpoints at a fixed Salem number and its growing radicals

For a nonzero $`y\in\mathbb F_p`$, let $`S_n(y)`$ consist of all ordinary binary sums on $`1,y,\ldots,y^{n-1}`$. Define

```math
 D_n=I-\frac1{2n}\sum_{i=0}^{n-1}(T_{y^i}+T_{-y^i})
```

on this set, extending functions by zero elsewhere. Each original power carries equal weight. Write $`N_n(a)`$ for the number of eigenvalues at most $`a`$, counting multiplicity. Use the same definitions in the additive order of an algebraic integer.

Fix a Salem number $`1<\beta<\sqrt2`$ of degree $`d`$, and put $`u=d-2`$. At every sufficiently large prime admitting a reduction $`\beta\mapsto y`$, the entire spectrum at $`n=\lfloor\log_2p\rfloor`$ equals its native counterpart. The lowest eigenvalue is $`\asymp_\beta 1/n`$. There are positive constants depending only on $`\beta`$ such that, for $`C_\beta\le k\le c_\beta n`$,

```math
 c_\beta n^{u/2}\exp(c_\beta k)
 \ \le\ N_n(k/n)
 \le\ C_\beta n^{u/2}(1+k)^{d/2}
              \exp\!\big(C_\beta k\ln(2n/k)\big).
```

Consequently the count is polynomial in $`n`$ for fixed $`k`$ in this range. At a fixed sufficiently small positive energy $`\eta`$ its exponential rate lies between $`c_\beta\eta`$ and $`C_\beta\eta\ln(2/\eta)`$ in the lower- and upper-limit senses.

The width-scaled lowest eigenvalue also has an exact limit. It equals twice the lowest energy of an explicit one-dimensional operator on the full real interval. If Salem numbers approach one, first taking the width limit and then sending $`\beta\downarrow1`$ gives $`n\lambda_{\min}(D_n)/\ln\beta\to\pi^2/2`$, with an absolute error bound at the second limit.

There is a matching count when a fixed fraction of boundary generators is omitted. Keep the original vertices and use the middle $`n-2l`$ powers, where $`l=\lfloor\varepsilon n\rfloor`$ and $`0<\varepsilon<1/2`$. For $`C_{\beta,\varepsilon}n^{-2}\le\eta\le c_{\beta,\varepsilon}n^{-1}`$, the equally weighted eigenvalue count below or at $`\eta`$ is of order $`\beta^{2l}n^{d-1}\eta^{d/2}`$. The largest subspace simultaneously satisfying this energy bound for every individual retained step has dimension of order $`\beta^{2l}n^{d-2}\eta^{d/2}`$.

The same graph at the growing-degree radicals used to test the Mahler gap has a different spectrum. When the exponent classes have two fixed lengths, the lowest eigenvalue has a strictly positive limit. The empirical eigenvalue law is exactly an average of independent finite spectra and concentrates exponentially about one. Both assertions concern the same rule for choosing all the jumps and imposing the Dirichlet boundary.

## Native walks lift exactly at the original prime width

For distinct native endpoints and for every test $`x-x'=\pm\beta^i`$ between them, each nonzero difference tested is represented with integer coefficients of magnitude at most two in degrees below $`n`$. Its absolute norm is at most $`(2n)^d\beta^{n-1}`$, less than $`2^n\le p`$ for every sufficiently large $`n`$. A nonzero such value cannot reduce to zero. Thus the vertex set and every labeled edge reduce faithfully. At the fixed source the ordinary endpoint count is $`K_n\asymp_\beta\beta^n n^u`$. [Centered native box, count and norm estimate](the-longest-arithmetic-progression-in-the-binary-sums-at-a-fixed-small-salem-number.md)

## The bottom and the number of localized test functions

The expanding real span of the whole binary set is $`(\beta^n-1)/(\beta-1)`$. Any path using only steps of $`\beta^{n-1}`$ has at most $`1+\beta/(\beta-1)`$ vertices. Its one-direction Dirichlet operator consequently has lowest eigenvalue at least a positive constant depending on $`\beta`$, by the sine formula for a finite path. All other terms in the full Dirichlet form are nonnegative. The weight of this last generator gives $`\lambda_{\min}(D_n)\ge c_\beta/n`$.

Multiply the ordinary window by $`\beta^{-m}`$, where $`m=\lfloor(n-1)/2\rfloor`$. In the Minkowski lattice of $`\mathbb Z[\beta]`$ the resulting support contains every lattice point in a translated rectangular box with both real widths $`\asymp_\beta\beta^{n/2}`$ and each of the $`u`$ neutral real widths $`\asymp_\beta n`$, for large $`n`$. For even widths the first $`2m+1`$ sites suffice for this inclusion. The original generator at site $`i`$ has now become $`\beta^{i-m}`$. [Completion of the interior lattice box](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#completing-an-arbitrary-residue-class)

For each integer $`0\le t\le n/4`$ pack at least $`c_\beta\beta^{2t}n^{u/2}`$ disjoint smaller boxes there, of widths comparable to $`\beta^{n/2-t}`$ at the two real places and $`\sqrt n`$ at each neutral real coordinate. Choose a fixed nonnegative Lipschitz tent on the unit cube, supported strictly inside it and equal to one on a still smaller cube. Translate and rescale this tent to each box, sampling it on the order lattice. Its squared norm is at least a constant times the box volume, uniformly in the box center. Its number of nonzero values is at most a constant times that volume. Indeed all widths tend uniformly to infinity; covering by translates of a bounded lattice fundamental parallelepiped gives the two comparisons.

In the middle range $`t\le i<n-t`$, the maximum coordinate displacement of $`\beta^{i-m}`$ in units of these small widths is at most

```math
 C_\beta\big(\beta^{i-n+t}+\beta^{t-i}+n^{-1/2}\big).
```

The squared values sum to $`O_\beta(1)`$ over the middle sites, by geometric summation at the two real places. The Lipschitz bound, applied to the globally zero-extended tent, therefore bounds its summed middle-jump energy by $`C_\beta`$ times its squared norm. Only points in its support or a translate of that support contribute to a given shift difference. For a linear combination of these disjoint tents, at most two terms contribute at each lattice point to its difference with a translate. Squaring thus costs at most a factor of two beyond the sum of the single-tent bounds. The remaining $`2t`$ one-step operators have norm at most two. Min–max now gives

```math
 N_n((C_\beta+4t)/n)\ge c_\beta\beta^{2t}n^{u/2}.
```

Taking $`t=0`$ supplies the upper bound on the first eigenvalue. Taking $`t=\lfloor(k-C_\beta)/4\rfloor`$ and increasing the lower cutoff for $`k`$ proves the stated multiplicity lower bound.

## The Fourier upper bound from integer recurrence defects

Let $`P=\sum_{j=0}^d P_j X^j`$ be the monic minimal polynomial of $`\beta`$. The additive dual of its order is a $`d`$-torus, parametrized by the phases on the integral basis $`1,\ldots,\beta^{d-1}`$. Write $`t_i\in[-1/2,1/2)`$ for the principal phase at $`\beta^i`$. The unrestricted operator multiplies in Fourier space by

```math
 E(t)=\frac1n\sum_{i\lt n}(1-\cos(2\pi t_i)).
```

Every normalized eigenfunction of the Dirichlet restriction with eigenvalue at most $`k/n`$, extended by zero, has at least half its squared Fourier norm in $`B=\{E(t)\le2k/n\}`$. The sum of those captured masses over an orthonormal list is at most $`K_n\,\mu(B)`$, for Haar probability $`\mu`$. Indeed the Fourier projection to $`B`$ has constant diagonal $`\mu(B)`$ on each of the $`K_n`$ spatial sites. Thus $`N_n(k/n)\le2K_n\mu(B)`$.

In $`B`$ one has $`\sum_i t_i^2\le k/4`$ since $`1-\cos(2\pi t_i)\ge8t_i^2`$. For $`0\le i<n-d`$ the defects $`b_i=\sum_{j=0}^dP_jt_{i+j}`$ are integers. Each is bounded in magnitude by $`\|P\|_1/2`$ and $`\sum_i b_i^2\le\|P\|_1^2\sum_i t_i^2`$. There are at most $`C_\beta k`$ nonzero defects. For $`1\le k\le c_\beta n`$, counting their positions and bounded values gives at most $`\exp(C_\beta k\ln(2n/k))`$ possible defect patterns.

For a fixed pattern choose one trajectory in $`B`$ realizing it. The difference from any other realizing trajectory satisfies the homogeneous real recurrence with polynomial $`P`$. Let $`v_i`$ be the coefficient vector of $`\beta^i`$ in the power basis. If the difference of initial phases is $`z\in\mathbb R^d`$, all its later entries equal $`v_i^{\mathsf T}z`$. Its total squared norm is at most $`k`$, so the initial phases lie within an ellipsoid of volume at most

```math
 C_\beta(1+k)^{d/2}\left(\det\sum_{i\lt n}v_i v_i^{\mathsf T}\right)^{-1/2}.
```

The initial phases have ordinary Lebesgue measure in their fundamental cube. Intersecting the ellipsoid with that cube cannot increase this bound.

Changing from the power basis to the conjugate embeddings uses a fixed invertible Vandermonde matrix. In the resulting complex matrix of columns $`(\gamma^i)_{i\lt n}`$, scale the expanding column by $`\beta^{-n}`$, each neutral one by $`n^{-1/2}`$, and leave the contracting column unchanged. Their Hermitian Gram matrix converges to a positive diagonal matrix. The contracting and expanding columns have nonzero limiting squared norms, distinct neutral columns have bounded unnormalized inner products, and a mixed neutral/real inner product after normalization is $`O_\beta(n^{-1/2})`$. The normalized expanding/contracting product is $`n\beta^{-n}`$. It follows that the original real Gram determinant is $`\asymp_\beta\beta^{2n}n^u`$. Summing the ellipsoid bounds over the defect patterns and multiplying by $`2K_n`$ proves the upper estimate.

## The small-Salem coefficient from finite inequalities

The coefficient has a proof independent of the existence or compactness of the limiting real operator. For each fixed Salem number $`1<\beta<\sqrt2`$ put $`r=\beta^{-1}`$, $`B=1-r`$, and let $`\lambda_n(\beta)`$ be the lowest eigenvalue of the **uniformly weighted** $`n`$-step Dirichlet operator on the native ordinary endpoints. Then

```math
 \pi^2\frac{1-\pi^2B^2/12}{(1+2B)^2}\frac{1-r}{1+r}
 \ \le\ \liminf_{n\to\infty}n\lambda_n(\beta)
 \ \le\ \limsup_{n\to\infty}n\lambda_n(\beta)
 \ \le\ \pi^2\frac{1-r}{1+r}.
```

The constants here are absolute. The widths at which the prime graph becomes identical to the native graph, and those at which the binary interior is filled, may depend on the individual Salem number.

**Lower bound.** Normalize the expanding coordinate of $`x`$ as $`X=B\beta^{-(n-1)}\sigma_+(x)`$ and the contracting one as $`Y=B\sigma_-(x)`$. Both lie in $`[0,1]`$ for every ordinary endpoint. Set $`a_j=Br^j`$. The step at site $`i`$ increments these two coordinates by $`(a_{n-1-i},a_i)`$. A step having increment $`a>0`$ in either coordinate can have at most $`1+\lfloor1/a\rfloor`$ vertices in each consecutive path within this interval. Its single-step Dirichlet form is bounded below by

```math
 \ell(a)=1-\cos\left(\frac{\pi}{2+\lfloor1/a\rfloor}\right)
 \ \ge\ \frac{\pi^2a^2}{2(1+2B)^2}(1-\pi^2B^2/12)
 \qquad (0\lt a\le B).
```

Indeed the angle in the cosine is between $`\pi a/(1+2a)`$ and $`\pi a`$. Apply $`1-\cos s\ge(s^2/2)(1-s^2/12)`$. Here $`B<1-1/\sqrt2`$ makes the last factor positive. For fixed $`J`$ and $`n\ge2J`$ the first and last $`J`$ terms of the sum of the step forms are disjoint. Each of the first $`J`$ obeys the bound using its contracting increment, and each of the last $`J`$ obeys it using the expanding increment. Thus $`n\lambda_n(\beta)\ge2\sum_{j<J}\ell(a_j)`$. Take the lower width limit and then $`J\to\infty`$. The squared step sum is exactly $`\sum_j a_j^2=(1-r)/(1+r)`$. This proves the left inequality using only the outer interval.

**Upper bound.** Choose any real $`f\in C_c^\infty((0,1))`$ with $`\|f\|_2=1`$. The needed inner theorem says that, for each compact interval strictly inside $`(0,(1-r)^{-1})`$, every order point with both *unscaled* normalized real coordinates there and neutral norm at most a positive constant times $`n`$ is an ordinary binary endpoint once the width is sufficiently large. The two real constraints of this theorem are precisely $`X/B`$ and $`Y/B`$. Thus the sites with $`X,Y\in\mathrm{supp}(f)`$ and neutral norm at most $`n^{3/4}`$ belong to the actual support for large $`n`$. The interior proof reserves a fixed number of bits at each end to steer any prescribed compact interval into the centered lattice box. These bits change the neutral vector by a bounded amount, and reserving end lengths differing by one covers even widths. [Full real interval and linear neutral margin, with proof](../2026-12-09/which-prefixes-can-reach-a-random-endpoint-at-a-salem-prime.md#filling-the-two-real-intervals-with-binary-digits)

Use the lattice test $`f(X)f(Y)g(v/n^{3/4})`$ for a smooth, compactly supported radial $`g`$ of unit norm on the neutral real space, supported in the unit ball. Its support is contained in those sites. After multiplying the exponent window by $`\beta^{-\lfloor(n-1)/2\rfloor}`$, the two real mesh scales shrink like $`O_\beta(\beta^{-n/2})`$ and the neutral mesh scale like $`n^{-3/4}`$. More explicitly, the linear normalization sends any fixed lattice fundamental parallelepiped to a cell whose diameter tends to zero in all coordinates. Normalized lattice sums of the compactly supported continuous test squares converge to their integrals. This holds also for any fixed number of test differences at the ends. The normalized real shifts there converge to exactly $`(a_j,0)`$ and $`(0,a_j)`$, and their neutral shifts tend to zero. After dividing by the test norm, the summed cost at the two ends therefore tends to twice the corresponding finite sum of $`\|f-T_{a_j}f\|_2^2/2`$. For sites at least $`J`$ from both ends the summed squared normalized displacements are at most $`C_\beta(r^{2J}+n^{-1/2})`$. Lipschitz continuity and the bounded ratio of the lattice support count to the test norm squared bound their summed quotient by a fixed test-dependent multiple of that expression. Taking the upper width limit, then $`J\to\infty`$, gives

```math
 \limsup_{n\to\infty}n\lambda_n(\beta)
 \ \le\ \sum_{j\ge0}\|f-T_{a_j}f\|_2^2
 \ \le\ \|f'\|_2^2\sum_{j\ge0}a_j^2 .
```

The last inequality is the real-line translation bound applied to the zero extension. Take smooth interior approximations in $`H^1_0((0,1))`$ to the normalized first sine function. Their derivative norms squared tend to $`\pi^2`$. This proves the upper bound.

Consequently, for **any hypothetical sequence** $`\beta_s\to1^+`$ of Salem numbers, both

```math
 \lim_{s\to\infty}
    \frac{\liminf_{n\to\infty}n\lambda_n(\beta_s)}{\ln\beta_s}
 \quad\hbox{and}\quad
 \lim_{s\to\infty}
    \frac{\limsup_{n\to\infty}n\lambda_n(\beta_s)}{\ln\beta_s}
```

equal $`\pi^2/2`$. Indeed $`(1-r)/(1+r)=\tanh((\ln\beta)/2)`$ and the explicit lower prefactor tends to one. The same two conclusions hold when the inner limits run through the original widths of primes admitting each fixed reduction, by the exact labeled-edge transfer. No uniform lower bound on $`\ln\beta`$, nor any diagonal comparison with a varying source at a prescribed moving width, is assumed in this computation.

## The limiting operator for the lowest eigenvalue

Put $`r=\beta^{-1}`$ and $`R=(1-r)^{-1}`$. For a function on $`[0,R]`$ extended by zero to the real line, define the closed form

```math
 \mathcal E_\beta(f)=\frac12\sum_{j\ge0}
          \|f-T_{r^j}f\|_2^2,\qquad
 \Lambda_\beta=\inf_{\|f\|_2=1}\mathcal E_\beta(f).
```

Then at the fixed source the full uniform graph satisfies

```math
               \lim_{n\to\infty}n\lambda_{\min}(D_n)=2\Lambda_\beta .
```

All large reducing primes have the same limit at their original widths. The two real coordinates give the two copies of the form. There is an absolute small-measure asymptotic, independent of the Salem degree:

```math
 2\Lambda_\beta=\pi^2\,\frac{1-r}{1+r}\big(1+O(1-r)\big).
```

In particular, along any sequence of Salem numbers decreasing to one, first taking the width limit gives $`n\lambda_{\min}(D_n)/\ln\beta\to\pi^2/2`$ in this iterated sense.

### Compactness of the real form

Its Fourier symbol $`\psi(\xi)=\sum_{j\ge0}(1-\cos(r^j\xi))`$ tends to infinity as $`|\xi|\to\infty`$. Otherwise take an unbounded sequence of bounded symbol and write $`|\xi_k|=2\pi a_k\beta^{m_k}`$ with $`a_k\in[1,\beta]`$ tending along a subsequence to $`a\ne0`$. For every fixed $`J`$ the symbol bounds $`\sum_{j=0}^J\|a_k\beta^j\|_{\mathbb R/\mathbb Z}^2`$ once $`m_k\ge J`$. Passing to the limit gives $`\|a\beta^j\|_{\mathbb R/\mathbb Z}\to0`$. Its nearest integers therefore eventually obey the recurrence $`P`$: their integer defect tends to zero by comparison with $`a\beta^j`$. On this tail they are sums of conjugate exponentials $`c_\gamma\gamma^j`$ with the coefficients permuted by field conjugation, by solving the distinct-root Vandermonde system from integer initial values. The expanding coefficient must be $`a`$. The sum of neutral terms must tend to zero, since the error tends to zero and the contracting term vanishes. Its Cesàro mean square is the sum of the squared neutral coefficients, so all those coefficients vanish. Irreducibility then forces the expanding coefficient to vanish as well, a contradiction.

A bounded set of functions with unit norm, bounded form and support in one fixed interval is consequently relatively compact in $`L^2`$. Its Fourier squared tails are uniformly small by the symbol bound; bounded support and the resulting uniform translation continuity give the usual compactness criterion. This also holds on a bounded rectangle for the sum of the two coordinate forms, whose symbol is $`\psi(\xi_1)+\psi(\xi_2)`$. Weak lower semicontinuity for the form follows by taking the supremum of its finite partial sums. In particular the infimum on $`[0,R]`$ is attained.

Smooth functions supported strictly inside the interval approximate the infimum. Multiplication by a fixed smooth bounded cutoff preserves the form domain, since its extra squared difference costs at most a constant times $`\sum_{j\ge0}r^{2j}`$. Split a function by a smooth partition into a piece supported in the left two thirds and one in the right two thirds. Translate the first right and the second left by a small distance, then mollify within the interval. Translations and these approximations to the identity converge in the form norm by the Fourier representation.

### Passing between the binary sums and the two real coordinates

Normalize the expanding and contracting images of a native sum $`x`$ to $`(\beta^{-(n-1)}\sigma_+(x),\sigma_-(x))`$. Both coordinates lie in $`[0,R]`$. Along a subsequence realizing the lower limit, choose nonnegative normalized ground vectors. Replacing any vector by its absolute value can only decrease its energy. Push their squared amplitudes to probability measures on this fixed rectangle and pass to a weak limit $`\mu`$.

For a fixed compactly supported smooth probability kernel of radius $`e`$, convolve each pushed probability with the kernel. Pushing forward and convolving can only decrease the squared distance between square roots, by Cauchy–Schwarz on the fibers of the common probability kernel. These operations commute with translation by the physical jump, using its normalized two-coordinate image after projection. The convolved probabilities converge in $`L^1`$ to the convolution of $`\mu`$, by uniform convergence on their common compact support. Their square roots converge in $`L^2`$. For any fixed number of jumps at each end the displacement vectors converge to $`(r^j,0)`$ or $`(0,r^j)`$. The finite sum of those squared shift costs, with factor one half, is at most the lower limit of $`n\lambda_{\min}(D_n)`$. Taking more end jumps bounds the full sum of the two real forms on the square root of the smoothed $`\mu`$. Let $`e`$ decrease to zero. The preceding compactness gives a unit-norm limit supported on the exact rectangle. Each coordinate form there costs at least $`\Lambda_\beta`$ times the squared norm, by applying the one-dimensional inequality on slices. This gives the lower limit $`2\Lambda_\beta`$.

For the upper limit choose a smooth compactly supported unit test $`f`$ in $`(0,R)`$. On the order lattice take the product of $`f`$ on both normalized real coordinates with a smooth nonzero radial tent on the neutral space scaled to radius $`n^{3/4}`$. For all large widths its support is inside the ordinary binary set: the full interior theorem permits any prescribed compact subinterval of $`(0,R)`$ in both real places and a positive linear neutral radius there. [Binary filling on arbitrary compact real intervals](../2026-12-09/which-prefixes-can-reach-a-random-endpoint-at-a-salem-prime.md#filling-the-two-real-intervals-with-binary-digits)

After centering the exponent window by a unit, all physical widths grow, so lattice Riemann sums converge to the corresponding integrals, after division by the common volume factor. This applies to the squared norm and to every fixed number of end-jump differences; the translations in normalized coordinates converge. Beyond $`J`$ positions from the ends, the summed squared displacements are at most $`C_\beta(r^{2J}+n/n^{3/2})`$. Lipschitz continuity and the lattice support count bound the summed normalized Rayleigh contribution by a fixed test-dependent multiple of this expression. The quotient, multiplied by $`n`$, thus tends to $`2\mathcal E_\beta(f)`$. Taking the infimum over smooth interior tests proves the limit.

Finally rescale $`[0,R]`$ to $`[0,1]`$, so the steps have lengths $`a_j=(1-r)r^j`$. Each one-dimensional displacement of length $`a`$ splits the interval into lattice fibers with at most $`1+\lceil1/a\rceil`$ vertices. The finite path eigenvalue is at least $`(\pi^2/2)a^2(1-O(a))`$ uniformly as $`a\to0`$. In the opposite direction, the normalized first sine function on the unit interval has shift energy at most $`(\pi^2/2)a^2`$ by the translation inequality for its zero extension in $`H^1(\mathbb R)`$. Summing and using $`\sum_j a_j^2=(1-r)/(1+r)`$ proves the absolute asymptotic.

## A common test for every weighting of the power steps

Give the original steps arbitrary nonnegative weights $`w_i`$ summing to one. With $`D_w=\sum_{i<n}w_iD_{\beta^i}`$ denoting the weighted Dirichlet operator on the same endpoints, its lowest eigenvalue satisfies

```math
 \lambda_{\min}(D_w)\asymp_\beta n^{-2}+
       \sum_{i\lt n}w_i\big(\beta^{-2i}+\beta^{-2(n-1-i)}\big).
```

The upper bound uses one fixed test function for all the weightings. Center the exponent window and take the tent used above on a fixed fraction of the entire interior box, with both real widths of order $`\beta^{n/2}`$ and neutral widths of order $`n`$. Its energy for the individual step $`\beta^{i-m}`$ is at most $`C_\beta(\beta^{-2i}+\beta^{-2(n-1-i)}+n^{-2})`$ by the normalized coordinate displacements. Sum these bounds with the chosen weights.

For the reverse bound, a path of $`L`$ points in step $`\beta^i`$ has difference $`(L-1)\beta^i`$ between its endpoints. The endpoints' difference has contracting real modulus at most $`(1-\beta^{-1})^{-1}`$, expanding modulus at most $`\beta^n/(\beta-1)`$ and neutral modulus at most $`n`$ in each neutral embedding. The step has modulus one at the neutral places. Hence $`L\le C_\beta\min(\beta^i,\beta^{n-1-i},n)`$. The first Dirichlet eigenvalue along that direction is at least $`c_\beta(\beta^{-2i}+\beta^{-2(n-1-i)}+n^{-2})`$ by the finite path formula. Every vector obeys these separate lower bounds. They add with the same weights. A lattice point within bounded distance of the interior box center also gives paths attaining the order of the preceding bound, at a common midpoint for all the power steps.

## Counting eigenvalues on a trimmed generator interval

Fix $`0<\varepsilon<1/2`$. Delete the first and last $`l=\lfloor\varepsilon n\rfloor`$ generators, retaining **all** the original binary endpoints as vertices. Let $`D_I`$ use equal weights on the remaining $`M=n-2l`$ powers. For some positive constants $`C,c`$ depending only on $`\beta,\varepsilon`$, the following estimate holds uniformly at every sufficiently large reducing prime and every indicated energy:

```math
 \#\{\lambda(D_I)\le\eta\}
    \asymp_{\beta,\varepsilon}
    \beta^{2l} n^{d-1}\eta^{d/2},
 \qquad Cn^{-2}\le\eta\le c n^{-1}.
```

Thus at $`\eta=A/n^2`$, for any fixed $`A\ge C`$, the count is of order $`\beta^{2l}/n`$. The preceding weighted estimate gives a lowest eigenvalue of order $`n^{-2}`$.

For the upper bound, multiplication by the unit $`\beta^l`$ on the order preserves Haar measure on its dual torus. The $`M`$ retained phases have the same law as $`M`$ consecutive original phases starting at zero. In the Fourier projection argument the selected region has $`\sum_{i<M}t_i^2\le M\eta/4`$. For $`c`$ sufficiently small the sum of squared integer defects is strictly less than one, so every defect is zero. The Gram ellipsoid at length $`M`$ has volume at most $`C_\beta(M\eta)^{d/2}\beta^{-M}M^{-u/2}`$. Multiplication by $`2K_n`$ gives the claimed upper bound since $`u=d-2`$ and $`M\asymp_\varepsilon n`$.

For the lower bound, use disjoint tents with both real widths $`B\beta^{n/2-l}/\sqrt{M\eta}`$ and each neutral real width $`B/\sqrt\eta`$. Here $`B`$ is a sufficiently large constant depending only on the source and $`\varepsilon`$. For large $`n`$ the real widths fit in the original interior since $`l`$ grows linearly. Taking $`C`$ sufficiently large makes the neutral widths fit at the lowest allowed energy. Throughout the range all widths grow. Summing the normalized squared real displacements over the retained generators costs $`O_\beta(M\eta/B^2)`$ by geometric summation; the neutral cost has the same bound. The disjoint-tent estimate therefore gives a subspace on which the mean energy is at most $`\eta`$. The number of boxes is at least a constant times

```math
           \beta^{2l}(M\eta)(n\sqrt\eta)^u .
```

This proves the matching lower bound.

The maximum dimension of a common subspace can be counted at the same precision. Let $`R_I(\eta)`$ be the maximum dimension of a vector space of functions on $`S_n`$ on which **each one** of the retained step forms is at most $`\eta`$ times the squared norm. In the same range $`Cn^{-2}\le\eta\le cn^{-1}`$, decreasing $`c`$ and increasing $`C`$ if needed,

```math
 R_I(\eta)\asymp_{\beta,\varepsilon}\beta^{2l} n^{d-2}\eta^{d/2}.
```

For the lower bound enlarge both real widths above to $`B\beta^{n/2-l}/\sqrt\eta`$ and keep neutral widths $`B/\sqrt\eta`$. Every individual displacement costs $`O_\beta(\eta/B^2)`$ in squared normalized units. The volume ratio gives the stated common dimension.

For the upper bound use one specific convex average consisting of half the uniform retained operator and one quarter each of the first and last retained step operators. Every common test subspace is low for this one average. The uniform component still forces zero integer defects in its doubled Fourier energy region. On that region, after the same unit dilation, the homogeneous real phases satisfy

```math
       M^{-1}\sum_{i\lt M}t_i^2+t_0^2+t_{M-1}^2\le C_0\eta
```

for an absolute $`C_0`$. The determinant of the Gram matrix of the quadratic form on the left in the integral initial coordinates is $`\asymp_\beta\beta^{2M}`$. To see this, again use the conjugate exponential columns, now scaling only the expanding column by $`\beta^{-M}`$. The normalized weighted matrix has bounded entries. Its mean-square component converges to the identity on the neutral coordinates and zero on the two real coordinates, since the normalized real columns have bounded squared norm before taking their mean. If its smallest eigenvalue tended to zero along a subsequence of unit coefficient vectors, their neutral coefficients would tend to zero. The value at the first index would then force the contracting coefficient to vanish in the limit, and the value at the last would force the expanding coefficient to vanish. This contradicts unit norm and gives the determinant claim. The low Fourier region thus has Haar measure $`O_\beta(\beta^{-M}\eta^{d/2})`$. Multiplying by $`2K_n`$ bounds $`R_I(\eta)`$ as asserted. In particular, at $`\eta=A/n^2`$ with fixed sufficiently large $`A`$ the common dimension is of order $`\beta^{2l}/n^2`$, versus $`\beta^{2l}/n`$ for the equally weighted graph.

## Exact spectra for the growing radical fields on positive-density primes

Fix a nontorsion algebraic unit $`\gamma`$ and a fixed integer $`m\ge1`$. For $`l=m,m+1`$ let $`D_l(\gamma)`$ be the finite native Dirichlet matrix with $`l`$ equally weighted power sites on $`S_l(\gamma)`$. In the moving-radical construction the $`s`$ exponent classes have lengths $`l_i\in\{m,m+1\}`$ with $`n=\sum_i l_i`$ and $`s/n\to\rho\in(1/(m+1),1/m)`$. The radical satisfies $`\alpha^s=\gamma`$ and has relative degree $`s`$. Its native binary endpoints are the Cartesian product of the fixed class supports, since $`1,\ldots,\alpha^{s-1}`$ are independent over $`\mathbb Q(\gamma)`$. Let $`h_*`$ be the limiting normalized log cardinality of that product. If $`2h_*<\ln2`$, there is a positive-relative-density set of primes admitting the construction with $`\mathrm{ord}_p(y)>p^{1/3}`$ at the original width, preserving all matrix entries.

Indeed, on each dyad choose the two prime radical exponents from the construction. Sieve the nonzero native endpoint differences and the nonzero tests $`x-x'\pm\alpha^i`$. There are at most $`(2n+1)\exp((2h_*+o(1))n)`$ tests per exponent, and each norm excludes $`O_\gamma(\ln n)`$ primes on that dyad. This costs $`o(2^n/n)`$ primes. The fixed splitting field, order cutoff, degree of the radicals, and choice of an exponent coprime to $`p-1`$ are exactly as in the original two-length construction. [Moving exponents, norm sieve and positive density](arithmetic-progressions-in-the-ordinary-subset-sums-of-a-prime-power-list.md#preserving-the-additive-relations-at-the-original-modulus)

On these primes the full generator in class $`i`$ moves only coordinate $`i`$ in the product. Therefore the eigenvalues, with exact multiplicity, are all

```math
 \sum_{i=1}^s\frac{l_i}{n}\lambda_{l_i,j_i},
 \qquad 1\le j_i\le |S_{l_i}(\gamma)| ,
```

where $`\lambda_{l,j}`$ are the eigenvalues of the two finite matrices. This follows by applying the matrices to tensor products of their orthonormal eigenvectors. Each finite matrix has strictly positive bottom since its energy includes a nonzero translation on a finite subset of a torsion-free group. Their weighted-mean bottom thus has a strictly positive limit. For a uniform draw from the full eigenvalue list the indices $`j_i`$ are independent and uniform. Each finite list has mean one by its trace, and its entries lie in $`[0,2]`$. Hoeffding's bound gives, for every fixed $`\varepsilon>0`$,

```math
 \Pr(|\lambda-1|\ge\varepsilon)\le
 2\exp\!\left(-\frac{\varepsilon^2 n^2}{2\sum_i l_i^2}\right)
 \le 2\exp\!\left(-\frac{\varepsilon^2 n}{2(m+1)}\right).
```

The finite matrices have positive eigenvalue variance because they have an edge between $`0`$ and $`1`$. In particular the exact variance of the full list is $`n^{-2}\sum_i l_i^2\mathrm{Var}(\lambda_{l_i})\asymp_{\gamma,m}n^{-1}`$.

If Lehmer fails, the choice of the source and of the two adjacent lengths puts examples of this positive spectral floor in every proposed rate band $`a\le h<2a`$ with $`0<a<(\ln2)/2`$. One chooses the interior target rate below both $`2a`$ and $`(\ln2)/2`$. The fixed-Salem bounds hold width first at a given source; their constants and degree dependence do not establish a uniform Mahler gap.
