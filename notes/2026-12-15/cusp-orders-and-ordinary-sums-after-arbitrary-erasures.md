# Cusp orders and ordinary sums after arbitrary erasures

At an odd prime $`p`$ let $`n=\lceil\log_2p\rceil`$, and let $`x`$ have multiplicative order at least $`n`$. Take any nonempty set $`I\subseteq\{0,\ldots,n-1\}`$, put $`m=|I|`$, and define

~~~math
 D_I(t)=\sum_{i\in I}\|tx^i/p\|^2,\qquad
 F_I(u)=p^{-1}\#\{t\bmod p:D_I(t)\le m u\}.
~~~

Here $`\|z\|`$ is distance to the nearest integer; the zero frequency is included. These are the normalized orders at the specified cusps of the masked Siegel unit. Write $`h`$ for the infimum of $`\log M(\alpha)`$ over nontorsion algebraic units. For absolute positive constants $`C,c`$ and $`0<u\le 1/2`$, at all sufficiently large primes one has, simultaneously on **all masks**,

~~~math
                 -m^{-1}\log F_I(u)\ \ge\ h-Cu\log(e/u).              \tag{1}
~~~

At the same mark let $`Y_I`$ be the number of ordinary subset sums and put $`\gamma_I=(\log Y_I)/m`$. For every sufficiently small $`\gamma_I`$, an irreducible nontorsion unit polynomial $`P`$ reduces to zero at $`x`$ and satisfies

~~~math
                    \log M(P)\le \gamma_I+C e^{-c/\gamma_I}.         \tag{2}
~~~

The coefficient of the observed masked binary exponent in (2) is one. Both estimates are uniform in the size and placement of the mask. The height infimum on the right of (1) is still unknown to be positive.

## A local determinant bound simultaneous on all masks

A local term in (1) can replace $`h`$. Let $`\delta`$ be the minimum of $`7/25`$, $`(\log p)/(2n)`$, and $`\log M(P)`$ over marked monic irreducible nontorsion integer unit polynomials of degree below $`n`$. The first two terms are always present, including when the polynomial list is empty. In computing $`\delta`$ it suffices to take the finite list with $`M(P)\le e^{7/25}`$ by the elementary coefficient bound. For large $`p`$, $`\delta\ge h`$ since the benchmark degree-ten unit has log measure less than $`0.17`$.

Every rank-$`k`$ sublattice of the length-$`n`$ modular relation lattice has determinant at least $`e^{\delta k}`$. Indeed if one violates this, choose $`a<\delta`$ strictly above its logarithmic determinant per rank. Minimizing $`\log\det L+(n-\mathop{\mathrm{rank}} L)a`$ gives a value strictly below $`na`$ and $`(\log p)/2`$. The common-factor theorem supplies a marked irreducible unit $`P`$ of degree less than $`n`$ dividing all the minimizing lattice, with $`\log M(P)<a`$. A nontorsion factor contradicts the definition of $`\delta`$. A cyclotomic factor has conductor $`q`$ at least the multiplicative order of $`x`$, hence $`q\ge n`$. Pad the relations of the minimizing lattice with zeros into the full $`q`$-term cyclotomic relation lattice. Its normalized log determinant at every positive rank exceeds $`7/25`$, whereas the minimizer has normalized log determinant less than $`a`$. This excludes the cyclotomic case. Padding with zeros from $`I`$ into the original interval gives the same determinant bound on its relation lattice $`L_I`$. [Marked common factor of a minimizing lattice](when-the-optimal-prime-determinant-has-a-common-polynomial-factor.md) · [Full cyclotomic determinant bound](the-exact-minimum-determinant-of-cyclotomic-relations.md)

## Gaussian comparison at finite aperture

For a lattice $`L`$ write $`\rho_s(L)=\sum_{v\in L}e^{-\pi |v|^2/s^2}`$. Put $`K=(1-e^{-1/(2e)})^{-1}`$. The stable-block Gaussian estimate, applied to the determinant bound just proved, gives for $`s\ge e^\delta`$

~~~math
 \rho_s(L_I)/s^m\le
 \max\left(\frac Ks,\frac{e^{-\delta}}
                   {1-\exp[-s^2/(2e\,e^{2\delta})]}\right)^m.        \tag{3}
~~~

This uses the determinant condition at every rank. Each normalized stable block and its dual are weakly stable. Bound the Gaussian by the estimate on one of these two lattices according as the block radius is above or below $`s`$, using Poisson summation for the dual estimate. [Stable-block proof, equation (2)](ordinary-subset-counts-from-the-minimum-determinant-of-relations.md#gaussian-masses-of-the-successive-lattice-quotients) · [Gaussian bound for weak stability, Corollary 4.4](https://arxiv.org/html/2610.29238v2#S4.E6)

Give each coefficient at a retained site independent probability proportional to $`e^{-\pi j^2/s^2}`$ on the integers. The probability of a zero sum at $`x`$ is $`\rho_s(L_I)/\rho_s(\mathbb Z)^m`$, and $`\rho_s(\mathbb Z)\ge s`$. On the Fourier side the digit transform is positive and at least $`e^{-\pi s^2\|y\|^2}`$ at the phase $`y`$. This follows by translating the dual Gaussian and pairing the terms of opposite index. It follows that

~~~math
 F_I(u)\le e^{\pi s^2mu}\,\rho_s(L_I)/s^m .
~~~

Take $`s^2=A\log(e/u)`$ with an absolute $`A`$ large enough that $`K/s\le e^{-7/25}`$ and $`\exp[-s^2/(2e\,e^{2\delta})]\le u/e`$. The negative logarithm of the denominator correction in (3) is $`O(u)`$. This proves (1) with $`\delta`$ in place of $`h`$. [Modular unit and Fourier comparison](a-siegel-unit-counting-ordinary-binary-sums-in-one-prime-cycle.md)

The coefficient of $`h`$ cannot be increased in an additive-error estimate tending to zero with $`u`$. More precisely, if $`u_p\to0`$ and $`\log(1/u_p)=o(n)`$, then even after deleting any set of primes of relative density zero,

~~~math
 \liminf_{p\to\infty}
     \min_{\mathop{\mathrm{ord}}_p x\ge n}\ \min_{I\ne\varnothing}
           -\frac{\log F_I(u_p)}{|I|}=h ,
~~~

where masks range over this interval. For the reverse bound use the full mask and fix a nontorsion unit of log measure $`H<\log2`$. On the positive-density completely split primes, almost all of its reductions have eligible order: all order violations in a dyad divide a product of the norms of $`\alpha^j-1`$ with $`j=O(\log p)`$, of logarithm polynomial in $`\log p`$. The Gram-ellipsoid lower bound for the cusp fraction is $`\exp[-nH-O_P(\log n+\log(1/u_p))]`$ for this fixed polynomial, as seen by taking radius $`\min(1,\sqrt{nu_p})/2`$ in the power basis. Then take the infimum in $`H`$. [Finite ellipsoid lower bound](a-small-frequency-ball-at-the-square-of-the-log-mahler-measure.md#finite-lower-estimate-for-the-same-ball)

## Recovering the measure from an ordinary binary mask

Let $`g=n^{-1}\log Y_{[0,n)}`$. The fractional covering inequality for the translated mask gives $`g\le(2-1/n)\gamma_I`$. In particular a sufficiently small measured $`\gamma_I`$ allows the full-width inverse theorem at $`x`$. It gives one nontorsion marked unit $`P`$, with $`H=\log M(P)=O(g)`$ and filtration cutoff $`\lambda\ge c_0/g`$. The same $`P`$ works on every mask $`J`$ in this interval. Each individual modular binary fiber on $`J`$ contains at most $`\exp(C|J|(1+\lambda)e^{-2\lambda})`$ distinct values at a root $`\alpha`$ of $`P`$. The dimension in this estimate is the number of retained sites: differences in the projected lattice lie in the projection of the coordinate space of the mask, and the cube there has squared radius $`|J|/4`$. [Fractional covering, equation (2)](../../research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation) · [Projection bound on each mask](../../research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#a-lattice-cutoff-from-the-measured-rank) · [Cutoff and order condition for the full-width lift](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width)

At the complex root apply the same fractional covering inequality to the interval $`[0,N)`$ with translates of $`I`$. Its per-site support exponent is at most $`(N+n-1)/N`$ times that of $`I`$. Let $`N\to\infty`$. The ordinary interval support at $`\alpha`$ has per-site exponent at least $`H(1-C_1 e^{-c_1/H})`$ for $`H`$ sufficiently small. Dividing the native mask support by the fiber bound therefore gives

~~~math
 \gamma_I\ge H(1-C_1 e^{-c_1/H})-C(1+\lambda)e^{-2\lambda}.
~~~

Insert $`H=O(\gamma_I)`$ and $`\lambda\ge c_0/(2\gamma_I)`$ to obtain (2). Thus even a sparse set of retained binary choices can certify a small measure, with exponentially small additive slack, at the original finite prime. The estimate leaves open whether such certificates occur with $`\gamma_I`$ tending to zero. [Finite native binary exponent near small measure](../2026-12-12/how-much-finite-binary-growth-exceeds-the-mahler-term-across-power-rows.md#paying-for-the-pressure-error)

## A product of ordinary binary cusp values

Write $`\widehat\nu_I(t)`$ for the Fourier transform of the fair binary sum on the retained powers. With $`B=2^k`$ for $`k\ge1`$, consider the positive average

~~~math
 C_{I,k}=\frac1p\sum_{t\bmod p}\prod_{j=0}^{k-1}
                                      |\widehat\nu_I(2^j t)|^2.
~~~

It uses only the Fourier magnitudes of the ordinary binary list, read at its modular cusps. There are absolute constants, uniform in the mark, the mask and $`k`$, for which

~~~math
             -\frac{\log C_{I,k}}{m}
                \ge \delta-O\!\left(\sqrt{k+1}\,2^{-k}\right).       \tag{4}
~~~

In fact the product is the squared Fourier magnitude of a sum of independent uniform $`B`$-ary digits, by binary place values. We bound even its largest point mass. Let $`G_s(j)=e^{-\pi j^2/s^2}/\rho_s(\mathbb Z)`$. Start with counting mass one at each of $`0,\ldots,B-1`$ and add mass $`s/2`$ at each endpoint. Normalize the resulting measure to a probability $`\sigma`$ of total mass one by dividing by $`B+s`$. For $`0\le v<B`$ the Gaussian tail beyond the left edge is bounded by

~~~math
 \sum_{l\ge1}G_s(v+l)
 \le G_s(v)\sum_{l\ge1}e^{-\pi l^2/s^2}\le (s/2)G_s(v).
~~~

The right edge satisfies the same bound with $`v`$ replaced by $`B-1-v`$. Consequently the uniform digit law is bounded pointwise by $`(1+s/B)(\sigma*G_s)`$. Tensorize at the $`m`$ sites and push forward under the sum. Convolution with the independent $`\sigma`$-digits cannot increase the largest Gaussian point mass, which occurs at zero by positivity of its Fourier transform. By (3) the uniform-digit peak probability, and hence its collision probability, is at most

~~~math
 (1+s/B)^m
 \max\left(\frac Ks,\frac{e^{-\delta}}
                {1-\exp[-s^2/(2e\,e^{2\delta})]}\right)^m .
~~~

Taking $`s^2=A\log(2B)`$ with a large absolute $`A`$ gives (4). This argument works for any integer $`B\ge2`$ before the binary interpretation. In particular, for any $`k=k(p)\to\infty`$ with $`k=o(n)`$, the liminf over primes of the minimum of $`-m^{-1}\log C_{I,k}`$ over all eligible marks and nonempty masks is exactly $`h`$, also after discarding any density-zero set of primes. For the upper bound again take the full mask at the completely split reductions of a fixed source. The ordinary embedding box contains at most $`(1+2nB)^{O_P(1)}e^{(n-1)H}`$ distinct sums, and the collision probability is at least the reciprocal of the support. [Embedding-box argument at the same finite primes](../../research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#sharpness-on-a-positive-proportion-of-primes)

For instance at every sufficiently large prime, all but at most $`\exp(O(\log p/\log\log p))`$ eligible multipliers have $`C_{I,8}\le e^{-0.24m}`$ for **every** retained mask. Indeed the bounded-measure polynomial catalogue of degree below $`n`$ has size $`\exp(O(n/\log n))`$, and each polynomial contributes at most $`n`$ residue roots. At all other marks $`\delta=7/25`$. Take $`B=256`$ and $`s=8`$ in the finite peak bound. Its base is below $`e^{-0.24}`$, using $`K<6`$, $`e^{14/25}<1.76`$ and $`\log(1+8/256)<0.031`$. A uniform estimate $`C_{[0,n),k}\le e^{-c n}`$ at any one fixed $`k`$ on the remaining marks would give $`Y_{[0,n)}\ge e^{c n/k}`$ there. Indeed the support of the combined endpoint law has size at least $`1/C_{[0,n),k}`$ and at most $`Y_{[0,n)}^k`$. [Size of the bounded-measure catalogue](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

There is an exact modular interpretation of this product over powers of two. If $`U_A(z)`$ denotes the level-$`2p`$ Siegel unit for a list $`A`$, with power $`L=24p`$ as in the linked construction, form

~~~math
                 \mathcal U_{A,k}(z)=
                  \prod_{j=0}^{k-1}U_{2^j A}(2^j z).
~~~

This is a modular unit on the principal congruence subgroup of level $`2^kp`$: conjugating its matrices by $`\mathop{\mathrm{diag}}(2^j,1)`$ gives integral matrices congruent to the identity modulo $`2p`$. Each scaling map sends cusps to cusps. At a cusp matrix with bottom row $`(2^kp,d)`$, $`d`$ odd and prime to $`p`$, the conjugated matrix has bottom row $`(2^{k-j}p,d)`$. Hence the absolute cusp value to power $`1/L`$ is exactly $`\prod_j|\widehat\nu_A(2^j d)|`$. Every nonzero frequency occurs; the zero term in the average is one. A positive absolute lower bound for the limiting exponent in (4) would prove the Mahler gap. The calculation determines that exponent as $`h`$; it does not establish its positivity. [Binary Fourier values at cusps](a-siegel-unit-counting-ordinary-binary-sums-in-one-prime-cycle.md#two-sets-of-cusps-of-the-same-unit)
