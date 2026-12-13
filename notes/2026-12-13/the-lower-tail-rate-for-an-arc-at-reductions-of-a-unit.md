# The lower-tail rate for an arc at reductions of a unit

Let $`n=\lceil\log_2p\rceil`$, and take a retained multiplier $`x`$ with its lifted nontorsion algebraic unit $`\alpha`$. Write $`d=\deg\alpha`$ and $`H=\ln M(\alpha)`$, so $`0\lt H\lt\ln2`$. For a fixed closed circle arc $`I`$ of length $`a`$, at positive distance from zero, and $`0\lt b\lt a`$, put

```math
 N_I(h)=\#\{0\le j\lt n:hx^j/p\bmod 1\in I\},\qquad
 Q_{p,x}(I,b)=\Pr_{h\in\mathbf F_p}\{N_I(h)\lt bn\}.
```

The following estimate is uniform over the degrees, signatures and retained marks. Constants may depend on the two fixed choices $`I,b`$:

```math
 -\ln Q_{p,x}(I,b)\le (1-b/a)nH
     +C_{I,b}\big[d\ln(2d)+\ln(2+nH)\big].                             \tag{1}
```

In particular if $`d\ln(2d)=o(nH)`$, the upper limit of $`-\ln Q_{p,x}/(nH)`$ is at most $`1-b/a`$, including along sequences of varying fields. For $`I=\{t:|\cos(\pi t)|\le1/4\}`$ and $`b=1/7`$ the coefficient is $`1-\pi/(14\arcsin(1/4))=0.11192318\ldots`$. The absolute-constant estimate in the opposite direction gives $`-\ln Q_{p,x}\ge c nH-O(1)`$ for this arc. The construction below produces the rare frequencies responsible for (1). [Fixed-arc estimate at the original prime width](poisson-counts-for-small-fourier-factors-of-a-prime-binary-word.md#the-exponential-rate-in-a-fixed-arc)

## Coupling all the original phases to the native torus

Put $`\mathcal O=\mathbf Z[\alpha]`$ and let $`X=\mathrm{Hom}(\mathcal O,\mathbf R/\mathbf Z)`$. Write $`v_j`$ for the power-basis column of $`\alpha^j`$, $`G_n=\sum_{j=0}^{n-1}v_jv_j^{\mathsf T}`$, and $`L`$ for the index-$`p`$ lattice of order elements reducing to zero at $`x`$. The group $`L^*/\mathbf Z^d`$ is precisely the $`p`$ characters of the reduction. The covering radius of $`G_n^{1/2}L^*`$ is at most

```math
 \rho_n=\frac{d\sqrt n}{2}(M(\alpha)^{n-1}/p)^{1/d}
             \le C d\sqrt{\ln(2n)}/n^{3/2}
```

for all sufficiently large retained primes, by the retained norm slack and lattice transference. In particular $`\rho_n=o(1)`$ since $`d\le n`$, and $`nH\rho_n=O(d)`$. Couple Haar measure on $`X`$ to the prime group by rounding to a nearest point of $`L^*`$ in this metric and reducing modulo $`\mathbf Z^d`$. All cells have the same volume by lattice translation, and ties have measure zero. The rounded character is uniform. In this coupling, for every $`j\lt n`$ the phase $`y(\alpha^j)`$ and its corresponding prime phase are at circle distance at most $`\rho_n`$, because the sum of squared real errors across the $`n`$ coordinates is at most $`\rho_n^2`$. [Norm bound and dual covering radius](a-distance-and-two-laplacians-on-the-prime-cycle-for-the-full-mahler-gap.md#from-the-distance-to-an-approximating-character)

## A set of frequencies with a quiet prefix and a spreading suffix

Choose $`d\le m\le n`$. In real embedding coordinates a real linear functional on $`\mathcal O\otimes\mathbf R`$ has values

```math
 y(\alpha^j)=\sum_{z\ {m real}}u_z z^j+
       \sum_{z\ {m nonreal\ pairs}}
          [u_z\Re(z^j)+v_z\Im(z^j)]
```

before reduction modulo one, with one representative per complex pair. For each coordinate in the embedding belonging to $`z`$, take an independent uniform real coefficient in an interval centered at zero with half-length $`c d^{-1}\min(1,|z|^{-m})`$. At one embedding of largest modulus replace $`c/d`$ by $`c`$ on its one or two coordinates. Choose $`c>0`$ depending only on the distance of $`I`$ from zero, sufficiently small that the centered real values on the whole prefix $`0\le j\lt m`$ have magnitude at most one third of that distance. Then the $`\rho_n`$-enlargement of $`I`$ misses every prefix phase for large $`n`$.

The real coordinate map to the first $`d`$ phase values has determinant of absolute value $`2^{-r_2}\sqrt{|\mathrm{disc}(P)|}`$, where $`P`$ is the minimal polynomial and $`r_2`$ is the number of complex pairs. This is the ordinary Vandermonde determinant after replacing each conjugate pair of rows by its real and imaginary parts. It is at least $`2^{-d/2}`$. These $`d`$ values lie in an interval of length less than one, so the box projects injectively to $`X`$. Its Haar probability is at least $`\exp[-mH-C_I d\ln(2d)]`$, and its conditional Haar law is the indicated product law.

Write $`u=\max_z\ln|z|\ge H/d`$. At any $`j\ge m`$, one coordinate in the chosen largest embedding sweeps a real interval of length at least $`c_I e^{(j-m)u}`$ when all other coordinates are fixed. For a complex pair, at least one of $`|\Re(z^j)|,|\Im(z^j)|`$ is at least $`|z|^j/\sqrt2`$, and the choice may be made separately for each $`j`$. The hit probability in the enlarged arc is at most $`a+2\rho_n+C_I e^{-(j-m)u}`$ by counting full turns of that interval. Thus the expected count over the whole tape inside the box is at most

```math
                    a(n-m)+2n\rho_n+C_I d/H .                         \tag{2}
```

Here $`u\le\ln2`$ so the geometric tail is at most an absolute constant times $`1/u`$. Set $`m`$ to the ceiling of $`(1-b/a)n+C_{I,b}(n\rho_n+d/H+1/H)+d`$, capped at $`n`$. Unless it is capped, (2) is at most $`bn-1/H`$ upon increasing the constant. Markov's inequality then leaves at least a fraction $`1/(bnH)`$ of the box strictly below $`bn`$. If capped, every point of the box has zero hits in the enlarged arc. Every selected torus point consequently rounds to a prime frequency with fewer than $`bn`$ hits in $`I`$. Taking logarithms of the resulting probability gives (1).

## The exact rate at a fixed source

Fix $`\alpha`$ with $`1\lt M(\alpha)\lt2`$, and let $`p`$ tend to infinity through primes with a reduction $`\alpha\mapsto x`$. Retention is unnecessary for this fixed-source conclusion. The first bound on $`\rho_n`$ tends to zero exponentially in $`n`$ up to a polynomial factor because the degree is fixed and $`M(\alpha)\lt2`$. Let $`T:X\to X`$ be dual to multiplication by $`\alpha`$ and let $`E=\{y:y(1)\in I\}`$. When both endpoints of $`I`$ are irrational, the full limit at the original prime width exists and equals

```math
 \lim_{p\to\infty}-\frac1n\ln Q_{p,x}(I,b)
    = H-\max_{\substack{\nu\ T\text{-invariant}\\ \nu(E)\le b}} h_\nu(T).
                                                                         \tag{3}
```

The Haar empirical measures of an ergodic toral automorphism satisfy the level-two large-deviation principle with rate $`h_{\rm top}(T)-h_\nu(T)`$ on invariant measures, and infinite rate otherwise. Here the automorphism is ergodic because its irreducible unit polynomial has no root of unity, and its topological entropy is $`H`$. The constant energy in this principle can also be seen from the Haar volume of a small dynamical ball. For small fixed radius, successive close points lift to successively close real vectors without lattice jumps. In eigen-coordinates their initial radii are comparable, up to constants depending on the fixed source and radius, to $`\min(1,|z|^{-n})`$. The ball consequently has volume comparable to $`e^{-nH}`$. This also covers conjugates of modulus one. [Yamamoto, large deviations for ergodic group automorphisms](https://doi.org/10.1090/S0002-9939-09-09937-7) · [Pfister and Sullivan, Theorem 2 and normalized energy](https://arxiv.org/pdf/1705.06939#page=3)

The prime empirical measures satisfy the same principle. Indeed, the first $`d`$ power coordinates of $`T^j y`$ are the phases at $`j,\ldots,j+d-1`$. Outside the last $`d`$ times the coupled torus points are within $`\rho_n`$ in each such coordinate. The two empirical measures thus have bounded-Lipschitz distance $`O_d(\rho_n+d/n)`$, deterministically outside a null set. The open and closed large-deviation bounds transfer by first enlarging or shrinking a neighborhood by a fixed amount and then sending that amount to zero.

Every invariant measure assigns zero mass to an irrational phase level $`y(1)=t`$. Otherwise some orbit visits that level with positive upper density by the ergodic theorem. There is then an arithmetic progression of $`d+1`$ visits with a positive stride $`r`$ by Szemerédi's theorem. If $`P_r`$ is the minimal polynomial of $`\alpha^r`$, its recurrence holds on the progression and gives $`P_r(1)t=0\bmod1`$. This is impossible because $`P_r(1)`$ is a nonzero integer. Thus $`\nu\mapsto\nu(E)`$ is continuous at every invariant measure, even when approached by noninvariant ones. The cosine arc in (1) has irrational endpoints since $`2\cos(\pi t)=\pm1/2`$ at its ends, whereas a rational $`t`$ would make this value an algebraic integer. [Szemerédi's theorem](https://doi.org/10.4064/aa-27-1-199-245)

Apply the closed large-deviation bound to the closure of the measures with mass below $`b`$. For the open bound, any invariant measure with mass strictly below $`b`$ has an open neighborhood of such measures. One with mass equal to $`b`$ is approximated by mixing in a vanishing fraction of the point mass at zero. This lowers the mass strictly and preserves entropy in the limit by affinity of metric entropy. Upper semicontinuity of entropy gives an attained maximum. This proves (3). In particular mixing Haar measure with the point mass at zero gives the fixed-source upper bound $`(1-b/a)H`$ directly from (3). Formula (1) supplies the finite estimate when the source varies. Establishing a positive rate independent of the unit remains open.

## The phase distribution in the same box

Let $`\ell`$ be a nonzero integer and let $`s=n-m>0`$. Conditional on the embedding box in the proof of (1), for any deterministic complex weights $`|w_j|\le1`$ one has

```math
 \mathbb E\left|\frac1s\sum_{j=m}^{n-1}w_j e^{2\pi i\ell y(\alpha^j)}\right|^2
                      \le \frac{C_c}{s u},\qquad u=\max_z\ln|z|.        \tag{4}
```

Indeed for $`k>j\ge m`$ the difference of the two powers at the largest conjugate, after the coefficient rescaling $`e^{-mu}`$, has modulus at least $`e^{(k-j)u}-1`$. In the complex case its real or imaginary part attains at least $`1/\sqrt2`$ of that bound in magnitude. Integration over the corresponding independent interval coefficient bounds the modulus of the joint Fourier average of this difference by $`\min(1,C_c/(e^{(k-j)u}-1))`$. The sum of these bounds over the positive gaps is $`O_c(1/u)`$, since $`u\le\ln2`$. Expanding the square proves (4). Translating the box to any native torus point only multiplies the site weights by phases, so (4) remains valid there.

Consequently, if $`su\to\infty`$, the suffix empirical phase distribution converges in probability to circle Haar measure on this same box. To check any finite list of weak-neighborhood conditions, approximate continuous tests by trigonometric polynomials and apply (4) to their nonconstant harmonics. Indicators of finitely many arcs follow by continuous upper and lower approximations. The weights in (4) even allow any prescribed sitewise translations of a fixed test on the suffix. The coupling transfers the convergence to the rounded prime points because the maximum phase displacement tends to zero. This is a statement about conditional sampling before rounding and suffices for a probability lower bound on every resulting prime event.

In particular let $`\mathcal L_{p,x}=n^{-1}\sum_{j=0}^{n-1}\delta_{hx^j/p}`$ be the empirical phase measure and write $`m_{\mathbb T}`$ for circle Haar measure. Suppose $`d\ln(2d)=o(nH)`$. For every fixed $`0\le\theta\le1`$ and every weak neighborhood $`U`$ of $`(1-\theta)\delta_0+\theta m_{\mathbb T}`$,

```math
 \liminf\frac{\ln\Pr(\mathcal L_{p,x}\in U)}{nH}
                               \ge -(1-\theta).                        \tag{5}
```

When $`0\lt\theta\lt1`$, take $`m=\lceil(1-\theta)n\rceil`$ and reduce the fixed width constant $`c`$ until the prefix phases are sufficiently close to zero for the chosen neighborhood. Now $`su\ge sH/d\to\infty`$. The box has probability at least $`\exp[-mH-O_U(d\ln(2d))]`$ and a fraction tending to one of its points produces the desired empirical measure after rounding. The case $`\theta=0`$ uses the full quiet box. For $`\theta=1`$ use the unconditioned native Haar measure: distinct powers give orthogonal characters for each nonzero harmonic, so the empirical averages have second moment $`1/n`$ and the coupling again applies. The same construction replaces $`\delta_0`$ by any weak limit of the prefix empirical law on a prescribed sequence of native center orbits, whenever the indicated weak limit exists.

## Simultaneous lower tails and the conditional distribution at a small Salem mark

Suppose now that the retained lifts are positive Salem numbers $`\alpha=e^H`$ with $`H\to0`$, $`d\ln(2d)=o(nH)`$, and $`\ln(1/H)=o(nH)`$. Fix finitely many closed arcs $`I_r`$, all at positive distance from zero, of lengths $`a_r>0`$, with $`0\lt b_r\lt a_r`$. Then

```math
 \lim\frac{-\ln\Pr\{N_{I_r}\lt b_r n\text{ for every }r\}}{nH}
                           =1-\min_r b_r/a_r.                          \tag{6}
```

For the upper bound on probability, choose an index attaining the minimum. The separated-block estimate at the expanding Salem embedding bounds this single-arc probability by $`\exp[-(1-b_r/a_r-o(1))nH]`$. Its block length is of order $`H^{-1}\ln(1/H)=o(n)`$. For the lower bound on probability choose $`\theta\lt\min_r b_r/a_r`$ in (5). The mixture in (5) assigns mass $`\theta a_r\lt b_r`$ to each arc and gives no mass to its endpoints. It admits a weak neighborhood satisfying all the strict inequalities. Send $`\theta`$ up to the minimum. [Separated-block estimate for an arbitrary fixed arc](the-sharp-cost-of-too-few-arc-visits-at-a-salem-reduction.md)

There is also a restriction on **every** weak distributional limit of the empirical measure conditioned on $`N_I\lt bn`$, for one such reference arc of length $`a`$. Almost surely a limiting measure $`\mu`$ admits a decomposition

```math
 \mu=(b/a)m_{\mathbb T}+(1-b/a)\nu,\qquad \nu(I^\circ)=0.             \tag{7}
```

For any fixed arc $`J`$ of positive length and $`0\lt t\lt b/a`$, the unconditional upper bound of the separated-block argument applies to $`N_J\lt t|J|n`$ even if $`J`$ contains zero. Dividing by the known probability of the conditioning event gives

```math
 \limsup\frac1{nH}\ln\Pr\{N_J\lt t|J|n\mid N_I\lt bn\}
                                     \le -(b/a-t).                     \tag{8}
```

For a closed rational arc $`J`$, the condition $`\mu(J)\ge t|J|`$ is closed on the space of probability measures. Apply (8) first to countably many rational arcs and $`t`$, then approximate any open arc from within to obtain $`\mu\ge (b/a)m_{\mathbb T}`$. The closed condition $`\mu(I^\circ)\le b`$ also passes to the weak limit. These two inequalities imply (7). They leave the distribution of the excess mass off the interior of the reference arc undetermined.
