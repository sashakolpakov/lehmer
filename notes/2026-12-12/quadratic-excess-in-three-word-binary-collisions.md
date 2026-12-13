# The quadratic excess in a three-word binary collision

Let $`N`$ be a width and let $`p_N(F)`$ be the probability that three independent fair binary polynomials of that width have the same remainder modulo a monic integral polynomial $`F`$ with unit constant coefficient. Write $`s=\log M(F)`$. Uniformly in $`F,N`$ as $`s\downarrow0`$,
```math
        p_N(F)\le \exp[-N(2s-\tfrac23s^2+O(s^3))].
```
The coefficient of $`s^2`$ improves the $`4/3`$ obtained by bounding the last two endpoint atoms separately.

This improves the descent for the three-word experiment. Let $`P`$ be the minimal polynomial of a nontorsion unit with degree $`d\le\log N`$ and $`H=\log M(P)\to0`$. Condition the three words on a common endpoint modulo $`P`$. With probability tending to one their two differences from the first word are nonzero. For every fixed $`\epsilon>0`$ the conditional probability that either difference vanishes or that their monic gcd $`G`$ has $`\log M(G/P)>(1/3+\epsilon)H^2`$ is at most
```math
          \exp[-(2\epsilon+o(1))NH^2].
```
In particular, with the complementary probability the differences isolate a simple copy of $`P`$ after removal of powers of $`T`$ and cyclotomic factors, or they exhibit a nontorsion irreducible factor of logarithmic measure at most $`(1/3+\epsilon)H^2`$. The bound concerns the prescribed three-word law. [Previous conditional bound and width hypotheses](which-factor-two-ordinary-binary-collisions-recover.md)

## A two-dimensional digit law

Project three independent fair signs orthogonally onto the plane $`x_0+x_1+x_2=0`$, identifying that plane isometrically with $`\mathbb R^2`$. The resulting random vector $`X`$ has mass $`1/4`$ at zero and mass $`1/8`$ at each of six directions of a regular hexagon, all at radius $`\sqrt{8/3}`$. Its covariance is the identity. With $`u`$ any unit vector in the plane, the elementary hexagon moments are
```math
 E|X|^2=2,\quad \mathop{\mathrm{Var}}(|X|^2)=4/3,\quad
 E[(u\cdot X)^4]=2,\quad E[|X|^2(u\cdot X)^2]=8/3 .
```
The projected joint endpoint is zero when all three original endpoints coincide. Passing between fair bits and signs changes all three by the same affine map.

Use the stable companion construction for $`F`$. Its real matrix $`A`$ satisfies $`F(A)=0`$, $`|\det A|=a=e^{-s}`$ and $`AA^t=I-\lambda vv^t`$, where $`\lambda=1-e^{-2s}`$ and $`v`$ is a unit vector. On two copies of the stable space use linear part $`A\otimes I_2`$ and independent increments $`hv\otimes X`$, with $`h=a\sqrt{\lambda}\,k`$ and $`k^2=1+2\lambda/3`$. For a standard Gaussian input, the output density divided by the input density has supremum $`a^{-2}\exp(\sup_z\Psi(\lambda,z))`$, where
```math
 \Psi(\lambda,z)=
  \log E\exp[-\lambda k^2|X|^2/2+z\cdot X]-|z|^2/(2k^2),
       \qquad z\in\mathbb R^2 .
```
This follows by taking the output in the two copies of the defect direction $`v`$ and canceling the other coordinates. After $`N`$ steps the Gaussian density ratio is at most the $`N`$th power of its one-step supremum by positivity. At the center of any component of the resulting Gaussian mixture the component density is its weight times $`a^{-2N}`$ times the maximum of the input Gaussian density. Thus the probability of any fixed projected word endpoint is at most $`\exp(N\sup_z\Psi(\lambda,z))`$. Having equal remainders implies the projected word endpoint vanishes, since $`F(A)=0`$. [Stable companion construction](../../solved-conjectures/research/lehmer-mahler-measure/binary-entropy-at-small-mahler-measure.md#stable-companion-and-entropy) · [Gaussian component argument](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Optimizing the Gaussian bound near zero

At $`\lambda=0`$ the moment-generating function is $`\prod_{i=0}^2\cosh(z_i)`$ in the original three plane coordinates. Its logarithm is strictly less than $`|z|^2/2`$ when $`z\ne0`$. Boundedness of $`X`$ makes $`\Psi`$ uniformly negative for sufficiently large $`|z|`$. On compact sets $`\Psi(\lambda,z)`$ converges uniformly to $`\Psi(0,z)`$, so every maximizing $`z`$ tends to zero.

Write $`r=|z|^2`$. By analyticity and the symmetry $`X\mapsto-X`$, Taylor expansion uniformly near zero gives
```math
 \Psi(\lambda,z)=-\lambda-\tfrac12\lambda^2
                  +\tfrac16\lambda r-\tfrac1{24}r^2
                  +O(\lambda^3+\lambda^2r+\lambda r^2+r^3).
```
Indeed the constant term comes from the first two cumulants of $`|X|^2`$. Under the radial tilt the directional variance is $`1-\lambda/3+O(\lambda^2)`$, since its derivative is $`-(8/3-2)/2`$. Its untilted fourth cumulant is $`2-3=-1`$, giving the $`r^2`$ coefficient. The tilted covariance is scalar by hexagonal symmetry. Subtracting the value at zero therefore gives $`\Psi(\lambda,z)-\Psi(\lambda,0)\le C\lambda r-r^2/48`$ for small $`r,\lambda`$. Here the constant-term error cancels. A maximizer has $`r=O(\lambda)`$, making the full error $`O(\lambda^3)`$. The displayed quadratic in $`r`$ has its maximum at $`r=2\lambda`$. Consequently
```math
 \sup_z\Psi(\lambda,z)
       =-\lambda-\lambda^2/3+O(\lambda^3)
       =-2s+\tfrac23s^2+O(s^3).
```

## Counting every extra factor in the gcd

For fixed $`s_0>0`$ there are $`\exp(O_{s_0}(N/\log N))`$ possible monic polynomials of degree at most $`N`$, logarithmic measure at most $`s_0`$, and no cyclotomic factors or powers of $`T`$. Indeed Dobrowolski gives every noncyclotomic unit factor of degree at most $`N`$ logarithmic measure $`\gg(\log(2N))^{-3}`$, so a polynomial with the stated bound on total measure has only $`O_{s_0}((\log(2N))^3)`$ occurrences. The number of ordered lists of their degrees costs $`O_{s_0}((\log(2N))^4)`$ in the logarithm. The bounded-measure irreducible catalogue costs $`O_{s_0}(j/\log(2j))`$ per degree-$`j`$ occurrence in the logarithm. The degrees below $`\sqrt N`$ cost $`O_{s_0}(\sqrt N(\log(2N))^3)`$ in total, and all larger degrees cost $`O_{s_0}(N/\log N)`$ because the sum of the degrees is at most $`N`$. [Counting bounded-measure irreducibles](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md) · [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

The triple-collision probability at $`P`$ is at least $`(2N+1)^{-2d}e^{-2(N-1)H}`$ by the endpoint-count bound. Dobrowolski at $`d\le\log N`$ gives $`N/\log N+d\log(2N)=o(NH^2)`$. Before conditioning, either zero difference costs at most $`2^{1-N}`$. For a gcd of logarithmic measure above the fixed cutoff $`s_0`$, reveal the first word and its nonzero difference with the second. The difference has uniformly $`\exp(o(N))`$ monic divisors with unit constant term. The last independent endpoint costs $`\exp[-NI(s_0)]`$ for any eligible divisor, with $`I(s_0)>0`$. [Endpoint and divisor bounds](the-largest-three-word-return-at-a-fixed-factor-degree.md#summing-over-all-common-factors)

For the remaining gcds strip off powers of $`T`$ and all cyclotomic factors. Their possible values lie in the preceding catalogue. If a stripped value has logarithmic measure $`s\ge H+(1/3+\epsilon)H^2`$, its unconditional triple probability is at most
```math
        \exp[-N(2H+2\epsilon H^2+O_\epsilon(H^3))].
```
Indeed the established bound is at least $`2s-2s^2/3-Cs^3`$ in the decay exponent for small $`s`$, and this polynomial increases throughout a sufficiently small fixed interval $`[0,s_0]`$. Union over the catalogue and division by the lower bound for collision at $`P`$ give the stated conditional probability. This improvement does not bound the frequency of a first low-measure irreducible factor uniformly in its degree.

## A prescribed first collision and one fresh independent pair

The two-word analogue uses the scalar projected sign $`Y=(\varepsilon_1-\varepsilon_0)/\sqrt2`$, with masses $`1/4,1/2,1/4`$ at $`-\sqrt2,0,\sqrt2`$. Its second and fourth moments are one and two. The same Gaussian proof with $`k^2=1+2\lambda/3`$ gives, for two independent binary words,
```math
 \Pr(F\mid U_1-U_0)\le \exp[-N(s-\tfrac13s^2+O(s^3))].
```
Indeed the scalar logarithmic ratio with the determinant removed is
```math
 -\lambda/2-5\lambda^2/24+\lambda r/12-r^2/24
       +O(\lambda^3+\lambda^2r+\lambda r^2+r^3),\qquad r=z^2.
```
Here $`\mathop{\mathrm{Var}}(Y^2)=1`$ and the directional fourth cumulant is $`-1`$. At zero tilt, $`\log E e^{zY}=2\log\cosh(z/\sqrt2)<z^2/2`$ for $`z\ne0`$, giving the same localization of the global maximum. The quadratic maximum is at $`r=\lambda`$ and its value is $`-\lambda/2-\lambda^2/6+O(\lambda^3)=-s+s^2/3+O(s^3)`$.

Fix any nonzero signed first difference $`D_1`$ at width $`N`$ divisible by $`P`$. Independently sample a fresh pair conditioned on $`P\mid D_2`$. The conditional probability that $`D_2=0`$ or that $`\log M(\gcd(D_1,D_2)/P)>(1/3+\epsilon)H^2`$ is at most $`\exp[-(\epsilon+o(1))NH^2]`$. For small-height divisors the preceding catalogue and the scalar rate give the numerator, and for high-height divisors the first-difference count and the endpoint upper bound apply. The conditioning probability is at least $`(2N+1)^{-d}e^{-(N-1)H}`$. The estimates are uniform in the first difference. This form permits a predetermined first witness.
