# A small endpoint increment of the prime theta series lifts with leading constant one

Let $`p`$ be an odd prime, $`n=\lceil\log_2 p\rceil`$, and $`x\in\mathbb F_p^\times`$ satisfy $`\varphi(\mathop{\mathrm{ord}}_p x)>n/2`$. Take independent integer digits $`D_i`$ with probabilities $`e^{-\pi k^2}/Z`$, where $`Z=\sum_{k\in\mathbb Z} e^{-\pi k^2}`$. For a multiplier $`z`$ in a prime field or an algebraic unit in characteristic zero, put

~~~math
 G_j(z)=\Pr\left(\sum_{i=0}^{j-1}D_i z^i=0\right),\qquad
 G_0(z)=1,\qquad a_j(z)=\ln\frac{G_{j-1}(z)}{G_j(z)}.
~~~

These are values at the fixed point $`\tau=i`$ of the ordinary relation-lattice theta series, normalized by $`Z^j`$. Write $`a=a_n(x)`$. There are absolute constants $`a_0,c,C>0`$ such that at every sufficiently large prime with $`a\le a_0`$, some monic irreducible nontorsion unit polynomial $`P`$ satisfies $`P(x)=0\bmod p`$. For a root $`\alpha`$ and $`H=\ln M(P)`$ it satisfies

~~~math
 H\le a+C\exp(-c/a),\qquad
 a_t(\alpha)\le a+C\exp(-c/a)\quad\text{for some }3n\lt t\le4n.       \tag{1}
~~~

For this same $`P`$, every reduction to a root $`y`$ modulo another prime satisfies $`a_j(y)\le a_t(\alpha)`$ for every $`j\ge t`$. In particular the bound recurs at the ordinary prime width $`\lceil\log_2\ell\rceil`$ on a positive lower proportion of primes $`\ell`$ in every sufficiently large dyad, even with $`\sqrt\ell<\mathop{\mathrm{ord}}_\ell y\le(\ell-1)/2`$. The proportion and the first such dyad can depend on $`P`$. A positive uniform lower bound on $`a_n(x)`$ remains open.

## Why increments decrease with width and reduction

Write $`q(h)`$ for the output probabilities of any fixed block of independent Gaussian digits, and $`f(h)=q(h)/q(0)`$. The Gaussian shift inequality and the arithmetic-geometric mean give

~~~math
 f(h+u)+f(h-u)\ge2f(h)f(u).
~~~

For attainable $`h,u`$, lift them to integer coefficient vectors and apply the lattice inequality to their shifts of the kernel. If the kernel has deficient rank, the perpendicular Gaussian factors satisfy the rotation identity with equality. An unattainable argument on the right makes the inequality immediate. Averaging in $`u`$ against symmetric independent noise shows that the shifted-to-centered ratio at $`h`$ can only increase on adding noise. Summing instead over $`u`$ in the kernel of an output quotient shows the same comparison on passing to that quotient, for each lift $`h`$. All the sums here are absolutely convergent. [Regev and Stephens-Davidowitz, Theorem 2.1](https://arxiv.org/pdf/1502.04796#page=4)

The ratio $`G_j/G_{j-1}`$ is the average of $`f(-D z^{j-1})`$ for the previous block. Translate that block and its proposed last site by one exponent, then add the independent initial digit. Multiplication by $`z`$ is injective on its native output group. The comparison just proved gives $`a_{j+1}\le a_j`$. Reduction at a root of $`P`$ is an additive quotient of $`\mathbb Z[\alpha]`$, so $`a_j(y)\le a_j(\alpha)`$ for each $`j`$. In all these groups $`0\le a_j\le\ln Z`$ by the centered Gaussian maximum and the zero digit. At the given prime $`a>0`$ because the normalized one-digit Fourier transform is strictly between zero and one at every nonzero frequency, and all previous Fourier factors are positive.

If $`Y_j`$ denotes the number of binary subset sums at the prime, then $`Y_j\ge 1/G_j`$: Jacobi's product bounds the normalized digit Fourier factor below by the fair binary collision factor, and Cauchy–Schwarz bounds the binary collision probability below by $`1/Y_j`$. Consequently $`\ln Y_j\ge-\ln G_j=\sum_{k=1}^j a_k\ge j a_j`$ by monotonicity. [Gaussian and binary collision comparison](the-covariance-of-the-ordinary-relation-lattice-at-an-imaginary-quadratic-point.md#the-covariance-and-the-scalar-return-probability)

## A small edge increment produces a polynomial at the original prime

Put $`v=1/(4\pi)`$, the digit variance at this height. For a word conditioned to return, write $`b_i=1-\mathop{\mathrm{Var}}(D_i\mid\mathrm{return})/v`$. The final-site bound at length $`j`$ is $`v b_j\le2a_j`$, and a site's deficit can only decrease when its word is enlarged. Under the dual probability tilted by the product of the normalized digit Fourier factors, the expected value of $`\sin^2(\pi \xi x^i/p)`$ is at most that site's deficit. These bounds apply to each finite word. [Covariance and single-site bounds](the-covariance-of-the-ordinary-relation-lattice-at-an-imaginary-quadratic-point.md#a-single-prescribed-site)

Extend the word to length $`N=n-1+4n`$. Each of the final $`4n`$ sites has deficit at most $`2a/v`$, by comparison with its initial prefix and monotonicity of the increments. Markov's inequality and $`\sin^2(\pi s)\ge4\|s\|_{\mathbb R/\mathbb Z}^2`$ put at least half the tilted mass in a ball of squared phase radius $`R^2=4na/v`$ on those final sites. Each tilted frequency weighs at most $`1/(pG_N)`$. Multiplication by $`x^{n-1}`$ permutes the frequencies. Thus the first $`4n`$ sites have at least $`B\ge pG_N/2`$ frequencies in that ball, with

~~~math
 \Delta=\ln(p/B)\le(n-1)\ln Z+4na+\ln2.
~~~

For a prefix length $`m\le4n`$, use the stable filtration of its index-$`p`$ relation lattice at log-slope $`w`$. Let $`d_0`$ be the low lattice determinant and $`k`$ the rank of the orthogonal high quotient. The Gaussian prefix estimate at $`U=5`$, $`g^2=10e\exp(2w)`$, $`K=(1-\exp[-1/(2e)])^{-1}`$ gives

~~~math
 \ln d_0+(w-\ln K)k\le\Delta+\pi g^2R^2+8n e^{-5}.
~~~

Choose $`\gamma=v/(1000\pi e)`$ and $`e^{2w}=\gamma/a`$. The radius cost is $`0.04n`$. Reducing $`a_0`$ gives $`w>3\ln2`$, and the displayed right side is strictly below $`\ln p`$ for large $`n`$, since $`\ln Z<0.084`$. At every prefix $`k=0`$ would give $`d_0=p`$, so all these high ranks are positive. [Prefix estimate](../2026-12-12/reading-a-small-degree-unit-from-the-number-of-large-binary-frequencies.md#a-direct-estimate-from-the-fourier-amplitudes)

Take the last consecutive pair of equal high ranks at $`t,t+1`$. The padding lemma gives $`4n-t\le k\le(\ln p)/w<n/3`$. At $`t`$ the low lattice consists of shifts of a primitive polynomial $`P_0`$ vanishing at $`x`$, of degree at most $`k`$. Its determinant is at least $`M(P_0)^{t-k}`$ and the high quotient determinant exceeds $`e^{wk}`$. Since $`w>2\ln p/(4n)`$, their product $`p`$ gives $`\ln M(P_0)<\ln p/(4n)`$. Choose an irreducible factor $`P`$ vanishing at $`x`$. This measure bound and $`x\ne0`$ force both its leading coefficient and constant term to have magnitude one. A cyclotomic marking factor would have degree at least $`\varphi(\mathop{\mathrm{ord}}_p x)>n/2`$. Change sign to make $`P`$ monic. [Last equal pair and determinant](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

Write $`\Gamma`$ for the high quotient at $`t`$ and $`\rho(\Gamma)=\sum_{z\in\Gamma}e^{-\pi\|z\|^2}`$. Inside each high fiber the shifted Gaussian mass on the low lattice is at most its centered mass, by Poisson summation. The low lattice is contained in the native return lattice at $`\alpha`$ because $`P\mid P_0`$. Conversely all native returns reduce to modular returns at every width. Consequently

~~~math
 G_t(x)\le G_t(\alpha)\rho(\Gamma),\qquad
 G_{n-1}(\alpha)\le G_{n-1}(x).
~~~

The scaled lattice $`e^{-w}\Gamma`$ is weakly stable, meaning every nonzero sublattice has determinant at least one. Its Gaussian estimate gives $`\rho(\Gamma)\le(1-\exp[-e^{2w}/(2e)])^{-k}`$. Summing the modular increments from $`n`$ through $`t`$ now gives

~~~math
 (t-n+1)a\ge\sum_{j=n}^{t} a_j(\alpha)-\ln\rho(\Gamma)
             \ge(t-n+1)a_t(\alpha)-\ln\rho(\Gamma).
~~~

Here $`t>3n`$ and $`k<n/3`$, so $`a_t(\alpha)\le a+C\exp[-\gamma/(2ea)]`$. [Weakly stable Gaussian estimate, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19)

## The coefficient of the height in the estimate

The native last-site deficit at width $`t`$ is at least $`1-M(P)^{-2}`$. Indeed the covariance on the native return lattice is bounded by $`vI`$ by the shifted-covariance inequality, and is supported on its real span. For any vector in this span the corresponding real polynomial $`R`$ is divisible by $`P`$. Jensen's inequality and Parseval give $`\|R\|_2\ge M(R)\ge M(P)|R_{t-1}|`$, where $`R_{t-1}`$ is the last coefficient. Hence the squared projection of the last coordinate direction onto the span is at most $`M(P)^{-2}`$. Together with $`vb_t\le2a_t(\alpha)`$ this first gives $`H=O(a)`$.

To obtain the leading constant in (1), let $`s=\lim_j a_j(\alpha)=\lim_j-j^{-1}\ln G_j(\alpha)`$ by monotonicity and averaging. Put $`q=e^{-\pi}`$ and $`\lambda=4q/(1+q)^2`$. Jacobi's product bounds the normalized digit Fourier transform at phase $`u`$ above by $`1-\lambda\sin^2(\pi u)\le\exp[-(\lambda/2)(1-\cos(2\pi u))]`$. Multiplying along the word and integrating over the native dual torus therefore gives $`-s\le\Psi_\alpha(\lambda/2)`$ in the notation of the native pressure estimate. That estimate gives absolute $`C_0`$ and $`A(H)\ge2\ln2`$ throughout $`0<H\le\ln2`$ such that

~~~math
 s\ge H\left(1-C_0\exp[-A(H)\lambda/(2H)]\right).
~~~

Since $`s\le a_t(\alpha)`$ and $`H=O(a)`$, substitution yields (1), with absolute constants. [Native pressure estimate (6) and proof](../../research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#a-relative-error-bound-independent-of-the-degree)

## Which later primes inherit the bound

Fix this polynomial and take $`a_0`$ small enough that $`H<\ln(7/6)`$. Put $`K=\mathbb Q(\alpha)`$ and $`E=K(\sqrt\alpha)`$. Outside finitely many primes, each degree-one prime ideal of $`E`$ gives a square root of the reduction $`y`$ of $`\alpha`$, hence $`\mathop{\mathrm{ord}}_\ell y\le(\ell-1)/2`$. The degree-one prime ideals in $`(X,2X]`$ have total log weight $`X+o_E(X)`$. Those of order at most $`\sqrt\ell`$ cost at most $`(2H+o_E(1))X`$ by charging each at its exact order $`j\le\sqrt{2X}`$ to $`|\mathop{\mathrm{Res}}(P,T^j-1)|\le2^{\deg P}e^{jH}`$, with at most $`[E:K]\le2`$ lifts per marked root. Distinct roots of the same order at the same prime contribute with multiplicity in that resultant. Since $`2H<1`$, dividing by the fixed maximum number $`[E:\mathbb Q]`$ of degree-one primes per rational prime gives the asserted positive lower dyadic proportion. At sufficiently large $`\ell`$ the ordinary width exceeds $`t`$, so quotient and width monotonicity finish the argument. [Prime ideal and exact-order count](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md#putting-roots-in-the-order-interval)

## The degree and the ordinary binary counts at a prescribed later width

The polynomial in (1) satisfies $`d=\deg P\ll na`$. Consequently, for every $`0<\epsilon\le1`$ and every integer

~~~math
 m\ge C_1\epsilon^{-1}n\ln(2n/\epsilon),\qquad X=2^{m-1},\qquad B=(d+1)\ln(2m),
~~~

there are at least $`X\exp(-C_2B)`$ rational primes $`X<\ell\le2X`$ admitting a square $`y\in\mathbb F_\ell^\times`$ with $`P(y)=0`$ and

~~~math
 \sqrt{\ell}\exp(-C_2 B)<\mathop{\mathrm{ord}}_\ell y\le(\ell-1)/2,
 \qquad \frac{\ln Y_m(y)}m\le (1+\epsilon)a+C_3e^{-c/a}.                 \tag{2}
~~~

Here $`Y_m`$ counts ordinary binary subset sums. Each such root gives exactly the same partition of the $`2^m`$ words by equal sums as $`\alpha`$. All constants are absolute, for the same hypotheses on the original prime and a sufficiently small absolute $`a_0`$. The proof permits $`C_1`$ large enough that $`C_2 B\le (\ln X)/8`$ throughout.

For the degree estimate, let $`W_s`$ be the orthogonal complement in $`\mathbb R^s`$ of the span of the coefficient vectors of multiples of $`P`$ of degree less than $`s`$. For $`s\ge d`$ the shifts of the monic $`P`$ give $`\dim W_s=d`$. The centered native return covariance is supported on $`W_s^\perp`$ and dominated by $`v I`$, so each diagonal of the orthogonal projection onto $`W_s`$ is at most the Gaussian variance deficit at that site. At length $`t`$ in (1), both endpoint deficits are at most $`2a_t(\alpha)/v`$. Indeed the single-site tilt proof uses the logarithm of the return ratio on deleting that site. Deleting either endpoint leaves return probability $`G_{t-1}(\alpha)`$, since the sum on the suffix is $`\alpha`$ times a length-$`t-1`$ sum. This argument also applies to nonreciprocal units. Each site of a $`2t`$ word is an endpoint of a length-$`t`$ subword. Extending its relation space by zeros embeds it in the longer relation space, so the corresponding diagonal of the complementary projection can only decrease. Taking the trace gives

~~~math
 d\le 2t\,\frac{2a_t(\alpha)}v\le\frac{16n}{v}(a+C e^{-c/a})\ll na .
~~~

The doubled interval is also used for the endpoint collision ratio of fair bits. [Earlier projection trace for binary collisions](../2026-12-09/a-single-terminal-collision-ratio-at-each-prime.md) · [Single-site Gaussian tilt bound](the-covariance-of-the-ordinary-relation-lattice-at-an-imaginary-quadratic-point.md#a-single-prescribed-site)

For any reducing root $`y`$ in the dyad, a signed difference $`F`$ of two words of length $`m`$ with $`F(\alpha)\ne0`$ satisfies

~~~math
 1\le |N_{K/\mathbb Q}F(\alpha)|\le m^d e^{(m-1)H}\lt X .
~~~

The last inequality uses $`H<\ln(7/6)`$ and $`d\ln(2m)\ll m/C`$ with an arbitrarily large fixed $`C`$ on increasing $`C_1`$, since $`d\le n`$. If it vanished at $`y`$, its nonzero norm would be divisible by $`\ell`$. Every native equality reduces to an equality at $`y`$. The power-basis zonotope bound gives $`\ln Y_m(\alpha)\le mH+2d\ln(2m)`$. Indeed its volume is at most the square root of $`\binom md`$ times the Gram determinant to the power $`1/2`$, and translating the unit cube to each distinct sum enlarges this volume by at most $`2^d`$. Hadamard in the conjugate coordinates bounds the Gram factor by $`m^{d/2}e^{(m-1)H}`$. With $`d\ll na`$ and $`n\ln(2m)/m\le c_1\epsilon`$ for arbitrarily small fixed $`c_1`$ on increasing $`C_1`$, (1) gives the second bound in (2). [Zonotope and discriminant bound](discriminants-and-the-length-of-a-score-prefix-certified-by-ordinary-subset-sums.md#volume-in-the-integral-power-basis)

It remains to count available roots at this specific width. The field $`E=\mathbb Q(\sqrt\alpha)`$ has degree $`u\le2d`$ and absolute discriminant $`D_E\le (2d)^{2d}e^{4dH}`$. Indeed the minimal polynomial of $`\sqrt\alpha`$ divides the monic $`P(T^2)`$, whose measure is $`e^H`$. The Vandermonde bound on the polynomial discriminant gives the asserted field bound. Apply the uniform prime ideal theorem of Thorner and Zaman to the trivial extension $`E/E`$. The relative error in their Theorem 1.1 is arbitrarily small at $`X`$ and $`2X`$ on taking $`C_1`$ sufficiently large, since $`\ln X\gg d\ln(2d)`$. In the presence of an exceptional zero $`\beta`$, the dyadic main term is

~~~math
 \int_X^{2X}\frac{1-t^{\beta-1}}{\ln t}\,dt
 \gg \frac X{\ln X}\min\{1,(1-\beta)\ln X\}.
~~~

This increment dominates an absolute positive fraction of the cumulative main term at $`2X`$, by bounding $`\mathop{\mathrm{Li}}(2X)-\mathop{\mathrm{Li}}((2X)^\beta)`$ by $`(2X-(2X)^\beta)/(\beta\ln(2X))`$. Their bound (1-4) gives $`(1-\beta)^{-1}\ll u^u\ln D_E+D_E^{1/u}`$. Without an exceptional zero the integrand is $`1/\ln t`$. In either case there are at least $`X\exp(-C_4 B)`$ prime ideals in the dyad, for an absolute $`C_4`$. [Thorner and Zaman, Theorem 1.1 and equation (1-4)](https://doi.org/10.2140/ant.2019.13.1039)

At most $`O(u\sqrt X)`$ of these ideals have residue degree greater than one. Set $`J=\sqrt{2X}\exp(-C_5B)`$. By the exact-order norm count above, the number of degree-one ideals for which $`\alpha`$ has order at most $`J`$ is at most $`2\sum_{j\le J}(d\ln2+jH)/\ln X`$. Choosing $`C_5>C_4+2`$, then $`C_1`$ large, makes both discarded counts together less than half the lower bound. Every remaining prime ideal gives a square root of $`y`$ and order greater than $`J`$. At most $`u`$ ideals lie above one rational prime. Absorbing this factor into $`C_2`$ proves (2).
