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
