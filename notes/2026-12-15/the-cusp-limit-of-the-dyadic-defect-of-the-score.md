# The cusp limit of the dyadic defect of the Graeffe score

For a monic irreducible integer unit polynomial $`P`$ with nontorsion roots, let $`P^{[n]}`$ raise the roots to the power $`n`$, with multiplicities. Write $`L`$ for the sum of the absolute values of the coefficients and $`M`$ for Mahler measure. Define

~~~math
G_n=\min_P 2^{\deg P}L(P^{[n]}),\qquad
h=\inf_P\log M(P),\qquad
b_n=\log(G_n^2/G_{2n}).
~~~

The operator $`2I-U_2`$, with $`U_2(\sum a_nq^n)=\sum a_{2n}q^n`$, takes the series of log scores to $`\sum b_nq^n`$. It removes any linear term $`hn`$ from the coefficients. The following two cusp limits exist, agree, and belong to $`(0,+\infty]`$.

~~~math
C=\lim_{t\downarrow0} t\sum_{n\ge1}b_n e^{-nt}
 =\lim_{t\downarrow0}\frac{t}{\log(1/t)}
   \sum_{n\ge1}\frac{b_n}{e^{nt}-1}.
~~~

* The infimum $`h`$ is attained if and only if $`C`$ is finite. In that case the smallest attaining degree $`D`$ satisfies $`C/(3\log2)\le D\le C/\log2`$.
* If the degree-ten benchmark attains $`h`$, then $`11\log2\le C<16\log2`$. If a smaller measure exists, then $`C\ge56\log2`$, including the possibility $`C=+\infty`$.

Thus a bound on the lower limit along even one sequence $`t\downarrow0`$, strictly below $`56\log2`$, would exclude every first dyadic drop below the benchmark. The distinction uses the magnitudes of the unrestricted scores. An upper bound of this strength remains open. [Equivalence with the first dyadic drop](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

## Existence of the limit and the degree of attainment

Let $`d_n`$ be the least minimizing degree at width $`n`$. For a monic polynomial $`F`$ one has $`L(F^{[2]})\le L(F)^2`$ by multiplying $`F(X)F(-X)`$. Testing the width-$`n`$ winner at $`2n`$ gives $`b_n\ge d_n\log2`$. Also $`M(P)^n\le L(P^{[n]})\le2^{\deg P}M(P)^n`$. By testing any fixed competitor, $`\log G_n/n\to h`$. If $`d_n`$ is bounded on an unbounded sequence, the winning polynomials on that sequence have bounded degree and bounded measure. Their integer coefficients lie in a finite box, and one repeated winner must attain $`h`$. Consequently nonattainment gives $`b_n\to+\infty`$. [Degree bounds and the doubling inequality](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#the-change-between-two-consecutive-graeffe-transforms)

Suppose $`P_*`$ attains $`h`$ in degree $`D`$, the least possible. Testing it gives $`\log G_n\le nh+2D\log2`$. A winning polynomial has degree at most $`2D`$ by the lower measure bound and has log measure at most $`h+2D\log2/n`$. There are only finitely many possible winners, again by the coefficient bound. Every one with log measure strictly above $`h`$ eventually leaves the minimum. Let $`\mathcal P`$ be the finite family of attaining polynomials among these candidates, including $`P_*`$.

For each $`P\in\mathcal P`$, collect its unit-circle roots in a vector. Concatenate these vectors into $`u`$, and take normalized Haar measure on the compact group $`K=\overline{\{u^n:n\in\mathbb Z\}}`$ inside the product of unit circles. Write $`v_P`$ for the coordinates belonging to $`P`$ and set

~~~math
g(v)=\min_{P\in\mathcal P}
 \left(\deg P\log2+\log L\left(\prod_{j}(X-v_{P,j})\right)\right).
~~~

This is continuous, including when a product is empty. In $`M(P)^{-n}P^{[n]}`$, an inside-root factor tends to $`X`$, and an outside-root factor after division by its modulus to the power $`n`$ differs from a scalar of modulus one by an exponentially small coefficient. Multiplication by a monomial with a scalar of modulus one preserves $`L`$. The triangle inequality and finiteness therefore give $`\log G_n=nh+g(u^n)+o(1)`$. The powers $`u^n`$ are equidistributed on $`K`$ by the geometric-sum formula for characters and uniform approximation. Consequently $`b_n`$ has Cesàro mean

~~~math
C=\int_K \big(2g(v)-g(v^2)\big)\,dv.
~~~

The expression includes every component of $`K`$. Eventually every minimizing degree is at least $`D`$, so $`b_n\ge D\log2`$. The bounds $`\log G_n\le nh+2D\log2`$ and $`\log G_{2n}\ge 2nh+D\log2`$ also give $`b_n\le3D\log2`$ eventually. These inequalities give the stated degree estimate.

For a bounded sequence with Cesàro mean $`C`$, Abel summation gives the first displayed limit. For the second, putting $`X=1/t`$ gives

~~~math
t\sum_{n\ge1}\frac{b_n}{e^{nt}-1}
=\sum_{n\le X}\frac{b_n}{n}+O(1).
~~~

Indeed $`t/(e^{nt}-1)=1/n+O(t)`$ for $`n\le X`$, and the remaining exponential tail contributes $`O(1)`$ for bounded $`b_n`$. Partial summation gives $`\sum_{n\le X}b_n/n=C\log X+o(\log X)`$. In the nonattainment case, compare the positive coefficients with any constant lower bound on a sufficiently late tail. Each normalized kernel gives asymptotic mass one to that tail, proving divergence of both limits.

## Separation at the degree-ten benchmark

Let $`P_0=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1`$ and $`\tau=M(P_0)`$. If $`h=\log\tau`$, the established ordinary-width comparison gives $`G_n=2^{10}L(P_0^{[n]})`$ for every $`n\ge4096`$. The roots are $`\tau^{\pm1}`$ and four unit-circle pairs $`e^{\pm i\theta_j}`$. The four selected roots are multiplicatively independent modulo torsion. Indeed a splitting-field automorphism sending any selected root to $`\tau`$ sends all other selected roots to the unit circle. Applying absolute values to a torsion relation makes that root's exponent zero. [Ordinary-width comparison](a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves) · [Benchmark roots and their torus](infinitely-many-radial-singularities-of-the-benchmark-graeffe-series.md#the-leading-coefficient-norm-as-a-function-on-a-torus)

With normalized Haar measure on $`\mathbb T^4`$ in angle coordinates, put $`Q_v(X)=\prod_{j=1}^4 (X^2-2\cos(v_j)X+1)`$. Doubling preserves Haar measure on this torus, giving

~~~math
C=10\log2+\int_{\mathbb T^4}\log L(Q_v)\,dv.
~~~

The leading and constant coefficients give $`L(Q_v)\ge2`$. For an upper bound, Cauchy–Schwarz on the nine coefficients and Parseval give

~~~math
\int L(Q_v)^2\,dv
\le 9\int_0^{2\pi}(4\cos^2\psi+2)^4\frac{d\psi}{2\pi}
=9\cdot454<64^2.
~~~

Here the expected square modulus of one factor at $`e^{i\psi}`$ is $`4\cos^2\psi+2`$ and the four factors are independent. The integral of $`(4+2\cos(2\psi))^4`$ equals $`256+192+6=454`$. Jensen's inequality now gives $`\int\log L(Q_v)<6\log2`$.

If instead $`h<\log\tau`$, a fixed polynomial of smaller measure eventually beats the benchmark at every integer width. At every sufficiently large such width the ordinary degree-below-20 comparison and the half-degree winner inequality force the winning measures below $`\tau`$. The low-degree minima and the nonreciprocal bound exclude all winning degrees through 55. Thus $`b_n\ge d_n\log2\ge56\log2`$ throughout the tail. [Degree and measure comparison](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#every-winner-improves-on-all-units-through-half-its-degree) · [Mossinghoff, Rhin and Wu](https://www.tandfonline.com/doi/abs/10.1080/10586458.2008.10128872) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)
