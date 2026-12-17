# The benchmark score on the divisors of almost every odd integer

For a nontorsion algebraic unit with minimal polynomial $`P`$, let $`P^{[m]}`$ have the $`m`$th powers of its roots, counted with multiplicity. Define the minimum log score $`g_m=\min_P\ln(2^{\deg P}\|P^{[m]}\|_1)`$ using the sum of absolute coefficients, and put $`u_m=2g_m-g_{2m}`$. For odd $`n`$ the normalized coefficient of its Lambert series is

~~~math
 A(n)=\frac1{\tau(n)}\sum_{d\mid n}u_d,
 \qquad F(q)=\sum_{m\ge1}u_m\frac{q^m}{1-q^{2m}},
 \qquad A(n)=\frac{[q^n]F}{\tau(n)},
~~~

where $`\tau(n)`$ counts divisors. Write $`A_0,F_0`$ for the same constructions using the degree-ten Lehmer polynomial alone. A first drop means that some nontorsion unit has smaller Mahler measure than this polynomial.

**Theorem.** On a set of relative natural density one among the odd integers, $`A_0(n)\to C_0`$, where $`11\ln2\le C_0<16\ln2`$ is the benchmark torus mean. On this set, after restricting further to relative density one if necessary, a first drop implies

~~~math
 \liminf_{n\to\infty}\big(A(n)-A_0(n)\big)\ge56\ln2-C_0>40\ln2.
~~~

If the benchmark is optimal, the difference tends to zero there. If the infimum is unattained, the difference tends to infinity there. Thus a bound $`A(n)-A_0(n)\le40\ln2`$ on a set of odd integers of positive upper density would exclude a first drop. This upper estimate for the actual minima remains open.

## The Eisenstein series giving the normalization

Write $`n=2^vw`$ with $`w`$ odd, and put $`b_n=[q^n]F`$. Expanding the denominator gives $`b_n=\sum_{d\mid w}u_{2^v d}`$. Replacing all weights by one gives $`c_n=\tau(w)`$ at **every** index. These are precisely the positive Fourier coefficients, in the Bessel basis $`\sqrt y K_0(2\pi n y)e^{2\pi i n x}`$, of the weight-zero level-two Eisenstein eigenfunction proportional to

~~~math
 \mathcal E^*(z,1/2)-2^{-1/2}\mathcal E^*(2z,1/2).
~~~

Here $`\mathcal E^*`$ is the completed level-one Eisenstein series, and the first positive coefficient fixes the common normalization. Its positive coefficients at the central parameter are proportional to $`\tau(n)`$. The dilation contributes $`\tau(n/2)`$ at even indices after the factor $`2^{-1/2}`$ cancels the change in $`\sqrt y`$. Their difference is $`\tau(w)`$. The holomorphic generating function uses the same coefficients with radial kernel $`e^{-2\pi n y}`$. [Real analytic Eisenstein Fourier expansion, Appendix A.3](https://nilsmatthes.github.io/MF_ETH.pdf#page=28)

Let $`b_n^0=[q^n]F_0`$. The comparison with this Eisenstein coefficient extends to all positive indices. On a set of natural density one, $`b_n^0/c_n\to C_0`$. On such a set, the ratio $`(b_n-b_n^0)/c_n`$ tends to zero if the benchmark persists and has lower limit at least $`56\ln2-C_0`$ after a drop. For each fixed $`v`$ the divisor argument below applies to $`2^v\theta`$, which still generates the connected benchmark torus. The finitely many small divisors contribute $`O(1/\tau(w))`$. These give convergence in density on each fixed valuation class. The union of the classes $`v\ge V`$ has density $`2^{-V}`$, proving the assertions on all integers. In particular an upper bound of $`40\ln2\,c_n`$ for $`b_n-b_n^0`$ on any positive-upper-density set of indices would settle the first-drop question.

## Applying uniform distribution on divisors

Dupain, Hall and Tenenbaum prove that, for every fixed irrational $`\alpha`$, the discrepancy of $`\{d\alpha\bmod 1:d\mid n\}`$, counted with one atom per divisor and normalized by $`\tau(n)`$, tends to zero along a set of integers of natural density one. In particular the normalized exponential sum tends to zero in natural density. Convergence in density means that each fixed positive error tolerance has an exceptional set of density zero. A diagonal choice of tolerances gives an ordinary limit on a density-one set. [Dupain, Hall and Tenenbaum, §1 and Theorem 1 of §2](https://tenenb.perso.math.cnrs.fr/PPP/Eq-div1.pdf#page=2)

For the benchmark write its four neutral-pair arguments as $`\theta\in(\mathbb R/\mathbb Z)^4`$. Its defect satisfies $`u_m^0=V_0(m\theta)+O(\rho^m)`$ for a continuous function with Haar integral $`C_0`$ and a fixed $`0<\rho<1`$. Multiplicative independence modulo torsion means that $`k\cdot\theta`$ is irrational for every nonzero integer vector $`k`$. Apply the divisor theorem to the finitely many characters in a uniform trigonometric approximation to $`V_0`$. Their divisor averages converge in density to their Haar integrals. The total exponential error over any divisor set is bounded, and $`\tau(n)\to\infty`$ in density, as follows also from the prime count below. Restricting to odd integers preserves relative density one. [Benchmark phases and torus mean](a-real-cusp-value-of-the-hecke-difference-at-the-first-drop.md#the-degree-ten-value)

After a first drop the root-squaring inequality and the low-degree census give $`u_m\ge56\ln2`$ for every sufficiently large $`m`$. Finitely many exceptional divisors cost $`O(1/\tau(n))`$ in the average. When the infimum is unattained, $`u_m\to\infty`$, so every fixed lower bound works by the same argument. When the benchmark is optimal, $`u_m=u_m^0`$ at all sufficiently large widths. These facts prove the theorem. A set of relative density one among odd integers can omit every odd primorial, so the theorem provides a separate test from the single primorial sequence. [Score bounds and the primorial test](testing-the-first-drop-against-one-level-two-eisenstein-series.md)

## The component means for an attained infimum

Suppose a unit attains the infimum. The finite family of eventual minimizers gives $`u_m=V(v^m)+O(\rho^m)`$ for a continuous function on the compact group $`H=\overline{\langle v\rangle}`$ in a finite-dimensional torus. Its component group is cyclic of order $`L`$. Write $`\nu_b`$ for the probability Haar mean of $`V`$ on $`v^bH^0`$, indexed modulo $`L`$. For odd $`n`$ put $`s=\prod_{p\mid L}p^{v_p(n)}`$. Then on a relative density-one set of odd integers,

~~~math
 A(n)-\frac{1}{\tau(s)\varphi(L)}
       \sum_{a\mid s}\ \sum_{b\in(\mathbb Z/L\mathbb Z)^\times}\nu_{ab}
 \longrightarrow 0.
~~~

The convention at $`L=1`$ gives the single mean. Along a relative density-one set among $`\gcd(n,2L)=1`$ the expression subtracted is the constant mean over the invertible residue classes. [Compact group of the attaining family](when-the-unrestricted-scores-admit-a-periodic-divisor-correction.md#component-means-for-the-actual-winners)

Indeed, subtract from $`V`$ its mean on each component. A character surviving this subtraction has infinite order on $`v`$, since otherwise it has finite image on $`H`$ and is trivial on $`H^0`$. Projecting a finite character approximation by the same subtraction preserves uniform approximation. The divisor theorem kills each surviving character in density. It remains to average the periodic sequence $`\nu_d`$ over $`d\mid n`$.

Write $`n=st`$, so that $`\gcd(t,L)=\gcd(s,t)=1`$. The divisors of $`t`$ become equidistributed in the unit group modulo $`L`$ in natural density as $`n`$ varies. For a nontrivial character $`\chi`$ of that group, each prime $`\ell`$ dividing $`t`$ exactly once with $`\chi(\ell)\ne1`$ contributes a factor $`(1+\chi(\ell))/2`$ to the normalized divisor character sum. Its modulus is bounded by a constant less than one depending on $`\chi`$. Every other local factor has modulus at most one. The eligible primes have divergent reciprocal sum. For a fixed finite set of them the indicators $`\ell\parallel n`$ are independent in natural density by the Chinese remainder theorem, with means $`1/\ell-1/\ell^2`$. The sum of their variances is at most their total mean. Taking increasing finite sets and applying Chebyshev's inequality shows that the number of such factors tends to infinity in density. The same argument with all odd primes proves $`\tau(n)\to\infty`$ in density. Finite character orthogonality now gives the asserted unit-group distribution. Averaging $`\nu_{ab}`$ over $`a\mid s`$ introduces no uniformity issue since only its residue modulo $`L`$ matters. [Reciprocal primes in reduced residue classes, equation 27.11.9](https://dlmf.nist.gov/27.11.E9)

## Allowing a fit by a fixed cusp space

Fix $`N`$ and $`S=S_2(\Gamma_0(N))`$ of trivial character. There exist an odd prime $`p\nmid N`$ and a finite $`J`$, depending only on $`N`$, such that the following holds on a relative density-one set of $`Q`$ coprime to $`2p`$. After a first drop,

~~~math
 \liminf_{Q\to\infty}\ \inf_{f\in S}\ \max_{0\le j\le J}
 \frac{\Re\big([q^{p^jQ}](F-F_0-f)\big)}{\tau(p^jQ)}
 \ge 56\ln2-C_0.
~~~

The form may vary with $`Q`$. Each fixed dilation $`Q\mapsto p^jQ`$ pulls a density-zero exceptional set back to a density-zero set. Intersect the finitely many resulting good sets. For every $`f\in S`$ the positive Hecke coefficient identity gives at least one of these indices with nonpositive real cusp coefficient, yielding the bound uniformly in $`f`$. On the benchmark branch the same minimax expression tends to zero, by using the zero form for the upper bound and the Hecke identity for the lower bound. [Positive Hecke identity for the entire fixed space](testing-the-first-drop-against-one-level-two-eisenstein-series.md#a-sparse-coefficient-test)
