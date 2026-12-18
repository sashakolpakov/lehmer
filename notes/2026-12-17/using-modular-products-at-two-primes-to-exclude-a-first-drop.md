# Using modular products at two primes to exclude a first drop

Let $`P`$ be the monic minimal polynomial of a nontorsion algebraic unit of degree $`d`$, with roots $`\alpha_i`$ and measure $`M=\prod_i\max(1,|\alpha_i|)`$. The score at width $`n`$ is $`2^d\|P^{[n]}\|_1`$, where $`P^{[n]}`$ raises the roots to the $`n`$th power with multiplicity. A first drop is the first width among $`64,128,256,\ldots`$ where the minimum score falls strictly below that of the degree-ten Lehmer polynomial $`P_0`$. Such a drop exists precisely when some unit has smaller measure than $`P_0`$. [Arithmetic comparison and persistence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

## An exclusion using partial information at two primes

Suppose some $`1\le e\le d`$ satisfies

~~~math
 r=\deg\gcd(P\bmod 2,T^e-1)\ge d/4,\qquad
 s=\deg\gcd(P\bmod 3,T^{2e}-1)\ge5d/8.
~~~

Degrees include multiplicities. Then

~~~math
 M\ge \left(\frac{2\cdot3^{5/4}+\sqrt2}{4}\right)^{1/4}>6/5.
~~~

This excludes the entire class as first-drop winners, since $`M(P_0)<1.1763`$. The factors outside these two gcds are unrestricted. The estimate specializes the two-sign resultant inequality. [Two-sign inequality and partial residue periods](../2026-12-16/partial-residue-periods-that-preserve-the-first-drop-modular-unit.md)

For the proof put $`A=|\mathrm{Res}(P,T^{2e}-1)|`$ and $`B=|\mathrm{Res}(P,T^{2e}+1)|`$. For integral $`D`$ the nullity of multiplication by $`D`$ on $`\mathbb F_\ell[T]/(\bar P)`$ equals $`\deg\gcd(\bar P,\bar D)`$. Smith normal form therefore gives at least this many factors of $`\ell`$ in its nonzero integral determinant $`\mathrm{Res}(P,D)`$. Apply this separately to $`T^e-1`$ and $`T^e+1`$ at two, and to their product at three. This gives $`2^{2r}3^s\mid A`$. Also $`2^r\mid B`$ because $`T^{2e}+1=(T^e-1)^2`$ in characteristic two. For $`z_i=\alpha_i^{2e}`$, Hölder and $`|1-z|^2+|1+z|^2=2(1+|z|^2)`$ now give

~~~math
 2^{4r/d}3^{2s/d}+2^{2r/d}
 \le A^{2/d}+B^{2/d}\le4M^{4e/d}.
~~~

The claimed power bound follows since $`e\le d`$. For the rational comparison use $`3^{1/4}>5/4`$ and $`\sqrt2>7/5`$, giving $`(2\cdot3^{5/4}+\sqrt2)/4>89/40>(6/5)^4`$.

## Fourier data at several root orders

Put $`R_m=|\mathrm{Res}(P,T^m-1)|`$. For every prime $`\ell`$, the earlier construction gives a meromorphic modular form of weight $`12d`$ whose Euler exponents are $`24w_\ell(m)`$ after its leading monomial is removed, with

~~~math
 w_\ell(m)=v_\ell(R_m)-\mathbf1_{\ell\mid m}v_\ell(R_{m/\ell}).
~~~

The second term is zero when $`\ell\nmid m`$. Reading successive Euler factors from its Fourier expansion and summing along descending powers of $`\ell`$ recovers every $`v_\ell(R_m)`$. In particular the two forms at two and three give their full prime parts in $`A=R_{2e}`$ and $`B=R_{4e}/R_{2e}`$ before the minimum over polynomials is taken. [Construction from cyclic resultants](../2026-12-16/the-exact-modular-level-of-the-prime-parts-of-cyclic-resultants.md)

There is a simultaneous bound at every order $`h\ge2`$. Choose any finite set of primes $`S`$, any $`e\ge1`$ and an integer $`1\le k<h`$. Let $`C_t`$ be the part of $`|\mathrm{Res}(P,\Phi_t(T^e))|`$ supported at $`S`$, where $`\Phi_t`$ is the cyclotomic polynomial of order $`t`$. Then

~~~math
 \sum_{t\mid h}\varphi(t)\, C_t^{2k/(d\varphi(t))}
 \le h\binom{2k}{k}M^{2ke/d}.
~~~

The modular forms at $`S`$ determine the left side by factoring $`T^{ej}-1=\prod_{t\mid j}\Phi_t(T^e)`$. To prove the bound, apply Hölder to $`\sum_{\zeta^h=1}\prod_i|\zeta-\alpha_i^e|^{2k/d}`$. For each single root $`z=\alpha_i^e`$ the corresponding sum is

~~~math
 \sum_{\zeta^h=1}|\zeta-z|^{2k}
 =h\sum_{j=0}^k\binom{k}{j}^2 |z|^{2j}
 \le h\binom{2k}{k}\max(1,|z|)^{2k}.
~~~

The equality is Fourier orthogonality, since $`k<h`$ leaves only equal powers under averaging. Within the terms of exact order $`t`$, the arithmetic mean is at least the geometric mean. Their product is the absolute cyclotomic resultant raised to $`2k/d`$. Replacing it by its part at $`S`$ proves the assertion. The case $`k=1`$ at prime order is the earlier root-of-unity inequality. [Prime-order case](../2026-12-14/two-cyclic-resultants-bound-the-real-salem-pair.md#the-finite-gcd-test-at-any-auxiliary-prime)

For the unrestricted score minimum $`G_n`$, let $`a_m`$ be the parity of $`G_{4096m}/1024`$. The product $`U(z)=q^{-30}\prod_{m\ge1}(1-q^m)^{24a_m}`$, with $`q=e^{2\pi iz}`$, equals $`\Delta(z)/\Delta(31z)`$ if the benchmark survives. Any drop makes its Euler product finite. Thus $`\lim_{y\downarrow0}-y\ln U(iy)`$ equals $`60\pi/31`$ in the first case and zero in the second. An independent positive lower bound along any sequence tending to that cusp would prove benchmark optimality. The local inequalities above exclude candidates meeting their hypotheses. Whether they cover every challenger remains open. [Proof of the two cusp limits](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#one-point-and-an-asymptotic-test-allowing-an-error) · [Eta transformation](https://dlmf.nist.gov/23.18#E5)

There is a uniform estimate away from the cusp. If all allowed indices below $`L`$ survive and $`U_0=\Delta(z)/\Delta(31z)`$, then for real $`0<q=e^{-2\pi y}<1`$,

~~~math
 0\le\ln\frac{U(iy)}{U_0(iy)}
 \le\frac{24q^L}{(1-q)(1-q^L)} .
~~~

Indeed, a missing allowed index $`m`$ contributes $`-24\ln(1-q^m)`$, bounded by $`24q^m/(1-q^L)`$ for $`m\ge L`$. A late truncation therefore gives exponentially small error at each fixed height. Its cusp limit is still exactly zero.
