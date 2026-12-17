# A Mahler measure bound from congruences of the Euler product to modular products

Let $`P`$ be the minimal polynomial of a nontorsion algebraic unit, $`d=\deg P`$ and $`H=\ln M(P)`$. Assume distinct conjugates have no root of unity as their quotient. This holds for every winning polynomial in the powered coefficient score. At a prime $`\ell`$ choose the prime-to-$`\ell`$ root-of-unity lift $`\omega`$ of each residual root, retaining multiplicities. Write $`C_\ell(T)=\prod_\omega(T-\omega)`$. This has coefficients in $`\mathbb Z_\ell`$ by Frobenius invariance. Let $`s_\ell`$ be the largest integer such that $`P\equiv C_\ell\bmod\ell^{s_\ell}`$. It is finite and at least one. [Power stability of winners](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#every-winner-improves-on-all-units-through-half-its-degree)

For each occupied residual order $`t`$, let $`d_{\ell,t}`$ be its total multiplicity. Let $`e_{\ell,t}`$ be the index in $`(\mathbb Z/t)^\times`$ of the subgroup preserving the multiplicity at every primitive $`t`$th root, including multiplicity zero. For $`t=1`$ take index one. Fix $`D\ge1`$. At any finite set of auxiliary primes, which may vary with $`P`$, define

~~~math
 W=\sum_\ell s_\ell\ln\ell
       \sum_{t:\,e_{\ell,t}\le D}\frac{d_{\ell,t}}{d\,e_{\ell,t}}.
~~~

Along any sequence as $`d\to\infty`$, for every $`\lambda>0`$,

~~~math
 \liminf\frac{W}{\sqrt{\ln d\,\ln\ln d}}\ge\lambda
       \quad\Longrightarrow\quad \liminf H\ge\frac{\lambda^2}{2}.        \tag{1}
~~~

For instance, take a single prime $`\ell\ge\exp(\sqrt{\ln d\,\ln\ln d})`$ where the reduction has constant multiplicity on the primitive roots of each order. Then $`\liminf H\ge1/2`$ on any such sequence. This excludes all sufficiently large degrees in this class from a first drop below the degree-ten benchmark. More generally the threshold in (1) for excluding a drop is $`\lambda>\sqrt{2\ln M(P_0)}`$ for the benchmark polynomial $`P_0`$. Residual orders, their prime factors and modular levels can all grow.

## What the congruence measures in the generating function

Write $`F^\vee(T)=T^{\deg F}F(1/T)`$ for monic $`F`$. The series $`\prod_{n\ge1}P^\vee(q^n)`$ and $`\prod_{n\ge1}C_\ell^\vee(q^n)`$ agree modulo $`\ell^{s_\ell}`$ at every coefficient, and some coefficient differs modulo $`\ell^{s_\ell+1}`$. Indeed congruence propagates to the product. Conversely at the first local coefficient where congruence fails, every contribution from factors with $`n\ge2`$ uses only earlier local coefficients. For reciprocal $`P`$ the roots of unity pair with their inverses. A nontrivial inverse pair gives a Siegel function up to a scalar and a power of $`q`$. Roots $`1`$ and $`-1`$ give eta factors or eta quotients. Hence the comparison is with an actual modular product after normalization. It is a coefficient congruence at the original width. [Siegel function product formula](https://www.numdam.org/article/CM_1983__49_1_121_0.pdf#page=5) · [Level-31 benchmark example at powered widths](three-powered-widths-and-the-level-31-discriminant.md)

There is a version using only the generating function and ordinary eta quotients. For each $`P`$ take any finite set $`\mathcal L(P)`$ of primes where $`\prod_{n\ge1}P^\vee(q^n)`$ agrees coefficientwise modulo $`\ell`$ with a finite eta quotient after removing its leading power of $`q`$. The eta quotient and its level may depend on $`\ell`$. If

~~~math
 \ln\prod_{\ell\in\mathcal L(P)}\ell\ge
        \frac35\sqrt{\ln d\,\ln\ln d},
~~~

then $`\liminf H\ge9/50`$ along any such sequence. Since $`9/50>\ln M(P_0)`$, such agreement rules out a first-drop winner in all sufficiently large degrees.

Indeed the normalized eta quotient has local Euler factor $`A(T)=\prod_j(1-T^j)^{a_j}`$ for finitely many integers $`a_j`$, allowing negative exponents. The first coefficient of disagreement argument above applies to all formal series with constant term one. It forces $`P^\vee(T)=A(T)`$ over $`\mathbb F_\ell`$ as formal series and hence as rational functions. At a primitive root of order $`t`$ prime to $`\ell`$, the multiplicity of $`1-T^j`$ is $`\ell^{v_\ell(j)}`$ if $`t\mid j`$, and zero otherwise. It depends only on the order, even after taking quotients. Thus every occupied order has index one. Conversely, for such multiplicities one can use the reversed ordinary cyclotomic factors of the occupied prime-to-$`\ell`$ orders to produce the eta quotient by Möbius inversion. Taking $`D=1`$ therefore gives $`W\ge\sum_{\ell\in\mathcal L(P)}\ln\ell`$, proving the assertion by (1). [Dedekind eta product](https://dlmf.nist.gov/27.14)

## One discriminant counts all the congruences

Take a set of $`k>D`$ distinct test primes $`q`$ with $`q-1\ge2k`$. Form the monic integer polynomial $`A=\prod_q P^{[q]}`$ with all roots retained after powering. The individual factors are irreducible of degree $`d`$ by the hypothesis on quotients of conjugates. Their measures $`M(P)^q`$ are distinct, so $`\mathop{\mathrm{disc}}(A)\ne0`$. Applying Hadamard's bound to its Vandermonde determinant gives

~~~math
 \ln|\mathop{\mathrm{disc}}(A)|
 \le dk\ln(dk)+2(dk-1)H\sum_q q.                                      \tag{2}
~~~

Fix $`\ell,t`$ in the sum defining $`W`$ and abbreviate $`s=s_\ell`$, $`e=e_{\ell,t}`$, $`b=d_{\ell,t}`$. Work in a local splitting field with $`v_\ell(\ell)=1`$. In the unramified extension containing all lifts, the monic factors above distinct residue values are pairwise coprime on reduction. Uniqueness of Hensel factorization modulo $`\ell^s`$ shows that the factor above a residue of multiplicity $`u`$ is congruent to $`(T-\omega)^u`$ there. In particular each of its roots satisfies $`v_\ell(\alpha-\omega)\ge s/u`$. For monic polynomials, powering a multiset of roots acts on the coefficients by integral polynomials, so it preserves these congruences.

Let $`a`$ of the test primes be coprime to $`t`$. Two such primes in the same coset of the stabilizer give identical powered multisets of lifts of order $`t`$. Their corresponding monic degree-$`b`$ factors are congruent modulo $`\ell^s`$. At every root of the first factor the second therefore has valuation at least $`s`$. Their resultant has valuation at least $`sb`$. Counting ordered pairs of distinct primes in the same coset gives at least $`a^2/e-a`$ by Cauchy–Schwarz. This contribution to the discriminant of $`A`$ is at least $`sb(a^2/e-a)`$.

For each of the other $`k-a`$ primes one has $`q\mid t`$. On a single orbit of the stabilizer, the map $`\omega\mapsto\omega^q`$ has constant fiber size $`f\ge(q-1)/e`$. Indeed the full group of units has kernel of size $`\varphi(t)/\varphi(t/q)\ge q-1`$ on reduction to modulus $`t/q`$, and intersection with the stabilizer reduces its size by at most $`e`$. Multiplicity $`u`$ is constant on this orbit. Above a fiber the $`fu`$ powered roots all lie at valuation distance at least $`s/u`$ from the same lift. Within this fiber the ordered distinct pairs contribute at least $`(s/u)fu(fu-1)\ge sfu(f-1)`$. Summing the fibers and orbits gives at least $`sb((q-1)/e-1)`$ from within this one powered polynomial.

The two counts concern disjoint ordered pairs. Distinct original orders also use disjoint pairs even if some powered residues coincide. Since $`q-1\ge2k`$, the combined contribution is at least

~~~math
 \frac{sb}{e}\big(a^2+2k(k-a)-ek\big)
      \ge \frac{sb}{e}\,k(k-e).
~~~

The same nonzero integer discriminant records every auxiliary prime. Summing the valuation bounds times $`\ln\ell`$, using $`e\le D`$, and applying (2) gives the finite inequality

~~~math
 (k-D)W\le\ln(dk)+2\left(1-\frac1{dk}\right)H\sum_q q.                \tag{3}
~~~

## Optimizing the prime range

Put $`L=\ln d`$, $`S=\sqrt{L\ln L}`$, $`X=cS`$ for any constant $`c>0`$, and use the primes in $`[4X/\ln X,X]`$. By the prime number theorem $`k\sim X/\ln X`$ and $`\sum q\sim kX/2`$ by partial summation. The smallest allowed prime satisfies $`q-1\ge2k`$ eventually. On every subsequence of bounded $`H`$, (3) becomes

~~~math
 \frac{W}{S}\le \frac1{2c}+cH+o_{D,c}(1).
~~~

If $`\liminf H`$ is finite take a subsequence realizing it. Choosing $`c=1/\lambda`$ proves (1). The case of infinite lower limit is immediate. In particular $`H\to0`$ would force $`W=o(S)`$ for every fixed $`D`$ and every choice of auxiliary primes. Establishing a uniform lower bound of order $`S`$ for all remaining candidates is open. [Prime number theorem](https://dlmf.nist.gov/27.12) · [Separate height bound under a bounded Frobenius index](a-uniform-gap-from-the-index-of-frobenius-in-the-residual-unit-group.md)
