# Weight one-half theta series from the candidate score parities

For a fixed monic integer unit polynomial $`P`$ of positive degree, let $`P^{[u]}`$ raise its roots to the $`u`$th power with multiplicity. Let $`L(Q)`$ denote the sum of the absolute values of the coefficients of $`Q`$. At the widths $`64m^6`$, form the following two bits, represented by the ordinary integers zero and one:

~~~math
 c_m(P)=L(P^{[64m^6]})\bmod 2,\qquad
 f_n(P)=
 \begin{cases}
 (\sum_{m\mid n}c_m(P))\bmod 2 & n\text{ odd},
 \\ 0 & n\text{ even}.
 \end{cases}
~~~

**The series $`\sum_{n\ge1} f_n(P)q^n`$ with these integer coefficients is a holomorphic modular form of weight $`1/2`$.** Its level can be taken to be $`16B`$, where $`B`$ is specified below from the reduction of $`P`$ modulo two. The same weight works after applying any fixed Boolean rule to finitely many such coefficient sequences, provided the rule sends the all-zero input to zero. This strengthens the weight-twelve description of the coefficients modulo two to an identity of series over the integers. [The divided logarithmic derivative giving these bits](a-weight-twelve-cusp-form-test-at-primes-and-their-squares.md#the-divided-logarithmic-derivative)

## The modulus and the integer theta expansion

For every distinct multiplicative order $`r`$ of a root of $`P\bmod 2`$ in $`\overline{\mathbb F}_2`$, set $`b(r)=\prod_{\ell\mid r}\ell^{\lceil v_\ell(r)/6\rceil}`$ and take $`B`$ to be the least common multiple of the $`b(r)`$. The roots are nonzero and their orders are odd. Since absolute value preserves parity, $`c_m(P)`$ is the parity of $`P^{[64m^6]}(1)`$. Reduction commutes with raising the roots to powers, as follows from the resultant formula for $`P^{[u]}`$. The parity is zero precisely when some $`r`$ divides $`64m^6`$, equivalently when some $`b(r)`$ divides $`m`$. For $`r=1`$ the empty product is one and all the bits vanish. [Root-order calculation](a-level-31-modular-unit-for-the-first-graeffe-drop.md#the-modular-unit-of-one-polynomial)

Inclusion-exclusion gives integers $`w_d`$ with $`c_m(P)=\sum_{d\mid \gcd(m,B)}w_d`$. For odd $`n`$, the divisor sum at $`n`$ counts the term $`w_d`$ with multiplicity equal to the number of divisors of $`n/d`$ when $`d\mid n`$. This multiplicity is odd precisely when $`n/d`$ is a square. Consequently the support of $`f_n(P)`$ is the symmetric difference of the sets

~~~math
 A_d=\{d u^2:u\ge1\text{ odd}\},\qquad d\mid B,\quad w_d\text{ odd}.
~~~

The intersection of any nonempty family of such sets is empty unless all their indices have the same squarefree part. If they do, write $`d_i=a v_i^2`$ with common squarefree $`a`$. The intersection consists of $`a u^2`$ with $`u`$ odd and divisible by every $`v_i`$, so it equals $`A_{\mathop{\mathrm{lcm}}(d_i)}`$. The integer indicator of a symmetric difference has expansion $`\sum_{\varnothing\ne I}(-2)^{|I|-1}\mathbf1_{\cap_{i\in I} A_{d_i}}`$, as follows by expanding the product of the signs $`1-2\mathbf1_{A_{d_i}}`$. Thus for some integers $`h_d`$ one has the exact identity

~~~math
 \sum_{n\ge1} f_n(P)q^n
 =\sum_{d\mid B}h_d\,\frac{\theta(dz)-\theta(4dz)}{2},
 \qquad \theta(z)=\sum_{v\in\mathbb Z}q^{v^2},\quad q=e^{2\pi i z}.
~~~

Each summand has coefficients $`\mathbf1_{A_d}`$ and is holomorphic of weight $`1/2`$ on $`\Gamma_1(16B)`$ with the standard theta multiplier. Indeed $`\theta(tz)`$ is of weight $`1/2`$ on $`\Gamma_0(4t)`$ with the quadratic character attached to $`t`$, which restricts trivially on the indicated subgroup for $`t=d,4d`$. For several polynomials use the least common multiple of their moduli $`B`$. Every Boolean rule taking zero at the origin has an integral multilinear expansion with no constant term. Its monomials multiply the indicators pointwise. The intersection formula proves the asserted closure. [Unary theta transformation law, Section 3](https://www.ma.imperial.ac.uk/~buzzard/maths/research/notes/modular_forms_of_half_integral_weight.pdf#page=2)

There is a degree bound on this level. For $`D=\deg P`$ one has $`B<2^D`$, since each irreducible factor of degree $`e`$ modulo two has root order dividing $`2^e-1`$. For reciprocal $`P`$ one also has $`B<\exp(1)2^{D/2}`$. Indeed a pair of distinct reciprocal factors of degree $`e`$ contributes a divisor of $`2^e-1`$ once to the least common multiple and uses degree $`2e`$. Every self-reciprocal factor other than $`X+1`$ has even degree $`2j`$ and contributes a divisor of $`2^j+1`$. To see this, inversion on its roots is a nonidentity involution in their cyclic Frobenius orbit, hence the $`j`$th Frobenius power. All factors of the same self-reciprocal degree contribute divisors of this one integer. Charging $`2^j`$ once per such distinct degree leaves a factor bounded by $`\prod_{j\ge1}(1+2^{-j})<\exp(\sum_{j\ge1}2^{-j})=\exp(1)`$. Multiplicities do not enlarge the least common multiple.

## One special value for the unrestricted minimum

Let $`G_u=\min_P 2^{\deg P}L(P^{[u]})`$ over monic irreducible nontorsion integer unit polynomials. For the minimum use $`c_m=(G_{64m^6}/1024)\bmod2`$ and define $`f_n`$ by the same odd-divisor parity formula. The established first-drop dichotomy gives two possibilities. With no drop, $`c_m=\mathbf1_{31\nmid m}`$. With a drop, its support is finite and contains one. This normalization of the minimum includes the degree factor. [Seeded score parities and persistence](a-level-31-modular-unit-for-the-first-graeffe-drop.md#a-divisibility-property-that-survives-minimization)

Fix any nonreal zero $`\rho`$ of the Riemann zeta function with $`\Re\rho\ge1/2`$. The Dirichlet series $`D(s)=\sum_{n\ge1}f_n n^{-s}`$ continues meromorphically to the whole plane, and

~~~math
 D(\rho)\ne0\quad\Longleftrightarrow\quad
 \text{there is no first drop}.
~~~

In the benchmark case the support is the disjoint union of the odd squares and $`31`$ times the odd squares. Indeed at odd $`n=31^j v`$ with $`31\nmid v`$, the divisor parity is one exactly when $`v`$ is a square. Therefore

~~~math
 D(s)=(1+31^{-s})(1-2^{-2s})\zeta(2s).
~~~

This gives a finite nonzero value at $`\rho`$, since $`2\rho`$ is nonreal and $`\zeta`$ has no zeros on or to the right of the line of real part one. Such zeros $`\rho`$ exist, including zeros on the critical line. [Zeros of the zeta function, DLMF §25.10](https://dlmf.nist.gov/25.10)

In the drop case set $`S=2\mathop{\mathrm{lcm}}\{m:m\text{ odd},\ c_m=1\}`$. Then $`f_n`$ is a function of $`\gcd(n,S)`$, including the vanishing at every even integer. Inverting on the divisors of $`S`$ gives integers $`b_d`$ with $`f_n=\sum_{d\mid \gcd(n,S)} b_d`$. Absolute convergence for $`\Re s>1`$ gives $`D(s)=\zeta(s)\sum_{d\mid S} b_d d^{-s}`$, proving continuation and vanishing at $`\rho`$. Establishing nonvanishing of the actual minimum's continued series at even one such zero would prove that the degree-ten benchmark attains the sharp infimum. The candidate-wise theta expansion gives no uniform control on which polynomial minimizes the score as the width varies.
