# The least unary theta level of a reciprocal candidate

Let $`P`$ be the monic irreducible reciprocal minimal polynomial of a nontorsion algebraic unit $`\alpha`$, of degree $`d=2D`$ and constant term one. Define the integers $`a_r`$ and the theta series by

~~~math
 \sum_{r\ge0}a_rX^r=\frac{X^{D-1}(1+X)}{P(X)},\qquad
 b_r=(-1)^ra_r,\qquad \Theta_P(q)=\sum_{r\ge0}b_r q^{(2r+1)^2}.
~~~

For $`m\ge2`$ write $`\ell_m`$ for the least positive period of the **signed** coefficients $`b_r\bmod m`$. Then $`\Theta_P`$ agrees coefficientwise modulo $`m`$ with a holomorphic modular form of weight $`1/2`$. Among groups $`\Gamma_1(N)`$ with $`4\mid N`$ and the standard theta multiplier, the least such level is

~~~math
                            N_m(P)=16\ell_m^2.
~~~

In particular the mod-two level satisfies

~~~math
                  \log M(P)>0.832\,\frac{d}{\sqrt{N_2(P)}}.
~~~

Consequently $`N_2(P)\le26d^2`$ excludes a measure below the degree-ten benchmark. The least-level assertion allows characteristic-zero models with Fourier coefficients in a number field integral at the primes above $`m`$, using congruence modulo $`m`$ in that semilocal ring. A model with rational integer coefficients attains the minimum.

## How the series arises from the reciprocal pairs

Write $`P(X)=X^D Q(X+X^{-1})`$. Choose one root $`\beta_i`$ from each inverse pair and set $`s_i=\beta_i+\beta_i^{-1}`$. The $`s_i`$ are distinct. For every integer $`r`$ put $`c_i(r)=(\beta_i^{r+1}-\beta_i^{-r})/(\beta_i-1)`$. For $`r\ge0`$ this is $`\sum_{k=-r}^r\beta_i^k`$, with generating function $`(1+X)/(1-s_iX+X^2)`$. Partial fractions for $`1/Q`$ at $`X+X^{-1}`$ give

~~~math
                      a_r=\sum_{i=1}^D\frac{c_i(r)}{Q'(s_i)} .
~~~

The triangular-index Jacobi identity for each reciprocal-pair product, with $`q`$ replaced by $`q^8`$ and the result multiplied by $`q`$, gives $`\Theta_P`$ after summing with these weights. Indeed $`8r(r+1)/2+1=(2r+1)^2`$. This constructs a scalar series from each polynomial before the score is minimized. [Reciprocal-pair Jacobi identity](triangular-fourier-coefficients-and-torsion-models-for-a-reciprocal-candidate.md#a-finite-test-for-all-the-coefficients-of-one-pair)

The formula extends $`a_r`$ to all integers with $`a_{-1-r}=-a_r`$, so $`b_{-1-r}=b_r`$. The recurrence from $`P`$ is invertible in both directions over the integers since both end coefficients are one. Hence the bilateral extension is integral and purely periodic modulo $`m`$. The sign twist preserves periodicity, and $`a_{D-1}=1`$. Over the complex numbers the coefficients $`a_r`$ are unbounded since the rational generating function has a pole inside the unit disk from a contracting conjugate.

## Proof of the least level

For positive $`u`$ let $`B(u)`$ be the coefficient at $`q^{u^2}`$ modulo $`m`$. Extend it evenly to the integers with $`B(0)=0`$. It vanishes at every even index and equals $`b_r`$ at $`u=2r+1`$. Its least period is $`L=2\ell_m`$. A period must be even since one odd coefficient is a unit modulo $`m`$. Half an even period is a period of $`b_r`$, and the reflection above ensures the converse.

By Serre–Stark the weight-$`1/2`$ space on $`\Gamma_1(N)`$ with the standard theta multiplier is spanned over the complex numbers by

~~~math
               \sum_{n\in\mathbb Z}\psi(n)q^{tn^2},\qquad 4f_\psi^2t\mid N ,
~~~

where $`\psi`$ is a primitive even Dirichlet character of conductor $`f_\psi`$. This follows by character decomposition from the theorem on $`\Gamma_0(N)`$. At $`q^{u^2}`$ with $`u>0`$ a summand contributes only if $`t=v^2`$. Its coefficient is then $`2\psi(u/v)`$ if $`v\mid u`$ and zero otherwise, a function of period $`vf_\psi`$. All these periods divide the largest integer $`h`$ with $`h^2\mid N/4`$. Thus all square-index readings of any model are $`h`$-periodic before reduction. This survives reduction regardless of denominators in a basis expansion. It forces $`L\mid h`$ and hence $`4L^2\mid N`$. It also rules out an exact complex form in this class for the unbounded characteristic-zero readings. [Borcherds, Theorem 7.1, quoting Serre and Stark](https://math.berkeley.edu/~reb/papers/reflor/reflor.pdf#page=13)

For the upper bound take an even integer-valued lift $`C`$ of the period-$`L`$ function $`B`$ with $`C(u)=0`$ on even integers. The series $`\tfrac12\sum_{u\in\mathbb Z}C(u)q^{u^2}`$ has integer coefficients and gives the required reduction, including at two. On each class $`\gcd(u,L)=e`$, expand $`C(ev)`$ on the units modulo $`k=L/e`$ in even Dirichlet characters. Extend each character by zero on nonunits. If a character is induced from conductor $`f`$, inclusion-exclusion at the primes dividing $`k`$ but not $`f`$ expresses its theta sum in primitive-character sums of dilations $`t=(ej)^2`$, with $`fj\mid k`$. Every such summand has $`4f^2t\mid4L^2`$. The class zero modulo $`L`$ contributes nothing since $`L`$ is even. This gives a form on $`\Gamma_1(4L^2)`$ and proves the matching upper bound.

## Excluding candidates at precision two

Set $`\ell=\ell_2`$. Periodicity of the integer generating function modulo two gives $`P\mid(1+X)(1-X^\ell)`$ over $`\mathbb F_2`$, because $`P(0)=1`$. Since $`1+X\mid1-X^\ell`$ in this field, $`P\mid1-X^{2\ell}`$ with all multiplicities. Lifting the division and substituting the algebraic unit $`\alpha`$ gives $`\alpha^{2\ell}\equiv1\bmod 2\mathcal O_{\mathbb Q(\alpha)}`$.

For any $`v`$ with $`\alpha^v\equiv1\bmod2`$, the auxiliary polynomial of Dubickas and Mossinghoff gives $`v\log M(P)>0.416d`$. Their degree-44 polynomial $`F(Z)=(Z^2-1)^{16}(Z^2+1)^4(5Z^4+6Z^2+5)`$ has $`F(\alpha^v)`$ divisible by $`2^{40}`$ and nonzero. Taking its norm and applying the unit-circle bound to each conjugate gives $`v\log M(P)\ge d(40\log2-\log\|F\|_\infty)/44`$. The published constant exceeds $`0.416`$. Take $`v=2\ell=\sqrt{N_2(P)}/2`$ to get the claimed bound. If $`P(1)`$ is odd, $`1+X`$ is coprime to $`P\bmod2`$, so $`v=\ell`$ works and doubles the bound. [Auxiliary polynomial and supremum bound, section 2.1](https://www.impan.pl/shop/en/publication/transaction/download/product/83734#page=6) · [Norm argument and nonvanishing](triangular-fourier-coefficients-and-torsion-models-for-a-reciprocal-candidate.md#when-the-approximation-excludes-a-drop)

Finally $`0.832/\sqrt{26}>\log(1.1763)`$. For the degree-ten benchmark the two distinct irreducible factors modulo two have roots of order 31 and neither cancels the numerator. Thus $`\ell_2=31`$ and $`N_2=15{,}376`$. Every hypothetical first-drop winner has degree at least 56 and would require $`N_2>26d^2`$. An independent upper bound on this level for unrestricted winners, or a measure estimate for winners at larger levels, remains open. [Benchmark factorization](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#the-modular-unit-of-one-polynomial) · [Degree bound for a strict winner](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)
