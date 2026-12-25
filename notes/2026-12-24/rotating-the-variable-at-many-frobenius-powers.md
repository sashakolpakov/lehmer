# Rotating the variable at many Frobenius powers

## A uniform estimate for related periods

Let $`P`$ be the monic minimal polynomial of a nontorsion algebraic unit $`\alpha`$, of degree $`d`$, with $`H=\ln M(P)`$ and $`h=H/d`$. Fix $`0<\delta\le1`$. For an auxiliary prime $`\ell`$, take distinct nonzero integers $`a_1,\ldots,a_{k-1}`$, $`k\ge2`$, such that at most $`B`$ of them have any one value of $`v_\ell(a_i)`$. Here $`B\ge1`$ is fixed. In particular one can use both signs of arbitrary distinct powers of $`\ell`$, with $`B=2`$. Set

~~~math
         b=1+\sum_i|a_i|,\qquad
         J=\ln(2bk),\qquad A=1+J/\ln\ell .
~~~

**Theorem.** There are positive constants $`C,c`$ depending only on $`\delta,B`$. If $`q\ge b`$ is an integer, $`d\ge CbkAJ`$ and

~~~math
    \deg\gcd\left(P\bmod\ell,\prod_{i=1}^{k-1}(T^{q-a_i}-1)\right)
                \ge\delta d ,
~~~

then

~~~math
                             kqh\ge c .                              \tag{1}
~~~

Thus if $`kq\le Kd`$ for fixed $`K`$, a uniform positive height gap follows even as $`k`$ grows. The gcd counts multiplicity. The loss in the [general grid bound](integral-bases-on-a-growing-grid-of-intervals.md#a-bound-uniform-in-the-number-of-blocks) comes in part from the diagonal term in a discriminant estimate. Here rotation supplies many disjoint copies of the algebraic roots, retaining their closeness to the same monomials.

## An equation over the rational function field

Suppose (1) fails, taking a sequence with

~~~math
            d/(bkAJ)\to\infty,\qquad kqh\to0 .
~~~

We may suppose $`k\to\infty`$ by the [fixed number of intervals estimate](a-height-gap-from-a-fraction-of-the-residual-roots.md#a-modular-common-divisor). Use the integral polynomial

~~~math
      g(T,U)=T^{\sum_i\max(0,-a_i)}
                      \prod_i (U-T^{a_i}).
~~~

It has $`T`$-degree $`b-1`$, $`U`$-degree $`k-1`$ and leading monomial coefficient one when comparing $`U`$-degrees first. Its specialization at $`U=T^q`$ is the product in the gcd up to a power of $`T`$. The constant coefficient of $`P`$ is a unit, so the gcd is unchanged. In particular $`\delta d\le kq`$, whence $`bA=o(q)`$.

Let $`\mathfrak m`$ denote logarithmic Mahler measure in all variables. Put $`\rho=\delta/2`$, $`t=\lceil1/\rho\rceil`$. We use the construction preceding the discriminant bound in the growing grid argument, with parameter $`\eta=1/k`$. It gives a primitive irreducible $`F(T,U)\in\mathbb Z[T,U]`$ with $`F(\alpha,\alpha^q)=0`$ and

~~~math
   1\le m=\deg_U F=O(kA),\qquad
   1+\deg_T F=O(bA),\qquad \mathfrak m(F)=o(m/k).                     \tag{2}
~~~

Use the Gauss valuation on $`\mathbb Q_\ell(T)`$, normalized by $`v(\ell)=1`$, extended to the algebraic closure of its completion. For at least $`\rho m/4`$ distinct roots $`u`$ of $`F`$ in $`U`$ we have

~~~math
                     v(g(T,u)^t)\ge1/2 .                            \tag{3}
~~~

Here are the parameter checks for these uses of the previous argument.

* In [the first rectangle](integral-bases-on-a-growing-grid-of-intervals.md#the-auxiliary-polynomial) we may use the displayed $`g`$ itself as lift. Divisibility at the good rows only uses its reduction and the leading coefficient is a Gauss unit. The rectangle has sides $`O(bA),O(kA)`$. The logarithmic height term is $`O((bA+qkA)h)=o(A)`$ and the area is $`O(bkA^2)=o(d)`$. The construction gives the first two bounds of (2). Since $`\deg_T F<q`$, the equation at $`(\alpha,\alpha^q)`$ excludes a cyclotomic polynomial in a Laurent monomial up to a monomial factor.
* For the larger rectangle there, with $`b_1=1+\deg_T F`$ and $`L'=\lceil C_0(1+kJ/m)\rceil`$, the resultant degree test costs $`2L'b_1m=O_{C_0}(bkA^2+bkAJ)=o(d)`$. The log of the area is at most $`3J+o(J)`$ for each fixed $`C_0`$. Thus the covolume comparison gives $`\mathfrak m(F)\le(6+o(1))m/(kC_0)+4(b_1+qm)h`$. The last term is $`o(m/k)`$, proving (2) by taking $`C_0`$ arbitrarily large.
* The [local lattice calculation](integral-bases-on-a-growing-grid-of-intervals.md#the-number-of-roots-close-to-the-congruence) uses $`\ln m\le J+o(J)`$ and $`\mathfrak m(F)=o(A)`$, both immediate here. In [specializing its identities](integral-bases-on-a-growing-grid-of-intervals.md#returning-the-lattice-calculation-to-the-actual-powers) the degree cost is $`O(bkA^2)=o(d)`$ and the height term is $`o(J)`$ by $`kqh\to0`$ and $`d\le kq/\delta`$. Hence its conclusion about $`g^t`$ gives (3).

We may assume $`m\to\infty`$, since in bounded $`U`$-degree the [one-variable measure estimate](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) contradicts (2). The monomials $`T^{a_i}`$ have Gauss norm one and pairwise differences of norm one. Every root in (3) is integral and belongs to a unique ball

~~~math
            v(u-T^{a_i})\ge\lambda,\qquad \lambda=1/(2t).            \tag{4}
~~~

Indeed a root of norm greater than one cannot satisfy (3), and among integral roots at most one difference can have positive valuation. In particular $`F`$ depends on $`T`$, since an algebraic constant cannot be in any of these balls.

## Which balls are preserved by rotation

Write $`\mu_s`$ for the group of $`s`$th roots of unity. Among $`\ell`$-power roots of unity the stabilizer of $`F`$ under $`T\mapsto\xi T`$, up to a scalar in $`\overline{\mathbb Q}(T)^\times`$, is $`\mu_{\ell^{v_0}}`$ for some nonnegative integer $`v_0`$. Indeed $`F`$ is primitive in $`U`$ over $`\overline{\mathbb Q}[T]`$, so an associate of this form differs by a constant. Two distinct $`T`$-degrees occur since $`F`$ depends on $`T`$ and is irreducible of positive $`U`$-degree. Their difference bounds the stabilizer order.

Rotation by a root of unity preserves the Gauss valuation on rational functions over the field generated by the root of unity over $`\mathbb Q_\ell`$. It extends by continuity to its completion and then to a valuation-preserving automorphism of the algebraic closure, by uniqueness of the extended valuation over a complete field. Write $`s_i=v_\ell(a_i)`$. If a ball (4) with $`s_i<v_0`$ is occupied, rotations by the stabilizer supply roots $`u`$ of $`F`$ satisfying $`v(u-z)\ge\lambda`$ at each center $`z`$ in the list

~~~math
                      \omega T^{a_i},\qquad
                         \omega\in\mu_{\ell^{v_0-s_i}} .
~~~

One root can account for at most $`C_\lambda`$ such centers. Indeed for any two of them the quotient of their phases must satisfy $`v(1-\omega_1/\omega_2)\ge\lambda`$. For a primitive $`\ell^a`$th root $`\xi`$, $`a\ge1`$, the valuation $`v(1-\xi)`$ equals $`1/\varphi(\ell^a)`$ by evaluating the cyclotomic polynomial at one and using conjugacy. The allowed quotients therefore lie in a group of order at most $`1+2/\lambda`$. In particular

~~~math
                \ell^{v_0-s_i}\le C_\lambda m .                     \tag{5}
~~~

Take $`r`$ minimal with $`\ell^r\ge m^5`$. By (5) there are $`O_{\delta,B}(\ln m)`$ occupied indices with $`s_i<v_0+r`$, since $`r\le1+5\log_2 m`$. We call these the low indices.

## The discriminant of many rotations

For a squarefree polynomial in $`U`$ of degree $`N`$ with integral polynomial coefficients in $`T`$ over a number field, consider the ordered pairs of distinct roots lying in the same ball (4). Suppose there are at least $`Z`$ such pairs at every embedding of the coefficient field into $`\overline{\mathbb Q}_\ell`$. Suppose also each complex embedding gives log Mahler measure $`M_0`$. Then

~~~math
               \lambda Z\ln\ell\le N\ln N+2(N-1)M_0 .               \tag{6}
~~~

In the discriminant product divide every distance by $`\max(1,\lvert u\rvert_\ell)\max(1,\lvert w\rvert_\ell)`$. Each normalized distance is at most one and each counted distance is at most $`\ell^{-\lambda}`$. The extracted factors together with the leading coefficient give the Gauss norm of the polynomial to power $`2(N-1)`$, at most one. Thus every coefficient of the discriminant has valuation at least $`\lambda Z`$. Multiply the discriminants over the embeddings of the coefficient field. This nonzero integral polynomial has log Mahler measure at least the field degree times $`\lambda Z\ln\ell`$ by the coefficient divisibility and nonnegativity of log measure for integral polynomials. At each complex embedding, the squared Vandermonde bound integrated over the unit circle in $`T`$ gives log measure at most $`N\ln N+2(N-1)M_0`$. This proves (6).

If at least $`\rho m/8`$ roots of $`F`$ fall into the low balls, Cauchy–Schwarz gives $`Z\gg_{\delta,B}m^2/\ln m`$ after subtracting the diagonal. Equation (6) with $`N=m`$ then contradicts (2) if $`k\ge\ln m`$. If $`k<\ln m`$, use the sharper count $`Z\gg_\delta m^2/k`$ since there are at most $`k`$ balls. This again contradicts (2). Consequently at least $`\rho m/8`$ roots lie in balls with $`s_i\ge v_0+r`$. Every rotation by $`\xi\in\mu_{\ell^{v_0+r}}`$ preserves each such center exactly, so $`F(\xi T,U)`$ has at least this many roots in the union of the high balls.

We can select $`n=m^3`$ of these rotations pairwise coprime over $`\overline{\mathbb Q}(T)`$. To see this, factor $`F`$ over $`\overline{\mathbb Q}(T)`$ into at most $`m`$ monic irreducible factors, ignoring the leading coefficient. They are distinct and conjugate under the absolute Galois group of $`\mathbb Q`$ by irreducibility over $`\mathbb Q(T)`$. If an $`\ell`$-power rotation fixes one factor, it fixes all its conjugates. Indeed the Galois conjugate of the rotation generates the same cyclic group. The stabilizer of each factor in the rotation group therefore has size at most $`\ell^{v_0}`$. For each ordered pair of factors the rotations taking the first to the second form either an empty set or a coset of such a stabilizer. Choosing a rotation and excluding every rotation sharing a factor removes at most $`m^2\ell^{v_0}`$ choices. The selection follows since $`\ell^r\ge m^5`$.

Multiply the $`n`$ selected polynomials. This product has algebraic integer coefficients, is squarefree in $`U`$, and has degree $`N=nm`$. Each complex embedding gives $`M_0=n\mathfrak m(F)`$ by rotation invariance. Every embedding into $`\overline{\mathbb Q}_\ell`$ again gives rotations preserving all the high centers. In each rotated copy one can take the images of the same original roots from the high balls. Thus at least $`\rho N/8`$ roots occupy at most $`\min(k,m)`$ of these balls. It follows that $`Z\gg_\delta N^2/\min(k,m)`$, since $`N=m^4`$ absorbs the diagonal. Now (6) implies

~~~math
         \frac{1}{\min(k,m)}
              \ll_\delta \frac{\ln N}{N}+\frac{\mathfrak m(F)}{m} .
~~~

This contradicts (2) and completes the proof of (1).

## A higher multiplicity allowance over finite fields

Fix $`C_0>0`$, and for any prime $`\ell`$ set $`J_0=\lfloor\log_\ell(C_0d\ln\ell)\rfloor`$. Count zero if $`J_0<1`$. For $`1\le j\le J_0`$ count irreducible factors of $`P\bmod\ell`$ of degree $`j`$ and self-reciprocal irreducible factors of degree $`2j`$. Cap each multiplicity at

~~~math
               c_j=\max(1,\ell^{S-j}),\qquad
                 S=\lfloor\log_\ell(d/J_0)\rfloor .
~~~

For a factor qualifying twice, take the larger allowance and count it once. Let $`E`$ be the resulting total degree. Then, uniformly in $`\ell`$,

~~~math
                           H\to0\quad\Longrightarrow\quad E=o(d).    \tag{7}
~~~

For fixed $`\ell`$ one has $`c_j\asymp_\ell\max(1,d/(J_0\ell^j))`$. This improves the [previous multiplicity allowance](simultaneous-parity-counts-at-a-growing-list-of-periods.md#factors-of-many-different-degrees-over-a-finite-field) for indices $`j`$ a fixed fraction below $`J_0`$. One can use the larger of the two allowances at every index by adding the two upper bounds.

As $`H\to0`$ we have $`d\to\infty`$ by finiteness in bounded degree and the characterization of units of measure one. A degree $`j`$ root has order dividing $`\ell^j-1`$, while for a self-reciprocal irreducible of degree $`2j`$, Frobenius to power $`j`$ acts as inversion. The required multiplicity is therefore covered by the periods $`c_j(\ell^j-1)`$ and $`c_j(\ell^j+1)`$, since $`c_j`$ is a power of $`\ell`$. For $`j>S`$ these are the original periods without any increase, covered by the previous estimate. We may assume $`J_0\to\infty`$, since for bounded $`J_0`$ the previous estimate permits multiplicity at least one, and all increased periods are at most $`2d`$ and bounded in number. For the latter use [the individual resultant bound (5)](simultaneous-parity-counts-at-a-growing-list-of-periods.md#counting-every-multiple-of-a-period), which gives $`o(d)`$ for each gcd degree.

Now put $`q=\ell^S\le d/J_0`$ and $`L=\lceil4\log_2(J_0+1)\rceil`$. For $`j\le\min(S,L,J_0)`$ both periods $`q\pm\ell^{S-j}`$ are at most $`2d/J_0`$. The individual resultant bound gives total degree

~~~math
      O\left(L\sqrt{J_0^{-1}\ln(2+J_0)}+L/J_0\right)d=o(d),
~~~

using $`H\le1`$ and $`\ln\ell\ge\ln2`$. For $`L<j\le\min(S,J_0)`$ take all the offsets $`a_i=\pm\ell^{S-j}`$ together, omitting this step if the range is empty. Here $`B=2`$, $`k\le2J_0+1`$, $`kq=O(d)`$ and

~~~math
      b=1+2\sum_{L\lt j\le\min(S,J_0)}\ell^{S-j}
                              \le 5q\ell^{-L-1}.
~~~

We used $`q\ell^{-L-1}\ge1`$ when the range is nonempty. In particular $`q\ge b`$ eventually, and with $`J,A`$ from (1) we have $`J=O(\ln d)=O_{C_0}(J_0\ln\ell)`$, $`A=O_{C_0}(J_0)`$. Thus

~~~math
            bkAJ/d\ll_{C_0}\ell^{-L-1}J_0^2\ln\ell=o(1).
~~~

A positive fraction of the degree in this range would contradict (1) because $`kqh=O(H)`$. This proves (7). The argument still permits large residual degrees and multiplicities above the allowances, so it does not give an unconditional positive height gap.
