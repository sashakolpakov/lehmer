# A fixed-threshold density for the degree coefficients

Fix a rational $`1<\lambda<2`$. Use either the Gram coefficients or the ordinary binary coefficients $`a_n`$ of the degree series. For a monic irreducible nontorsion unit polynomial $`P`$ of degree $`n`$, divide $`n`$ by the gcd of the positive exponents in its support to obtain $`d(P)`$. Give $`P`$ weight $`d(P)^2`$ when $`R_{n^2}(P)<\lambda^2`$ in the Gram version, or when $`K_{n^2}(P)<\lambda^{n^2}`$ in the binary version. Here $`R_j`$ is the ratio of consecutive Gram determinants of coefficient shifts and $`K_j`$ counts distinct ordinary subset sums of the first $`j`$ powers of a root. Cap the sum of the weights at $`b(n)=\min(n,\lfloor\sqrt{200n}\rfloor)`$ to obtain $`a_n`$. [Definitions and finite algorithms](an-abel-mean-that-bounds-the-last-degree-to-check.md)

For positive integers $`t`$ put

~~~math
 D_\lambda(t)=\liminf_{Y\to\infty}
        \frac{\#\{n\le Y:a_n\ge t\}}Y,\qquad
 C_\lambda=\sup_{t\ge1}\sqrt t\,D_\lambda(t).
~~~

If $`C_\lambda\le C<\infty`$ for either series, every nontorsion algebraic unit satisfies

~~~math
                  M(\alpha)\ge\lambda^{1/(\lfloor8C^2\rfloor+1)} .
~~~

Each density takes its limit inferior at a fixed integer threshold. The bound needs no convergence rate in $`Y`$. Each density is also the probability of an explicit union of divisibility conditions in independent geometric random variables. At $`\lambda=59/50`$ the known degree-ten family already gives $`C_\lambda\ge\sqrt2`$. Equality for either series would prove the sharp lower bound given by Lehmer's number. The unrestricted upper bounds on these probabilities remain open.

## How one unit contributes to the tail

Given a nontorsion unit with log measure $`H`$, minimize degree among nontorsion units of log measure at most $`H`$, then minimize log measure at that degree. Denote the selected degree and log measure by $`d,h`$. For every integer $`L\ge1`$ with $`Lh<\log\lambda`$, the minimal polynomials of the $`2L`$ numbers $`\pm\alpha^j`$ for the selected unit $`\alpha`$ and $`1\le j\le L`$ are distinct, of degree $`d`$ and exponent gcd one. For each such $`j`$, substituting $`T^k`$ gives an irreducible polynomial whenever $`(j,k)=1`$. At sufficiently large $`k`$ it passes the specified finite test because its base has measure $`e^{jh}<\lambda`$. The cap eventually accommodates all $`2Ld^2`$ units of weight. [Minimal representative, substitutions and ordinary binary estimates](an-abel-mean-that-bounds-the-last-degree-to-check.md#how-one-unit-contributes-to-infinitely-many-degrees)

Write $`J_L(k)=\#\{1\le j\le L:(j,k)=1\}`$. Take $`k`$ uniformly modulo $`\mathop{\mathrm{lcm}}(1,\ldots,L)`$. For $`1\le m\le L`$, the sufficiently large multiples $`dk`$ with $`J_L(k)\ge m`$ give

~~~math
 D_\lambda(2d^2m)\ge \Pr(J_L\ge m)/d,\qquad
 C_\lambda\ge
 \frac{\sqrt2\sum_{j=1}^L\varphi(j)/j}{\sum_{m=1}^L m^{-1/2}} .
~~~

The second inequality sums $`\Pr(J_L\ge m)\le C_\lambda/\sqrt{2m}`$ and uses $`\mathbb E J_L=\sum_{j\le L}\varphi(j)/j`$. To bound the numerator sum from below by $`L/2`$, average the union bound $`1-\varphi(j)/j\le\sum_{\ell\mid j,\ \ell\ {\rm prime}}1/\ell`$, and use $`\sum_{\ell\ {\rm prime}}\ell^{-2}\le1/2`$. The latter follows by separating $`2`$ and using $`(2i+1)^{-2}<1/(4i(i+1))`$ for $`i\ge1`$. The denominator sum is at most $`2\sqrt L`$. Consequently $`L\le8C_\lambda^2`$. Taking $`L=\lfloor8C^2\rfloor+1`$ excludes $`H<(\log\lambda)/L`$ and proves the bound.

## The exact independent-prime probability

There is an absolute constant $`c`$ such that, with $`B(n)=\max(2,c(\log(3n))^4)`$, putting $`n'=nm`$ gives $`a_{n'}\ge a_n`$ whenever every prime factor of $`m`$ exceeds $`B(n)`$. To prove this, write $`u`$ for a root of a passing polynomial of degree $`n`$. For the Gram test $`\log M(u)<\log2`$. In the binary test there is a collision because $`\lambda<2`$. Thus the minimal polynomial divides a nonzero signed integer polynomial of length at most $`n^2`$. By Parseval and Jensen the latter has measure at most $`n`$, and every nonzero integer factor has measure at least one.

In the unit group of $`E=\mathbb Q(u)`$ modulo torsion, let $`g`$ be the content of the vector of $`u`$ in an integral basis. Then $`u=\zeta\eta^g`$ for a root of unity $`\zeta\in E`$ and a unit $`\eta\in E`$. The absolute height identity gives $`\log M(\eta)\le(\log M(u))/g`$. Dobrowolski's lower bound gives $`\log M(\eta)\gg(\log(3n))^{-3}`$ since $`\deg\eta\le n`$. Thus $`g\le B(n)`$ for a common absolute $`c`$. For $`z^m=u`$ write $`e=[E(z):E]`$. Applying an integral unit-group homomorphism that takes $`u`$ to $`g`$ to the identity $`N_{E(z)/E}(z)^m=u^e`$ gives $`m\mid eg`$. Hence $`e=m`$ when $`(m,g)=1`$, so $`P(T^m)`$ is irreducible. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

The substitution preserves $`d(P)`$ and is injective on the passing polynomials of degree $`n`$. The new Gram ratio is $`R_{n^2m}(P)\le R_{n^2}(P)`$. The new binary count is $`K_{n^2m}(P)^m\le K_{n^2}(P)^{m^2}`$ by concatenation of blocks. Together with $`b(nm)\ge b(n)`$ these identities give the claimed closure. [Gram and binary substitution identities](an-abel-mean-that-bounds-the-last-degree-to-check.md)

For each prime $`\ell`$ take an independent random variable $`V_\ell`$ with $`\Pr(V_\ell\ge i)=\ell^{-i}`$ for $`i\ge0`$. Define

~~~math
 W_n=\{V_\ell\ge v_\ell(n)\text{ for every }\ell\mid n,\quad
           V_\ell=v_\ell(n)\text{ for every prime }\ell\le B(n)\}.
~~~

Then

~~~math
 D_\lambda(t)=\Pr\left(\bigcup_{n:\ a_n\ge t}W_n\right)
       =\lim_{X\to\infty}\frac1{\log X}\sum_{\substack{n\le X\\a_n\ge t}}\frac1n .
~~~

It also equals the lower normalized Abel density of the same set of degrees. Here are the details for applying the divisibility-event argument to both coefficient sequences. Membership of an ordinary integer $`n'`$ in $`W_n`$ means precisely that $`n'=nm`$ with every prime factor of $`m`$ exceeding $`B(n)`$. Thus the union on ordinary integers gives exactly $`\{n':a_{n'}\ge t\}`$. Each finite subunion has a density given by its periodic residue classes. For the opposite bound, sample integers $`N_u`$ with probabilities $`n^{-1-u}/\zeta(1+u)`$ for $`0<u<1`$. Couple their prime valuations coordinatewise below the $`V_\ell`$ by inverse distribution functions. Up to $`\ell\le u^{-10}`$ the probability that any valuations differ is $`O(u(\log(2/u))^2)`$, by summing $`\sum_{i\ge1}\ell^{-i}(1-\ell^{-ui})`$. Also $`\Pr(\log N_u>u^{-2})=O(e^{-1/(2u)})`$ by the moment $`\mathbb E N_u^{u/2}`$. On the complementary event $`B(N_u)\le u^{-10}`$ for sufficiently small $`u`$, so the random vector lies in $`W_{N_u}`$. This gives the claimed union probability as the limit of $`\Pr(a_{N_u}\ge t)`$, using finite subunions for the lower bound. The logarithmic Tauberian argument and the lower natural and Abel density bounds now apply to this indicator. [Proof of the density identities from the Dirichlet limit and the finite subunions](../../research/lehmer-mahler-measure/the-abel-density-of-a-fixed-degree-count-threshold.md#passing-to-natural-and-abel-means)

## The sharp calibration at 59/50

Let $`\tau`$ be the degree-ten Salem number of Lehmer. Its two sign polynomials have measure $`\tau<59/50`$, exponent gcd one, and irreducible substitutions at every index. Consequently the sufficiently large multiples of ten all have weight at least 200, for either series. Thus $`D_{59/50}(200)\ge1/10`$ and $`C_{59/50}\ge\sqrt2`$. For the Gram series restricted to stable degree at most 55 the coefficients are eventually exactly 200 on multiples of ten and zero elsewhere. Its constant is exactly $`\sqrt2`$. [Exact degree-ten calculation and stable-degree census](an-abel-mean-that-bounds-the-last-degree-to-check.md#an-exact-calibration-at-5950)

Suppose a unit had measure below $`\tau`$. Its selected representative has degree $`d\ge56`$ by the census. The two signs at $`j=1`$ give weight $`2d^2`$ on all sufficiently large multiples of $`d`$, independently of the degree-ten family. If $`10\nmid d`$, the two progressions together give

~~~math
 D_{59/50}(200)\ge\frac1{10}+\frac1d-\frac1{\mathop{\mathrm{lcm}}(10,d)}
                      >\frac1{10}.
~~~

If $`10\mid d`$, the weights add on the multiples of $`d`$, giving $`D_{59/50}(200+2d^2)\ge1/d`$. In either case $`C_{59/50}>\sqrt2`$. This proves the sharp implication for both series. The single condition $`D_{59/50}(201)=0`$ also suffices, since such a representative would give $`D_{59/50}(201)\ge1/d`$. By the finite-congruence formula, vanishing at this threshold is equivalent to $`a_n\le200`$ at every degree. Every individual nonempty cylinder has positive probability.
