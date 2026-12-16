# A Rankin series and a real oscillation test for the first Graeffe drop

A fixed linear combination of six circle means of the Graeffe score Euler product is positive arbitrarily close to the unit circle if and only if the degree-ten benchmark is optimal. Each mean is given by an absolutely convergent series. The sign test follows from a nonreal pole of the Dirichlet series of the squared logarithmic Fourier coefficients. That series also has an unconditional meromorphic continuation to the whole plane, with zero residue at $`-1`$ exactly at the benchmark. Establishing the required positivity for the actual minima remains open.

Let $`G_u`$ be the minimum of $`2^{\deg P}L(P^{[u]})`$ over monic irreducible polynomials of nontorsion algebraic units. Here $`P^{[u]}`$ raises the roots to the power $`u`$ with multiplicities, and $`L`$ is the sum of the absolute coefficients. Define $`c_m=(G_{64m^6}/1024)\bmod 2`$ with representatives zero and one, and $`S=\{m:c_m=1\}`$. The score comparison gives two alternatives. If the degree-ten Lehmer polynomial attains the least Mahler measure among nontorsion units, then $`S=\{m:31\nmid m\}`$. A strict improvement at any dyadic width beginning at 64 is equivalent to a smaller Mahler measure, and then $`S`$ is finite. In both cases $`1\in S`$. [First-drop equivalence](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md) · [Finite cutoff for the bits](how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md)

For $`|q|<1`$ take the logarithm of $`E(q)=\prod_{d\in S}(1-q^d)`$ with value zero at the origin. Then

~~~math
-\log E(q)=\sum_{n\ge1}a_nq^n,\qquad
a_n=\frac1n\sum_{\substack{d\mid n\\d\in S}}d,\qquad
R(s)=\sum_{n\ge1}\frac{a_n^2}{n^s}\quad(\Re s>1).
~~~

The coefficients satisfy $`0\le a_n\le\sum_{k\mid n}1/k\le1+\log n`$. This normalization omits the factor four and the Laurent monomial in the level-31 modular unit $`q^{-5}E(q)^4`$. [Normalization of the modular unit](the-boundary-slope-and-winding-of-the-first-drop-euler-product.md)

## The real residue and the first nonreal pole

In the finite case put $`[d,e]=\operatorname{lcm}(d,e)`$. Expanding the square and summing over multiples of $`[d,e]`$ gives

~~~math
R(s)=\zeta(s+2)\sum_{d,e\in S}\frac{de}{[d,e]^{s+2}}.
~~~

Thus the only pole is at $`-1`$, and the special value at $`-3`$ is separated from zero by an absolute constant.

~~~math
\operatorname*{Res}_{s=-1}R(s)=\sum_{d,e\in S}\gcd(d,e)\ge1,\qquad
-12R(-3)=\sum_{d,e\in S}de[d,e]\ge1 .
~~~

At the benchmark, $`a_n`$ is multiplicative. Its values on powers of a prime $`p\ne31`$ are $`\sigma_{-1}(p^j)=\sum_{i=0}^j p^{-i}`$. At $`p=31`$ the only eligible divisor of $`31^j`$ is one, so $`a_{31^j}=31^{-j}`$. Ramanujan's identity for the square of a divisor sum, with that one Euler factor replaced, gives

~~~math
R(s)=
\frac{\zeta(s)\zeta(s+1)^2\zeta(s+2)}{\zeta(2s+2)}
\frac{(1-31^{-s})(1-31^{-s-1})^2}{1-31^{-2s-2}} .
~~~

Indeed with $`X=p^{-s}`$ and $`r=1/p`$, the ordinary local series is $`(1-r^2X^2)/((1-X)(1-rX)^2(1-r^2X))`$. Replacing it by $`1/(1-r^2X)`$ gives exactly the displayed correction. At $`s=-1+u`$ the zeta quotient is $`1/(24u)+O(1)`$ and the correction is $`-15u\log31+O(u^2)`$. Hence $`R`$ is regular at $`-1`$ with value $`-5\log(31)/8`$. At $`s=-3`$, the double zero of $`\zeta(s+1)^2`$ and simple zero in the denominator give a simple zero of $`R`$. [Ramanujan's divisor-sum identity](https://mathworld.wolfram.com/DivisorFunction.html) · [Special values](https://dlmf.nist.gov/25.6) · [Zeros of the zeta function](https://dlmf.nist.gov/25.10)

Let $`\rho`$ be a nontrivial zeta zero of least positive imaginary part. At $`s_0=\rho/2-1`$ the denominator $`\zeta(2s+2)`$ vanishes. The factor $`\zeta(\rho/2)`$ is nonzero by the choice of height. The arguments of the other two numerator factors lie, respectively, in the open left half-plane off the real axis and to the right of one. The correction at 31 is finite and nonzero there. Thus $`R(s)`$ has a pole at $`s_0`$ with the multiplicity of $`\rho`$. This argument uses no assumption on other zeta zeros. [Location of the first nontrivial zero](https://maths-people.anu.edu.au/brent/pd/Brent-CARMA21.pdf#page=19)

## A sign test using six real radii

Define $`K(t)=\sum_{n\ge1}a_n^2e^{-nt}`$ for $`t>0`$. Parseval identifies this with the circle mean of $`|\log E(q)|^2`$ at radius $`e^{-t/2}`$. Write $`VK(t)=K(2t)`$ and put

~~~math
P(X)=(X-\tfrac12)(X-1)^2(X-2)^2,\qquad J(t)=P(V)K(t).
~~~

After a drop $`J(t)<0`$ for all sufficiently small $`t`$. At the benchmark $`J(t)`$ takes both signs arbitrarily close to zero. More precisely, for every $`a>1-\Re(\rho)/2`$,

~~~math
\limsup_{t\downarrow0}\frac{J(t)}{t^a}=+\infty,\qquad
\liminf_{t\downarrow0}\frac{J(t)}{t^a}=-\infty .
~~~

For the finite case expand $`K(t)`$ as the sum of $`de\operatorname{Li}_2(e^{-[d,e]t})/[d,e]^2`$ over $`d,e\in S`$. Integrating the derivative $`\log(1-e^{-u})`$ gives $`\operatorname{Li}_2(e^{-u})=\zeta(2)+u\log u-u-u^2/4+O(u^3)`$. The filter kills the constant, $`t`$ and $`t\log t`$, giving

~~~math
J(t)=-\frac{P(4)}4\left(\sum_{d\in S}d\right)^2t^2+O_S(t^3).
~~~

Here $`P(4)>0`$. [Dilogarithm integral](https://dlmf.nist.gov/25.12)

The negative range has an absolute scale. If $`M`$ is the first $`m`$ prime to 31 with $`c_m=0`$, the score comparison gives $`d<bM`$ for all $`d\in S`$, where $`b=(17/6)^{1/6}`$. Then

~~~math
             J(t)<0\qquad\left(0<t\le\frac1{32b^2M^2}\right).
~~~

Indeed $`0\le\log(\sinh v/v)\le v^2/6`$ for $`v>0`$, since $`(2j+1)!\ge6^jj!`$ term by term in the series for $`\sinh v/v`$. Integrating $`\log(1-e^{-u})=\log u-u/2+\log(\sinh(u/2)/(u/2))`$ bounds the absolute remainder after the quadratic term by $`u^3/72`$ for all $`u>0`$. The coefficients of $`P`$ alternate, so the remainder after applying $`P(V)`$ is at most $`|P(-8)|u^3/72`$. Here $`P(4)=126`$ and $`|P(-8)|=68{,}850`$, giving $`P(V)\operatorname{Li}_2(e^{-u})<0`$ for $`0<u\le1/32`$. Apply this to each $`u=[d,e]t`$ in the positive sum for $`J`$. Any observed positive value therefore gives $`M>1/(b\sqrt{32t})`$ if a drop exists. [Bound on the last active index](how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

At the benchmark the Mellin transform of $`J`$ on $`\Re s>1`$ equals $`P(2^{-s})\Gamma(s)R(s)`$. It has no real singularity on $`(-1,\infty)`$. At $`s=1`$ the filter cancels a simple pole. At $`s=0`$ the zero of $`1-31^{-s}`$ removes one of the two powers of the zeta pole, leaving at most a double pole of $`\Gamma(s)R(s)`$, which the filter cancels. At the nonreal pole $`s_0`$, the magnitude of $`2^{-s_0}`$ lies strictly between $`\sqrt2`$ and $`2`$, so the pole survives.

If $`J(t)\le Ct^a`$ eventually, the function $`Ct^a-J(t)`$ on $`(0,1)`$ has one sign near zero. Its Mellin transform has the same nonreal pole at $`s_0`$, since omitting $`t\ge1`$ removes an entire function and the added term has its only pole at $`-a<\Re s_0`$. The abscissa of convergence is finite, at least $`\Re s_0`$ and at most one. Landau's oscillation theorem requires a singularity at this real abscissa, where the continuation is regular. Applying the same argument to $`Ct^a+J(t)`$ proves both assertions. [Landau's oscillation theorem for Mellin integrals](https://mathworld.wolfram.com/LandausOscillationTheorem.html)

For the last step, write $`t=e^{-y}`$ and discard a bounded interval in $`y`$, which changes the transform by an entire function. If the Laplace transform of a nonnegative function $`f(y)`$ were analytic at its finite real abscissa $`\sigma_c`$, its Taylor series at a real $`\sigma_0>\sigma_c`$ sufficiently close to $`\sigma_c`$ would converge at some $`\sigma_0-h<\sigma_c`$. At that point its terms are $`\int_0^\infty e^{-\sigma_0y}(hy)^j f(y)\,dy/j!`$. By monotone convergence their convergent sum over all $`j`$ would equal $`\int_0^\infty e^{-(\sigma_0-h)y}f(y)\,dy`$, contradicting the definition of $`\sigma_c`$.
