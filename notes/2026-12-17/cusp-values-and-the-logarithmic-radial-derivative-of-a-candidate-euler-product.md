# Rational cusp values and the radial derivative of a candidate Euler product

Let $`P`$ be the monic reciprocal minimal polynomial of a nontorsion algebraic unit, of even degree $`d`$ and constant term one. Write its roots as $`\alpha_j=\exp(h_j+2\pi i\theta_j)`$, and put $`H=\ln M(P)=\sum_j(h_j)_+`$ and $`V=\sum_j(h_j)_+^2`$, where $`x_+=\max(x,0)`$. For real $`u`$ define

~~~math
 F_u(q)=\prod_{n\ge1}P(e^u q^n),\qquad
 C_b(u)=\lim_{t\downarrow0}\frac1t\int_t^{2t}s\ln|F_u(\xi e^{-s})|\,ds
~~~

at any primitive $`b`$th root of unity $`\xi`$. The product converges locally uniformly in the disk. The radial average handles zeros of the product on the integration ray.

**Theorem.** The limit exists and depends only on $`b`$ and $`u`$. At $`u=0`$ it is

~~~math
 C_b(0)=\frac{V}{2}-\frac{\pi^2}{b^2}
              \sum_{j=1}^d B_2(\{b\theta_j\}),\qquad
 B_2(x)=x^2-x+\tfrac16 .                                              \tag{1}
~~~

The braces denote fractional part. Consequently the values at cusps of increasing denominator approach $`V/2`$, with error at most $`\pi^2d/(6b^2)`$. A fixed nonzero scalar modular form meromorphic at the cusps of a finite-index subgroup has corresponding cusp values of size $`O_f(b^{-2})`$. In the Salem case $`V=H^2`$. In general the radial perturbation recovers $`H`$ itself,

~~~math
 A(u):=\lim_{b\to\infty} C_b(u)=\frac12\sum_{j=1}^d(h_j+u)_+^2,
 \qquad A'(0)=H.                                                       \tag{2}
~~~

The derivative at each finite denominator is also an arithmetic quantity,

~~~math
 C_b'(0)=\frac1b\ln\left|\mathop{\mathrm{Res}}(P,T^b-1)\right|\ge0,
 \qquad C_b''(0)=\frac d2 .                                           \tag{3}
~~~

The positivity of the first derivative uses the nonzero integer resultant. The second derivative is independent of the measure. The order in (2) takes the radial limit first, then the denominator to infinity, and finally the derivative. The example below has $`V\to0`$ and $`H`$ bounded away from zero with no root-of-unity quotient between distinct conjugates.

## Computing the cusp value

For each residue $`a`$ modulo $`b`$, let $`f_a(v)=\ln|P(\xi^a e^{u-v})|`$. This is absolutely integrable on $`(0,\infty)`$. Its singularities are integrable logarithms at finitely many points, possibly including the endpoint, and it decays exponentially at infinity. In the terms with $`n\equiv a\bmod b`$, substitute $`v=ns`$ into the radial integral. The resulting kernel multiplying $`f_a(v)`$ is

~~~math
 \frac vt \sum_{\substack{v/(2t)\le n\le v/t\\n\ge1,\ n\equiv a\bmod b}} n^{-2}.
~~~

It is bounded by an absolute constant and converges to $`1/b`$ for every fixed $`v>0`$, by a Riemann sum on $`[1/2,1]`$. Absolute integrability with the same kernel justifies the sum and integral interchange. Dominated convergence and the identity $`P(T)=\prod_j(1-\alpha_j T)`$ now give

~~~math
 C_b(u)=\frac1{b^2}\sum_j I(e^{bu}\alpha_j^b),\qquad
 I(w)=\int_0^\infty \ln|1-we^{-v}|\,dv.                               \tag{4}
~~~

Indeed the product over the $`b`$ rotated arguments combines the factors for $`\alpha_j`$ into $`1-e^{bu}\alpha_j^b e^{-bv}`$.

For $`\lambda>0`$ split the integral for $`w=e^{\lambda+i\phi}`$ at $`v=\lambda`$. The part below the split contributes $`\lambda^2/2`$ and the integral of a logarithm with parameter of modulus at most one. Expand those logarithms using $`\ln|1-re^{i\phi}|=-\sum_{k\ge1}r^k\cos(k\phi)/k`$ for $`r<1`$. The integrated series converge absolutely. This gives

~~~math
 I(w)+I(w^{-1})=\frac{\lambda^2}{2}
                         -2\sum_{k\ge1}\frac{\cos(k\phi)}{k^2}.
~~~

For $`|w|=1`$ a single copy gives just the negative cosine sum. Pair reciprocal roots in (4) and use the Fourier series of $`B_2`$ to obtain (1). [Bernoulli Fourier series](https://dlmf.nist.gov/24.8.E1)

For the scalar modular comparison take $`\xi=e^{2\pi i a/b}`$ with $`(a,b)=1`$. A scaling matrix in $`\mathrm{SL}_2(\mathbb Z)`$ carrying infinity to $`a/b`$ sends $`a/b+is/(2\pi)`$ under its inverse to height $`2\pi/(b^2s)`$. If the leading cusp exponent is $`v/w`$ with cusp width $`w`$, the resulting cusp value is $`-4\pi^2v/(wb^2)`$. The weight factor contributes only $`O_f(|\ln s|)`$ to the logarithm at each fixed cusp representative. The finitely many cusp classes bound $`|v/w|`$ uniformly. Thus the limiting discrepancy between (1) and the cusp values of any fixed such form is precisely $`V/2`$ as the denominator grows. [Cusp expansions, Milne, chapter I](https://www.jmilne.org/math/CourseNotes/MF.pdf)

## Recovering the measure from the perturbation

The same split gives $`|I(w)-(\ln^+|w|)^2/2|\le3\zeta(2)=\pi^2/2`$ for all nonzero $`w`$. For $`|w|>1`$ the correction consists of twice the cosine sum at radius one and once at radius $`|w|^{-1}`$, each bounded by $`\zeta(2)`$. For $`|w|\le1`$ one sum suffices. Hence $`|C_b(u)-A(u)|\le\pi^2d/(2b^2)`$ uniformly in $`u`$. Differentiating the explicit $`A`$ proves (2). In particular there is a finite-denominator approximation, for each $`b\ge1`$,

~~~math
 \left|\frac b2\big(C_b(1/b)-C_b(-1/b)\big)-H\right|
                  \le \frac{(1+\pi^2)d}{2b}.                          \tag{5}
~~~

The finite difference for $`A`$ is the average of $`A'`$ on $`[-1/b,1/b]`$, and $`A'`$ is $`d`$-Lipschitz. Substitution of the uniform error at both endpoints gives (5).

For fixed $`w`$, changing variables in the integral gives $`I(e^s w)=\int_{-\infty}^s\ln|1-e^v w|\,dv`$. At $`u=0`$ all $`\alpha_j^b`$ differ from one. Differentiating (4) therefore gives the first identity in (3). The second derivative sums $`\Re(z/(z-1))`$ over $`z=\alpha_j^b`$. The two summands for $`z`$ and its inverse add to one. This proves (3) including at multiplicities in the powered roots.

## An obstruction even for candidates without torsion quotients

Take $`n=2^k`$ tending to infinity and

~~~math
 P_n(T)=T^{2n}-2T^{n+1}-8T^n-2T^{n-1}+1.
~~~

The shifted polynomial $`P_n(T+1)`$ is Eisenstein at two. Its reduction is $`T^{2n}`$, and its constant coefficient is $`P_n(1)=-10`$. Thus $`P_n`$ is irreducible, monic and reciprocal. A unit-circle root would require $`2\cos(n\theta)=8+4\cos\theta`$, which is impossible.

There is a unique root of maximum modulus, the positive real $`R=e^t`$ with $`2\cosh(nt)=8+4\cosh t`$. For $`n\ge2`$, $`\cosh(ns)-2\cosh s`$ is strictly increasing for $`s>0`$ and tends to infinity. For a root $`z=e^{s+i\theta}`$, the equation reads $`z^n+z^{-n}=8+2(z+z^{-1})`$. At $`s\ge t`$ the left side lies on the ellipse with semiaxes $`A=2\cosh(ns)`$ and $`B=2\sinh(ns)`$. In the norm $`\|(x,y)\|=\sqrt{(x/A)^2+(y/B)^2}`$ its norm is one. The right side has coordinates $`(8+a\cos\theta,b'\sin\theta)`$ with $`a=4\cosh s`$ and $`b'=4\sinh s`$. Since $`b'/B<a/A`$, its norm is at most $`(8+a)/A\le1`$, with equality only at $`s=t`$ and $`\theta=0`$ modulo $`2\pi`$. This proves the assertion. If distinct roots had root-of-unity quotient, a splitting-field automorphism carrying the first to $`R`$ would carry the second to a distinct root of modulus $`R`$. Therefore these polynomials satisfy the torsion-quotient exclusion.

For large $`n`$, $`t<1`$ and $`nt\le\mathop{\mathrm{arcosh}}(4+2\cosh1)`$, so each expanding logarithm $`s`$ is $`O(1/n)`$. The same equation gives $`2\cosh(ns)\ge|8+2(z+z^{-1})|\ge8-4\cosh t\ge3`$ eventually. Thus every expanding logarithm is also at least $`\mathop{\mathrm{arcosh}}(3/2)/n`$. Reciprocity gives exactly $`n`$ expanding roots. It follows that $`H`$ is bounded above and bounded away from zero, while $`V`$ is bounded above and below by positive absolute multiples of $`1/n`$.

For this family the measure exceeds the degree-ten benchmark for all sufficiently large $`n`$. The example rules out a uniform lower bound on $`V`$ over the whole structural class. A positive lower bound on the derivative in (2) over the candidates that could improve the benchmark remains open. [Root-powering law and the benchmark comparison](root-powering-in-the-euler-product-and-an-eta-factor-that-excludes-a-first-drop.md)
