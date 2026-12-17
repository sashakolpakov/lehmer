# Jacobi inversion at the real cusp of a Salem Euler product

Let $`P`$ be the minimal polynomial of a Salem number $`e^H`$, of degree $`2s`$. Its real roots are $`e^{\pm H}`$, and its remaining roots are the pairs $`e^{\pm 2\pi i\theta_j}`$, with $`0\lt\theta_j\lt 1/2`$ for $`1\le j\lt s`$. Write $`F_P(q)=\prod_{n\ge1}P(q^n)`$. The constant term of $`P`$ is one, so the product converges locally uniformly in the open unit disk. Set $`B_2(x)=x^2-x+1/6`$ and

~~~math
 C_P=\frac{H^2}{2}-\frac{\pi^2}{3}-2\pi^2\sum_{j=1}^{s-1}B_2(\theta_j).
~~~

For every $`t>0`$ Jacobi inversion gives

~~~math
 F_P(e^{-t})=
 \frac{2}{\sqrt{|P(1)|}}\exp\!\left(\frac{st}{12}+\frac{C_P}{t}\right)
 \sin\!\left(\frac{\pi H}{t}\right)
 \prod_{j=1}^{s-1}\big(1-e^{-4\pi^2\theta_j/t}\big) R_P(t).
~~~

Here $`R_P(t)>0`$ and, with an absolute implied constant,

~~~math
 |\log R_P(t)|\ll s e^{-2\pi^2/t}\qquad(0\lt t\le1).
~~~

The identity holds at the zeros themselves. Retaining the displayed angular factors permits their arguments to approach zero with the degree. For each fixed $`P`$, their product times $`R_P(t)`$ is $`1+O_P(e^{-\kappa_P/t})`$ for some $`\kappa_P>0`$.

## Inverting the factors

For $`a=H`$ or $`a=2\pi i\theta_j`$ write $`K_a(t)=\prod_{n\ge1}(1-e^{a-nt})(1-e^{-a-nt})`$ and $`Q=e^{-4\pi^2/t}`$. The single-pair identity is

~~~math
 K_a(t)=\exp\!\left(\frac{t}{12}+\frac{a^2/2-\pi^2/3}{t}\right)
 \frac{\sin(\pi a/t)}{\sinh(a/2)}
 \prod_{n\ge1}\big(1-e^{2\pi i a/t}Q^n\big)\big(1-e^{-2\pi i a/t}Q^n\big).
~~~

Indeed, put $`\tau=it/(2\pi)`$, $`z=ia/(2\pi)`$ and $`q=e^{2\pi i\tau}`$. Jacobi's product gives $`\theta_1(\pi z\mid\tau)/\eta(\tau)=2q^{1/12}\sin(\pi z)K_a(t)`$. Inversion sends $`(z,\tau)`$ to $`(z/\tau,-1/\tau)`$ with $`z/\tau=a/t`$. The multiplier for the quotient, when expressing its original value through the transformed value, is $`i\exp(-\pi iz^2/\tau)`$. Substituting the product at the transformed arguments proves the identity. [Jacobi product](https://dlmf.nist.gov/20.5.E1) · [Theta inversion](https://dlmf.nist.gov/20.7.E30) · [Eta transformation](https://dlmf.nist.gov/23.18.E5)

The real pair contributes the sine in the theorem and the factors $`|1-e^{2\pi i H/t}Q^n|^2`$ to $`R_P(t)`$. For $`a=2\pi i\theta`$, the sine divided by $`\sinh(a/2)`$ becomes $`\sinh(2\pi^2\theta/t)/\sin(\pi\theta)`$. Its positive exponential combines with the Gaussian to give the term $`-2\pi^2 B_2(\theta)/t`$. Its other term gives $`1-Q^\theta`$. The factors left in $`R_P(t)`$ for this pair are $`(1-Q^{n-\theta})(1-Q^{n+\theta})`$. Finally $`|P(1)|=4\sinh^2(H/2)\prod_j 4\sin^2(\pi\theta_j)`$ gives the constant. Every residual logarithm has absolute value at most a constant times $`Q^{n-1/2}`$ for $`t\le1`$. Summing the geometric series proves the uniform bound.

## Distance from scalar modular forms

In the coordinate $`u=1/t`$, all positive zeros occur at $`u=k/H`$ for positive integers $`k`$, and each is simple. After removing the exponential and the constant, the radial value is asymptotic to $`\sin(\pi H u)`$ with an exponentially decaying additive error for fixed $`P`$. In this normalization the best limiting mean squared error among fixed scalar modular forms is exactly $`1/2`$.

More precisely, let $`W_P(u)=(\sqrt{|P(1)|}/2)\exp(-s/(12u)-C_Pu)`$. Let $`f`$ range over scalar modular forms of integral weight and trivial character on fixed congruence subgroups, meromorphic at the cusp zero, including the zero form. Then

~~~math
 \inf_f\liminf_{U\to\infty}\frac1U\int_U^{2U}
 \left|W_P(u)\left[F_P(e^{-1/u})-f\!\left(\frac{i}{2\pi u}\right)\right]\right|^2du
 =\frac12.
~~~

Indeed, a nonzero form of weight $`k`$ has radial behavior $`A u^k e^{-4\pi^2\nu u/w}(1+O_f(e^{-4\pi^2u/w}))`$, where $`A\ne0`$, $`w`$ is the cusp width and $`\nu`$ is its first Fourier index there. Thus the normalized model tends to a complex constant or diverges in modulus. In the constant case the mean squared difference tends to $`1/2`$ plus the squared modulus of the constant by integration of the sine over $`[U,2U]`$. The zero model attains the infimum. [Fourier expansion at a cusp](https://wstein.org/books/modform/modform/modform.html)

The sine frequency involves the log measure $`H`$ of this individual Salem polynomial. A positive lower bound on that frequency uniform over Salem polynomials remains open. The unrestricted score minimizes over polynomials at every width and also includes other reciprocal signatures. Its level-two modular approximation has a separate error term. [Modular comparison for the unrestricted scores](the-sharp-error-of-modular-approximation-for-the-ordinary-score-series.md)
