# Reading the dyadic first drop from curvature at the level-two fixed point

Let $`G_n`$ be the minimum of $`2^{\deg P}\|P^{[n]}\|_1`$ over monic minimal polynomials of nontorsion algebraic units. Here $`P^{[n]}`$ raises the roots to their $`n`$th powers with multiplicity, and the norm is the sum of absolute coefficients. Set $`n_j=64\cdot2^{j-1}`$ for $`j\ge1`$. Write $`P_0(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1`$ and retain $`j`$ when $`G_{n_j}=2^{10}\|P_0^{[n_j]}\|_1`$. The dyadic persistence theorem says the retained indices are exactly $`1\le j<J`$, allowing $`J=\infty`$. A finite $`J`$ exists exactly when some nontorsion unit has smaller measure than $`P_0`$. [Arithmetic persistence and the certified prefix](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

Assign one distinct partition part of size $`j`$ to each retained index. With $`q=e^{2\pi iz}`$ put

~~~math
 F(z)=e^{2\pi iz/24}\prod_{j\ {\rm retained}}(1+q^j),\qquad
 F_\infty(z)=\frac{\eta(2z)}{\eta(z)} .
~~~

The eta product formula gives this $`F_\infty`$ when all indices survive. If $`J`$ is finite, the partition products after removal of the leading monomial first differ in the coefficient of $`q^J`$, by one. The raw score series $`\sum G_n q^n`$ is a different function. [Obstruction to a meromorphic modular model for the raw scores](../2026-12-16/why-the-integer-score-series-has-no-meromorphic-modular-model.md) · [Eta product and modular discriminant](https://dlmf.nist.gov/27.14#iv)

Parameterize the imaginary axis by $`z(s)=i e^s/\sqrt2`$ for real $`s`$. The level-two Fricke involution $`z\mapsto-1/(2z)`$ exchanges $`z(s)`$ and $`z(-s)`$. Define its logarithmic error

~~~math
 E(s)=-\ln\!\bigl(\sqrt2\,F(z(s))F(z(-s))\bigr),\qquad a=\pi\sqrt2 .
~~~

**Theorem.** If every width survives then $`E(s)=0`$ identically. After a first drop, $`E(0)>0`$, its minimum is attained uniquely at zero, and one relative second derivative recovers the exact index by rounding.

~~~math
 J=\left\lfloor \frac1a\sqrt{\frac{E''(0)}{E(0)}}+\frac12\right\rfloor .
 \tag{1}
~~~

In particular an independent bound $`E''(0)\le B E(0)`$ yields the finite cutoff $`J<\tfrac12+\sqrt B/a`$ for any possible first drop. The inequality also makes sense on the full modular branch. The derivative uses logarithmic height $`s`$.

The three certified widths 64, 128 and 256 give $`J\ge4`$ in the finite case. Thus a single independently proved inequality $`E''(0)\le(49\pi^2/2)E(0)`$ would already rule out a drop, since the proof of (1) gives $`E''(0)>a^2(J-1/2)^2 E(0)`$. The constant uses only that three-width prefix.

## Transformation and rounding

The eta transformation gives $`F_\infty(z)F_\infty(-1/(2z))=2^{-1/2}`$ on the imaginary axis. With $`f(u)=\ln(1+e^{-u})`$ this gives the exact positive tail after a first drop,

~~~math
 E(s)=\sum_{j\ge J}\bigl(f(aj e^s)+f(aj e^{-s})\bigr).
 \tag{2}
~~~

The sum can be differentiated twice locally uniformly. Each summand strictly increases for $`s>0`$. To see this put $`u=aj e^s`$, $`v=aj e^{-s}`$. The derivative is $`v/(1+e^v)-u/(1+e^u)`$. The derivative of $`\ln(1+e^t)`$ is at least $`1/2`$ for $`t\ge0`$, and $`(u-v)/2=aj\sinh s>2s=\ln(u/v)`$. Hence $`(1+e^u)/(1+e^v)>u/v`$. Evenness proves the minimum assertion. [Dedekind eta transformation](https://dlmf.nist.gov/23.18#E5)

The ratio $`E''(0)/E(0)`$ is the weighted mean, with weights $`f(aj)`$ over $`j\ge J`$, of the values $`K(aj)`$ where

~~~math
 K(u)=\frac{u^2 f''(u)+u f'(u)}{f(u)}
 =\frac{x}{\ln(1+x)}
   \left(\frac{u^2}{(1+x)^2}-\frac{u}{1+x}\right),\qquad x=e^{-u}.
~~~

For $`u\ge a>4`$ the bracket is positive. Using $`x/(1+x)\le\ln(1+x)\le x`$ gives

~~~math
 u^2-u-2u^2e^{-u}\ \le K(u)\le u^2 .
~~~

The lower bound strictly exceeds $`(u-a/2)^2`$. Indeed $`u e^{-u}<1/8`$, and $`(a-5/4)u>a^2/4`$. Consequently the weighted mean exceeds $`a^2(J-1/2)^2`$.

For the other direction put $`r=e^{-a}<1/50`$. The weight at $`J+h`$ divided by the weight at $`J`$ is at most $`(1+r)r^h`$. The weighted mean of $`j^2`$ is thus at most

~~~math
 J^2+(1+r)\sum_{h\ge1}(2Jh+h^2)r^h
 =J^2+\frac{2J(1+r)r}{(1-r)^2}+
       \frac{(1+r)^2r}{(1-r)^3}
 \lt (J+1/2)^2 .
~~~

Together the two strict inequalities give (1). At the fixed point the error itself lies between $`2r^J/((1+r)(1-r))`$ and $`2r^J/(1-r)`$ by the logarithm inequalities and geometric summation. An absolute tolerance at this point therefore accommodates arbitrarily late truncations even though their relative curvature grows quadratically.

## Thresholds for a positive measure gap

Fix $`\lambda>0`$ and retain $`j`$ when $`s_j=(\ln G_{n_j})/n_j\ge\lambda`$. The inequality $`G_{2n}\le2^{-d}G_n^2`$ from any degree-$`d`$ minimizer makes $`s_j`$ strictly decreasing. Its limit is $`H_*=\inf_P\ln M(P)`$, by $`2^{\deg P}M(P)^n\le2^{\deg P}\|P^{[n]}\|_1\le4^{\deg P}M(P)^n`$. Thus the theorem applies verbatim, with $`J_\lambda=\infty`$ precisely when $`H_*\ge\lambda`$. This version is independent of the degree-ten benchmark.

If $`H_*=0`$, the uniform dyadic score bound gives $`s_j\gg(\ln j/j)^3`$ for large $`j`$. Then $`J_\lambda`$ is finite and tends to infinity as $`\lambda\downarrow0`$. The strict inequality $`s_{J_\lambda}<\lambda`$ implies first $`J_\lambda\gg\lambda^{-1/3}`$ and then $`J_\lambda\gg\lambda^{-1/3}\ln(1/\lambda)`$. Applying (1) yields

~~~math
 \frac{E_\lambda''(0)}{E_\lambda(0)}
       \gg \lambda^{-2/3}\ln^2(1/\lambda).
 \tag{3}
~~~

Hence if $`B(\lambda)=o(\lambda^{-2/3}\ln^2(1/\lambda))`$ gives $`E_\lambda''(0)\le B(\lambda)E_\lambda(0)`$ along a sequence $`\lambda\downarrow0`$, there is a positive measure gap. The missing input is an upper estimate for the relative curvature from the minimizing polynomials. The transformation law proves (1) for every truncation and by itself supplies no upper bound on its index. [Unconditional lower bound on the unrestricted scores](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes)
