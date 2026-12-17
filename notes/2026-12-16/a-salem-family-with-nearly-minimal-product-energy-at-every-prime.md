# A Salem family with nearly minimal product energy at every prime

Let $`f(X)=X^3-X-1`$, $`g(X)=1-X^2-X^3`$ and $`F_N(X)=X^Nf(X)+g(X)`$ for $`N\ge1`$. Let $`P`$ be any monic nonconstant factor of $`F_N`$ in $`\mathbb Z[X]`$, of degree $`d`$. For each rational prime $`\ell`$, count the roots of $`\bar P`$ in $`\overline{\mathbb F}_\ell`$ with multiplicity and let $`\mu_\ell`$ assign mass $`1/d`$ to each occurrence. On the multiplicative group of any finite splitting field, with counting measure and multiplicative convolution, one has

~~~math
 \frac1d\le
 \frac{\|\mu_\ell*\mu_\ell\|_2^2}{\|\mu_\ell\|_2^2}
 \le\frac{49}{d}.
~~~

Every sufficiently large $`N\equiv2\pmod{360}`$ gives a Salem polynomial $`P=F_N/(X+1)`$ of degree $`d=N+2`$. Its Mahler measure converges to the plastic number, the real root of $`X^3-X-1`$. Its distinct complex roots have nontorsion quotients. Indeed an embedding sending one of two distinct roots to the unique expanding root sends the other to a root of strictly smaller modulus. Thus the upper bound tends to zero simultaneously at every prime even for reciprocal, power-degree-preserving units of bounded measure. [Salem factor on the progression](../../research/lehmer-mahler-measure/arithmetic-gaps-in-the-spectrum-of-coplanar-returns.md) · [Plastic-number limit for the two branches](../../research/lehmer-mahler-measure/primitive-units-in-salem-boyd-families.md)

## Product representations and multiplicities

Work in an algebraic closure of $`\mathbb F_\ell`$. The reductions of $`f,g`$ are coprime in every characteristic. Indeed $`f+g=-X(X+1)`$ and $`f(0)=f(-1)=-1`$. No root of $`F_N`$ is zero or a pole of $`h=-g/f`$, and every root satisfies $`x^N=h(x)`$. This rational function has degree three and satisfies $`h(U)h(1/U)=1`$.

For $`t\ne0`$, the rational function $`h(U)h(t/U)`$ has degree at most six. If it is constant, then $`h(tV)/h(V)`$ is constant by taking $`V=1/U`$. Its value at zero is one. The equality $`h(tV)=h(V)`$ preserves the full finite pole divisor, with multiplicities. Thus $`f(tV)=t^3 f(V)`$. Comparing the constant and linear coefficients gives $`t^3=t^2=1`$, hence $`t=1`$ in every characteristic. For each $`t\ne0,1`$, every ordered pair of roots with $`xy=t`$ therefore gives a solution $`U=x`$ of the nonconstant equation

~~~math
                     h(U)h(t/U)=t^N.
~~~

It has at most six distinct solutions, including in positive characteristic.

Each root of $`F_N`$ has multiplicity at most seven modulo every prime. At poles of a rational function with pole order $`j`$ prime to $`\ell`$, its logarithmic derivative has a simple pole. The cubic $`f`$ always has a root of order prime to $`\ell`$, since only $`\ell=3`$ divides its degree and $`f'=-1`$ in characteristic three. This root is nonzero and $`g`$ is nonzero there. Thus $`U h'(U)-Nh(U)`$ is a nonzero rational function: otherwise $`U h'/h`$ would be the constant $`N`$. Its numerator over $`f^2`$ has degree at most six. At any root $`x`$ of $`F_N`$ of multiplicity $`m`$, the rational function $`Q(U)=U^N-h(U)`$ vanishes to order $`m`$. The identity $`UQ'-NQ=Nh-Uh'`$ forces a zero of order at least $`m-1`$ in that numerator. This proves $`m\le7`$, also for each factor $`P`$. [Multiplicity estimate on the plastic progression](../../research/lehmer-mahler-measure/arithmetic-gaps-in-the-spectrum-of-coplanar-returns.md#uniform-global-comparison-on-the-plastic-progression)

## The energy bound

Write $`m_x`$ for the multiplicities of the distinct roots of $`\bar P`$, $`S=\sum_x m_x^2`$ and $`A_t=\sum_{xy=t}m_xm_y`$. The number of ordered pairs with $`xy=t`$ is at most six for $`t\ne1`$. Cauchy–Schwarz gives

~~~math
 \sum_{t\ne1} A_t^2\le6\sum_{x,y}m_x^2m_y^2=6S^2,
 \qquad A_1\le S.
~~~

The second estimate uses that inversion permutes the ambient group, with masses zero off the support. On the other hand $`\sum_t A_t^2\ge\sum_{x,y}m_x^2m_y^2=S^2`$ by retaining equal ordered pairs. The normalized energy is $`\sum_t A_t^2/(d^2S)`$. The assertion now follows from $`d\le S\le7d`$. Young's inequality gives the same upper bound for $`\|\mu_\ell^{*j}\|_2^2/\|\mu_\ell\|_2^2`$ simultaneously for every $`j\ge2`$, even when $`j`$ depends on $`d`$ and $`\ell`$.

This family rules out a uniform positive lower bound for residual energy based only on reciprocity, irreducibility, preservation of the degree under powering, and bounded Mahler measure. Its limiting measure exceeds the degree-ten benchmark. Proving a lower bound for winners below that benchmark, or otherwise excluding a sequence of them with measure tending to one, remains open. [All-prime energy bound for a hypothetical small-measure sequence](three-term-progressions-and-the-product-energy-of-residue-roots.md)
