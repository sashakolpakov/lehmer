# The first missing odd score from the value at one CM point

Let $`P`$ range over the monic minimal polynomials of nontorsion algebraic units. Write $`d=\deg P`$, let $`M(P)`$ be its Mahler measure, and let $`P^{[m]}`$ have as roots the $`m`$th powers of the roots of $`P`$, retaining multiplicities. Write $`\|\cdot\|_1`$ for the sum of absolute coefficients. Set

~~~math
 G_m=\min_P 2^d\|P^{[m]}\|_1,\qquad h=\inf_P\ln M(P).
~~~

For a fixed $`0<t\le\ln2`$, retain the odd indices $`S_t=\{m\ge1:m\text{ odd},\ G_m\ge e^{tm}\}`$. Put $`q=e^{2\pi iz}`$ and $`V_t(z)=q^{-1}\prod_{m\in S_t}(1-q^m)^{24}`$. The only point at which we test this product is $`z_*=(1+i)/4`$.

**Theorem.** Write $`D=\ln(8/|V_t(z_*)|)`$ and $`A=\mathop{\mathrm{Arg}}V_t(z_*)\in(-\pi,\pi]`$. If $`h\ge t`$, then $`V_t(z_*)=8`$. If $`h<t`$, let $`M`$ be the first omitted odd index. Then $`D>0`$, the sign of $`A`$ is $`(-1)^{(M-1)/2}`$, and rounding either expression below to the nearest odd integer gives $`M`$.

~~~math
 \frac1\pi\ln\frac{12}{D},\qquad
 \frac2\pi\ln\frac{24}{|A|}.
~~~

Indeed $`M(P)^m\le\|P^{[m]}\|_1\le2^d M(P)^m`$. The lower bound follows from Jensen's formula and the circle supremum, and the upper bound follows by multiplying the coefficient norms of the linear factors. Thus every odd index survives when $`h\ge t`$. If $`h<t`$, one polynomial with $`\ln M(P)<t`$ makes all sufficiently large indices fail. The first index survives because $`d\ge2`$, so $`M\ge3`$. [Odd score selector and its transition](../2026-12-16/where-the-odd-index-score-selector-ends-in-a-moving-window.md)

## The full modular product has value eight

For the set of all odds the product is $`v(z)=(\eta(z)/\eta(2z))^{24}=\Delta(z)/\Delta(2z)`$. The matrix with rows $`(1,0),(2,1)`$ sends $`i/2`$ to $`z_*`$ and preserves $`v`$. In fact the transformations of $`\Delta(z)`$ and $`\Delta(2z)`$ both have factor $`(2z+1)^{12}`$. For the denominator use the matrix with rows $`(1,0),(1,1)`$ acting on $`2z`$. [Modular transformation of the Dedekind eta function](https://dlmf.nist.gov/23.18.E5)

To evaluate $`v(i/2)`$, the eta product gives

~~~math
 |\eta(z/2)\eta((z+1)/2)\eta(2z)|=|\eta(z)|^3.
~~~

Indeed, with $`s=e^{\pi iz}`$, the factors at odd powers in the first two products combine as $`(1-s^n)(1+s^n)=1-s^{2n}`$. Together with the factors $`1-s^{4n}`$ in the third product these supply one full copy of $`\prod_{n\ge1}(1-s^{2n})`$. Even powers in the first two products supply the other two copies. The leading factors agree in modulus. Inversion gives $`\eta(i/2)=\sqrt2\,\eta(2i)`$, and the matrix with rows $`(1,0),(1,1)`$ gives $`|\eta((1+i)/2)|=2^{1/4}\eta(i)`$. Substituting at $`z=i`$ yields $`\eta(2i)/\eta(i)=2^{-3/8}`$, since eta is positive on the imaginary axis. Hence $`v(z_*)=v(i/2)=(2^{1/8})^{24}=8`$. [Eta product](https://dlmf.nist.gov/27.14.E12)

## Recovering the first omission

Let $`u=e^{-\pi/2}<0.21`$ and let $`E_t`$ be the set of omitted odds. At $`z_*`$ the nome is $`iu`$. Dividing out the omitted factors from the full product gives the absolutely convergent formulas

~~~math
 D=12\sum_{m\in E_t}\ln(1+u^{2m}),\qquad
 A=24\sum_{m\in E_t}(-1)^{(m-1)/2}\arctan(u^m).
~~~

The second sum initially gives the argument modulo $`2\pi`$. Since $`1\notin E_t`$, its absolute value is at most $`24u^3/(1-u^2)<1`$, which fixes the principal argument.

When $`E_t\ne\varnothing`$, its first term and a geometric majorant give

~~~math
 \frac{12u^{2M}}{1+u^{2M}}\le D\le \frac{12u^{2M}}{1-u^4}.
~~~

In the phase formula the tail after $`M`$ has absolute value at most $`24u^M u^2/(1-u^2)`$. The first term has magnitude at least $`24u^M(1-u^{2M}/3)`$, using $`\arctan s\ge s-s^3/3`$. It determines the sign. In particular

~~~math
 11e^{-\pi M}\lt D<13e^{-\pi M},\qquad
 22e^{-\pi M/2}<|A|<26e^{-\pi M/2}.
~~~

Each logarithmic estimate in the theorem is therefore within $`(2/\pi)\ln(12/11)<0.06`$ of $`M`$. For a certified upper bound $`D\le\delta`$, any first omission must satisfy $`M>\pi^{-1}\ln(11/\delta)`$. With $`|A|\le\delta`$ the bound is $`M>(2/\pi)\ln(22/\delta)`$.

An exact arithmetic criterion also follows. On a failed threshold, $`S_t`$ is finite and $`|V_t(z_*)|^2=X^{-1}\prod_{m\in S_t}(1+X^m)^{24}`$ at $`X=e^{-\pi}`$. This Laurent polynomial has a pole at zero and rational coefficients. Its value is transcendental since $`e^{-\pi}=(-1)^i`$ is transcendental by the Gelfond–Schneider theorem, taking $`\log(-1)=i\pi`$. Consequently algebraicity of the squared modulus at any single positive threshold would imply $`h\ge t`$. Whether the defect vanishes at any such threshold remains open.
