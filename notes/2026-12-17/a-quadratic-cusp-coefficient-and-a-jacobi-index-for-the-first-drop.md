# A quadratic cusp coefficient and a Jacobi index for the first drop

For each positive integer $`j`$, let $`G_j`$ be the minimum of $`2^{\deg P}\lVert P^{[j]}\rVert_1`$ over minimal polynomials of nontorsion algebraic units. The polynomial $`P^{[j]}`$ has the $`j`$th powers of the roots, with multiplicity, and the norm is the sum of the absolute coefficients. Define

~~~math
 c_m=(G_{64m^6}/1024)\bmod 2,\qquad S=\{m\ge1:c_m=1\},\qquad
 V(q)=q^{-30}\prod_{m\in S}(1-q^m)^{24}.
~~~

The score quotient is integral. The arithmetic input about these *unrestricted* minima is that if the degree-ten benchmark $`\tau_0=1.1762808\ldots`$ persists, $`S`$ consists of all positive integers prime to 31. If any nontorsion unit has smaller measure, $`S`$ is finite and contains 1. More precisely, with $`M`$ its first missing positive index prime to 31 and $`b=(17/6)^{1/6}`$, it contains every eligible index below $`M`$ and only eligible indices below $`bM`$. [Proof of the arithmetic alternatives and the transition bound](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md) · [Normalization of the Euler product](../2026-12-16/a-symmetric-modular-equation-for-the-first-drop-product-and-its-square-argument.md)

## One integer from one cusp

Set $`f(t)=\log V(e^{-t})`$ for $`t>0`$. Write $`Tf(t)=f(2t)`$ and $`L=(T-\tfrac12)(T-1)^2(T-2)`$. Then the limit exists and is integer-valued.

~~~math
 I=\lim_{t\downarrow0}\frac{Lf(t)}{63t^2}
   =\begin{cases}
     0,&\text{if the degree-ten benchmark persists},
     \\ \displaystyle\sum_{m\in S}m^2,&\text{if a smaller measure exists}.
   \end{cases}                                                        \tag{1}
~~~

In particular, proving $`\liminf_{t\downarrow0}Lf(t)/(63t^2)<1`$ would prove persistence. Along one sequence it suffices to bound this expression by $`1-\epsilon`$ for some fixed $`\epsilon>0`$. All five radii in the expression are fixed multiples of $`t`$, with no degree cutoff or fitted constants. An effective upper bound $`I\le B`$ would restrict a putative first omission to the finite set of $`M`$ satisfying $`\sum_{m<M,\,31\nmid m}m^2\le B`$. Uniformly over a late first omission,

~~~math
 \left(\frac{10}{31}-O(M^{-1})\right)M^3
 \le I\le
 \left(\frac{10}{31}\sqrt{17/6}+O(M^{-1})\right)M^3.                 \tag{2}
~~~

Indeed the sum of the squares of positive integers below $`x`$ prime to 31 is $`(10/31)x^3+O(x^2)`$.

For the proof of (1), in the persistence case $`V=\Delta(z)/\Delta(31z)`$ with $`q=e^{2\pi iz}`$ and $`\Delta=\eta^{24}`$. At $`z=it/(2\pi)`$ the modular inversion of $`\Delta`$ gives

~~~math
 f(t)=12\log31-\frac{4\pi^2(1-1/31)}t
           +24\exp\left(-\frac{4\pi^2}{31t}\right)
           +O\left(\exp\left(-\frac{8\pi^2}{31t}\right)\right).
~~~

Both elementary terms are annihilated by $`L`$. At a drop, for each of the finitely many $`m`$ in $`S`$,

~~~math
 \log(1-e^{-mt})=\log(mt)-\frac{mt}{2}+
         \frac{m^2t^2}{24}-\frac{m^4t^4}{2880}+O_m(t^6).
~~~

This follows from $`1-e^{-x}=xe^{-x/2}\sinh(x/2)/(x/2)`$. The double root of $`L`$ at 1 kills the constant and $`\log t`$, and the root at 2 kills the linear term, including the normalization $`30t`$. Finally $`Lt^2=63t^2`$, proving (1). The Taylor expansion in the finite branch is taken after fixing $`S`$. [Dedekind eta inversion](https://dlmf.nist.gov/23.18.E5)

There is also a sign criterion once the quadratic term itself is removed. With $`H=(T-4)L`$, the first nonzero term of $`Hf(t)`$ after a drop is

~~~math
 -\frac{(16-4)(16-\tfrac12)(16-1)^2(16-2)}{120}
       \left(\sum_{m\in S}m^4\right)t^4 .
~~~

It is strictly negative. Under persistence the leading term of $`Hf(t)`$ is $`24\exp(-4\pi^2/(31\cdot32t))>0`$. The term at the largest of the six radii dominates the other exponential errors. Consequently nonnegativity along even one sequence tending to zero is equivalent to persistence. If fewer evaluations matter, $`f(2t)-f(t)/2`$ tends to $`6\log31`$ under persistence and to $`-\infty`$ after a drop. The higher differences extract the integer in (1) and retain a sign test even after removing that integer.

## The same integer is a Jacobi index

Suppose a first drop occurs. Take the odd Jacobi theta function $`\vartheta(\omega,u)`$ in the normalization with leading term $`Q^{1/8}(y^{1/2}-y^{-1/2})`$, where $`Q=e^{2\pi i\omega}`$ and $`y=e^{2\pi iu}`$. Form the finite theta block

~~~math
     J(\omega,u)=\prod_{m\in S}\vartheta(\omega,mu)^{24}.
~~~

It is a holomorphic Jacobi form of weight $`12|S|`$ and index $`12I`$. Indeed dilation in the elliptic variable by $`m`$ multiplies the theta index $`1/2`$ by $`m^2`$, and the 24th powers remove the theta multiplier. Multiplication preserves holomorphy and adds weights and indices. Its first Fourier coefficient in the independent nome $`Q`$ is

~~~math
 [Q^{3|S|}]J
   =y^{-12\sum_{m\in S}m}\prod_{m\in S}(1-y^m)^{24}
   =y^{30-12\sum_{m\in S}m}V(y).
~~~

On every smooth elliptic curve with period ratio $`\omega`$, each point of exact order $`a`$ has vanishing order $`24\,\#\{m\in S:a\mid m\}`$. This follows from the simple zeros of the odd theta function at lattice points. The total degree of the zero divisor is $`24\sum_{m\in S}m^2=24I`$. Thus $`I`$ is one twenty-fourth of the divisor degree. The Jacobi form uses a second variable. Its existence in the finite branch is compatible with a smaller measure. [Gritsenko, Skoruppa and Zagier, *Theta blocks*](https://ems.press/journals/jems/articles/14297885)

The remaining inequality concerns the actual score minima. For example, truncating the level-31 product at any eligible index gives a finite product matching an arbitrarily long initial coefficient range and converging to the modular product on every compact subset of the punctured disk. Nevertheless its quadratic cusp coefficient is the sum of the retained squares, which grows cubically in the truncation point. These truncations explain why agreement on a finite range alone cannot give $`I<1`$.
