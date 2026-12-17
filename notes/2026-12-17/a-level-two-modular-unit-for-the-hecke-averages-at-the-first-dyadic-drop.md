# A level-two modular unit for the Hecke averages at the first dyadic drop

Let $`G_n`$ be the minimum of $`2^{\deg P}\|P^{[n]}\|_1`$ over minimal polynomials of nontorsion algebraic units. The roots of $`P^{[n]}`$ are the $`n`$th powers of the roots of $`P`$ with multiplicity, and the coefficient norm sums absolute values. Let $`D`$ be the first width among $`64,128,256,\dots`$ where this minimum is strictly smaller than the score of the degree-ten Lehmer polynomial. When such a width exists put $`J=\log_2(D/64)`$. The three certified widths give $`J\ge3`$. For $`m=2^v u`$ with $`u`$ odd, let $`\eta_m`$ be the bit $`(G_{64\cdot2^v u^4}/1024)\bmod2`$. Along powers of two these bits are all one up to and excluding $`2^J`$, then all zero. They are all one if the benchmark persists. [Integer scores, parity and permanence of a drop](the-critical-period-at-the-original-dyadic-first-drop.md#which-widths-the-bits-detect)

Form the parity Lambert series and its successive normalized Hecke averages,

~~~math
 A(z)=\frac54+\sum_{m\ge1}m\eta_m\frac{q^m}{1-q^m},\qquad
 c_j=[q]\,(T_2/3)^j A,\qquad
 D_A(w)=\sum_{j\ge1}(c_{j-1}-c_j)w^j,\qquad q=e^{2\pi iz}.
~~~

Here $`T_2`$ acts on Fourier coefficients by $`a_n\mapsto a_{2n}+2a_{n/2}`$ at positive indices, with the second term zero for odd $`n`$. This formula defines the averages for either outcome of the minimization. Under persistence $`A=(31E_2(31z)-E_2(z))/24`$, a weight-two modular form of level 31. [Benchmark parity](the-critical-period-at-the-original-dyadic-first-drop.md#which-widths-the-bits-detect) · [Hecke operators on Fourier expansions](https://wstein.org/books/modform/level_one.html)

**Theorem.** Put $`t(z)=64\Delta(2z)/\Delta(z)`$ and $`w(z)=3t(z)/(\sqrt2(1+t(z)^2))`$, where $`\Delta`$ is the modular discriminant. The germ $`D_A(w(z))`$ at the infinity cusp extends to the whole modular curve $`X_0(2)`$. Under persistence it vanishes identically. After a first drop it is exactly

~~~math
                          2^{J/2}t(z)^J .
~~~

Its divisor is $`J[\infty]-J[0]`$. The *same level* accommodates every possible first width through the pole order at zero. The series in $`w`$ itself converges at $`w_*=3/(2\sqrt2)`$, the value at the Fricke fixed point. At this argument its sum is zero under persistence and at least $`2\sqrt2`$ after a drop.

## The generating function in the number of Hecke averages

Write $`e_v=\eta_{2^v}`$. The coefficient of $`A`$ at $`2^v`$ is $`b_v=\sum_{r=0}^v2^r e_r`$. Taking $`b_{-1}=0`$ gives

~~~math
                    3b_v-b_{v+1}-2b_{v-1}=2^{v+1}(e_v-e_{v+1}).
~~~

Only powers of two enter $`c_j`$. When every $`e_v=1`$ this difference vanishes. After a drop the only nonzero difference occurs at $`v=J-1`$ and equals $`2^J`$.

Write $`x=w/3`$ and $`C(x)=(1-\sqrt{1-4x})/(2x)`$. In the resolvent of $`T_2/3`$, walks on the indices $`v\ge0`$ have upward weight $`x`$ and downward weight $`2x`$. An excursion from a height back to it while staying above it has series $`C(2x^2)`$. A walk ending at $`v`$ decomposes at its last upward crossing of each of the first $`v`$ levels, so its series is $`x^v C(2x^2)^{v+1}`$. Applying this at $`J-1`$ to the displayed difference multiplies the walk series by $`2^Jw/3`$. Consequently

~~~math
 D_A(w)=\Phi(w)^J,\qquad
 \Phi(w)=2x C(2x^2)=\frac{3-\sqrt{9-8w^2}}{2w},
 \qquad w=\frac{3\Phi}{2+\Phi^2}.
~~~

In particular the first nonzero coefficient occurs at $`j=J`$, where it equals $`(2/3)^J`$. At $`w=2/3`$ the sum is $`2^{-J}=64/D`$. [Catalan walk formula for the unthresholded scores](hecke-averages-of-the-minimum-scores-and-the-radius-of-their-generating-function.md#the-generating-function-at-the-prime-two)

The quotient $`t`$ is a modular unit of level two. It has a simple zero at infinity by the discriminant product and satisfies $`t(-1/(2z))=1/t(z)`$ by $`\Delta(-1/z)=z^{12}\Delta(z)`$. The two cusps of $`X_0(2)`$ are zero and infinity. Thus it has a simple pole at zero and no other zeros or poles. Near infinity the small solution of $`w=3\Phi/(2+\Phi^2)`$ is $`\Phi=\sqrt2\,t`$. This proves the modular identity and the divisor statement. At $`z=i/\sqrt2`$ the positive real value of $`t`$ is one. Since $`\Phi`$ has nonnegative coefficients and increases to $`\sqrt2`$ as $`w\uparrow w_*`$, its series and every finite power converge there by monotone convergence. [Discriminant and modular transformations](https://www.jmilne.org/math/CourseNotes/MF.pdf)

There is a distinction between the value inside the disk and the boundary tail. Write $`a_j=c_{j-1}-c_j`$. Lagrange inversion of $`\Phi=w(2+\Phi^2)/3`$ gives, for $`j\ge J`$ with $`j-J`$ even,

~~~math
                 a_j=\frac{J}{j}\binom{j}{(j+J)/2}
                         \frac{2^{(j+J)/2}}{3^j} .
~~~

All other coefficients vanish. For fixed $`J`$ on the indicated parity, Stirling's formula gives $`j^{3/2}w_*^j a_j\to J2^{J/2}\sqrt{2/\pi}`$. Hence the unweighted boundary sum is finite on both branches. Convergence of $`\sum_{j\ge1}\sqrt j\,w_*^j a_j`$ would exclude every drop. An independent estimate of this boundary sum for the actual bits remains open.

## Applying the same modular unit to a positive gap

For $`\lambda>0`$, replace $`e_v`$ by the indicator that $`s_v=(\ln G_{64\cdot2^v})/(64\cdot2^v)\ge\lambda`$. Only the coefficients $`b_v`$ enter, so bits away from the powers of two may be set to zero in this version. Let $`D_\lambda(w)`$ denote the resulting series. The scores $`s_v`$ decrease strictly to $`h=\inf_P\ln M(P)`$. For $`0<\lambda<s_0`$ the same calculation gives $`D_\lambda(w_*)=0`$ if $`h\ge\lambda`$ and $`D_\lambda(w_*)=2^{J_\lambda/2}`$ otherwise, where $`J_\lambda`$ is the first index with $`s_v<\lambda`$. [Dyadic score bounds](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

If $`h=0`$ the unconditional degree-height bound gives $`s_v\gg(\ln v/v)^3`$ for large $`v`$. Thus $`J_\lambda\to\infty`$ as $`\lambda\downarrow0`$, and $`s_{J_\lambda}<\lambda`$ implies first $`J_\lambda\gg\lambda^{-1/3}`$ and then $`J_\lambda\gg\lambda^{-1/3}\ln(1/\lambda)`$. In particular

~~~math
            \ln D_\lambda(w_*)\gg\lambda^{-1/3}\ln(1/\lambda).
~~~

A bound $`D_\lambda(w_*)\le(1/\lambda)^C`$ with fixed $`C>0`$ along any sequence $`\lambda\downarrow0`$ would therefore imply a positive gap. This is a bound at one fixed point of one fixed modular curve. The level and transformation law alone allow arbitrary pole order $`J_\lambda`$. [Unconditional lower bound for the dyadic scores](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes)
