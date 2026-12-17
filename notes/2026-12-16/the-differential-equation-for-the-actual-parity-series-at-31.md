# The differential equation for the actual parity series at 31

Let $`G_n`$ minimize $`2^{\deg P}\|P^{[n]}\|_1`$ over minimal polynomials of nontorsion algebraic units, with the powered roots counted with multiplicity. Take the bits of the **actual** minimum,

~~~math
 c_m=(G_{64m^6}/1024)\bmod 2,\qquad
 L(q)=\frac54+\sum_{m\ge1}c_m\frac{m q^m}{1-q^m},\qquad
 \Theta=q\frac{d}{dq}.
~~~

Their support lies in $`I=\{m\ge1:31\nmid m\}`$. If the benchmark persists, the support equals $`I`$. After a strict drop it is divisor closed, contains all eligible indices below the first omission $`M`$, omits $`M`$ itself, and lies in $`[1,bM)`$, where $`b=(17/6)^{1/6}<2`$. [Arithmetic implications for the sharp selector](../2026-12-15/the-hecke-relation-at-two-for-the-first-drop-generating-function.md)

For every $`k\ge1`$, without deciding which case occurs,

~~~math
 \Theta^{30\cdot31^{k-1}}L(q)\equiv L(q)-L(q^{31})\pmod{31^k}.
~~~

Indeed $`a_n=[q^n]L=\sum_{m\mid n}m c_m`$ for $`n\ge1`$, so $`a_{31n}=a_n`$ exactly. On indices prime to 31 the multiplier on the left is one modulo $`31^k`$ by Euler's theorem. On positive multiples of 31 it vanishes modulo $`31^k`$, and both constant terms are zero. In characteristic 31, Frobenius gives the differential equation

~~~math
                       \Theta^{30} L=L-L^{31}.                         \tag{1}
~~~

The integral coefficient identity is the level-31 relation $`U_{31}L=L`$. At the full benchmark a separate **first-order** equation holds modulo 31. Its defect detects any first omission at index $`M`$ or $`M+1`$. Proving that first-order equation for the unrestricted minimum would rule out a drop. [Level-31 operator on the actual series](the-level-needed-for-global-weight-two-accuracy-after-a-first-drop.md) · [The benchmark's first-order equation and the first failing coefficient](the-first-drop-euler-and-lambert-series-in-every-characteristic.md#a-first-order-equation-and-the-first-coefficient-where-it-fails)

## Which equations follow from the support conditions?

Consider all finite sets $`S`$ satisfying the support conditions in the first paragraph for some first omission $`M`$, and form $`L_S`$ by replacing $`c_m`$ with $`\mathbf1_{m\in S}`$. Over $`K=\mathbb F_{31}(q)`$, **no nonzero polynomial in $`L_S,\Theta L_S,\ldots,\Theta^{29} L_S`$ vanishes for every such $`S`$.** In fact, at every sufficiently large eligible $`M`$, some admissible $`S`$ defeats any one prescribed nonzero polynomial. These sets need only satisfy the stated conditions; realizing them as minima is an additional arithmetic constraint.

To prove this, include all eligible $`m<M`$, and for each $`a\in\{1,\ldots,30\}`$ include exactly one $`n_a`$ with $`M<n_a<bM`$ and $`n_a\equiv a\pmod{31}`$. Include no other indices. The resulting $`S`$ is divisor closed because every proper divisor of an optional index is smaller than $`M`$. Let $`B_r`$ be $`\Theta^r`$ applied to the fixed prefix, including its constant. The resulting $`r`$th iterate on $`L_S`$ is $`B_r+T_r`$ at $`x_a=q^{n_a}`$, where

~~~math
 T_r(x)=\sum_{a=1}^{30}a^{r+1}(x_a\partial_{x_a})^r
                    \frac{x_a}{1-x_a},\qquad 0\le r\le29.
~~~

At the origin the linear coefficient matrix of the $`T_r`$ is $`(a^{r+1})_{r,a}`$. This is an invertible Vandermonde matrix times an invertible diagonal matrix. For any nonzero $`P\in K[Y_0,\ldots,Y_{29}]`$, the translated polynomial $`P(B+Y)`$ is nonzero. Its lowest nonzero homogeneous part remains nonzero under that invertible linear substitution. Thus $`P(B+T(x))`$ is a nonzero rational function of the independent $`x_a`$.

Clearing powers of $`1-x_a`$ gives a nonzero polynomial whose degree in each $`x_a`$ is bounded solely in terms of $`P`$ and the derivative order. The prefix $`B`$ affects only the coefficients in $`K`$. For each $`a`$, the number of allowable values $`q^{n_a}\in K`$ grows without bound with $`M`$, and the values are distinct. A polynomial with degree below the size of each coordinate set that vanishes on their Cartesian product is zero, by successive univariate interpolation. Hence some allowed selection gives a nonzero value of $`P`$.

This also identifies every common polynomial equation involving higher derivatives in characteristic 31. Equation (1) eliminates $`Y_{30}`$ as $`Y_0-Y_0^{31}`$, and its successive derivatives eliminate $`Y_{31+j}`$ as $`Y_{1+j}`$ for $`j\ge0`$. The remaining polynomial in $`Y_0,\ldots,Y_{29}`$ must be zero by the preceding argument. Thus (1) and its derivatives generate the common differential ideal of this support class.

In characteristic zero the same class has no common nonzero polynomial differential equation of any finite order over $`\mathbb Q(q)`$. Otherwise clear denominators and reduce a nonzero polynomial of order $`r`$ modulo a sufficiently large prime $`p>r+1`$, chosen different from 2 and 31 and with the reduced polynomial still nonzero. Pick $`r+1`$ distinct nonzero residues modulo $`p`$ and vary one optional index in each, also omitting multiples of 31. The Chinese remainder theorem supplies arbitrarily many choices in every coordinate as $`M`$ grows. The same Vandermonde and interpolation argument contradicts the reduced identity. The first-order modular equation at the benchmark consequently tests information about the winning polynomials beyond these support conditions.
