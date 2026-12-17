# Two heights recover the minimizing degree from the actual theta averages

For the minimal polynomial $`P`$ of a nontorsion algebraic unit, let $`d_P=\deg P`$, $`H_P=\ln M(P)`$ and $`L=\ln2`$. The polynomial $`P^{[m]}`$ raises every root to its $`m`$th power with multiplicity. Define

~~~math
 g_m=\min_P\big(d_PL+\ln\|P^{[m]}\|_1\big),\qquad
 F(x)=\min_P(xH_P+d_PL),\qquad r(x)=F(x)/x,\qquad h=\inf_P H_P .
~~~

Let $`d(x)`$ be the least degree of a minimizer for $`F(x)`$. Use the Gaussian kernel $`W(z)=-(d/dz)\vartheta_4(0,e^{-\pi^2/z^2})`$, of integral one, and form the two averages of actual scores

~~~math
 A_q(X)=\frac1X\sum_{m\ge1}(qg_m-g_{qm})W(m/X)\quad(q=2,3),\qquad
 S(X)=A_2(X)/2+A_3(X)/3.
~~~

**Theorem.** Put $`\ell(X)=(\ln\ln X)^3/(\ln X)^4`$ for $`X>e`$. Along the full real limit $`X\to\infty`$, $`S(X)/(X\ell(X))`$ has a finite limit if and only if $`d(X)/(X\ell(X))`$ has a finite limit $`D`$. When either limit exists,

~~~math
 \lim_{X\to\infty}\frac{S(X)}{X\ell(X)}
     =L\,\frac{\pi^{3/2}}2\,(\ln6) D,\qquad
 r(X)-h=\left(\frac{LD}{3}+o(1)\right)
                     \left(\frac{\ln\ln X}{\ln X}\right)^3.             \tag{1}
~~~

In particular, $`D<27/(4L)`$ proves $`h>0`$. The case $`D=0`$ gives a little-oh bound in the second formula. Existence of the limit or an upper bound below the stated threshold for this polynomial family remains open. [Gaussian theta transform](a-positive-theta-transform-of-the-actual-hecke-error.md) · [Degree and phase estimates](a-power-saving-for-the-phase-error-in-the-unrestricted-real-hecke-cusp.md)

## Passing from polynomial scores to a continuous average

At each positive $`x`$, a fixed competitor bounds the degree and measure of all possible minimizers, and the coefficient bounds give a finite set locally in $`x`$. As $`x`$ increases the slopes of the active affine functions decrease and their intercepts increase. Thus $`d(x)`$ is nondecreasing, $`d(x)=O(1+x)`$, and $`r'(x)=-Ld(x)/x^2`$ away from the locally finite switching points. Integration gives

~~~math
 G_q(x):=qF(x)-F(qx)=qL\int_1^q d(xv)\,\frac{dv}{v^2}.                  \tag{2}
~~~

For $`E_m=g_m-F(m)`$ the polynomial phase estimate is $`E_m\ge0`$ and $`\sum_{M\le m<2M}E_m\ll M^{8/5}(\ln(2M))^{4/5}`$. At either height, $`|qg_m-g_{qm}-G_q(m)|\le qE_m+E_{qm}`$. The second term sums over a subset of the interval from $`qM`$ to $`2qM`$, so the same bound applies to the absolute errors. Multiply on each dyadic interval by the supremum of $`W(m/X)/X`$ and sum. The Gaussian decay in both $`m/X`$ and $`X/m`$ gives error $`O(X^{3/5}(\ln(2X))^{4/5})`$, which is $`o(X\ell(X))`$. [Phase estimate for the unrestricted minimum](a-power-saving-for-the-phase-error-in-the-unrestricted-real-hecke-cusp.md#estimating-all-the-switching-minima-on-a-dyadic-interval)

Replacing the sum of $`G_q(m)W(m/X)/X`$ by its integral costs $`O(1)`$. Indeed $`G_q`$ is nonnegative and nondecreasing by (2), with $`G_q(t)=O(1+t)`$. The variation of $`G_q(t)W(t/X)`$ is bounded by $`\int W(t/X)\,dG_q(t)+\int G_q(t)|W'(t/X)|\,dt/X`$. Integration by parts bounds the first term by the second. Both are $`O(X)`$ by the differentiated Gaussian tails, and variation bounds the mesh error before division by $`X`$. We obtain

~~~math
 S(X)=L\sum_{q=2,3}\int_0^\infty W(z)
         \int_1^q d(Xzv)\,\frac{dv}{v^2}\,dz+o(X\ell(X)).                \tag{3}
~~~

## The Mellin multiplier and the converse

Let $`k(t)\,dt`$ be the sum, for $`q=2,3`$, of the images of $`zW(z)\,dz\,dv/v`$ on $`z>0`$, $`1\le v\le q`$ under $`t=\ln(zv)`$. It has a positive integrable density, since the change from $`z`$ to $`t`$ is smooth for fixed $`v`$. With the positive-exponential Fourier convention its transform is

~~~math
 \widehat k(\xi)
   = \left(\int_0^\infty W(z)z^{1+i\xi}\,dz\right)
        \frac{2^{i\xi}+3^{i\xi}-2}{i\xi}.                               \tag{4}
~~~

The Mellin transform of $`W`$ at $`s`$ is $`2\pi^s\Gamma(1-s/2)(1-2^{1+s})\zeta(-s)`$. It is nonzero on $`s=1+i\xi`$. Zeta reflection reduces the zeta factor to the absolutely convergent Euler product at $`2+i\xi`$, with nonzero remaining factors there, and $`|2^{2+i\xi}|=4`$. At $`s=1`$ it is $`\pi^{3/2}/2`$ using $`\zeta(-1)=-1/12`$. For the second factor of (4), two unit complex numbers add to two only when both are one. A nonzero common frequency would make $`\ln2/\ln3`$ rational, contradicting unique factorization. The removable value at zero is $`\ln6`$. Thus $`\widehat k`$ is nowhere zero and $`\int k=(\pi^{3/2}/2)\ln6`$. [Mellin formula and proof](a-positive-theta-transform-of-the-actual-hecke-error.md#which-oscillations-survive-the-transform) · [Zeta reflection](https://dlmf.nist.gov/25.4)

Fix $`x_0>e^e`$. Define $`f(y)=d(e^y)/(e^y\ell(e^y))`$ for $`e^y\ge x_0`$, and set it to zero below that cutoff. If $`S(X)/(X\ell(X))`$ is bounded at infinity then $`f`$ is bounded. In fact the integral in (3) on $`1\le z\le2`$, $`1\le v\le2`$ dominates a fixed positive multiple of $`d(X)`$. Boundedness also holds if the degree limit is assumed directly.

In either case,

~~~math
 \frac{S(X)}{X\ell(X)}
       =L\int_{\mathbb R} f(\ln X+t)k(t)\,dt+o(1).                       \tag{5}
~~~

To see this, the ratio $`\ell(Xe^t)/\ell(X)`$ tends to one uniformly on compact $`t`$-intervals. It is bounded on $`Xe^t\ge\sqrt X`$ because $`\ell`$ eventually decreases and $`\ell(\sqrt X)/\ell(X)\to16`$. Boundedness of $`f`$ and integrability of $`k`$ control these tails. When $`Xe^t<\sqrt X`$, the integral in (3) has $`z<X^{-1/2}`$. There $`d(Xzv)=O(1+\sqrt X)`$ and the Gaussian decay at zero makes its normalized contribution tend to zero. This proves (5). If $`f(y)\to D`$, dominated convergence proves the first formula in (1).

Conversely let $`S(X)/(X\ell(X))\to S_0`$ and set $`D=S_0/(L\int k)`$. Each translate of $`k`$ has the same limiting average against $`f(y+\cdot)`$ as $`y\to\infty`$. By Wiener's theorem their linear span is dense in $`L^1(\mathbb R)`$. Since $`f`$ is bounded, it follows that $`\int f(y+t)b(t)\,dt\to D\int b`$ for every $`b\in L^1`$. In particular both the preceding and the following interval averages of any fixed length $`\delta>0`$ tend to $`D`$. For $`0\le t\le\delta`$, monotonicity of $`d`$ and local uniformity of the slowly varying factor give $`f(y+t)\ge(e^{-\delta}-o(1))f(y)`$. On $`-\delta\le t\le0`$ they give $`f(y+t)\le(e^\delta+o(1))f(y)`$. Together these yield $`e^{-\delta}D\le\liminf f\le\limsup f\le e^\delta D`$. Let $`\delta\downarrow0`$. [Wiener's translate theorem, van Neerven, Theorem 5.21](https://fa.ewi.tudelft.nl/~neerven/FA/JvN-Functional_Analysis.pdf#page=201)

Finally $`r(X)\to h`$ by testing each fixed unit. Integrating $`-r'`$ gives $`r(X)-h=L\int_X^\infty d(t)\,dt/t^2`$. Substitution $`y=\ln t`$ gives $`\int_X^\infty\ell(t)\,dt/t\sim(\ln\ln X/\ln X)^3/3`$, proving (1) including its zero case. Louboutin's lower bound gives $`r(X)\ge(9/4-o(1))(\ln\ln X/\ln X)^3`$ because the minimizing degree is $`O(X)`$, and bounded degrees have a positive minimum log measure. At $`h=0`$ comparison with (1) would force $`D\ge27/(4L)`$. [Louboutin's asymptotic bound in Smyth, §4.2](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

## What one height misses

At one fixed height $`q`$ the second multiplier in (4) becomes $`(q^{i\xi}-1)/(i\xi)`$, zero at $`\xi=2\pi/\ln q`$. An abstract monotone degree function can exhibit this failure. For sufficiently large $`x`$ take

~~~math
 d_*(x)=\left\lfloor x\ell(x)\big(1+\epsilon\cos(\xi\ln x)\big)\right\rfloor
~~~

with $`0<\epsilon<1/(4(1+|\xi|))`$. The derivative before taking the floor is positive eventually because $`x\ell'(x)/\ell(x)\to0`$. Extend by a positive constant on the initial interval so the function stays nondecreasing. Its normalized values have two different subsequential limits. For the one-height integral in (3), (5) applies to this bounded normalized function and the oscillatory term integrates to zero by the one-height multiplier. The resulting normalized average has a limit. This example concerns the integral for a monotone degree function; whether one height can suffice for the actual polynomial minima requires further arithmetic information.
