# Angular density at the scale of one row length

## Zeros close to the positive real axis

Suppose uniform exponential growth fails. Use the [row collision polynomial and high moment estimate (1)](high-moments-of-rows-at-the-binary-collision-transition.md#a-narrow-transition-for-one-sum-in-the-prime-cycle) on the inputs constructed there at every sufficiently large bit length. In particular the row length is $L$, the number of rows is $q$, and $h\asymp L\ln L$. Fix $`R_0>1`$, use $`\theta_0=\ln R_0`$ in the construction, and write $`R=e^{LH}=R_0+O(1/L)`$, where $H$ is the log measure of the lift.

The [circle law](the-circle-of-zeros-of-the-row-collision-polynomial.md#a-finite-experiment) describes the limiting zero measure. Here we count zeros on shrinking sets, always with multiplicities.

**Local count.** For every $r\to0$ with $rL\ln L\to\infty$,

~~~math
       \boxed{\displaystyle
       \#\{z:Z(z)=0,\ |z-(R-1)|\le r\}
                       =(1+o(1))\,\frac{qr}{\pi R}.}                \tag{1}
~~~

The center can be found from the polynomial alone. One may replace $R$ by $([z^q]Z)^{-1/q}$ in (1). In particular for $`R_0=2`$, a disk of radius $1/L$ about the resulting positive point must contain $(1+o(1))q/(2\pi L)$ zeros. One can fix the center at $1$ if $rL\to\infty$.

**All angles.** Write $w=(1+z)/R$. Uniformly over all arcs $I$ of the unit circle with normalized length $`|I|`$,

~~~math
       \boxed{\displaystyle
       \frac1q\#\{z:Z(z)=0,\ \arg w\in I\}=|I|+O(1/L).}            \tag{2}
~~~

Here the angle of a zero with $w=0$ can be assigned arbitrarily. For any fixed $A>0$, all but $`O_A(q L^{-A})`$ of the zeros satisfy $`|\ln|w||\le C_A/L`$, with $w=0$ counted as exceptional. The global estimate and local count give different precision near the positive axis.

Under uniform growth, even the fraction of zeros in the fixed disk $`|z|\le 2 R_0`$ is $`O_{R_0}(\exp(-cL))`$ by the [dissociated subset estimate](the-circle-of-zeros-of-the-row-collision-polynomial.md#why-growth-sends-the-zeros-away). The missing step is to rule out the concentration in (1) for the high-order multipliers at the original primes.

## Rescaling the potential at the positive point

Set $F(w)=Z(Rw-1)$. By the [Fourier product (6)](the-circle-of-zeros-of-the-row-collision-polynomial.md#the-shift-that-fixes-the-center) its coefficients are nonnegative. It takes value one at $1/R$. Write $`a_q=[w^q]F`$ and $\mathcal E=d\ln(6qL)/q\le e^{-L^2}$ as in the high moment construction. For a sufficiently small fixed $`s_0>0`$ and all real $`|s|\le s_0`$, the high moment estimate gives

~~~math
 \begin{aligned}
  -\mathcal E&\le q^{-1}\ln a_q\le \exp(-L^{\gamma}),
      \\ s_+-\mathcal E
          &\le q^{-1}\ln F(e^s)
           \le s_++\frac{e^{-h|s|}}h+\exp(-L^\gamma) .
 \end{aligned} \tag{3}
~~~

Here $\gamma>0$ may decrease. Indeed $R e^s-1$ ranges in a compact positive interval. Use the upper bound at $`s=s_0`$ and positivity to bound the leading coefficient from above. The lower bound is the embedding estimate there. This proves that the two proposed radii $R$ differ by $O(\exp(-L^\gamma))$.

Put $\rho=r/R$ and define on the complex plane

~~~math
         U_\rho(\zeta)=\frac1{q\rho}\ln|F(e^{\rho\zeta})| .
~~~

On every fixed disk this function is bounded above by $`(\Re\zeta)_++o(1)`$ by (3) and the coefficient signs. At every real point it converges to the upper bound. We give the details that allow the passage to zeros.

First, on compact subsets of either open half-plane the convergence to $`(\Re\zeta)_+`$ is in $L^1$. Indeed any such compact set in the right half-plane lies in a disk with positive real center contained in that half-plane, by taking the center sufficiently far to the right. The difference of the harmonic upper bound $\Re\zeta+o(1)$ and $`U_\rho`$ is nonnegative and superharmonic on this disk. Its area mean is bounded by its value at the center, which tends to zero. The other side works with a constant upper bound.

For clarity, no integral mass can be lost on the imaginary axis. On any disk about zero of fixed radius $T>1$ the $L^2$ norms of $`U_\rho`$ are bounded uniformly. Take a circle of radius $B$ between $2T$ and $3T$ avoiding zeros. The boundary log divided by $q\rho$ has bounded $L^1$ mean, since the positive part is bounded and its mean before taking positive parts is at least $`U_\rho(0)\ge0`$. Its harmonic extension is bounded on the disk of radius $T$. The difference between that extension and $`U_\rho`$ is a sum over zeros $`\zeta_j`$ in the larger disk of terms

~~~math
      \frac1{q\rho}\ln\left|
          \frac{B^2-\overline{\zeta_j}\zeta}{B(\zeta-\zeta_j)}
                             \right|.
~~~

Each logarithm without the prefactor has bounded $L^2$ norm on the smaller disk, by local square integrability of the log singularity, uniformly in $`\zeta_j`$. Jensen at radius $4T$ bounds the number of terms by $`O_T(q\rho)`$ from the upper bound and $`U_\rho(0)\ge0`$. This proves the asserted $L^2$ bound. Now shrink a strip about the axis and use Cauchy–Schwarz there. We obtain local $L^1$ convergence on the plane.

Applying $(2\pi)^{-1}\Delta$ distributionally shows that the zero measures of $F(e^{\rho\zeta})$ divided by $q\rho$ converge on compactly supported tests to $1/(2\pi)$ times length on the imaginary axis. Indeed $`\Delta\ln|\zeta|=2\pi\delta_0`$ and $`(\Re\zeta)_+`$ has a unit jump of normal derivative. Positivity allows approximation of fixed disks by smooth tests from inside and outside. The exponential map on a fixed neighborhood of the unit disk is injective for small $\rho$, and the preimage there of $`|w-1|\le\rho`$ is between disks of radii $1-O(\rho)$ and $1+O(\rho)$. These account for every zero in the target disk by the local logarithm. Its limiting normalized count is $1/\pi$, proving (1).

## Concentration of the moduli

For the global assertion work on the cylinder with coordinates $(s,y)$, where $y$ is in radians modulo $2\pi$. Write

~~~math
           U(s,y)=q^{-1}\ln|F(e^{s+\mathrm i y})| .
~~~

Take $A\ge2$ as large as needed and put $`a=C_A/L`$. Increase $`C_A`$ so that the upper error in (3) is at most $L^{-A-5}$ throughout $`a/2\le |s|\le 2a`$. This is possible since $h\gg L\ln L$. Then on each of these circles,

~~~math
           \int_0^{2\pi}|U(s,y)-s_+|\,\frac{dy}{2\pi}
                                  \ll L^{-A-5}.                     \tag{4}
~~~

For $s>0$ the mean of $U$ is at least $`s+q^{-1}\ln a_q`$ by the leading coefficient. For $`s<0`$ use the Poisson average at $1/R$ of the boundary values of the log on the disk of radius $e^s$. This average is at least zero since $F(1/R)=1$. Its density is bounded above and below by positive constants depending only on $`R_0`$. In both cases the pointwise upper bound from (3) gives (4).

At $s=a/2$, the excess of the mean over $`s+q^{-1}\ln a_q`$ is $1/q$ times the sum of $`\ln(|w_j|/e^s)`$ over roots outside the circle. Thus at most $`O_A(q L^{-A-4})`$ roots have $`\ln|w_j|>a`$. At $s=-a/2$ use instead the disk factors at $1/R$. Each root with $`|w_j|\le e^{-a}`$ contributes $\gg a$ to the excess of the Poisson mean of the log over the value at $1/R$, by the [disk factor bound following (8)](the-circle-of-zeros-of-the-row-collision-polynomial.md#the-shift-that-fixes-the-center) after dividing both radii by $e^s$. This gives the same bound for the inner exceptions.

## Transferring angular mass across the narrow annulus

Here we use the potential only on the two sides of the annulus. Set $b=3a$. For $`|s|<b`$ let

~~~math
     K_s(y)=\Re\left(\frac1{2b}
               \mathop{\mathrm{sech}}\left(\frac{\pi(y+\mathrm i s)}{2b}\right)
                       \right)
~~~

and periodize this expression by summing over $y+2\pi j$, $j\in\mathbb Z$. The kernel is positive and harmonic in $(s,y)$ and integrates to one with respect to $dy$. Before periodizing, the real part of $`\mathop{\mathrm{sech}}(u+\mathrm i v)`$ is $\cosh u\cos v/(\sinh^2 u+\cos^2 v)$, which integrates to $\pi$ in $u$ for $`|v|<\pi/2`$. For $`|s|\le 2a`$, the kernel on the line has tails of mass $O(\exp(-cD/a))$ beyond distance $D$ and its first derivatives have $L^1$ norms $O(1/a)$ by scaling.

For an arc $I$ let $g(s,y)$ be convolution in $y$ of this kernel with $`\mathbf1_I`$. It is harmonic, between zero and one, and has angular mean $`|I|`$. Multiply it by a smooth cutoff $\chi(s)$ equal to one for $`|s|\le a`$ and zero for $`|s|\ge 2a`$, with derivatives of orders one and two bounded by $O(a^{-1})$ and $O(a^{-2})$. The Laplacian of $\chi g$ is supported on $`a\le |s|\le2a`$ and bounded by $O(a^{-2})$ there. Test $`\Delta(U-s_+)`$ against this function. Equation (4) gives

~~~math
      \frac1q\sum_{|\ln|w_j||\le a} g(\ln|w_j|,\arg w_j)
                    = |I|+O_A(L^{-A-4}).                             \tag{5}
~~~

Indeed the reference Laplacian is length on $s=0$, and the discarded zeros have the stated small total normalized mass.

First apply (5) to an enlargement by a sufficiently large fixed multiple of $a$ on both sides of an arbitrary arc of length $a$ in radians. Every zero over the original arc with $`|\ln|w_j||\le a`$ then has weight at least $1/2$. Thus such arcs have normalized mass $O(a)$. For a general arc the absolute difference of $g$ from its indicator is bounded by $C e^{-c k}$ at distances in $[ka,(k+1)a)$ from the nearest endpoint. Each of these sets is covered by at most four arcs of length $a$. Summing over $k$ costs $O(a)$, giving (2).
