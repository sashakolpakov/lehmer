# Exponential variation of the first-drop product on one parabolic orbit

Let $`G_j`$ be the least $`2^{\deg P}\|P^{[j]}\|_1`$ over monic irreducible integer polynomials of nontorsion units. The polynomial $`P^{[j]}`$ raises the roots to their $`j`$th powers with multiplicity. Use the selector and product

~~~math
 S=\{m\ge1:(G_{64m^6}/1024)\bmod2=1\},\qquad
 V(z)=q^{-30}\prod_{m\in S}(1-q^m)^{24},\qquad q=e^{2\pi iz}.
~~~

Consider the single orbit $`z_k=i/(31ki+1)`$ for $`k=1,2,\ldots`$. If the degree-ten benchmark is the least Mahler measure among nontorsion units, $`V(z_k)`$ is identically $`\Delta(i)/\Delta(31i)`$. If a smaller measure exists, let $`M`$ be the first omitted positive index prime to 31, and $`N=|S|`$. For this fixed finite selector,

~~~math
 |V(z_k)|\sim
   \left(\frac{2\pi}{31k}\right)^{24N}
   \left(\prod_{m\in S}m\right)^{24}\qquad(k\to\infty).          \tag{1}
~~~

At the scale of a late first omission the same orbit instead exhibits exponential variation. For $`M\ge100000`$, take $`k_0`$ nearest to $`3M/62`$. Then

~~~math
             \ln|V(z_{k_0})|\ge 3M,\qquad
             \ln|V(z_{2k_0})|\le-3M .                            \tag{2}
~~~

In particular an independently known polynomial bound for the ratios within all sufficiently large dyadic intervals would give an explicit finite upper bound on $`M`$.

The arithmetic input is the established selector dichotomy. The full selector consists of every positive $`m`$ prime to 31. After a first omission there are finitely many survivors, all prime to 31, all smaller than $`6M/5`$, and every eligible index below $`M`$ survives. For the limiting profile we also use $`K=|S\cap[M,\infty)|=o(M)`$ uniformly for late omissions. Indeed the winning degree at the first omitted width satisfies $`d\gg\ln\ln(16M)`$ and $`K\ll_\epsilon M d^{-1/43+\epsilon}`$. Equation (2) only needs the elementary transition bound on the largest survivor. [Selector dichotomy and transition bound](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval) · [Winning degree and number of survivors](the-size-of-the-first-omission-at-the-two-types-of-level-31-cusps.md)

## The modular value and the finite product

In the full case $`V(z)=\Delta(z)/\Delta(31z)`$. The matrices with diagonal entries one, upper right zero, and lower left entries $`31k`$ and $`k`$ send $`i`$ to $`z_k`$ and $`31i`$ to $`31z_k`$, respectively. The two weight-twelve transformation factors are identical. This proves constancy along the orbit. [Discriminant transformation law](https://dlmf.nist.gov/27.14)

In the finite case put $`w=31k`$. Then $`z_k=(w+i)/(w^2+1)\sim1/w`$. For each fixed retained $`m`$ one has $`|1-e^{2\pi i m z_k}|\sim2\pi m/w`$, and the leading monomial has modulus tending to one. Multiplication gives (1). In particular $`|V(z_k)/V(z_{2k})|\to 2^{24N}`$ in the finite case.

There is also a test using only two fixed members of this orbit. For any $`k\ne l`$, the modulus $`|V(z_k)/V(z_l)|`$ equals one on the full branch and is transcendental on the finite branch. In fact the positive values $`|V(z_k)|`$ on the finite branch are multiplicatively independent modulo nonzero algebraic numbers.

To see this for a finite product with nonzero integer exponents $`e_k`$, write $`w_k=31k`$, $`d_k=1+w_k^2`$, and let $`D_0`$ be a common multiple of the involved $`d_k`$. Put $`u=\exp(-2\pi/D_0)`$, which is transcendental by Gelfond–Schneider since $`\exp(-2\pi)=(-1)^{2i}`$ with the logarithm $`i\pi`$. The nome at $`z_k`$ is $`\xi_k u^{D_0/d_k}`$ with $`\xi_k=\exp(2\pi i w_k/d_k)`$ a root of unity. The square of $`\prod_k |V(z_k)|^{e_k}`$ is therefore a rational function of $`u`$ over the algebraic numbers. If its leading Laurent exponent at zero is nonzero, the function is nonconstant. If the leading powers cancel, choose the largest involved $`k`$, which has the smallest positive exponent $`b=D_0/d_k`$. The coefficient of $`u^b`$ after dividing by the leading constant equals $`-24 e_k(\xi_k+\xi_k^{-1})`$ by the product expansion. Indeed the first part survives and all the other functions begin their nonconstant corrections at exponents larger than $`b`$. This coefficient is nonzero since $`0<w_k/d_k<1/4`$. A nonconstant rational function over the algebraic numbers takes a transcendental value at $`u`$, proving the claim. [Gelfond–Schneider argument and the separate CM dilation test](../2026-12-16/the-first-drop-product-on-a-complex-multiplication-orbit.md)

## The log-sine profile through the transition

For $`t>6/5`$ define

~~~math
       A(t)=\int_0^1\ln(2\sin(\pi u/t))\,du.
~~~

Uniformly for $`t=31k/M`$ in a fixed compact subinterval of $`(6/5,\infty)`$, a finite selector satisfies

~~~math
 \frac{\ln|V(z_k)|}{24M}
       =\frac{30}{31}A(t)
          +O\!\left(\frac{\ln(2M)+K}{M}\right).                \tag{3}
~~~

The constant depends only on the compact interval. Thus if $`31k/M\to t_0>6/5`$ at late first omissions, the left side converges to $`(30/31)A(t_0)`$. This is a uniform statement conditional on the size of a possible first omission.

To see (3), replacing $`e^{2\pi i m z_k}`$ by $`e^{2\pi i m/w}`$ costs $`O(m/w^2)`$ in absolute value. For $`0<m<6M/5`$, the modulus $`2\sin(\pi m/w)`$ is bounded below by a fixed multiple of $`m/w`$ on the indicated compact interval. Thus the logarithm of each retained modulus changes by $`O(1/w)`$, with total error $`O(1)`$. The polar monomial adds $`60\pi/(w^2+1)`$ to the logarithm of $`|V|`$.

For $`u=m/M`$ the resulting summand is $`f_t(u)=\ln(2\sin(\pi u/t))`$. On $`0<u\le1`$ write $`f_t(u)=\ln u+h_t(u)`$, with $`h_t`$ continuously differentiable on $`[0,1]`$ and uniformly bounded there along with its derivative. On the grid of spacing $`1/M`$, the sum of $`\ln u`$ for $`0<u<1`$ differs from its scaled integral by $`O(\ln(2M))`$ by monotone integral comparison. For $`h_t`$ the error is $`O(1)`$. Subtracting the grid of multiples of 31 gives the same error and the factor $`30/31`$ in the leading integral. On $`1\le u\le6/5`$ the summand is uniformly bounded, so the extra survivors cost $`O(K)`$.

## Explicit bounds on opposite sides of one dyadic interval

The Fourier expansion of $`\ln|1-r e^{2\pi i v}|`$ for $`r<1`$, integrated in $`v`$ and then taken to the limit, gives

~~~math
 A(t)=-\frac{t}{2\pi}
           \sum_{j\ge1}\frac{\sin(2\pi j/t)}{j^2}.
~~~

The limiting integral is justified by an integrable bound $`O_t(1+|\ln v|)`$ near zero. Put $`C=\sum_{j\ge1}\sin(2\pi j/3)/j^2`$. Grouping residue classes shows

~~~math
 C=\frac{\sqrt3}{2}\sum_{b\ge0}
    \bigl((3b+1)^{-2}-(3b+2)^{-2}\bigr)
   \ge 3\sqrt3/8,\qquad
 A(3/2)=\frac{3C}{4\pi},\qquad A(3)=-\frac{3C}{2\pi}.
~~~

At $`s=3/2`$, every optional summand $`f_s(u)`$ for $`1\le u\le6/5`$ is nonnegative since $`u/s\in[2/3,4/5]`$. At $`s=3`$, the total of those summands is at most $`(M/5)\ln2`$, since $`M`$ itself is omitted and every survivor is strictly below $`6M/5`$. Thus even the worst possible optional part set leaves a positive margin at the first argument and a negative margin at the second.

Here are explicit error bounds supporting the onset in (2). For $`k=k_0,2k_0`$ pair $`w=31k`$ with $`s=3/2,3`$ respectively. For $`M\ge3100`$ one has $`|w-sM|\le31`$ and $`w\ge1.49M`$. Hence, uniformly for $`m<6M/5`$,

~~~math
 \left|e^{2\pi i m z_k}-e^{2\pi i m/(sM)}\right|
 \le 2\pi m\left(\frac1{w^2}+\frac1{w^3}
                       +\frac{31}{wsM}\right)
 <110m/M^2 .
~~~

Here the exponential is Lipschitz with constant $`2\pi m`$ along the segment between the two arguments in the closed upper half-plane. For $`v=m/(sM)\le4/5`$ one has $`2\sin(\pi v)\ge4\min(v,1-v)\ge v`$. Dividing gives relative error at most $`330/M`$ for each modulus. The total log-modulus error over all factors before multiplication by 24 is at most $`(6M/5)(660/M)=792`$.

For the prefix Riemann sum at the two specified $`s`$, $`h_s`$ is positive, decreasing, and bounded by two on $`[0,1]`$ since $`\sin v/v`$ decreases on $`(0,\pi)`$. At either grid scale $`y=M`$ or $`y=M/31`$, replacing $`\sum_{1\le j<y}h_s(j/y)`$ by $`y\int_0^1 h_s(u)\,du`$ costs at most four. The corresponding error for $`\ln u`$ is at most $`\ln y+2`$ for $`y\ge1`$. This follows by comparing adjacent rectangles, including the missing first cell whose log integral is $`-(1+\ln y)/y`$. Thus the combined prefix error, the log-modulus error and the polar term after division by 24 cost at most $`2\ln M+820`$.

Set $`c=(30/31)9\sqrt3/(32\pi)`$. The last estimates imply

~~~math
 \begin{aligned}
 \frac{\ln|V(z_{k_0})|}{24}&\ge cM-(2\ln M+820),
 \\ \frac{\ln|V(z_{2k_0})|}{24}&\le
       -\bigl(2c-(\ln2)/5\bigr)M+(2\ln M+820).
 \end{aligned}
~~~

Both $`c>0.149`$ and $`2c-(\ln2)/5>0.159`$. The error is below $`0.009M`$ for $`M\ge100000`$. Each margin therefore exceeds $`M/8`$ in magnitude, proving (2).

## A finite cutoff from a polynomial bound

Suppose known constants $`C_0\ge1`$, $`A_0\ge0`$, and $`N_0\ge1`$ satisfy the estimate

~~~math
   \max_{N\le i,j\le2N}\frac{|V(z_i)|}{|V(z_j)|}
       \le C_0(2N)^{A_0}
       \quad\text{for every power of two }N\ge N_0 .                 \tag{4}
~~~

Then either the full modular product persists or

~~~math
  M\le\max\!\left\{100000,\ 50N_0,
    \left(\frac{A_0+\sqrt{A_0^2+12\ln C_0}}6\right)^2
  \right\}.                                                        \tag{5}
~~~

For $`M\ge\max(100000,50N_0)`$ let $`N`$ be the largest power of two at most $`k_0`$. Then $`N>k_0/2>M/50`$ and $`4N\le4k_0<M`$. The intervals $`[N,2N]`$ and $`[2N,4N]`$ cover the segment from $`k_0`$ to $`2k_0`$. By (2) the log moduli at its endpoints differ by at least $`6M`$. At least one of the two intervals therefore has log oscillation at least $`3M`$. By (4) this is at most $`\ln C_0+A_0\ln M\le\ln C_0+A_0\sqrt M`$. Solving the quadratic inequality proves (5).

In particular a verified prefix covering (5) would exclude a first omission if (4) were independently proved with those constants. Constants obtained by fitting a fixed finite product after its last survivor can depend on the unknown omission. An effective bound of the form (4) for the actual unrestricted scores remains open.
