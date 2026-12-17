# The first radius where fixed-level modularity detects a score drop

After division by the degree-ten benchmark product, the level-31 product for the actual score minima admits arbitrarily accurate modular approximations on every closed disk of radius less than $`e^{-2\pi/31}`$. On every larger disk inside the unit circle a first missing parity at index $`M`$ forces the best uniform error to have order $`r^M`$. At the critical radius the modular symmetry gives a positive sum whose benchmark value is exactly $`75/2`$. Algebraicity of the sum for the actual minima would exclude a first drop.

## The score selectors

For the minimal polynomial $`P`$ of a nontorsion algebraic unit, let $`P^{[m]}`$ have its roots raised to their $`m`$th powers with multiplicities. Write $`G_m`$ for the minimum of $`2^{\deg P}\|P^{[m]}\|_1`$, where the norm sums the absolute coefficients. Two choices of indices use the same argument.

- For the degree-ten benchmark take $`p=31`$ and $`S=\{m\ge1:(G_{64m^6}/1024)\bmod 2=1\}`$. The score comparison gives $`1\in S\subseteq A_p=\{m\ge1:p\nmid m\}`$. If the benchmark has least measure, $`S=A_p`$. A smaller unit makes $`S`$ finite. The first missing parity index $`M`$ corresponds to ordinary score width $`64M^6`$. [Arithmetic of these parities](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)
- For a fixed measure threshold $`1<\lambda\le2`$, take any odd prime $`p`$ and $`S=A_p\cap T_\lambda`$, where $`T_\lambda=\{m\ge1:G_m\ge\lambda^m\}`$. A competitor of degree $`d`$ and measure $`\mu`$ has score between $`2^d\mu^m`$ and $`4^d\mu^m`$. Hence $`S=A_p`$ if every unit has measure at least $`\lambda`$, and $`T_\lambda`$ is finite if some unit has smaller measure. Also $`1\in S`$. [The threshold product at level three](../2026-12-16/the-elliptic-fiber-of-the-level-three-threshold-product.md)

Write $`q=e^{2\pi iz}`$, put $`O=A_p\setminus S`$, and define

~~~math
 V(q)=q^{1-p}\prod_{m\in S}(1-q^m)^{24},\qquad
 V_0(q)=\frac{\Delta(z)}{\Delta(pz)},\qquad
 U(q)=\frac{V(q)}{V_0(q)}=\prod_{m\in O}(1-q^m)^{-24}.
~~~

The discriminant product gives the last equality, and its weight-twelve transformation makes $`V_0`$ a modular unit on $`\Gamma_0(p)`$. The normalized function $`U`$ is holomorphic and zero-free on the open disk with $`U(0)=1`$. [Modular transformations](https://dlmf.nist.gov/23.18)

## How close the actual product is

Let $`E_p(r)`$ be the infimum of $`\sup_{|q|\le r}|U(q)-F(z)|`$ over meromorphic functions on $`X_0(p)`$ whose poles are confined to the cusp zero. The pole order is unrestricted. Set $`\rho=e^{-2\pi/p}`$. If $`S=A_p`$ then $`E_p(r)=0`$ for every $`0<r<1`$, by taking $`F=1`$. If $`S`$ is finite, with $`M=\min O`$, then

~~~math
 \begin{aligned}
 E_p(r)&=0 &&(0\lt r\lt\rho),
 \\ E_p(\rho)&>0,
 \\ E_p(r)&\asymp_{p,r}r^M &&(\rho\lt r\lt1).
 \end{aligned}
~~~

The comparison constants are independent of $`M`$ and the subsequent choices of indices.

**Below the critical radius.** If a matrix $`\gamma`$ in $`\Gamma_0(p)`$ has bottom row $`(c,d)`$ with $`c\ne0`$, then $`\Im(\gamma z)\le1/(p^2\Im z)`$. Above height $`1/p`$, the only identifications within this region are integer translations. The closed disk of radius $`r<\rho`$ embeds with a neighborhood in $`X_0(p)`$, including the cusp at infinity. Its complement is connected and contains the cusp zero. Runge approximation gives the zero infimum with all poles at that one cusp. Royden's interpolation theorem also permits agreement with any finite Taylor expansion of the target at infinity. [Runge approximation and interpolation, Theorem 4 and the following paragraph](https://users.fmf.uni-lj.si/forstneric/papers/2020Approximation.pdf#page=10)

**At first contact.** Let $`\zeta=e^{2\pi i/p}`$. The matrix acting by $`z\mapsto z/(pz+1)`$ identifies $`(-1+i)/p`$ with $`(1+i)/p`$. Hence the benchmark takes the same nonzero real value at $`q=\rho\zeta^{\pm1}`$, using its real Fourier coefficients. For finite $`S`$ the function $`V`$ is an integer Laurent polynomial with leading term $`q^{1-p}`$. The Laurent polynomial $`V(X\zeta)-V(X\zeta^{-1})`$ is nonzero because its leading coefficients differ for odd $`p`$. It cannot vanish at the transcendental number $`\rho=(-1)^{2i/p}`$ with logarithm $`i\pi`$ for the base. Thus the two values of $`U`$ differ, whereas every model takes the same value at both points. Half their distance bounds $`E_p(\rho)`$ from below. [Gelfond–Schneider theorem](https://people.math.harvard.edu/~siu/math113/20_gelfond_scheider_theorem_on_transcendental_numbers.pdf)

**Beyond first contact.** Write $`r=\rho^t`$ with $`0<t<1`$ and put $`u=\rho^{1/t}<\rho`$. For $`1\le s<p`$ choose $`a`$ with $`as\equiv-1\bmod p`$. The matrix with rows $`(a,(-as-1)/p)`$ and $`(p,-s)`$ sends $`(s+it)/p`$ to $`(a+i/t)/p`$. Thus every model has the same multiset of values at $`r\zeta^s`$ and $`u\zeta^s`$. Put $`f(x)=1+x+\cdots+x^{p-1}`$. Since multiplication by each $`m\in O`$ permutes the nonzero residues modulo $`p`$, the target mean is

~~~math
 A(v)=\frac{1}{p-1}\sum_{s=1}^{p-1}\log|U(v\zeta^s)|
     =-\frac{24}{p-1}\sum_{m\in O}\log f(v^m).
~~~

Every omitted index contributes positively to $`A(u)-A(r)`$. On $`[0,1]`$, coefficient comparison gives $`(1+x)f'(x)\ge f(x)`$. A model with uniform log-modulus error $`e`$ on the disk has equal orbit means, so

~~~math
       2e\ge A(u)-A(r)\ge\frac{12}{p-1}(r^M-u^M).
~~~

Conversely the constant model one gives $`|\log U(q)|\le B_M=24r^M/((1-r)(1-r^M))`$ for the analytic logarithm vanishing at zero. The complex error is at most $`e^{B_M}B_M`$. Since $`|U|\ge e^{-B_1}`$ on the disk, any complex error below $`e^{-B_1}/2`$ gives log-modulus error at most $`2e^{B_1}`$ times the complex error. Larger errors already exceed a constant times $`r^M`$. Now $`r^M-u^M\ge(1-u/r)r^M`$, proving the comparison.

For two fixed radii $`\rho<r_1<r_2<1`$, this gives $`E_p(r_2)/E_p(r_1)\asymp_{p,r_1,r_2}(r_2/r_1)^M`$ on the finite branch. An independent bound on this ratio would put a finite upper bound on the first omission.

## A positive identity at the critical radius

Define

~~~math
 w_{p,m}=m\rho^m\frac{f'(\rho^m)}{f(\rho^m)},\qquad
 W_p(S)=\sum_{m\in S} w_{p,m}.
~~~

For both score selectors one has

~~~math
 W_p(A_p)=\frac{(p-1)^2}{24},\qquad
 W_p(A_p)-W_p(S)\asymp_p M\rho^M\quad(S\text{ finite}).
~~~

In the finite case $`W_p(S)`$ is transcendental. To prove the identity, average $`\log|V_0(v\zeta^s)|`$ over $`1\le s<p`$. The matrices above make this average invariant under $`t\mapsto1/t`$ for $`v=\rho^t`$, so its derivative vanishes at $`t=1`$. The product gives the average explicitly as

~~~math
 (1-p)\log v+\frac{24}{p-1}\sum_{m\in A_p}\log f(v^m).
~~~

Logarithmic differentiation at $`v=\rho`$ gives the full sum. Local uniform exponential convergence justifies the differentiation. The deficit is exactly $`\sum_{m\in O}w_{p,m}`$. Since $`1/2\le f'(x)/f(x)\le 1/(1-x)`$ on $`0\le x<1`$, its first term gives the lower bound and the geometric tail gives the upper one. For finite $`S`$ the retained sum is a rational function of $`\rho`$ over the rationals. It is nonconstant because the function vanishes at zero and its coefficient at degree one is one, from $`1\in S`$. Its value at $`\rho`$ is therefore transcendental. Thus algebraicity of the benchmark parity sum would force its value to be $`75/2`$. At level three the full threshold sum is $`1/6`$.

## Varying the level for one fixed measure threshold

For the ordinary threshold $`\lambda`$ put $`H_p(\lambda)=24W_p(A_p\cap T_\lambda)/(p-1)^2`$. If every unit has measure at least $`\lambda`$ then $`H_p(\lambda)=1`$ at every odd prime. If a smaller unit exists, rounding the following limit along the odd primes to the nearest integer gives the number of retained widths.

~~~math
 \lim_{p\to\infty}\frac{\pi p}{12}H_p(\lambda)
    = |T_\lambda|-2\pi\sum_{m\in T_\lambda}\frac{m}{e^{2\pi m}-1}.
~~~

Indeed $`f(x)=(1-x^p)/(1-x)`$ gives

~~~math
 w_{p,m}=\frac{m}{e^{2\pi m/p}-1}-\frac{pm}{e^{2\pi m}-1}.
~~~

Once $`p>\max T_\lambda`$ every member is present. Divide the expression by $`p`$ and take its limit termwise in the finite sum. The correction to the integer is positive and less than $`1/50`$, independently of the retained widths. For $`x=e^{-2\pi}<1/500`$ it is at most $`2\pi x/(1-x)^3<1/50`$.

If $`J`$ is the first ordinary width below threshold, all widths $`j\ge2J`$ are below it. A winner with measure $`\mu`$ and degree $`d`$ has $`2^d\mu^J<\lambda^J`$, so $`4^d\mu^j<\lambda^j`$ for $`j\ge2J`$. Hence $`J-1\le|T_\lambda|\le2J-2`$. Proving that $`pH_p(\lambda)`$ is unbounded along odd primes at one fixed $`\lambda>1`$ would establish a positive uniform gap. This growth estimate for the unrestricted score minima and the algebraicity of the level-31 retained sum for the sharp benchmark remain open.
