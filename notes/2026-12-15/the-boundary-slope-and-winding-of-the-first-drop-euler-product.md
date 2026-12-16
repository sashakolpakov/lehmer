# The boundary slope and winding of the first-drop Euler product

The modulus of the degree-ten benchmark is constant on the Fricke semicircle of level 31. For the Euler product of the actual minimum scores, the change in log modulus between heights $`y`$ and $`y/2`$ on this circle is always $`O(y)`$. Its first-order coefficient distinguishes the two arithmetic possibilities with a fixed margin.

Let $`G_n`$ minimize $`2^{\deg P}L(P^{[n]})`$ over the monic irreducible integer polynomials of nontorsion algebraic units. Here $`P^{[n]}`$ has the $`n`$th powers of the roots with multiplicity, and $`L`$ sums the absolute coefficients. A first drop means a strict improvement on the degree-ten Lehmer polynomial at a dyadic width at least 64. We use the previously established implications for the bits

~~~math
c_m=(G_{64m^6}/1024)\bmod 2\ \in\{0,1\}.
~~~

If there is no drop, $`c_m=\mathbf1_{31\nmid m}`$. If there is a drop, write $`M`$ for the first index prime to 31 with $`c_M=0`$ and $`b=(17/6)^{1/6}`$. The bits agree with the benchmark below $`M`$, vanish at multiples of 31, and vanish at every $`m\ge bM`$. In both cases $`c_1=1`$. A first drop exists precisely when a nontorsion unit has smaller Mahler measure than the degree-ten benchmark. [Score comparison and first drop](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure) · [Parity bits and the transition interval](how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

## The first-order term on the Fricke semicircle

Write $`q=e^{2\pi iz}`$, $`\alpha=1/\sqrt{31}`$ and define

~~~math
U(z)=q^{-5}\prod_{m\ge1}(1-q^m)^{4c_m},\qquad
z_y=\sqrt{\alpha^2-y^2}+iy,\qquad V(y)=\log|U(z_y)|,
\quad 0<y<\alpha .
~~~

The following limit exists for the actual minimum scores:

~~~math
\lim_{y\downarrow0}\frac{V(y/2)-V(y)}{\pi y}
=
\begin{cases}
0 & \text{if there is no first drop},\\
2\sum_{m\ge1}m c_m-5 & \text{if there is a first drop}.
\end{cases}                                                     \tag{1}
~~~

The second value is an odd integer. Thus even

~~~math
\liminf_{y\downarrow0}\frac{|V(y/2)-V(y)|}{\pi y}<1              \tag{2}
~~~

would prove that the degree-ten benchmark is optimal. The $`O(y)`$ bound for the numerator is unconditional, with a constant that may depend on the actual finite support in the drop case. Establishing (2) independently of the alternatives is open.

**Proof.** In the first case the product expansion gives $`U(z)=(\eta(z)/\eta(31z))^4`$. Dedekind inversion gives $`U(z)U(-1/(31z))=31^2`$. On this circle $`-1/(31z)=-\bar z`$, and the real Fourier coefficients give $`U(-\bar z)=\overline{U(z)}`$. Thus $`V(y)=\log31`$ everywhere on the arc. [Benchmark eta product](a-modulo-four-hecke-test-for-the-first-graeffe-drop.md#the-modular-benchmark-and-finite-prefixes) · [Dedekind transformation law](https://dlmf.nist.gov/23.18#E5)

In the second case the Laurent polynomial defining $`U`$ is nonzero at $`q=e^{2\pi i\alpha}`$ because $`\alpha`$ is irrational. It admits a local analytic logarithm. Put $`A=\sum_m m c_m`$. Its logarithmic derivative with respect to $`q`$ is

~~~math
\frac{q\,dU/dq}{U}=-5-4\sum_m m c_m\frac{q^m}{1-q^m}.
~~~

At $`q=e^{2\pi i\alpha}`$ the real part of every $`q^m/(1-q^m)`$ is $`-1/2`$. Since $`z'_0=i`$, differentiation along the arc gives $`V'(0)=-2\pi(2A-5)`$. The Taylor expansion gives (1). The odd integer comes from the pole order five and the fourth powers in this specific normalized product.

## The scale on which a drop changes the slope

Put $`Q(y)=(V(y/2)-V(y))/(\pi y)`$. In the drop case,

~~~math
\frac{30}{31}M^2-O(M)\ \le\ 2A-5\ \le\
\frac{30}{31}b^2 M^2+O(M).
~~~

This follows by summing the integers prime to 31 below $`M`$ and below $`bM`$. There are absolute constants in the following estimates, which also control an arbitrarily late drop:

~~~math
|Q(y)|\ll \frac{e^{-\pi My}}{y^2} \quad (My\ge1),\qquad
Q(y)=2A-5+O(yM^4)\quad (0<y\le c/M)
~~~

for an absolute $`c>0`$ on the arc. Thus $`Q(y)`$ is small at heights at least $`3\log M/(\pi M)`$ for large $`M`$, and has magnitude comparable to $`M^2`$ at all heights $`y\le c'/M^2`$ for a sufficiently small absolute $`c'>0`$ and sufficiently large $`M`$.

For the first estimate compare log moduli with the benchmark, which gives constant log modulus at both points. The two products have identical factors before $`M`$. At height $`u`$ the absolute difference of log moduli is at most $`4\sum_{m\ge M}-\log(1-e^{-2\pi m u})`$. At $`u=y,y/2`$ this is $`O(e^{-\pi My}/y)`$.

For the second estimate let $`R=\max\{m:c_m=1\}<bM`$. Write $`\|t\|`$ for distance to the nearest integer. The inequality $`\|k\alpha\|\gg1/k`$ follows by taking the nearest integer $`h`$ and using $`|k^2-31h^2|\ge1`$. Thus the points $`m\alpha`$ modulo one, $`0\le m\le R`$, have mutual spacing at least a constant times $`1/R`$. Ordering by distance from zero gives $`\sum_{m\le R}\|m\alpha\|^{-2}\ll R^2`$. When $`u\le c/M`$, the horizontal displacement of $`z_u`$ from $`\alpha`$ is $`O(u^2)`$, so $`\|m\Re z_u\|\ge\|m\alpha\|/2`$ for sufficiently small absolute $`c`$. Uniformly for $`0\le r\le1`$, $`|1-r e^{2\pi i t}|\gg\|t\|`$. Differentiating the finite logarithmic product twice along the arc, where both $`z'_u`$ and $`z''_u`$ are bounded in this range, therefore gives

~~~math
|V''(u)|\ll 1+\sum_{m\le R}
\left(\frac{m}{\|m\alpha\|}+\frac{m^2}{\|m\alpha\|^2}\right)\ll M^4 .
~~~

Taylor's theorem gives the estimate for $`Q(y)`$. The upper and lower height ranges leave an interval where neither estimate determines the observed slope.

## Winding along the same closed geodesic

The matrix $`\gamma=\left(\begin{smallmatrix}1520&273\\8463&1520\end{smallmatrix}\right)\in\Gamma_0(31)`$ preserves this semicircle, fixes its endpoints $`\pm\alpha`$, and translates toward $`+\alpha`$. Put $`\lambda=1520+273\sqrt{31}`$ and $`\kappa=\lambda^{-2}`$. The canonical logarithm on the upper half-plane is

~~~math
\mathcal L(z)=-10\pi iz+4\sum_m c_m\log(1-q^m),
~~~

where each logarithm uses its series at zero. Along the vertical line at the same endpoint it satisfies

~~~math
\lim_{y\downarrow0}
\bigl(\mathcal L(\alpha+i\kappa y)-\mathcal L(\alpha+iy)\bigr)
=\begin{cases}-6\pi i&\text{if there is no first drop},\\
0&\text{if there is a first drop}.
\end{cases}                                                     \tag{3}
~~~

In the first case use Dedekind's transformation law for the canonical $`\log\eta`$. The matrices acting on $`z`$ and $`31z`$ are $`\gamma`$ and $`\gamma'=\left(\begin{smallmatrix}1520&8463\\273&1520\end{smallmatrix}\right)`$. The two logarithmic automorphy factors cancel. For a matrix with entries $`a,b',c,d`$ and $`c>0`$ put $`\Phi=(a+d)/c-12s(d,c)`$, with $`s`$ the Dedekind sum. The exact values are

~~~math
s(1520,8463)=26909/50778,\qquad s(1520,273)=-59/819,\qquad
\Phi(\gamma)=-6,\quad\Phi(\gamma')=12 .
~~~

They follow by summing $`(2j-c)(2(dj\bmod c)-c)`$ over $`1\le j<c`$ and dividing by $`4c^2`$. The respective integer sums are $`151820578`$ and $`-21476`$. Consequently $`\mathcal L(\gamma z)-\mathcal L(z)=(\pi i/3)(-6-12)=-6\pi i`$ at every $`z`$. This counts three clockwise turns during the translation by $`\gamma`$. [Razar, equation (5), for the unwrapped logarithm](https://doi.org/10.1215/ijm/1256049416)

At $`\alpha`$ the derivative of $`\gamma`$ is $`\kappa`$, so $`\gamma(\alpha+iy)=\alpha+i\kappa y+O(y^2)`$. The hyperbolic norm $`(\Im z)|\mathcal L'(z)|`$ is invariant under $`\gamma`$ in the modular case. It is bounded in a fixed hyperbolic tube about the axis because the quotient of that tube by the translation has compact closure. The two points just compared are at hyperbolic distance $`O(y)`$ and approach the axis in that metric. Hence replacing one by the other changes $`\mathcal L`$ by $`O(y)`$. In the finite-product case $`\mathcal L`$ extends analytically across $`\alpha`$, so the difference is $`O(y)`$ there as well. This proves (3).

In terms of the actual coefficients $`a(k)=\sum_{m\mid k}m c_m`$, (3) gives the Abel limit

~~~math
\lim_{t\downarrow0}\sum_{k\ge1}\frac{a(k)}{k}\sin(2\pi k/\sqrt{31})
             \bigl(e^{-\kappa kt}-e^{-kt}\bigr)
=\begin{cases}3\pi/2&\text{if there is no first drop},\\
0&\text{if there is a first drop}.
\end{cases}
~~~

Indeed $`\log(1-q^m)=-\sum_{r\ge1}q^{mr}/r`$ converges absolutely for each positive height. The linear term in $`\mathcal L`$ has the same imaginary part at both heights. The ordinary quotient of the two values of $`U`$ tends to one in both cases. The modulus slope in (1) and the continuous phase in (3) retain information lost in that quotient limit. A positive lower bound for the displayed Abel sum along any sequence of heights tending to zero would suffice for the sharp benchmark assertion.
