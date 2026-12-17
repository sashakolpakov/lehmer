# A hyperbolic orbit sign test for the score product

Let $`G_N`$ be the minimum of $`2^{\deg P}\|P^{[N]}\|_1`$ over minimal polynomials of nontorsion algebraic units. The polynomial $`P^{[N]}`$ raises the roots to their $`N`$th powers with multiplicity, and the norm sums the absolute coefficients. Write $`\tau_0`$ for the degree-ten Lehmer number. Consider the selector and its canonical logarithm on the upper half-plane,

~~~math
 S=\{m\ge1:G_{64m^6}/1024\text{ is an odd integer}\},\quad
 H(z)=-30z+\frac{24}{2\pi i}\sum_{m\in S}\log(1-e^{2\pi i m z}),\quad
 Q(z)=H'(z).
~~~

Each logarithm uses its power series at $`q=e^{2\pi i z}=0`$. Fix one hyperbolic transformation and its orbit,

~~~math
 \gamma=\begin{pmatrix}1&2\\31&63\end{pmatrix},\qquad
 z_j=\gamma^j i=x_j+iy_j,\qquad
 \alpha=-1+\sqrt{33/31}.
~~~

**Theorem.** If the degree-ten benchmark attains the smallest measure, then $`H(z_j)-H(i)=-90j`$ and $`\Re(Q(z_j)+30)<0`$ for every $`j\ge1`$. If a unit of smaller measure exists, $`H(z_j)`$ converges and $`\Re(Q(z_j)+30)\to12\sum_{m\in S}m>0`$. Thus either unbounded winding along this orbit or the nonpositive derivative sign infinitely often would prove benchmark optimality. Establishing either property for the unrestricted scores remains open.

A single sign also gives a finite arithmetic conclusion. Whenever $`\Re(Q(z_j)+30)\le0`$, every integer $`m<8\cdot10^{-5}/\sqrt{y_j}`$ prime to 31 belongs to $`S`$. For sufficiently large such $`j`$, this proves more than $`e^{n/55}`$ binary subset sums of $`1,x,\ldots,x^{n-1}`$ at every prime $`p`$ and multiplier $`x\in\mathbb F_p^\times`$ of order at least $`n=\lceil\log_2p\rceil`$, throughout $`n\le64\cdot10^{-30}y_j^{-3}`$.

## The period of the logarithm

The established score comparison shows that $`1\in S`$. When the benchmark is optimal, $`S`$ consists of all positive indices prime to 31. After any drop, the first missing index $`M`$ prime to 31 exists, and $`S`$ has no index at or above $`bM`$, where $`b=(17/6)^{1/6}<6/5`$. At each surviving index prime to 31 the score equals that of the benchmark. [Score comparison and transition interval](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

On the full branch $`V=\exp(2\pi iH)=\Delta(z)/\Delta(31z)`$. Translation $`Tz=z+1`$ gives $`H(Tz)=H(z)-30`$ directly from the logarithm. For $`Wz=-1/(31z)`$, weight-twelve inversion gives $`V(Wz)V(z)=31^{12}`$, so $`H(Wz)+H(z)`$ is constant by continuity. Consequently $`A=WT^{-1}W^{-1}`$, represented by the matrix with rows $`(1,0)`$ and $`(31,1)`$, satisfies $`H(Az)=H(z)-30`$. Now $`\gamma=AT^2`$, giving the claimed period $`-90`$. This is the winding number of $`V`$ around zero on the loop represented by $`\gamma`$ on the modular curve. [Dedekind eta transformation](https://dlmf.nist.gov/23.18.E5) · [Discriminant product](https://dlmf.nist.gov/27.14)

Write $`(c,d)`$ for the bottom row of $`\gamma^j`$. Right multiplication by $`\gamma`$ sends it to $`(c+31d,2c+63d)`$, so $`0<c/d<1/2`$ for $`j\ge1`$. Differentiating the period gives $`Q(z_j)=(ci+d)^2 Q(i)`$, with $`Q(i)<-30`$ by the product. Since $`y_j=1/(c^2+d^2)`$ and $`(d^2-c^2)/(c^2+d^2)>3/5`$, it follows that $`\Re Q(z_j)<-18/y_j`$. Already $`y_1=1/(31^2+63^2)`$, and the heights decrease to zero.

The attracting fixed point $`\alpha`$ satisfies $`31\alpha^2+62\alpha-2=0`$. From $`\gamma^j\alpha=\alpha`$ and the determinant-one difference formula,

~~~math
 |z_j-\alpha|=y_j\,\frac{|i-\alpha|\,|ci+d|}{c\alpha+d}<2y_j .
~~~

If $`S`$ is finite, every factor extends across $`\alpha`$ with nonzero value because $`\alpha`$ is irrational. The boundary value of $`\Re(w/(1-w))`$ is $`-1/2`$ for $`|w|=1`$, $`w\ne1`$. The series derivative therefore gives the positive limit in the theorem. In addition, the argument of $`1-e^{2\pi i t}`$ for nonintegral $`t`$ is $`\pi(\{t\}-1/2)`$, where braces denote fractional part. In this case the limiting real part of the winding is the explicit number

~~~math
 \lim_j \Re H(z_j)
   =\left(12\sum_{m\in S}m-30\right)\alpha
       -12\sum_{m\in S}\lfloor m\alpha\rfloor-6|S| .
~~~

## How far one sign certifies the scores

Only the finite branch needs an estimate. Write $`L=\max S`$ and $`y=y_j`$. Since every $`m<M`$ prime to 31 survives, subtracting the multiples of 31 from the sum of the first $`M-1`$ integers gives

~~~math
 \sum_{m\in S}m\ \ge\ \frac{15}{31}(M-1)^2\ >\ \frac{L^2}{16}.
~~~

Here $`M\ge2`$ and $`L<bM<6M/5`$. Put $`q_j=e^{2\pi i z_j}`$ and $`P_m=(1-|q_j^m|^2)/|1-q_j^m|^2`$. The identity $`2\Re(w/(1-w))=(1-|w|^2)/|1-w|^2-1`$ gives

~~~math
 \Re(Q(z_j)+30)=12\sum_{m\in S}m(1-P_m).
~~~

We show this is positive if $`yL^2\le10^{-8}`$. Let $`\|t\|`$ denote distance to the nearest integer. The other root of the equation for $`\alpha`$ is $`\beta=-2-\alpha`$. For integers $`r\ge1`$ and $`a`$ nearest to $`r\alpha`$, the nonzero integer $`31(a-r\alpha)(a-r\beta)`$ has absolute value at least one. Since $`|a/r-\beta|<3`$, one gets $`\|r\alpha\|\ge1/(93r)`$. Using $`|x_j-\alpha|<2y`$, for $`1\le r\le L`$ we obtain $`\|rx_j\|\ge1/(186L)`$. The points $`0,x_j,\ldots,Lx_j`$ modulo one are therefore separated by at least $`\delta=1/(186L)`$. On each side of zero each half-open interval of length $`\delta`$ contains at most one point, whence

~~~math
 \sum_{m\le L}\|mx_j\|^{-2}\le2\delta^{-2}\sum_{k\ge1}k^{-2}
 <4(186L)^2 .
~~~

For $`m\le L`$, one has $`|q_j^m|>1/2`$, $`1-|q_j^m|^2\le4\pi my`$ and $`|1-q_j^m|^2\ge8\|mx_j\|^2`$. Thus $`P_m\le2my/\|mx_j\|^2`$. It follows that $`\sum_{m\in S}mP_m<8\cdot186^2 yL^4<L^2/16`$. This proves positivity under the stated assumption. A nonpositive sign forces $`L>10^{-4}/\sqrt y`$, and hence $`M>L/b>8\cdot10^{-5}/\sqrt y`$.

For sufficiently small $`y`$ choose an integer $`m`$ prime to 31 between $`10^{-5}/\sqrt y`$ and $`2\cdot10^{-5}/\sqrt y`$. The preceding estimate gives $`m\in S`$. At $`N=64m^6`$ the benchmark score wins, so $`\ln G_N\ge N\ln\tau_0`$. If the finite-field conclusion failed, the fixed-scale inverse theorem would supply a unit of degree $`d\le n\ln2/12`$ and log measure below $`3/160`$. Its log score at $`N`$ is at most $`N(3/160)+2d\ln2`$. For $`n\le N`$ this contradicts $`\ln\tau_0>\ln(7/6)>1/7>3/160+(\ln2)^2/6`$. Finally $`N\ge64\cdot10^{-30} y^{-3}`$. [Fixed-scale inverse and the measure margin](a-first-drop-test-at-every-fourier-index-and-the-prime-width-it-certifies.md#the-measure-margin-and-the-prime-widths)
