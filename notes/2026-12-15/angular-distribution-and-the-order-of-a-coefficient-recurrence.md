# Angular distribution and the order of a coefficient recurrence

Let $P$ be a monic reciprocal irreducible integer polynomial of degree $d$ and positive logarithmic Mahler measure. Let $s=s(P)$ be the least positive integer such that some rational $C$ with $C(0)\ne0$ and $\deg C\le s$ makes $CP$ vanish outside its first and last $s+1$ coefficient positions. Then

~~~math
 d\ge100001\,s^{3/2}\log(10^6s)\quad\Longrightarrow\quad M(P)>61/50.
~~~

More generally, along any sequence with $d/(s^{3/2}\log(2s))\to\infty$, the lower limit of $M(P)$ is at least the real root $\rho$ of $X^3-X-1$. The degree test applies to the ratio of consecutive Gram determinants at $d^2$ because that ratio is at least $M(P)^2$. The earlier quadratic cutoff has a smaller constant. [Short-recurrence reduction and quadratic cutoff](a-degree-cutoff-from-a-short-recurrence-in-the-coefficients.md) · [Gram determinant comparison](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## Reduction to the two ends

Write $m(D)=\log M(D)$. We use the short-recurrence reduction for $n>3s$. After cancelling common factors it gives

~~~math
 CP=X^n B\pm B^*,\qquad n\ge d-s,\qquad B^*(X)=X^bB(1/X),\qquad b=\deg B\le s,
~~~

with $B,C$ primitive integer polynomials, $B(0)\ne0$, $b\ge1$ and $`\gcd(B,B^*)=1`$. Each of the $J$ primitive irreducible factors of $B$, counted with multiplicity, has measure at least $\rho$. Indeed each is nonreciprocal, and a nonunit leading coefficient already gives measure at least two. Thus $H=m(B)\ge\log\rho>1/4$ and $J\le4H$. Evaluating $`\beta^n=\pm B^*(\beta)/B(\beta)`$ at the roots of $C$ gives

~~~math
 m(C)\le\frac{s}{n-s}\log\|B\|_1
       \le\frac{s}{n-s}(s\log2+H).
~~~

Here $`\|B\|_1`$ is the sum of absolute coefficients. On a circle of radius $t>1$ where $`|B^*/(X^nB)|\le u<1`$, Jensen's formula also gives

~~~math
 m(P)\ge H-b\log t-m(C)+\log(1-u).                                      \tag{1}
~~~

These height and circle inequalities are proved in the companion note. [Reduction, heights and Jensen's formula](a-degree-cutoff-from-a-short-recurrence-in-the-coefficients.md#the-contribution-of-the-denominator) · [Smyth's nonreciprocal measure bound](https://doi.org/10.1112/blms/3.2.169)

We first bound $H$ when $m(P)\le\log2$ and $n\ge100s$. There is a radius $9/8\le t\le5/4$ with $`\sup_{|z|=t}\log|B^*(z)/B(z)|\le5s`$. For completeness, average $t=1+v/8$ for $1\le v\le2$. A root of modulus at most one contributes at most zero. For a root of modulus $1+w/8>1$, the maximum of the modulus ratio for this root is $(t(1+w/8)-1)/|t-(1+w/8)|\le(2+2w)/|v-w|$. For $w\ge4$ this is at most five. Otherwise its logarithm averages to at most $\log10+2<5$. Summing the averaged maxima proves the assertion. We can use $u=\exp(5s-n\log(9/8))<1/2$ in (1), whence

~~~math
 H\le 2\log2+s\log(5/4)+(s\log2+H)/99 .
~~~

Since $2\log2+s\log(5/4)+s\log2/99<2s$, this gives $H\le3s$.

## A circle on which the angular potential is small

Fix $0<\eta\le1/1000$ and set

~~~math
 \delta=\frac{\eta(1+H)}s,\qquad L=\log(1000s/\eta).
~~~

Then $\eta/s\le\delta\le4\eta$. Choose $t\in[1+\delta,1+2\delta]$ at distance at least $\delta/(4s)$ from every root modulus of $B$. The deleted intervals have total length at most $\delta/2$. Write the $b$ roots as $\alpha_i=r_i e^{i\theta_i}$ and set

~~~math
 u_i=e^{i\theta_i}\min(r_i/t,t/r_i),\qquad
 J_t=\log|\mathop{\mathrm{lc}}(B)|+\sum_i\log\max(t,r_i).
~~~

The angular variation of $\log|B|$ is the logarithmic potential of these points.

~~~math
 \log|B(te^{i\theta})|-J_t=\sum_i\log|1-u_i e^{-i\theta}|.
~~~

We claim that its absolute value is at most $`V=8(1+H)\sqrt{s}\,L`$ on the whole circle. To prove this, take one irreducible factor $f$ of degree $e$, and restrict indices to its roots. Write $H_f=m(f)$. The integral discriminant of $f$ is nonzero, so

~~~math
 \prod_{i\lt j}\frac{|\alpha_i-\alpha_j|}
 {\max(1,r_i)\max(1,r_j)}\ge e^{-(e-1)H_f}.
~~~

For arbitrary nonzero complex $x,y$, put $u(x)=x/\max(1,|x|)^2$. Then $|x-y|/(\max(1,|x|)\max(1,|y|))\le|1-u(x)\overline{u(y)}|$. When both points are inside the unit disk this follows by subtracting squared moduli, giving $(1-|x|^2)(1-|y|^2)\ge0$. Inverting both points proves the exterior case, and for one inside and one outside the inequality is equality. Apply this to $x=\alpha_i/t,y=\alpha_j/t$. The normalized distance of the scaled points is at least $1/t$ times the original normalized distance. Hence

~~~math
 \prod_{i\lt j}|1-u_i\overline{u_j}|
 \ge t^{-e(e-1)/2}e^{-(e-1)H_f}.
~~~

The radial separation gives $1-|u_i|\ge\delta/(8s)$, using $t+\delta/(4s)<2$. The absolutely convergent logarithmic series gives the following bound for the Fourier coefficients of the angular distribution.

~~~math
 \begin{aligned}
 E_f&=\sum_{h\ge1}\frac1h\left|\sum_{i\in f}u_i^h\right|^2
     =-\sum_{i,j\in f}\log|1-u_i\overline{u_j}|
    \\ &\le e\bigl(2H_f+2s\delta+\log(8s/\delta)\bigr).
 \end{aligned}
~~~

Use one such estimate for each occurrence of a factor. Cauchy–Schwarz, $\sum e=b\le s$, $\sum H_f=H$, and $J\le4H$ give

~~~math
 \sum_f\sqrt{E_f}
 \le\sqrt{s\left(2H+4H(2\eta(1+H)+2L)\right)}
 \le 4(1+H)\sqrt{sL}.
~~~

To recover the pointwise potential, let $\sigma=\delta/(100s^2)$. Replacing each $u_i$ by $e^{-\sigma}u_i$ changes its logarithm of absolute value by at most $\sigma/(1-|u_i|)$, by differentiating in the smoothing parameter. The total change is less than one. The smoothed Fourier series for a factor $f$ has absolute value at most

~~~math
 \sqrt{E_f}\left(\sum_{h\ge1}e^{-2h\sigma}/h\right)^{1/2}
 \le\sqrt{3L E_f},
~~~

since $1-e^{-2\sigma}\ge\sigma$ here and $\log(1/\sigma)\le3L$. Summing proves the claimed bound $V$.

## The effective cutoff

We have $H\le J_t\le H+s\log t$ and $s\log t\le2\eta(1+H)$. Cauchy's coefficient formula on this same circle yields

~~~math
 \log\|B\|_1\le\log(s+1)+J_t+V\le11(1+H)\sqrt{s}\,L .
~~~

Also $`|B^*(z)|\le t^b\|B\|_1`$ while $\log|B(z)|\ge J_t-V$. Keeping $J_t$ in the coefficient estimate therefore gives

~~~math
 \sup_{|z|=t}\log|B^*(z)/B(z)|
 \le b\log t+\log(s+1)+2V\le18(1+H)\sqrt{s}\,L.
~~~

If $n\ge100\eta^{-1}s^{3/2}L$, then $`n\log t\ge n\delta/2\ge50(1+H)\sqrt{s}\,L`$. The relative error $u$ in (1) is at most $\eta$. Moreover $`s\log\|B\|_1/(n-s)\le\eta(1+H)`$. Under the standing assumption $M(P)\le2$, (1) proves

~~~math
 m(P)\ge (1-3\eta)H-5\eta.
~~~

For $\eta=1/1000$ this exceeds $\log(61/50)$ since $H>1/4$ and $\log(61/50)<11/50$. The stated degree condition implies the one on $n$ because $n\ge d-s$. For the limiting assertion apply the inequality at each fixed $\eta$, use $H\ge\log\rho$, and then send $\eta$ to zero. The hypothesis $M(P)\le2$ only entered to bound $H$ and is automatic for any sequence with measures tending below $\rho$.
