# The shortest uniform width for a normalized dilate test

For a nontorsion algebraic unit with minimal polynomial $F$, degree $d$, roots $\alpha_i$ and logarithmic Mahler measure $H$, define

~~~math
 N_t(F)=\prod_{i=1}^d\frac{1+|\alpha_i|+\cdots+|\alpha_i|^t}{t+1},
 \qquad t\ge1 .
~~~

The numerator before normalization is the sharp limiting constant for $t+1$ consecutive prime-field dilates of one set at that multiplier. At width $t=d$ we have

~~~math
           \ln\!\left(\frac{\sinh H}{H}\right)
           \le \frac{\ln N_d(F)}d\le H .                              \tag{1}
~~~

Every positive lower bound on $H$ therefore gives a positive lower bound on the normalized logarithm, and the converse holds. For **every** positive integer function $t(d)=o(d)$ there are monic irreducible reciprocal $F$ of unbounded degree, with no root-of-unity quotient between distinct roots, for which

~~~math
 M(F)\ge 1+\frac{0.31\ln2}{1920},\qquad
                \frac{\ln N_{t(d)}(F)}{t(d)}\longrightarrow0.          \tag{2}
~~~

Thus even on this uniformly separated family any sublinear width loses the entire normalized separation. [Sharp consecutive-dilate formula](the-consecutive-dilate-minimum-and-its-successive-ratios.md)

## The linear width

Write $\delta_i=\ln|\alpha_i|$. Unit norm gives $\sum_i\delta_i=0$ and $\sum_i|\delta_i|=2H$. Let $f_t(s)$ be the logarithm of the mean of $e^{(j-t/2)s}$ over $0\le j\le t$. It is even and convex, since its second derivative is a variance. Centering leaves the product unchanged, so $\ln N_t=\sum_i f_t(\delta_i)\ge d f_t(2H/d)$ by Jensen. At $t=d$ the exponential of this last single-coordinate value is

~~~math
 \frac{\sinh(H+H/d)}{(d+1)\sinh(H/d)}
   =\frac{\sinh H\coth(H/d)+\cosh H}{d+1}
   \ge \frac{\sinh H}{H} .
~~~

Here $\coth u\ge1/u$ and $\cosh H\ge\sinh H/H$. The upper estimate follows from $f_t(s)\le t|s|/2$. This proves (1).

More generally, let $b$ count the roots off the unit circle and put $w=tH/b$. The same computation using those $b$ coordinates gives

~~~math
  \frac{b}{t}\ln\!\left(\frac{\sinh w}{w}\right)
     \le \frac{\ln N_t(F)}{t}\le H .
~~~

Indeed the single-coordinate exponential now equals $(\sinh w\coth(w/t)+\cosh w)/(t+1)$. In particular any width $t\ge c b$, with fixed $c>0$, gives lower bound $c^{-1}\ln(\sinh(cH)/(cH))$. To see monotonicity, $\ln(\sinh w/w)$ is the logarithm of the mean of $e^{wz}$ for $z$ uniform on $[-1,1]$, so it is convex and zero at the origin.

There is a uniform truncation estimate for the measure of each polynomial. Subtracting the lower bound from $H$ gives

~~~math
 0\le H-\frac{\ln N_t(F)}t
  \le\frac bt\ln\!\left(\frac{2w}{1-e^{-2w}}\right)
  \le\frac bt\ln(1+2tH/b).
~~~

The last inequality follows from $e^{2w}\ge1+2w$. If $H\le h_0$ and $t\ge s b$, the error is at most $\ln(1+2s h_0)/s$, since $\ln(1+y)/y$ decreases on the positive axis. Thus when $b\le B$ one width depending only on $B$, $h_0$ and the desired precision estimates the measure throughout the class, however high the degrees. Minimizing that normalized quantity over an unbounded-degree class still requires an arithmetic estimate.

For a unit $F$ and positive integers $u,v$ there is also the propagation bound

~~~math
 N_{uv-1}(F)\ge N_{u-1}(F)\,N_{v-1}(F)^u ,
 \qquad N_0(F)=1 .
~~~

Indeed $S_{uv-1}(r)=S_{u-1}(r)S_{v-1}(r^u)$, and the mean of the $u$-th powers of $1,r,\ldots,r^{v-1}$ is at least the $u$-th power of their mean. A uniform positive lower bound on $v^{-1}\ln N_{v-1}$ at one fixed width therefore gives a lower bound on $H$ throughout the same class by sending $u$ to infinity. The family below shows why this finite-width certificate cannot hold over all degrees.

## A reciprocal family at smaller widths

For $n\ge3$ put

~~~math
 Q_n(X)=X^{2n}-X^{n+1}-X^n-X^{n-1}+1 .
~~~

It has a unique positive root $R_n>1$ outside the circle, and this root strictly exceeds the moduli of all other roots. To prove the claim, the equation for a root $z=e^{u+iv}$ with $u>0$ is $z^n+z^{-n}=1+z+z^{-1}$. Taking real and imaginary parts gives

~~~math
 1=\frac{(1+2\cosh u\cos v)^2}{4\cosh^2(nu)}
         +\frac{\sinh^2 u\sin^2 v}{\sinh^2(nu)}.
~~~

The right side, as a quadratic in $\cos v$, has positive leading coefficient because $\tanh(nu)>\tanh u$, and its linear coefficient is positive too. Its unique maximum on $[-1,1]$ is therefore at $\cos v=1$. Hence $2\cosh(nu)\le1+2\cosh u$, with equality only on the positive real axis. The function $2\cosh(nu)-2\cosh u$ increases strictly from zero to infinity. Write $u_n=\ln R_n$ for its unique solution at level one. The inequalities $u_n<2/n$ for $n\ge3$ and $`nu_n\to\mathop{\mathrm{arcosh}}(3/2)`$ follow by substituting $2/n$ and then taking the limit in the defining equation. Reciprocity bounds the absolute log radius of **every** root by $u_n$.

Let $F_n$ be the minimal polynomial of $R_n$. If two distinct conjugates have root-of-unity quotient, a Galois automorphism taking one of them to $R_n$ sends the other to a different root of equal modulus. This contradicts strict domination.

We check reciprocity of $F_n$ for all large $n$. At $\theta=j\pi/n$ in $(\pi/3,\pi)$ the function $2\cos(n\theta)-1-2\cos\theta$ alternates strictly in sign as $j$ increases. Thus $Q_n$ has at least $4n/3-O(1)$ distinct roots on the unit circle, by conjugation. The reciprocal pairing leaves at most $n/3+O(1)$ roots outside, including multiplicities. Hence

~~~math
 \limsup_{n\to\infty}\ln M(Q_n)
       \le \tfrac13\mathop{\mathrm{arcosh}}(3/2)<2\ln\rho ,
 \qquad \rho^3=\rho+1,\quad \rho>1 .
~~~

For example $`\mathop{\mathrm{arcosh}}(3/2)<1`$ and $\rho>1.3>e^{1/6}$. If $F_n$ were nonreciprocal, both it and its distinct reciprocal would divide $Q_n$, contributing measure at least $\rho^2$ by Smyth. This proves reciprocity. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

If $d_n=\deg F_n$, Dimitrov's house theorem and $u_n<2/n$ give $d_n>n\ln2/8$. Dobrowolski's sparse-factor lemma, applied to the five terms of $Q_n$ of degree $2n$, gives $`M(F_n)-1\ge0.31d_n/(5!\,2n)`$. Together these give the first inequality of (2). [Dimitrov, Theorem 1](https://arxiv.org/pdf/1912.12545#page=1) · [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3)

Finally $0\le f_t(s)\le t^2s^2/8$. Indeed $f_t(0)=f_t'(0)=0$ and $f_t''$ is the variance of a tilted random variable in an interval of length $t$, hence at most $t^2/4$. Consequently

~~~math
 0\le\frac{\ln N_t(F_n)}t\le\frac t8\sum_i\delta_i^2
           \le \frac{td_n}{2n^2}\le\frac tn .
~~~

On this family the number $b_n$ of roots off the circle grows proportionally to $d_n$. Indeed $2H(F_n)=\sum_i|\delta_i|\le2b_n/n$, and the measure bound gives $H(F_n)\ge\ln(1+0.31\ln2/1920)>0$. Since $d_n\le2n$, taking $t=t(d_n)=o(d_n)$ proves (2). The unresolved lower estimate at linear width is precisely a uniform bound $\ln N_d(F)\ge c d$.
