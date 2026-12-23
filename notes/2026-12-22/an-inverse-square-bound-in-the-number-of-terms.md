# An inverse square bound in the number of terms

## The result

For a nonzero integral Laurent polynomial $P$ in any finite number of variables let $m(P)=\ln M(P)$, let $k$ count the nonzero terms, and let $\ell(P)$ be the sum of their absolute coefficients. We prove

~~~math
      \boxed{\displaystyle
         m(P)\ge\max\left\{\frac3{1024(k-1)^2},
                       \frac1{4096(k-1)\ln\ell(P)}\right\}
                          \quad(k\ge2,\ m(P)>0).}                   \tag{1}
~~~

In particular if the absolute coefficients are bounded by a fixed power of $k$, the bound is $\gg1/(k\ln k)$. The degrees, number of variables, and cyclotomic factors are unrestricted.

More generally, suppose $P=F/G$ is an integral Laurent polynomial, with nonzero integral Laurent polynomials $F,G$ of term counts $`k_F,k_G`$. Put

~~~math
          b=k_F+k_G-2,\qquad W=\ln(\ell(F)\ell(G)).
~~~

If $b\ge1$ and $m(P)>0$, we have

~~~math
          \boxed{\displaystyle
             m(P)\ge\max\left\{\frac3{1024 b^2},\frac1{4096 b W}\right\}.} \tag{2}
~~~

This includes quotients with arbitrarily many terms. Take $G=1$ for (1). When $P$ consists of one term, positive measure gives $m(P)\ge\ln 2$.

For comparison, [Shiwei Chen, *A polynomial sparsity bound for Mahler measure*, v1, Theorem 1](https://hexagonmath.org/pdf/2612.04014v1#page=1) gives $2^{-18}k^{-3}$ in the general case and separate stronger bounds under dimension hypotheses. The divisor bound there gives an inverse square in $k$ with an additional ratio of degrees. The inverse square in (1) uses all roots, including those of unity, throughout the trace argument. For earlier results see [Dobrowolski on the number of monomials](https://www.impan.pl/shop/publication/transaction/download/product/83526) and [Dobrowolski and Smyth on several variables](https://arxiv.org/abs/1606.04376). For quotients, (2) improves [the earlier factorial estimate](../2026-12-15/a-degree-uniform-gap-for-dense-polynomial-quotients-of-two-sparse-polynomials.md) when the two term counts are comparable and grow.

## An explicit constant from the trace estimate

First take $P$ univariate. Remove the lowest power of the variable. Its leading and constant coefficients have absolute value at most $M(P)$ by Jensen's formula applied in both orders. Thus when $`0<H=m(P)<\ln 2`$ we can take $P$ monic with constant coefficient $\pm1$. Write $`z_i`$ for its roots, including multiplicities, and $`\theta_i`$ for their arguments in turns in $[0,1)$. Let $d=\deg P$ and

~~~math
          D(x)=\#\{i:\theta_i\le x\}-d\cdot x
           -\int_0^1(\#\{i:\theta_i\le t\}-d\cdot t)\,dt,
                \qquad E=\max(1/\sqrt3,\|D\|_2).
~~~

We record an explicit version of [the bound without logarithms](applying-integer-trace-constraints-before-estimating-the-recurrence.md#a-bound-without-logarithms),

~~~math
                         H>\frac1{4096 E^2}.                       \tag{3}
~~~

Suppose instead $H\le1/(4096 E^2)$. Put

~~~math
          f_n=\frac1n\sum_i z_i^n,\qquad
          y_n=\frac1n\sum_i e^{2\pi\mathrm i n\theta_i},
                       \qquad R_n=f_n-y_n .
~~~

By [the trace and Fourier identities](integer-traces-and-displacement-of-the-angles.md#the-two-trace-sequences), $`\|y\|_2=\sqrt2\pi\|D\|_2`$ and $`f_n=\sum_{a\mid n}\lambda_{n/a}/a`$ for integers $`\lambda_j`$. These identities need only the integral coefficients of $`\prod_i(1-z_iT)`$ and apply without irreducibility. Likewise [the Blaschke recurrence and the Fejér estimate](integer-traces-and-displacement-of-the-angles.md#no-large-jump-in-the-error-sequence) apply with all roots. They give unbounded $R$ and

~~~math
       R_m=-v_m-\sum_{j+k=m,\ j,k\ge1}\frac{k}{m}v_jR_k+\epsilon_m,
               \qquad \|v\|_2\le\tfrac{10}7\sqrt H,
               \qquad |\epsilon_m|\le 11H .                        \tag{4}
~~~

Indeed $`\|v\|_2^2=e^{2H}-1\le 2H/(1-2H)`$ and the error is bounded by $2H+4H(1+e^H)$, using $`\sum_i|\ln|z_i||=2H`$. Our assumption and $E\ge1/\sqrt3$ give $H\le3/4096$, which ensures both numerical bounds.

Stop at the first $N$ for which $`R_*:=\|R_{\le N}\|_2\ge(9/2)E`$. By (4),

~~~math
       |R_N|\le \frac{10}{7\cdot64}(\sqrt3+9/2)+\frac{33}{4096}<1/5,
             \qquad R_*^2\le (9E/2)^2+1/25\le(23E/5)^2 .
~~~

For each integer $q\ge1$ sum $`|R_{aq}|/a`$ through $aq\le N$. Up to $a\le16/H$ use (4). The linear and bilinear terms cost at most

~~~math
                   \|v\|_2(\pi/\sqrt6+\pi R_*).
~~~

In fact the linear term uses Cauchy–Schwarz. The bilinear term after dropping $k/m\le1$ is bounded by the [Hilbert matrix argument on complementary residues](applying-integer-trace-constraints-before-estimating-the-recurrence.md#the-recurrence-on-multiples-of-an-index). For the constant, the matrix $1/(1+j+k)$ on indices starting at zero has norm at most $\pi$. Use weights $(k+1/2)^{-1/2}$ and bound the weighted row sum by

~~~math
         \int_0^\infty \frac{t^{-1/2}}{j+1/2+t}\,dt
                              =\frac\pi{\sqrt{j+1/2}}
~~~

by convexity on each unit interval and the midpoint rule. Symmetry and weighted Cauchy–Schwarz give the norm bound.

The errors cost at most $11H(1+\ln(16/H))$, increasing in $H$ on this range. For $a>16/H$ use Cauchy–Schwarz directly on $R$, giving at most $`\sqrt{H/15}\,R_*`$ since the sum of $a^{-2}$ on that tail is at most $1/\lfloor16/H\rfloor$. Using $\sqrt H\le\sqrt3/64$ and $`\sqrt H\,R_*\le23/320`$ gives

~~~math
 \begin{aligned}
       \sup_{q\ge1}\sum_{a\le N/q}\frac{|R_{aq}|}{a}
            &\le \frac{10\pi}{448\sqrt2}
            +\left(\frac{10\pi}7+\frac1{\sqrt{15}}\right)\frac{23}{320}
            +\frac{33}{4096}\left(1+\ln\frac{65536}3\right)
             <0.49 .
 \end{aligned}
~~~

The [integer Fourier inequality (2)](applying-integer-trace-constraints-before-estimating-the-recurrence.md#an-integer-trace-inequality) gives $`|f_m|\le\sum_{a\mid m}|f_{m/a}|^2/a`$. Interchanging the sums yields $`\sum_{m\le N}|f_m R_m|\le\tfrac12\sum_{m\le N}|f_m|^2`$. Thus

~~~math
       \|y\|_2^2\ge\sum_{m\le N}|f_m-R_m|^2\ge R_*^2,
~~~

contradicting $`\sqrt2\pi<9/2`$. This proves (3).

## Counting roots in sectors

Let $`V(X)=\sum_{j=0}^{r-1} c_j X^{n_j}`$ be a real polynomial with nonzero coefficients $`c_j`$ and strictly increasing exponents starting at $`n_0=0`$. For the centered discrepancy $`D_V`$ defined above we claim the sharp bounds

~~~math
          \|D_V\|_p\le\frac{r-1}{2(p+1)^{1/p}}\quad(1\le p<\infty),
                    \qquad \|D_V\|_\infty\le\frac{r-1}{2}.
~~~

For $r=1$ the discrepancy is zero. Otherwise write $e(x)=\exp(2\pi\mathrm i x)$. For a ray avoiding all zeros let $A(x)$ be the net change in radians of a continuous argument of $V(t e(x))$ from $t=0$ to $t=\infty$. The argument has endpoint limits since the constant and leading terms dominate at the respective ends. For two such rays $`0<x<y<1`$, apply the argument principle to the sector from $x$ to $y$, truncated at small and large radii. The inner arc contributes zero in the limit and the outer arc contributes $2\pi\deg(V)(y-x)$. The outward ray contributes $A(x)$ and the inward ray contributes $-A(y)$. Thus

~~~math
            D_V(y)-D_V(x)=\frac{A(x)-A(y)}{2\pi}.
~~~

Since $A(1-x)=-A(x)$ by conjugation and $`D_V`$ has mean zero, we get $`D_V(x)=-A(x)/(2\pi)`$ almost everywhere.

Fix the ray and put $`w_j=c_j e(n_jx)`$. For almost every angle $\psi\in[0,\pi)$ the real polynomial

~~~math
             \Im(e^{-\mathrm i\psi} V(t e(x)))
                   =\sum_j \Im(e^{-\mathrm i\psi} w_j)t^{n_j}
~~~

has no zero coefficient among the displayed terms. Each level $\psi+\pi m$, $m\in\mathbb Z$, strictly between the two endpoint arguments is attained at some positive $t$, giving a distinct positive root. By Descartes' rule the number of these levels is at most the number of sign changes of the displayed coefficients. Integrating the level count in $d\psi$ gives exactly $`|A(x)|`$, since the intervals $[m\pi,(m+1)\pi)$ tile the line. Each consecutive pair contributes to the integrated sign count its shorter angular distance $`\Delta_j(x)\in[0,\pi]`$ between $`w_{j-1}`$ and $`w_j`$. Indeed the two imaginary parts have opposite signs precisely when the line through zero at angle $\psi$ separates the two vectors. Hence

~~~math
                 2\pi |D_V(x)|\le\sum_{j=1}^{r-1}\Delta_j(x).
~~~

Under uniform $x$, each $`\Delta_j`$ is uniform on $[0,\pi]$, since $`n_j-n_{j-1}`$ is a nonzero integer. The triangle inequality in $L^p$ proves the bounds. Equality holds for $V=(1-X)^{r-1}$, whose discrepancy is $(r-1)(1/2-x)$ almost everywhere.

Remove the lowest powers from $F,G,P$ in the univariate identity $F=PG$. The identity persists, since lowest exponents add. Then $`D=D_F-D_G`$ by addition of the root counts. Applying the bounds to $F$ and $G$ gives

~~~math
                     \|D\|_\infty\le b/2,\qquad
                     \|D\|_2\le b/\sqrt{12}.                       \tag{5}
~~~

When $b\ge2$, we have $b/\sqrt{12}\ge1/\sqrt3$, so (3) gives $H>12/(4096 b^2)=3/(1024 b^2)$. For $b=1$ the normalized $F$ must be a binomial and $G$ constant, since $\deg F\ge\deg G$ rules out the other order. Thus $P$ is an integral binomial. Its Mahler measure is the maximum of the two absolute coefficients, so positive log measure gives $H\ge\ln 2$ and both bounds in (2).

## Keeping the coefficient lengths

For a polynomial $V$ with nonzero constant define $`L_V`$ to be its centered logarithm on the unit circle. Then $`\|L_V\|_1\le2\ln\ell(V)`$ for integral $V$ by bounding its positive part, using $m(V)\ge0$. In particular $`\|L_P\|_1\le2W`$. We continue with $`H<\ln 2`$ so the normalized $P$ is monic. Move its roots radially to the unit circle and put

~~~math
                L_0(x)=\sum_i\ln|1-e^{2\pi\mathrm i(x-\theta_i)}|.
~~~

The logarithm from each linear factor after centering is $`\ln|1-\exp(-u_i)e^{2\pi\mathrm i(x-\theta_i)}|`$ with $`u_i=|\ln|z_i||`$. Its difference from the corresponding summand in $`L_0`$ is at least $`-u_i/2`$ because $`|1-r e^{\mathrm i t}|^2\ge r|1-e^{\mathrm i t}|^2`$ for $0\le r\le1$. Since $`\sum_i u_i=2H`$, we have $`L_0\le L_P+H=\ln|F|-\ln|G|`$ almost everywhere. To bound $`\|L_0\|_1`$ by $2W$, use

~~~math
        \int (\ln|F|)_+\le\ln\ell(F),\qquad
        \int (\ln|G|)_-\le\int (\ln|G|)_+\le\ln\ell(G).
~~~

The mean of $`L_0`$ is zero, so the claim follows.

Consider the analytic function inside the disk

~~~math
             V(Z)=\sum_i\log(1-Ze^{-2\pi\mathrm i\theta_i}),
                         \qquad V(0)=0 .
~~~

Its boundary real part is $`L_0`$ and its boundary imaginary part is $-\pi D$ by the argument of $1-e^{2\pi\mathrm i t}$ for $`0<t<1`$. Its imaginary part inside the disk is therefore bounded by $\pi b/2$ by (5) and Poisson averaging of the bounded boundary values. Each summand has bounded imaginary part in the disk, so this averaging also follows by taking radial limits in the Poisson formula.

Integrate the real part of $\cos(2V/(\pi b))$ on concentric circles and pass to the boundary. The imaginary part bound allows dominated convergence, and the mean is one by analyticity. Hence

~~~math
 \begin{aligned}
   \frac{2\|D\|_2^2}{b^2}
       &\le\int(\cosh(2D/b)-1)
        =\int\cosh(2D/b)\big(1-\cos(2L_0/(\pi b))\big)
 \\    &\le\frac{2\cosh 1}{\pi b}\|L_0\|_1
                      \le\frac{4\cosh 1}{\pi b}W .
 \end{aligned}
~~~

Here $`1-\cos u\le |u|`$. This gives $`\|D\|_2^2\le bW`$ since $`2\cosh 1<\pi`$. As $b\ge1$ and $W\ge\ln 2>1/3$, also $E^2\le bW$. Equation (3) proves the second bound in (2). The case $H\ge\ln2$ satisfies both claimed inequalities immediately.

## Laurent polynomials in several variables

Apply the substitution $`X_i=T^{m^{i-1}}`$ with positive integers $m$ tending to infinity. Distinct exponent vectors in each of the three finite supports remain distinct for all sufficiently large $m$, since each difference gives a nonzero polynomial in $m$. Thus the term counts and coefficient lengths persist exactly. The shortest nonzero integer relation among the substitution exponents tends to infinity in supremum norm, since each fixed bound allows only finitely many such vectors and each can vanish at only finitely many $m$.

The [Boyd–Lawton theorem](https://www.sciencedirect.com/science/article/pii/0022314X8390063X), also [stated for these substitutions in Theorem 1.1](https://dms.umontreal.ca/~mlalin/Boyd-Lawton-gen-fv.pdf#page=1), gives convergence of the logarithmic measures of the specializations of $P$ to $m(P)$. One may clear monomials before applying it. When $m(P)>0$ the specialized measures are eventually positive. Apply the univariate bounds and pass to the limit.

## Further savings for a concentrated expansion

In one variable suppose $`U=\max_i\ln|z_i|\ge\eta H`$ for some fixed $\eta>0$. Equations (5) and [the trace intervals with several expanding conjugates](trace-intervals-with-several-expanding-conjugates.md#a-logarithmic-obstruction-to-cyclotomic-corrections) imply for small $H$

~~~math
               H b^2\gg_\eta \ln(1/H).
~~~

If $P$ is a Salem polynomial times a cyclotomic product then [the longer Salem intervals](longer-trace-intervals-for-salem-numbers.md#the-bounds-after-arbitrary-cyclotomic-corrections) give $H b^2\gg (\ln(1/H))^{3/2}$. In either case one can also replace $b^2$ on the left by $bW$ using the coefficient-length estimate. The hypotheses here concern the roots of $P$ itself. The sector bounds permit $F$ and $G$ to have arbitrary additional common factors.
