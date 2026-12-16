# Testing the first Graeffe drop against the full weight-two modular space

Let $`G_n`$ be the minimum of $`2^{\deg P}L(P^{[n]})`$ over monic irreducible integer polynomials of nontorsion algebraic units. Here $`P^{[n]}`$ raises each root to the $`n`$th power with multiplicity and $`L`$ sums the absolute coefficients. A first drop means that $`G_n`$ beats the degree-ten Lehmer polynomial at a dyadic width $`n\ge64`$. It exists exactly when some such unit has smaller Mahler measure than the benchmark. Its characteristic-two factorization into reciprocal irreducible quintics gives order 31 for each root, which fixes the modular level here. [Benchmark factorization](a-level-31-modular-unit-for-the-first-graeffe-drop.md#the-modular-unit-of-one-polynomial)

Set $`c_m=(G_{64m^6}/1024)\bmod2\in\{0,1\}`$ and $`S=\{m:c_m=1\}`$. Without a drop, $`S`$ comprises all positive integers prime to 31. After a drop it is finite and contains one. [Seeded parities and the transition interval](how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

Write $`q=e^{2\pi i z}`$ and take the parity Lambert series and its benchmark to be

~~~math
 L_S(z)=\frac54+\sum_{m\in S}m\frac{q^m}{1-q^m},\qquad
 E(z)=\frac54+\sum_{31\nmid m}m\frac{q^m}{1-q^m}
     =\frac{31 E_2(31z)-E_2(z)}{24}.
~~~

On the circle at height $`y>0`$ let $`\|f\|_y^2=\int_0^1|f(x+iy)|^2\,dx`$. For $`\mathcal M=M_2(\Gamma_0(31))`$ of trivial character put $`e_S(y)=\min_{f\in\mathcal M}\|L_S-f\|_y/\|L_S\|_y`$. The minimizing modular form can be chosen independently at each height, with unrestricted complex coefficients. Without a drop $`L_S=E`$ and $`e_S(y)=0`$ at every height. After a drop write

~~~math
 a_c=\#\{m\in S:c\mid m\},\qquad C_c=\frac{1-\gcd(c,31)^2/31}{24c^2}.
~~~

Then the exact limiting fraction of squared norm explained by the best modular form is

~~~math
 \lim_{y\downarrow0}(1-e_S(y)^2)=
 \frac12\frac{\big(\sum_{c\ge1}\varphi(c)a_c C_c\big)^2}
 {(\sum_{c\ge1}\varphi(c)a_c^2)(\sum_{c\ge1}\varphi(c)C_c^2)}.       \tag{1}
~~~

Write $`P(X)=1-e_S(1/(4\pi X))^2`$ for the fraction of squared norm captured by the projection. It equals one identically at the benchmark. After a drop, let $`M`$ be the first positive integer prime to 31 missing from $`S`$. We prove

~~~math
 \lim_{X\to\infty}P(X)\le\min\!\left(\frac{993}{2048},\frac{15}{\log M}\right),
 \qquad P(X)\asymp\frac{1}{1+\log\min(M,X/M)}\quad(X\ge M).       \tag{2}
~~~

All logarithms are natural. The comparison constants are absolute. In particular **capturing half the squared norm on any unbounded sequence of circles would exclude every drop**. An independent lower bound $`\limsup P(X)\ge\eta>0`$ would already restrict the first missing index to $`M\le\exp(15/\eta)`$. Such a bound with a specified $`\eta`$ would leave finitely many integer score comparisons. The missing step is a lower bound from the arithmetic of the minimizing polynomials. Removing the constant from $`L_S`$ preserves its limiting captured fraction in both cases.

## The two orders of boundary poles

Suppose $`S`$ is finite. At any reduced rational $`a/c`$ where $`a_c>0`$, the singular part of $`L_S(x+iy)`$ is $`a_c/(2\pi(y-i(x-a/c)))`$. The remainder is bounded in a fixed neighborhood since there are finitely many terms. The distinct rationals are understood modulo one. With $`x-a/c=yt`$, write $`K_j(t)=(1-it)^{-j}`$ for $`j=1,2`$. Thus $`y^{1/2}L_S`$ has limiting squared norm $`\|K_1\|_2^2\sum_c\varphi(c)(a_c/(2\pi))^2`$, wholly concentrated at those rationals. More precisely its mass off the union of the arcs of radius $`\sqrt y`$ about them tends to zero by integration of the simple-pole tails.

For the Eisenstein series an approximation with finitely many poles is available in the same norm. Put $`U(z)=q/(1-q)^2`$ and truncate

~~~math
 E_R(z)=\tfrac54+\sum_{r\le R}\big(U(rz)-31U(31rz)\big).
~~~

Expanding the Lambert denominators gives $`E=\lim E_R`$, and Parseval gives $`y^{3/2}\|E-E_R\|_y\ll\sum_{r>R} r^{-3/2}`$ uniformly in $`0<y\le1`$. At $`a/c`$ the double-pole coefficient of $`E_R`$ is

~~~math
 C_{c,R}=\frac1{4\pi^2}\sum_{r\le R}
            \frac{\mathbf1_{c\mid r}-\mathbf1_{c\mid31r}/31}{r^2}.
~~~

The other terms in its local Laurent expansion are bounded. For fixed $`R`$ the normalized function $`y^{3/2}E_R`$ therefore has local profile $`C_{c,R}K_2`$ under the same change of variables, with squared norm concentrated on finitely many arcs of radius $`\sqrt y`$. Here $`|C_{c,R}|\ll c^{-2}`$ and $`C_{c,R}\to C_c`$. Taking $`R\to\infty`$ using the uniform norm tail gives $`y^3\|E\|_y^2\to\|K_2\|_2^2\sum_c\varphi(c)C_c^2>0`$. Taking the mixed inner product first for $`E_R`$, then sending $`R\to\infty`$, gives

~~~math
 \lim_{y\downarrow0}y^2\langle L_S,E\rangle_y
  =\langle K_1,K_2\rangle\sum_c\varphi(c)\frac{a_c}{2\pi} C_c .
~~~

Different poles have zero limiting cross term by localization to disjoint arcs. The three kernel integrals are $`\|K_1\|_2^2=\pi`$, $`\|K_2\|_2^2=\pi/2`$, and $`\langle K_1,K_2\rangle=\pi/2`$, the last by integrating $`(1-it)/(1+t^2)^2`$. This gives precisely the factor $`1/2`$ in the squared correlation. [Eisenstein dilation estimate and rational pole calculation](the-eisenstein-profile-on-full-circles-for-the-graeffe-minimum.md#where-the-mass-goes)

## Projection onto the cusp forms

The weight-two Eisenstein quotient at this prime level is one-dimensional. For example, a weight-two form gives a differential with at most simple poles at the two cusps of $`X_0(31)`$, whose residues sum to zero. Vanishing residues characterize cusp forms, and $`E`$ has nonzero constant at infinity. Thus $`\mathcal M=\mathbb C E\oplus S_2(\Gamma_0(31))`$. Fix a basis $`f_1,\ldots,f_s`$ of the cusp space. Each $`y|f_j(x+iy)|`$ is bounded on the upper half-plane by modular invariance of its absolute value and decay at every cusp. The invariant functions $`y^2 f_i(z)\overline{f_j(z)}`$ are continuous and tend to zero in every cusp. Expanding closed horocycles give

~~~math
 \lim_{y\downarrow0} y^2\langle f_i,f_j\rangle_y=
 \frac1{\operatorname{area}(\Gamma_0(31)\backslash\mathbb H)}
 \int_{\Gamma_0(31)\backslash\mathbb H}
              (\Im z)^2 f_i(z)\overline{f_j(z)}\,d\mu(z),
 \qquad d\mu=(\Im z)^{-2}dx\,dy.
~~~

The equidistribution theorem for compactly supported smooth functions extends to these functions by uniform cutoff at the cusps. Its hypotheses apply since $`\Gamma_0(31)`$ is cofinite and the cusp at infinity has width one. The limiting Petersson Gram matrix is positive definite. [Closed-horocycle equidistribution, equation (1.1)](https://doi.org/10.1007/s00208-021-02267-7)

On any fixed finite union of arcs of radius $`\sqrt y`$, the $`L^2`$ norm of $`y f_j`$ tends to zero by its uniform pointwise bound. Off those arcs the normalized pole parts of $`L_S`$ and $`E_R`$ have vanishing norm. Hence $`y^{1/2}L_S`$ and $`y^{3/2}E`$ are each asymptotically orthogonal to every $`y f_j`$, using the dilation tail for $`E`$. The Gram matrix of $`y^{3/2}E,yf_1,\ldots,yf_s`$ thus converges to an invertible block diagonal matrix. Orthogonal projection using its inverse shows that the limiting fraction explained for $`y^{1/2}L_S`$ equals its squared limiting correlation with $`y^{3/2}E`$. This proves (1), including for fits whose coordinates in an unscaled modular basis grow with $`1/y`$.

## How much of the norm a modular form can capture after a drop

Put $`p=31`$, $`s=1-1/p`$, and $`b=(17/6)^{1/6}`$. The score comparison gives every $`m<M`$ with $`p\nmid m`$ in $`S`$, and $`S\subset[1,bM)`$ with no multiples of $`p`$. This also gives $`M\ge2`$. At denominators divisible by $`p`$ we have $`a_c=0`$. Factoring $`c=p^jv`$ with $`p\nmid v`$ gives the ratio of Eisenstein mass at the two types of denominator,

~~~math
 \frac{\sum_{p\mid c}\varphi(c)C_c^2}{\sum_{p\nmid c}\varphi(c)C_c^2}
     =p^2\sum_{j\ge1}\frac{\varphi(p^j)}{p^{4j}}=\frac{p}{p^2+p+1}.
~~~

Cauchy–Schwarz in (1) gives the upper bound $`(p^2+p+1)/(2(p+1)^2)=993/2048`$.

For $`p\nmid c\le M-1`$ we have $`a_c\ge s\lfloor(M-1)/c\rfloor\ge s(M-1)/(2c)`$. Also $`a_c\le bM/c`$ everywhere. Since $`\sum_{d\mid n}\varphi(d)=n`$, summing $`1/n`$ over $`p\nmid n\le M-1`$ gives

~~~math
 s\log M\le\sum_{\substack{n<M\\p\nmid n}}\frac1n
       \le\zeta(2)\sum_{\substack{c<M\\p\nmid c}}\frac{\varphi(c)}{c^2}.
~~~

Thus $`\sum\varphi(c)a_c^2\ge s^3(M-1)^2\log M/(4\zeta(2))`$. In the numerator of (1), use $`\sum\varphi(c)a_c C_c\le C_1 bM\zeta(2)`$, where $`C_1=s/24`$. Retaining just $`C_1^2`$ in the Eisenstein norm gives a bound of

~~~math
 \frac{2b^2\zeta(2)^3}{s^3\log M}\left(\frac{M}{M-1}\right)^2
~~~

for the captured fraction. The multiplier of $`1/\log M`$ is below $`15`$ for $`M\ge100`$, using $`b<1.19`$ and $`\zeta(2)<1.65`$. At smaller $`M`$ the bound $`15/\log M`$ exceeds one. This proves the explicit bound in (2).

## At what Fourier scale a drop becomes visible

The norm at height $`y=1/(4\pi X)`$ weights the squared Fourier coefficient of index $`n`$ by $`e^{-n/X}`$. We first prove that in the drop case

~~~math
 \|L_S\|_y^2\asymp XM^2\big(1+\log\min(M,X/M)\big)\qquad(X\ge M).
~~~

The positive-degree coefficients are $`\ell_n=\sum_{d\mid n,\ d\in S}d`$. Squaring and summing gives the exact identity

~~~math
 \|L_S\|_y^2-25/16=\sum_{d,e\in S}\frac{de}{\exp(\operatorname{lcm}(d,e)/X)-1}.
~~~

Write $`d=gu,e=gv`$ with $`g=\gcd(d,e)`$, and $`B=bM`$. Each term is $`Xg H(guv/X)`$ for $`H(t)=t/(e^t-1)`$. For $`g\le B^2/X`$, use $`H(t)\ll t^{-1/2}`$ and $`\sum_{u\le B/g}u^{-1/2}\ll\sqrt{B/g}`$. At each $`g`$ the sum is at most $`O(X^{3/2}B/\sqrt g)`$, giving $`O(XB^2)`$ over this range. For larger $`g`$, use $`H\le1`$, giving at most $`XB^2/g`$ at each $`g`$. The resulting harmonic sum gives the required upper bound.

For the lower bound the diagonal $`d=e<M`$ with $`p\nmid d`$ contributes $`\gg XM^2`$. Also take $`p\nmid g\le M-1`$ with $`g\ge (M-1)^2/X`$, and put $`J=\lfloor(M-1)/g\rfloor`$. Among $`1\le u,v\le J`$, at least $`(2-\zeta(2)-2/p)J^2`$ pairs are coprime and have $`p\nmid uv`$. Indeed a shared divisor $`j\ge2`$ excludes at most $`J^2/j^2`$ pairs and multiples of $`p`$ in either coordinate exclude at most $`2J^2/p`$. Every retained pair occurs in the exact norm and has $`guv\le X`$, hence $`H(guv/X)\ge1/(e-1)`$. This gives $`\gg XM^2/g`$ for each such $`g`$. Summing $`1/g`$ on this interval with multiples of 31 omitted, and using the diagonal for the constant term, proves the lower bound.

Let $`E_n`$ be the coefficient of $`q^n`$ in $`E`$. It lies between zero and $`\sigma_1(n)`$, and $`E_n\ge n`$ when $`p\nmid n`$. For $`X\ge M`$ these give

~~~math
                 \langle L_S,E\rangle_y\asymp MX^2.
~~~

For the upper bound, $`\sigma_1(dr)\le\sigma_1(d)\sigma_1(r)`$ and $`\sum_r\sigma_1(r)e^{-r/Z}\ll Z^2`$ for $`Z>0`$, by the divisor expansion (with exponential decay for $`Z<1`$). Summing first over $`r`$ costs at most $`X^2\sum_{d\le B}\sigma_1(d)/d\ll MX^2`$. For the lower bound retain $`d<M`$ prime to $`p`$ and $`p\nmid r`$. The inner sum $`d^2\sum_{p\nmid r}r e^{-dr/X}`$ is $`\gg X^2`$ since $`X/d\ge1`$.

For a normalized cusp eigenform $`f=\sum_{n\ge1}a_nq^n`$ in this space we claim $`|\langle L_S,f\rangle_y|\ll_f MX^{3/2}`$. The pointwise bound $`(\Im z)|f(z)|\ll_f1`$ and Parseval give $`\sum_{n\le T}|a_n|^2\ll_f T^2`$ for $`T\ge1`$. Cauchy–Schwarz and partial summation give $`\sum_{u\le T}|a_u|/\sqrt u\ll_f T`$ and $`\sum_{v\ge1}|a_v|e^{-v/Z}\ll_f Z^{3/2}`$ for $`Z>0`$. For $`Z<1`$ use exponential decay. All $`d\in S`$ are prime to the level. The good Hecke relation and Möbius inversion therefore give

~~~math
            a_{dr}=\sum_{k\mid (d,r)}\mu(k)k\,a_{d/k}a_{r/k}.
~~~

In $`\sum_{d\in S}d\sum_r\overline{a_{dr}}e^{-dr/X}`$ substitute $`d=ku,r=kv`$ and apply the exponential estimate with $`Z=X/(k^2u)`$. The absolute value is at most a constant times

~~~math
 X^{3/2}\sum_{k\le B}\frac1k\sum_{u\le B/k}\frac{|a_u|}{\sqrt u}
          \ll_f MX^{3/2}.
~~~

A normalized eigenbasis exists here since level one has no weight-two cusp forms. [Hecke operators and newforms, Kimball Martin, Chapters 6 and 8](https://kimballmartin.github.io/mfs/mfs.pdf) · [The weight-two newspace at level 31](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/31/2/a/a/)

By the positive definite limiting Gram matrix above, the squared norm of the full modular projection is comparable to the sum of the squared inner products against $`X^{-3/2}E`$ and $`X^{-1}f_j`$ over a fixed cusp eigenbasis. The comparison extends to every $`X\ge2`$ by compactness and linear independence. The Eisenstein inner product gives a lower bound $`\gg M^2 X`$, and all the inner products together give the matching upper bound. Division by the norm of $`L_S`$ proves the finite-scale assertion in (2).

At coarser resolution, $`1\le X\le M/2`$, the relative squared error satisfies $`1-P(X)\ll e^{-M/(2X)}`$. Indeed $`L_S-E`$ has zero coefficients below $`M`$, and every coefficient difference is bounded in absolute value by the corresponding positive-degree coefficient of $`E`$. Thus $`\|L_S-E\|_y^2\ll e^{-M/(2X)}X^3`$ by the Eisenstein norm estimate at scale $`2X`$. The common coefficients through $`X`$ give $`\|L_S\|_y^2\gg X^3`$, using $`E_n\ge n`$ on indices prime to 31. These bounds quantify how close a finite product can look to the modular benchmark before the missing part sizes affect its coefficients. The estimates in this section and in (1) apply, for instance, to the sets $`S=\{m<M:31\nmid m\}`$ with arbitrarily large $`M`$. A uniform positive lower bound for the captured fraction as $`X\to\infty`$ must therefore use additional information about the actual Graeffe minima.

## The log scores and a positive gap

There is a related criterion for $`h=\inf_P\log M(P)`$. Put $`g_n=\log G_n`$, $`b_n=g_n/n`$, $`A(z)=\sum_{31\nmid n}g_n q^n/(1-q^n)`$ and $`y_k=2^{-k}`$. For these actual scores let $`d_k=\min_{F\in\mathcal M}\|A-F\|_{y_k}/\|A\|_{y_k}`$. Then

~~~math
                     h>0\quad\Longleftrightarrow\quad
                           \sum_{k\ge0} d_k<\infty .                   \tag{3}
~~~

We use three estimates for the score series. Writing $`B=E-5/4`$ and $`N=2^k`$, one has $`b_n\to h`$, $`y^{3/2}\|A-hB\|_y\to0`$, and $`b_n\gg(\log\log n/\log n)^3`$ for large $`n`$. For $`h>0`$, the relative errors of fits $`b_NB`$ are summable in $`k`$ by the dyadic variation estimate. Replacing $`b_NB`$ by $`b_NE`$ adds at most $`5b_N/(4\|A\|_{y_k})`$, which is summable since $`\|A\|_{y_k}\asymp y_k^{-3/2}`$ in this case. This proves the forward direction of (3). [Score estimates and dyadic approximation](the-eisenstein-profile-on-full-circles-for-the-graeffe-minimum.md#a-summability-test-using-only-the-shape-on-each-circle)

For the reverse, assume $`\sum d_k<\infty`$. The Gram matrix calculation gives the uniform norm equivalence, for all sufficiently small $`y`$,

~~~math
 y^{3/2}\big\|aE+\textstyle\sum_j v_j f_j\big\|_y
                   \asymp \|(a,y^{1/2}v)\|_2 .                       \tag{4}
~~~

Write a best fit as $`F_k=a_kE+\sum_j v_{k,j}f_j`$, put $`U_k=(a_k,y_k^{1/2}v_k)`$, and set $`D(a,w)=(a,2^{-1/2}w)`$. At large $`k`$, $`\|U_k\|_2\asymp y_k^{3/2}\|A\|_{y_k}`$ since $`d_k\to0`$. By Parseval a holomorphic Fourier series with nonnegative frequency support has no larger norm at $`y_k`$ than at $`y_{k+1}`$. Thus on the common circle $`y_k`$,

~~~math
 \|F_{k+1}-F_k\|_{y_k}
      \le d_k\|A\|_{y_k}+d_{k+1}\|A\|_{y_{k+1}}.
~~~

Use (4) at $`y_k`$, then multiply the cusp coordinates by $`2^{-1/2}`$. The result is $`\|U_{k+1}-DU_k\|_2\ll d_k\|U_k\|_2+d_{k+1}\|U_{k+1}\|_2`$. Since $`D`$ is a contraction and $`d_{k+1}\to0`$, absorption first gives $`\|U_{k+1}\|_2\ll\|U_k\|_2`$. Thus

~~~math
 \|U_{k+1}-DU_k\|_2\le \delta_k\|U_k\|_2,\qquad \sum_k\delta_k<\infty
~~~

on a tail, with $`\delta_k=C(d_k+d_{k+1})`$. In particular $`\sup_{j\ge k}\|U_j\|_2\ll\|U_k\|_2`$ by iterating $`1+\delta_k`$. The first coordinate $`a_k`$ converges since its successive differences are summable. If its limit were zero, tail summation would give $`|a_k|=o(\|U_k\|_2)`$. The recurrence would then imply $`\|U_{k+1}\|_2\le(2^{-1/2}+o(1))\|U_k\|_2`$, and hence exponential decay in $`k`$. But for $`N\le n\le2N`$ prime to 31, the $`n`$th Fourier coefficient of $`A`$ is at least $`g_n\gg N/(k+1)^3`$. Parseval on these indices gives $`\|U_k\|_2\gg(k+1)^{-3}`$. This contradiction makes the limit of $`a_k`$ nonzero. If $`h=0`$ the absolute score approximation above would give $`\|U_k\|_2\to0`$. This proves the reverse implication.

The first-drop test requires a strict upper bound for the parity-series distance along a sequence of heights tending to zero. The positive-gap test requires summable full-space errors for the log scores. Both estimates for the unrestricted minima remain open.
