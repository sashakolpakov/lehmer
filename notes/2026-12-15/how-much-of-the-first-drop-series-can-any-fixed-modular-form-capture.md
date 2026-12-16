# How much of the first-drop series can any fixed modular form capture?

At any one height the parity Lambert series of the Graeffe minima can be approximated arbitrarily closely by holomorphic modular forms of weight two. Allowing the level to depend on the height makes this true for either outcome of the first-drop problem. Holding the form fixed while approaching the boundary gives an exact distinction. With the degree-ten benchmark, one form captures the whole series. After a drop, the supremum of the limiting squared correlations over **all finite levels** is exactly one half, and each individual form falls strictly below it.

For a monic irreducible integer polynomial $`P`$ of a nontorsion unit let $`P^{[n]}`$ raise its roots to their $`n`$th powers with multiplicity. Let $`G_n`$ be the minimum of $`2^{\deg P}\sum_j|[X^j]P^{[n]}|`$ over these polynomials. Write $`S`$ for the positive integers $`m`$ such that $`G_{64m^6}/1024`$ is odd, and put

~~~math
 L(z)=\frac54+\sum_{m\in S}m\frac{q^m}{1-q^m},\qquad q=e^{2\pi iz}.
~~~

A first drop means that at some dyadic width at least 64 the minimum beats the degree-ten Lehmer polynomial. The score comparison gives two alternatives. Without a drop $`S`$ consists of all integers prime to 31. After a drop $`S`$ is finite and contains one. [Score comparison and transition interval](how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

For $`f\ne0`$ in $`M_2(\Gamma_0(N))`$ let $`R_y(f)`$ be the squared correlation of $`L`$ and $`f`$ on the horizontal line at height $`y`$, namely

~~~math
 R_y(f)=\frac{|\langle L,f\rangle_y|^2}{\|L\|_y^2\|f\|_y^2},\qquad
 \langle u,v\rangle_y=\int_0^1u(x+iy)\overline{v(x+iy)}\,dx .
~~~

This is the fraction of squared norm captured by the best scalar multiple of $`f`$. The level is any positive integer. The two orders of approximation give

~~~math
 \sup_{N,f}\limsup_{y\downarrow0}R_y(f)=
 \begin{cases}1&\text{without a drop},\\[2pt]1/2&\text{after a drop},\end{cases}
 \qquad \sup_{N,f}R_y(f)=1\quad\text{for every fixed }y>0.
~~~

Consequently it suffices to construct **one fixed form at any finite level** with limiting upper squared correlation at least one half for the actual minima. The quantitative bound at the particular level 31 also controls fits whose coordinates vary with the height. [Fixed-level estimate](how-close-the-first-drop-series-is-to-a-level-31-modular-form.md)

## The upper bound for an arbitrary fixed form

Without a drop the divisor expansion gives $`L=(31E_2(31z)-E_2(z))/24`$ identically. This is a holomorphic weight-two form at level 31. Here $`E_2=1-24\sum_{n\ge1}\sigma_1(n)q^n`$. The transformation law implies that $`\sum_d b_d E_2(dz)`$ for a finite set of positive $`d`$ is holomorphic modular at their common multiple whenever $`\sum_d b_d/d=0`$. [Weight-two transformation law, Zagier](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf#page=19)

Suppose $`S`$ is finite. At each reduced rational $`r=a/c`$ modulo one put $`a_c=\#\{m\in S:c\mid m\}`$. Exactly the finitely many $`r`$ with $`a_c>0`$ are simple poles of $`L`$ on the circle. For $`z=r+y(t+i)`$ the local profiles of $`L`$ and $`f`$ satisfy, uniformly for $`|t|\le B`$ at any fixed $`B`$,

~~~math
 y L(z)\longrightarrow u_r K_1(t),\qquad
 y^2 f(z)\longrightarrow v_r K_2(t),\qquad
 u_r=a_c/(2\pi),\quad K_j(t)=(1-it)^{-j}.
~~~

The first formula is the Laurent expansion of the finite sum. The second follows by sending $`r`$ to infinity and taking the constant term of the cusp expansion of $`f`$. If that constant vanishes then $`f(z)=O_{r,B}(y^{-2}e^{-\kappa_{r,B}/y})`$ for some $`\kappa_{r,B}>0`$ on the indicated arc. The poles are points of the full period circle, including the point represented by zero.

The simple poles carry all the leading squared norm of $`L`$. In fact $`y\|L\|_y^2\to\|K_1\|_2^2\sum_r|u_r|^2`$. Outside arcs of radius $`By`$ about those poles, the fraction of squared norm is $`O(1/B)`$ as $`y\downarrow0`$ for $`B\ge1`$, by the simple-pole bound. If $`v_r=0`$ at all these poles, their contribution to the normalized correlation vanishes by exponential decay and the lower bound $`\|f\|_y\gg_f1`$ from any nonzero Fourier coefficient. Letting $`B\to\infty`$ then gives $`R_y(f)\to0`$.

Otherwise choose one such $`r`$ with $`v_r\ne0`$. Its cusp has infinitely many equivalent rational representatives modulo one, each with a nonzero constant term. For instance translate $`r`$ to a nonzero representative and take its images under the matrices with rows $`(1,0)`$ and $`(kN,1)`$. Choose a representative $`r'`$ outside the finite pole set of $`L`$. Integrating the modular profiles over disjoint arcs about the poles and about $`r'`$ gives

~~~math
 \liminf_{y\downarrow0}y^3\|f\|_y^2\ \ge\
 \|K_2\|_2^2\left(\sum_{u_r\ne0}|v_r|^2+|v_{r'}|^2\right).
~~~

In the mixed inner product the arcs about the poles give $`\langle K_1,K_2\rangle\sum_r u_r\overline{v_r}`$ after scaling by $`y^2`$ and taking the two limits. More precisely the contribution off those arcs, **after normalization by both norms**, is $`O(B^{-1/2})`$ by Cauchy–Schwarz, so no upper estimate on the total norm of $`f`$ is required. Since $`\|K_1\|_2^2=\pi`$, $`\|K_2\|_2^2=\pi/2`$, and $`\langle K_1,K_2\rangle=\pi/2`$, another Cauchy–Schwarz inequality gives

~~~math
 \limsup_{y\downarrow0}R_y(f)\le\frac12\,
 \frac{\sum_{u_r\ne0}|v_r|^2}{\sum_{u_r\ne0}|v_r|^2+|v_{r'}|^2}<\frac12.
~~~

## Why one half is sharp over the levels

The squared norm of a vector of cusp amplitudes depending only on the denominator is $`\sum_{c\ge1}\varphi(c)|v_c|^2`$. For $`E_2(dz)`$ the amplitude in the convention above is

~~~math
 V_d(c)=-\frac{\gcd(c,d)^2}{d^2c^2}.
~~~

For finite linear combinations of these dilations, this amplitude vector accounts for the entire leading squared norm. To check the formula and the norm assertion, expand $`E_2(dz)=1-24\sum_{j\ge1}U(jdz)`$ with $`U(z)=q/(1-q)^2`$. Parseval gives $`\|U(jdz)\|_y\ll(jdy)^{-3/2}`$ using $`\sum_{n\ge1}n^2e^{-4\pi jdyn}\ll(jdy)^{-3}`$. Truncation at $`j\le J`$ thus loses $`O(d^{-3/2}\sum_{j>J}j^{-3/2})`$ in norm after scaling by $`y^{3/2}`$. For a fixed truncation each term has only double poles. At $`a/c`$ the contributions sum in the limit to $`-24\sum_{c\mid jd}(2\pi jd)^{-2}=V_d(c)`$. The truncated amplitudes converge in the stated weighted norm by dominated convergence. For any such combination with nonzero amplitude vector $`V`$, the resulting limiting correlation is exactly

~~~math
 \frac12\frac{|\sum_c\varphi(c)a_c\overline{V(c)}|^2}
 {(\sum_c\varphi(c)a_c^2)(\sum_c\varphi(c)|V(c)|^2)}.
~~~

The amplitude vectors of the **modular** combinations are dense in this space. First allow all finite combinations. The identity $`\gcd(c,d)^2=\sum_{h\mid c,\ h\mid d}J_2(h)`$, with $`J_2(h)=h^2\prod_{\ell\mid h,\ \ell\ {\rm prime}}(1-\ell^{-2})>0`$, shows by divisor inversion that their span contains $`c^{-2}\mathbf1_{d\mid c}`$ for every $`d`$. It therefore contains

~~~math
 \frac{d^2}{c^2}\mathbf1_{d\mid c}
     \prod_{\ell\le B,\ \ell\ {\rm prime}}(1-\mathbf1_{d\ell\mid c}).
~~~

As $`B\to\infty`$ these converge in the weighted norm to the point mass at $`d`$. Indeed they converge pointwise and their squares are dominated by $`d^4/c^4`$. To impose modularity on $`\sum b_dE_2(dz)`$, subtract $`A\ell E_2(\ell z)`$ for a large prime $`\ell`$, where $`A=\sum b_d/d`$. This cancels the transformation anomaly. Its change to the amplitude vector tends to zero since $`\|\ell V_\ell\|^2\ll1/\ell`$, by splitting the sum into $`\ell\mid c`$ and $`\ell\nmid c`$ and using $`\varphi(\ell k)\le\ell k`$. The resulting modular vectors can thus approximate the nonzero finite vector $`(a_c)_c`$ arbitrarily closely. The displayed correlation formula gives the supremum one half.

## Approximation on a fixed horizontal line

It remains to consider finite $`S`$, since the infinite benchmark is already modular. Möbius inversion gives the normally convergent identity at every $`y>0`$

~~~math
 \frac{q^m}{1-q^m}=\frac1{24}\sum_{d\ge1}\mu(d)d\,(1-E_2(dmz)).
~~~

The coefficient identity is $`(\mu\,{\rm id})*\sigma_1=\mathbf1`$ in Dirichlet convolution, with $`\mathbf1(n)=1`$. Normal convergence follows from exponential decay in $`dm`$ at this height. Truncation therefore approximates $`L`$ uniformly by $`C+\sum b_dE_2(dz)`$. With $`A=\sum b_d/d`$, replace $`C`$ by

~~~math
 (-2MA-C)E_2(Mz)+(2MA+2C)E_2(2Mz).
~~~

This has constant term $`C`$ and cancels the anomaly of the other summands. Its difference from $`C`$ is $`O_{y,A,C}(M e^{-2\pi My})`$ uniformly in $`x`$. It gives holomorphic weight-two approximants to arbitrary accuracy on the chosen line. To settle the first-drop question one still needs an arithmetic lower bound on the correlation that holds toward the boundary with one form held fixed.

## A derivative test using just the explicit Eisenstein series

There is also a test that uses no search over forms and has an absolute separation even for an arbitrarily late drop. Write $`E=(31E_2(31z)-E_2(z))/24`$, $`\partial=q\,d/dq`$, and let $`R_y(U,E)`$ be the squared correlation of $`U`$ and $`E`$. Then

~~~math
 \lim_{y\downarrow0}\frac{R_y(\partial L,E)}{R_y(L,E)}=
 \begin{cases}3/4&\text{without a drop},\\[2pt]2&\text{after a drop}.\end{cases}
~~~

In particular, proving $`R_y(\partial L,E)\le R_y(L,E)`$ along just one sequence of heights tending to zero would exclude a first drop. The ratio is well-defined since the Fourier coefficients of $`L,E`$ are nonnegative and the coefficients of $`q`$ are positive.

To prove the limits, write $`l_n,e_n`$ for these Fourier coefficients, include $`n=0`$, and put $`t=4\pi y`$. Parseval expresses the ratio as

~~~math
 \left(\frac{\sum_n n l_n e_n e^{-nt}}{\sum_n l_n e_n e^{-nt}}\right)^2
 \frac{\sum_n l_n^2 e^{-nt}}{\sum_n n^2 l_n^2 e^{-nt}}.
~~~

Without a drop both undifferentiated sums $`\sum l_n e_n e^{-nt}`$ and $`\sum l_n^2 e^{-nt}`$ are asymptotic to a positive constant times $`t^{-3}`$ by the double-pole norm calculation. After a drop their exponents are respectively $`2`$ and $`1`$, by the mixed simple- and double-pole calculation and the simple-pole norm. The mixed leading constant is strictly positive because the amplitude of $`E`$ has the same positive value up to the factor $`c^{-2}`$ at every denominator prime to 31, and all poles of $`L`$ have such denominators. [Cusp amplitudes of the benchmark](how-close-the-first-drop-series-is-to-a-level-31-modular-form.md#the-two-orders-of-boundary-poles)

For completeness, if $`a_n\ge0`$ and $`Z(t)=\sum a_n e^{-nt}\sim C t^{-s}`$ with $`C,s>0`$, the law of $`tn`$ with weights $`a_n e^{-nt}/Z(t)`$ tends to the gamma law of shape $`s`$ and rate one. Its Laplace transform at $`u\ge0`$ is $`Z((1+u)t)/Z(t)\to(1+u)^{-s}`$. Its exponential moment at $`1/2`$ remains bounded by the same asymptotic at $`t/2`$, so its first two moments tend to $`s`$ and $`s(s+1)`$. Applying this observation to the two sums gives $`3^2/(3\cdot4)=3/4`$ and $`2^2/(1\cdot2)=2`$. The derivative inequality along such a sequence is still open for the unrestricted minima.
