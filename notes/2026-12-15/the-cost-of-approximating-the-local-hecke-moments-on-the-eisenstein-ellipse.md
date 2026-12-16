# The cost of approximating the local Hecke moments on the Eisenstein ellipse

Let $`G_m`$ be the minimum of $`2^{\deg P}\|P^{[m]}\|_1`$ over the minimal polynomials of nontorsion algebraic units. The polynomial $`P^{[m]}`$ has the $`m`$th powers of the roots, counted with multiplicity. Define $`c_r=(G_{64r^6}/1024)\bmod2`$. The positive Fourier coefficients of the resulting parity Lambert series are $`a_k=\sum_{r\mid k}r c_r`$. A first drop is a strict improvement over the degree-ten Lehmer polynomial at some dyadic width at least 64. If there is no drop the bits are exactly the indicator of the integers prime to 31. After a drop they form a finite divisor-closed set. Hence for any fixed prime $`p\ne31`$ there is $`h\in\{0,1,\ldots,\infty\}`$ such that

~~~math
 c_{p^j}=\mathbf1_{j\le h},\qquad
 a_{p^j}=\sum_{i=0}^{\min(j,h)}p^i \quad (j\ge0).
~~~

Infinite $`h`$ is equivalent to the sharp benchmark at all dyadic widths. [Arithmetic input and the first missing index](how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

Put $`V_0=1, V_1=X, V_{j+1}=X V_j-pV_{j-1}`$. Define a linear functional $`\ell_h`$ on polynomials by $`\ell_h(V_j)=a_{p^j}`$. Let $`E_p`$ be the **filled ellipse** whose boundary has parametrization $`X=pz+z^{-1}`$ for $`|z|=1`$. This includes the full real tempered interval and all unramified weight-two Eisenstein eigenvalues of trivial nebentypus at $`p`$. The total variation of a complex measure counts the absolute sizes of its signed or complex weights.

**Theorem.** For finite $`h`$, the least total variation of a measure on $`E_p`$ representing all the moments of $`\ell_h`$ is comparable to $`\log(2+h)`$ with absolute constants, uniformly for $`p\ge2`$. Already the moments through degree $`2h-1`$ force this order of magnitude for $`h\ge2`$. At $`h=\infty`$ the least variation is one, attained by the point mass at $`p+1`$. For each finite moment cutoff, finite sums of classical weight-two Eisenstein systems at levels prime to $`p`$ give **exact** interpolation at the asserted cost. [The measure on the real tempered interval](the-local-hecke-spectral-measure-of-the-first-drop-generating-function.md)

## A bounded polynomial detecting the end of the initial segment

For $`j\ge1`$ use the normalized Chebyshev polynomials

~~~math
 C_j(X)=2p^{-j/2}T_j(X/(2\sqrt p))
       =p^{-j}(V_j-pV_{j-2}),\qquad V_{-1}=0.
~~~

On the boundary $`C_j(pz+z^{-1})=z^j+p^{-j}z^{-j}`$. Direct subtraction gives, for finite $`h`$,

~~~math
 \ell_h(C_j)=
 \begin{cases}
 1+p^{-j},&1\le j\le h,\\
 p^{-j},&j=h+1,\\
 (1-p^{h+1})p^{-j},&j\ge h+2 .
 \end{cases}                                                        \tag{1}
~~~

For $`h\ge2`$ let $`Q_h=\sum_{u=1}^{h-1}(C_{h-u}-C_{h+u})/u`$. Equation (1) gives $`\ell_h(Q_h)\ge H_{h-1}`$, where $`H_r=\sum_{u=1}^r1/u`$. On the ellipse boundary its positive powers sum to $`-2iz^h\sum_{u=1}^{h-1}\sin(u\theta)/u`$, where $`z=e^{i\theta}`$. The latter sine sum has absolute value at most $`1+\pi`$. Indeed reduce the angle to $`0<t\le\pi`$ by symmetry, sum the terms with $`u\le1/t`$ using $`|\sin(ut)|\le ut`$, and apply summation by parts to the rest. The geometric partial sums have modulus at most $`1/\sin(t/2)\le\pi/t`$. The angle zero follows directly. The negative powers in $`Q_h`$ have combined magnitude at most $`2/(p-1)`$ by two geometric sums. The maximum modulus principle therefore gives $`\sup_{E_p}|Q_h|\le 11`$.

For **any** complex measure $`\nu`$ supported on the filled ellipse write $`e_j=|\int C_j\,d\nu-\ell_h(C_j)|`$. We have proved the explicit stable inequality

~~~math
 H_{h-1}\le 11\|\nu\|_{\rm TV}
               +\sum_{u=1}^{h-1}\frac{e_{h-u}+e_{h+u}}u .             \tag{2}
~~~

In particular, uniform moment errors at most $`\eta<1/2`$ through $`2h-1`$ imply $`(1-2\eta)\log h\le11\|\nu\|_{\rm TV}`$. For exact interpolation of degree zero, variation is always at least one by the constant moment. These bounds include $`h=0,1`$ in the two-sided order statement by using only the constant moment there.

At $`p=2`$, suppose that **for every finite prefix of the actual normalized moments** there is an approximating measure of variation at most an explicitly given $`B`$ and errors at most $`\eta<1/2`$. The measure and its support may vary with the prefix. Any finite last exponent satisfies $`h\le\exp(11B/(1-2\eta))`$, with $`h=0,1`$ covered automatically. Put $`J=1+\lfloor\exp(11B/(1-2\eta))\rfloor`$. The single bit $`c_{2^J}`$ then decides the sharp benchmark: it is one precisely when there is no drop. If a drop occurs, the first missing index prime to 31 is at most $`2^J`$. This gives a fully finite decision conditional on a specified bound $`B`$. The unconditional comparison by $`\log(2+h)`$ provides no source-independent numerical bound on the last finite exponent. [Finite computation of each score](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#the-integer-minimum-and-its-binary-relation)

## Exact interpolation on the Eisenstein boundary

Set $`m_j=\ell_h(C_j)/(1+p^{-j})`$. On the unit circle use the real signed density, relative to probability Haar measure,

~~~math
               R_h(\theta)=1+2\sum_{j\ge1}m_j\cos(j\theta).
~~~

The series converges absolutely for every finite $`h`$. Its pushforward under $`e^{i\theta}\mapsto pe^{i\theta}+e^{-i\theta}`$ has the prescribed moments by Fourier orthogonality. Indeed the constant and all the $`C_j`$ form a polynomial basis. The density is the Dirichlet kernel $`D_h=1+2\sum_{j=1}^h\cos(j\theta)`$ plus a function of uniformly bounded supremum, since $`\sum_{j>h}|m_j|\le 1+1/(p-1)`$. The elementary bound $`|D_h(\theta)|\le\min(2h+1,1/|\sin(\theta/2)|)`$ gives $`\|R_h\|_1\ll\log(2+h)`$ by integration. At infinite $`h`$ the polynomial evaluations at $`p+1`$ have exactly the prescribed values. This proves the upper bound in both cases.

For a nonnegative finite cutoff $`J`$, truncate the same cosine series to $`j\le J`$, giving a trigonometric polynomial $`R_{h,J}`$ of degree at most $`J`$. This polynomial consists of $`D_{\min(h,J)}`$ and a remainder of bounded supremum. Sample it on the $`L`$th roots of unity with weights $`R_{h,J}(2\pi a/L)/L`$, for any integer $`L\ge4(J+1)`$. Orthogonality on the finite group integrates every product $`R_{h,J} C_j`$ exactly for $`0\le j\le J`$, interpreting the test at zero as the constant one. The summed absolute weights are $`O(\log(2+\min(h,J)))`$. Indeed for $`l=\min(h,J)`$, the grid points within distance $`1/(l+1)`$ of zero contribute $`O(1)`$ to the mean of $`|D_l|`$. On the remaining grid points the reciprocal-sine bound gives $`O(1+\log(l+1))`$ by the harmonic sum. The bounded remainder contributes $`O(1)`$.

Every sampled $`z`$ occurs as $`\chi(p)`$ for a Dirichlet character of conductor prime to $`p`$. Take modulus $`p^L-1`$. The residue of $`p`$ has order exactly $`L`$, as each $`p^j-1`$ for $`0<j<L`$ is strictly smaller than this modulus. Prescribe $`z`$ on that generator and extend the character to the finite unit group. This is elementary: on adjoining an element whose first power in the subgroup is its $`b`$th, take any $`b`$th root of the prescribed value there. Pass to the inducing primitive character. When $`z\ne1`$, the normalized weight-two Eisenstein series of the character pair $`(\chi^{-1},\chi)`$ has local parameters $`z^{-1},pz`$, hence $`V_j(pz+z^{-1})`$ as its Fourier coefficient at $`p^j`$. When $`z=1`$ take the weight-two level-$`q`$ Eisenstein series obtained from $`E_2(w)-q E_2(qw)`$ at any prime $`q\ne p`$, normalized to Fourier coefficient one at index one. All levels are prime to $`p`$ and may be combined at their least common multiple. Thus these finite approximants are actual linear combinations of classical forms, with the claimed sum of absolute coefficients. [Eisenstein coefficients and the weight-two exception](https://wstein.org/books/modform/modform/eisenstein.html)

## Allowing an arbitrary nebentypus

There is also a direct cost bound on mixtures of normalized weight-two cuspidal and Eisenstein Hecke eigenforms at levels prime to $`p`$, even when their characters vary. For any such form let $`b_j`$ be its Fourier coefficient at $`p^j`$ divided by $`p^j`$. Use the linear test $`\sum_{u=1}^{h-1}(b_{h-u}-b_{h+u})/u`$. On the actual moments it equals $`(p/(p-1))H_{h-1}+O(1)`$. This follows from the geometric sum for $`a_{p^j}`$: for $`j\le h`$ the error from $`p/(p-1)`$ is at most $`p^{-j}/(p-1)`$, and at $`j=h+u`$ the value is $`O(p^{-u})`$. All constants are absolute.

An unramified Eisenstein system has parameters $`\xi,p\zeta`$ with $`|\xi|=|\zeta|=1`$. Consequently $`b_j=\zeta^j/(1-\xi/(p\zeta))+O(p^{-j})`$. Its test is bounded by an absolute constant, by the sine-sum estimate above. In the cuspidal case the two Satake parameters have modulus $`\sqrt p`$, so $`|b_j|\le(j+1)p^{-j/2}`$. Summing this geometric majorant already bounds the test by an absolute constant. Therefore the sum of absolute coefficients in every such exact mixture is $`\gg\log(2+h)`$, and the boundary interpolation attains the matching upper bound on every prefix. Uniform errors of size $`\eta`$ in the normalized $`b_j`$ change the test by at most $`2\eta H_{h-1}`$. All assertions in this paragraph concern local moments at a good prime. [Good-prime Satake parameters for holomorphic eigenforms](https://indico.ictp.it/event/a06207/session/4/contribution/2/material/0/0.pdf#page=27)

For trivial nebentypus, even an absolutely summable **countable** mixture of eigenforms at levels prime to $`p`$ cannot give all the finite-$`h`$ moments exactly. Its Eisenstein contribution is an atomic measure on the ellipse boundary while its cuspidal part is atomic on the real tempered interval. On the interval, $`|C_j|\le2p^{-j/2}`$. The moments in (1) tend to zero, so the boundary masses $`w_z`$, combined at equal $`z`$, satisfy $`\sum_z w_z z^j\to0`$. The Cesàro mean of the absolute square tends to $`\sum_z|w_z|^2`$ by the geometric sum for each pair and absolute summability. Thus the boundary masses all vanish. On the real interval the moment problem determines a finite complex measure uniquely by uniform polynomial approximation. The actual finite-$`h`$ measure there has a nonzero absolutely continuous density with respect to the semicircle measure, so it cannot equal the remaining atomic measure. Exact interpolation on every finite prefix and one exact countable eigenform expansion have different consequences here. [Explicit semicircle density](the-local-hecke-spectral-measure-of-the-first-drop-generating-function.md)

## A fixed variation margin reduces the question to one bit at width 4096

There is an absolute gap above one in the cost of a late drop. For every $1\le h<\infty$, a complex measure of mass one on the filled ellipse matching the moments of $C_h,C_{2h}$ alone has total variation at least $19/18$. For $h=0$ and $h=\infty$ the full sequence has a probability measure, by the real-interval formula (1) in the [local spectral theorem](the-local-hecke-spectral-measure-of-the-first-drop-generating-function.md#one-prime-and-one-signed-measure).

Indeed set $s=p^{-h}$ and $Z=C_h/(1+s)$. On the ellipse $|Z|\le1$ by its boundary formula. One has $\ell_h(Z)=1$ and $Z^2=(C_{2h}+2s)/(1+s)^2$. By (1), for $h=1$ the second moment is $1-1/(1+s)^2\le5/9$. For $h\ge2$ it is at most $2s/(1+s)^2\le1/2$. Hence $|\ell_h((1-Z)^2)|\ge4/9$.

More generally suppose both prescribed $C$-moments have error at most $\eta$. Write $d\nu=u\,dm$ with $m=|\nu|$, $|u|=1$ and $B=m(E_p)$. The moments of $Z$ and $Z^2$ then have errors at most $\eta$. Since $\int u\,dm=1$ and $\operatorname{Re}\int Zu\,dm\ge1-\eta$,

~~~math
 \int|u-1|^2\,dm=2(B-1),\qquad
 \int|Zu-1|^2\,dm\le2(B-1+\eta).
~~~

The triangle inequality squared gives $\int|1-Z|^2\,dm\le8(B-1)+4\eta$. This dominates $|\int(1-Z)^2\,d\nu|$, which is at least $4/9-3\eta$. Consequently

~~~math
              B\ \ge\ 1+\frac1{18}-\frac78\eta .
~~~

In particular, at $p=2$ an independent construction that approximates every finite prefix by mass-one spectral measures with variation strictly below this threshold and uniform $C_j$ errors at most $\eta$ leaves exactly $h=0$ and $h=\infty$ as possibilities. Then the single bit $c_2=(G_{4096}/1024)\bmod2$ decides between a drop and the sharp benchmark. This conclusion applies in particular to positive measures with $\eta<4/63$. Establishing such approximate positivity for the minima is open. Their nonnegative Fourier coefficients alone do not supply it.
