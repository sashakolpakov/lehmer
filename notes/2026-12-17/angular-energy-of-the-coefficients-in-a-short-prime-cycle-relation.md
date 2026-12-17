# Angular energy of the coefficients in a short prime-cycle relation

Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d`$ with $`H=\ln M(\alpha)`$ and absolute logarithmic height $`h=H/d`$. Suppose a nonzero rational Laurent polynomial $`F`$ vanishes at $`\alpha`$. Shift its terms so the first and last exponents are $`0,T`$. Write $`F=\sum_{j=0}^T c_j X^j`$ and put $`c_j=0`$ outside that range. Define

~~~math
 C_k=\sum_j c_{j+k}\overline{c_j},\qquad
 A=\frac{\sum_k |C_k|}{C_0},\qquad
 S=\frac{(\sum_j|c_j|)^2}{C_0},\qquad z=Th .
~~~

**Theorem.** One has $`Th>1/(12A^2)`$. In particular a relation of $`s`$ terms has $`Th\gg1/s^2`$, independently of the coefficient sizes and of the degrees of the powers of $`\alpha`$. Indeed $`A\le S\le s`$. Along every sequence with $`z\to0`$ the sharper statements are

~~~math
 \liminf z A^2\ge\tfrac12,\qquad
 \liminf z S^2\ge\frac{1}{2u^2},\qquad
 u=\frac{\sqrt\pi\,\Gamma(3/4)}{\Gamma(1/4)}.
~~~

The earlier coefficient-correlation theorem already gives $`Th\ge1/(81A^2)`$ with cancellation between rows, $`Th\ge1/(64s^2)`$ for one sparse row, and $`\liminf zA^2\ge1/2`$ as $`z\to0`$. Its separate maximum-coefficient bound can be stronger for unbalanced coefficients. The improvements here are the explicit $`1/12`$ in the correlation bound, the asymptotic constant for $`S`$, and the prime-field consequences below. [Earlier coefficient-correlation estimates](../../research/lehmer-mahler-measure/a-coefficient-correlation-bound-for-every-multiple-of-a-small-measure-factor.md) · [Earlier sparse-factor comparison](../2026-12-15/how-many-terms-a-short-signed-collision-needs-in-a-prime-cycle.md)

## The degree term for the powers

For $`1\le k\le T`$ put $`D=[\mathbb Q(\alpha^k):\mathbb Q]`$ and $`E=d/D`$. The unit $`b`$ obtained by taking the relative norm of $`\alpha`$ to $`\mathbb Q(\alpha^k)`$ satisfies $`b^k=(\alpha^k)^E`$. It is nontorsion, has absolute height $`Eh`$, and has degree at most $`D`$. Hence $`\ln M(b)\le H`$. By the effective Dobrowolski bound in large degree and bounded-degree finiteness, every nontorsion unit of degree $`m`$ satisfies $`\ln M\gg1/\sqrt m`$. Consequently $`D\gg H^{-2}`$ for every $`k`$. The vanishing polynomial has $`T\ge d`$, giving $`H\le z`$. Thus as $`z\to0`$ we have $`D\to\infty`$ and $`\ln(2D)/D=o(z)`$ uniformly in $`k`$. This controls the error even when taking the power reduces the degree. [Voutier on the degree-height bound](https://arxiv.org/pdf/1211.3110#page=2)

Let $`w_i`$ be the distinct conjugates of $`\beta=\alpha^k`$, and set $`v_i=w_i/\max(1,|w_i|)^2`$. Then $`|v_i|\le1`$ and

~~~math
 \frac{|w_i-w_j|}{\max(1,|w_i|)\max(1,|w_j|)}
                    \le |1-v_i\overline{v_j}|.
~~~

For two points inside the unit disk this follows by squaring and using $`(1-|w_i|^2)(1-|w_j|^2)\ge0`$. Inversion in the circle handles two exterior points, and a mixed pair gives equality. The nonzero integral discriminant and the height formula now give

~~~math
 \sum_{i\ne j}\ln|1-v_i\overline{v_j}|\ge-2D(D-1)kh .
~~~

For $`0<r<1`$ and $`|v|\le1`$, the maximum modulus principle gives $`|1-v|/|1-rv|\le2/(1+r)`$, with the maximum at $`-1`$. Expand the regularized logarithm on the disk to obtain

~~~math
 \begin{aligned}
 r\left|D^{-1}\sum_i v_i\right|^2
 &\le D^{-2}\sum_{l\ge1}\frac{r^l}{l}\left|\sum_i v_i^l\right|^2
 =-D^{-2}\sum_{i,j}\ln|1-rv_i\overline{v_j}|
 \\ &\le 2kh+\ln\frac{2}{1+r}+D^{-1}\ln\frac1{1-r}.
 \end{aligned}
~~~

The unit phases differ from $`v_i`$ in mean absolute value by at most $`D^{-1}\sum_i|\ln|w_i||=2kh`$. Take $`r=1-1/D`$ for $`D\ge2`$. Each conjugate of $`\beta`$ occurs equally often among the powers of the conjugates of $`\alpha`$. Writing $`U`$ for the phase of a uniformly chosen conjugate of $`\alpha`$ gives, uniformly for $`1\le k\le T`$ as $`z\to0`$,

~~~math
                 |\mathbb E U^k|\le\sqrt{2kh}+o(\sqrt z).
~~~

This proof estimates only the angular moments that occur in the relation. [Related estimates for angular moments of algebraic conjugates, Baker and Masser](https://doi.org/10.1093/imrn/rnac197)

## Cancellation at a fixed difference of exponents

Write $`W=\max_{|v|=1}|F(v)|`$. Bernstein's inequality for a polynomial on the circle, followed by the maximum modulus principle for its derivative, gives $`\sup_{|v|\le1}|F'(v)|\le TW`$. For a conjugate $`w`$ inside the disk, radial integration from the root $`w`$ to its unit phase $`v`$ gives $`|F(v)|\le TW|\ln|w||`$. For an outside conjugate apply the same argument to $`X^T\overline{F(1/\bar X)}`$, which vanishes at $`1/\bar w`$ and has the same modulus as $`F`$ on the circle. Since $`|F(v)|\le W`$, averaging gives $`\mathbb E|F(U)|^2\le 2z W^2`$. Here $`W^2\le\sum_k |C_k|`$ by the Fourier expansion of $`|F|^2`$. [Bernstein's inequality for trigonometric polynomials](https://mathworld.wolfram.com/BernsteinsInequality.html)

Apply the angular moment bound to the same Fourier expansion, retaining the signed coefficient at each common lag. With $`J=C_0^{-1}\sum_{k\ne0}|C_k|\sqrt{|k|/T}`$, this gives

~~~math
                 1\le\sqrt{2z}\,J+o(\sqrt z)A+2zA.
~~~

Using $`J\le A`$ proves the first limit. It also proves $`z\gg A^{-2}`$ globally, since $`A\ge1`$ and any sequence with $`zA^2\to0`$ necessarily has $`z\to0`$.

For the second limit place probability $`|c_j|/\sum_i|c_i|`$ at $`j/T`$ and let $`V,V'`$ be independent with that law. Expanding the absolute correlations term by term gives $`J\le S\mathbb E\sqrt{|V-V'|}`$. The largest possible expectation among probability laws on $`[0,1]`$ is $`u`$. To check this take the probability density $`[t(1-t)]^{-3/4}/\mathrm B(1/4,1/4)`$, where $`\mathrm B`$ is the beta integral. Its potential against the square-root distance is constant. Indeed the derivative on $`(0,1)`$ is proportional to $`I(x)-I(1-x)`$, where

~~~math
 I(x)=\int_0^x (x-t)^{-1/2}[t(1-t)]^{-3/4}\,dt
       =\mathrm B(1/4,1/2)[x(1-x)]^{-1/4}.
~~~

For the equality set $`t=xv`$, expand $`(1-xv)^{-3/4}`$ by the binomial series and evaluate each beta integral. The coefficients left after cancellation give $`(1-x)^{-1/4}`$. Evaluating the constant potential at zero gives $`u`$. For any signed difference $`\sigma`$ of two probability measures, the energy of $`\sigma`$ for this kernel is nonpositive. Use $`|y|^{1/2}=c\int_0^\infty(1-\cos(ty))t^{-3/2}dt`$ for a positive constant $`c`$. The constant term integrates to zero against $`\sigma\otimes\sigma`$, and the cosine gives the squared absolute Fourier transform. Expanding the energy of any other law about the constant-potential law proves maximality. Now $`J\le uS`$ and $`A\le S`$ give the second limit. The value of $`u`$ is optimal for this interval-energy step.

## An absolute constant at every span

Suppose $`zA^2\le1/12`$. Since $`A\ge1`$ this gives $`H\le z\le1/12`$. Every relative norm $`b`$ above consequently has degree $`m\ge55`$ by the lower bounds for degrees through 54. For $`v=\ln m\ge4`$ the function $`4(1+v)v^3 e^{-v}/(\ln v)^3`$ decreases, as follows from its logarithmic derivative, and its value at four is less than nine. Voutier's explicit lower bound $`\ln M(b)>(\ln v/v)^3/4`$ gives

~~~math
 \frac{1+\ln D}{D}\le\frac{1+\ln m}{m}\le9\ln M(b)\le9z .
~~~

In the discriminant estimate take $`r=1-1/D\ge54/55`$. The two logarithmic terms sum to at most $`(1+\ln D)/D`$ since $`-\ln(1-1/(2D))\le1/D`$. It follows that $`|\mathbb E U^k|\le 2z+B\sqrt z`$, where $`B=\sqrt{11\cdot55/54}<\sqrt{12}`$. Thus $`1\le2z A+(2z+B\sqrt z)(A-1)`$. Substituting $`z\le1/(12A^2)`$ makes the right side at most $`B/\sqrt{12}+(1/3-B/\sqrt{12})/A<1`$. This proves the stated explicit constant. The same constant works for every family in the next section. [Voutier, effective bound](https://arxiv.org/abs/1211.3110) · [Reciprocal census through degree 54](https://doi.org/10.1080/10586458.2008.10128872) · [Nonreciprocal bound, Smyth](https://doi.org/10.1112/blms/3.2.169)

## Combining relations before taking absolute values

The bound $`Th\gg A^{-2}`$ and the sharper limit $`\liminf z A^2\ge1/2`$ also hold for a finite family of rational polynomials $`F_j`$ of degree at most $`T`$ vanishing at the same unit, not all zero. Give each polynomial an arbitrary positive real weight $`w_j`$. Now $`C_k`$ is the $`k`$th Fourier coefficient of the single trigonometric polynomial $`\sum_j w_j|F_j|^2`$. Opposite autocorrelations from different relations cancel before the absolute value is taken. To prove this, take the polynomial vector with entries $`\sqrt{w_j}F_j`$, and let $`W`$ be the supremum of its Euclidean norm on the circle. Bernstein's derivative bound holds with this norm by applying the scalar inequality to each unit linear functional and taking the supremum. For an exterior root reverse each component at the common degree $`T`$. Thus the same radial bound and Fourier argument hold with the joint $`C_k`$.

For example, take any width $`m=T+1`$ at the algebraic unit and choose a fair random word $`V\in\{-1,1\}^m`$. Conditioned on its endpoint $`Z=\sum_i V_i\alpha^i`$, draw an independent second word $`V'`$ from the same fiber. Their difference gives a family of relations with probability weights. Its matrix of coefficient second moments is $`2(I-R)`$, where $`R=\mathbb E[\mathbb E(V\mid Z)\mathbb E(V\mid Z)^{\mathsf T}]`$. The Fourier coefficients above are the sums along the diagonals of this matrix. If $`L`$ is the number of distinct endpoints, then $`0\le R\le I`$ and $`\mathrm{Tr}(R)\le2\ln L`$. Indeed for each coordinate $`I(V_i;Z)\ge\mathbb E|\mathbb E(V_i\mid Z)|^2/2`$ by the binary relative entropy inequality in nats. Independence of the coordinates and subadditivity of conditional entropy give $`\sum_i I(V_i;Z)\le I(V;Z)\le\ln L`$. The signed and ordinary binary words have the same endpoint count by an affine change of variables. Whenever $`\mathrm{Tr}(R)<m`$, the resulting estimate is

~~~math
 Th\gg\left(1+
       \frac{2\sum_{k=1}^{m-1}|\sum_{i=0}^{m-k-1} R_{i,i+k}|}
            {m-\mathrm{Tr}(R)}\right)^{-2}.
~~~

This estimate involves correlations of predictors of individual bits from their common endpoint. The entropy bound controls their squared lengths; a comparable estimate on their summed correlations across the lags would require additional information.

## Consequences for ordinary subset sums

For a scalar reduction $`x`$ of $`\alpha`$ at $`p`$, a nonzero integral relation of span $`T`$ and circle norm $`W`$ at $`x`$ lifts whenever $`d\ln W+TH<\ln p`$. After shifting its smallest exponent to zero, one has $`|F(w)|\le W\max(1,|w|)^T`$ by the maximum modulus principle inside and outside the circle. A nonzero algebraic integer value would then have a nonzero absolute norm less than $`p`$ divisible by $`p`$.

In particular take $`t\ge1`$. If $`d\ln(2t)+TH<\ln p`$ and $`Th<c/(2t)^2`$ for a sufficiently small absolute $`c>0`$, every subset of at most $`t`$ sites among the first $`T+1`$ powers has a distinct ordinary sum modulo $`p`$. A collision would give a relation with at most $`2t`$ nonzero signed coefficients. The number of sums is consequently at least $`\sum_{j=0}^{\min(t,T+1)}\binom{T+1}{j}`$.

There is also a bound given just a relation at the prime. Let $`n=\lceil\log_2p\rceil`$, $`\mathrm{ord}_p(x)\ge n`$, and $`g=n^{-1}\ln Y_n(x)`$, with $`Y_n`$ counting the distinct ordinary binary sums. Suppose an integral polynomial $`F`$ of span $`1\le T\le K n`$, $`K\ge1`$, vanishes at $`x`$ modulo $`p`$. Assume that all of its irreducible nontorsion unit factors over the rationals that vanish at $`x`$ modulo $`p`$ have degree at least $`\delta T`$, with $`0<\delta\le1`$. These factors are taken monic. For sufficiently large primes,

~~~math
 g\gg \min\left\{\frac1K,\quad
       \frac{\ln(2+\ln(2W))}{\ln(2W)},\ \frac{\delta}{A^2}\right\}.
~~~

Indeed for all sufficiently small $`g`$ the all-prime inverse gives a unit $`\alpha`$ reducing to $`x`$ with $`H\ll g`$ and $`d/n\ll g/\ln(1/g)`$. If $`g`$ is less than a sufficiently small absolute constant times both of the first two entries, then $`TH+d\ln W<\ln p`$. For the second entry write $`L=\ln(2W)`$. The inequality $`g<c\ln(2+L)/L`$ implies $`gL/\ln(1/g)\ll c`$ uniformly for small absolute $`c`$, by splitting off bounded $`L`$ and using $`\ln(1/g)\ge(\ln L)/2`$ for large $`L`$. The lifted relation gives $`d\ge\delta T`$ by hypothesis. Thus $`g\gg H\gg (d/T)A^{-2}\ge\delta A^{-2}`$, proving the bound. [All-prime inverse with simultaneous degree and measure bounds](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width)

For example, an irreducible monic nontorsion unit relation has $`\delta=1`$. If its coefficients are $`0,\pm1`$, then $`W\le s`$ and $`A\le s`$, so $`g\gg\min(1/K,1/s^2)`$. The estimate permits both the number of nonzero terms and the width to grow, and sharper rates follow when correlations cancel. A uniform absolute lower bound over arbitrary eligible multipliers would require further information about their relations.
