# Odd ramification and height of the CM value at the original dyadic drop

Let $`G_w`$ be the minimum of $`2^{\deg P}\|P^{[w]}\|_1`$ over minimal polynomials of nontorsion algebraic units, where $`P^{[w]}`$ raises roots to their $`w`$th powers with multiplicity. The benchmark $`T_w`$ is this score for the degree-ten Lehmer polynomial. For $`m=2^v u`$ with $`u`$ odd, put

~~~math
 w(m)=64\cdot2^v u^4,\qquad \eta_m=(G_{w(m)}/1024)\bmod2,\qquad
 I=\{m:\eta_m-\eta_{2m}=1\},\qquad X=\sum_{m\in I}\frac{\Delta(mi)}{\Delta(i)} .
~~~

Here $`\Delta`$ is the weight-twelve modular discriminant. If there is no dyadic drop below the benchmark then $`X=0`$. After a first drop at the dyadic width $`D\ge512`$, put $`U=(17D/384)^{1/4}`$. For the absolute logarithmic Weil height and the degree over the rationals, uniformly as the possible first width grows,

~~~math
 \begin{aligned}
   (47/50-o(1))U &\le h(X)\le (12+o(1))U,
   \\ (47/600-o(1))U &\le \ln[\mathbb Q(X):\mathbb Q]\le (2+o(1))U .
 \end{aligned}
~~~

In particular the field degree is exponential in $`D^{1/4}`$. The lower bounds come from distinct odd primes that ramify independently in fields contained in $`\mathbb Q(i,X)`$. The earlier dyadic calculation determines the valuation of $`X`$ above two. [Dyadic theorem and definition of the sampled widths](the-critical-period-at-the-original-dyadic-first-drop.md)

There is a finite prime-field consequence. Suppose $`\ell`$ is any odd prime and $`X`$ has negative valuation at one place above $`\ell`$, or $`\mathbb Q(i,X)/\mathbb Q(i)`$ ramifies above $`\ell`$. For every prime $`p`$, with $`n=\lceil\log_2p\rceil`$, and every $`x\in\mathbb F_p^\times`$ of order at least $`n`$, the first $`n`$ powers of $`x`$ then have more than $`e^{n/55}`$ distinct ordinary subset sums whenever

~~~math
                           n\le(6144/17)\ell^4 .                     \tag{1}
~~~

## Locating one summand at each large odd prime

On every odd ray $`u,2u,4u,\ldots`$ the bits decrease. They vanish on multiples of $`31`$. On the other rays a bit is one precisely at equality with the benchmark. Once a sampled width $`w`$ loses, every integer width $`s\ge17w/6`$ loses. In fact a winning polynomial there has degree $`d\ge56`$ and measure $`\mu<\tau`$, where $`\tau`$ is the benchmark measure. The inequalities $`2^d\mu^w<T_w\le 2^{20}\tau^w`$ and $`2^{2d}\mu^s\ge G_s`$ give persistence since $`(2d-10)/(d-20)\le17/6`$ and $`T_s\ge2^{10}\tau^s`$. The input applies at sampled widths on rays prime to $`31`$. [Score comparison and degree bound](the-critical-period-at-the-original-dyadic-first-drop.md#which-widths-the-bits-detect)

Consequently an active index satisfies $`w(m)<17D/6`$, giving $`u<U`$. Its doubled width $`2w(m)`$ loses. Since the benchmark persists at $`D/2`$, we also have $`w(m)>3D/34`$. In particular $`m\gg D^{1/4}`$ because $`w(m)\le64m^4`$. A selected odd index has exactly one active multiple on its doubling ray.

Let $`\mathcal P`$ consist of the primes $`p\equiv3\pmod4`$, other than $`31`$, satisfying

~~~math
                            U/3\lt p<(49/100)U .
~~~

For large $`D`$, every such $`p`$ is selected on its initial ray. Indeed $`64p^4<3D/17`$ by $`289(49/100)^4<18`$. A loss there would propagate to $`D/2`$. The only odd multiple of $`p`$ below $`U`$ is $`p`$, so there is exactly one active index $`m_p=2^v p`$ divisible by $`p`$. In particular $`p`$ divides the least common multiple $`L`$ of the active indices exactly once. With $`A=D/128`$, the dyadic theorem gives $`v_2(L)=\log_2 A`$. The odd part of $`L`$ divides the least common multiple of the positive integers up to $`U`$. Hence $`\ln L\le\ln A+\psi(U)\le(1+o(1))U`$, where $`\psi`$ is the Chebyshev function.

## Upper bounds at all places

Put $`F=\mathbb Q(i)`$ and $`Z_m=\Delta(mi)/\Delta(i)`$. The modular function $`f_m(z)=\Delta(mz)/\Delta(z)`$ has level $`m`$ and rational Fourier expansion. Complex multiplication puts $`Z_m`$ in the ray class field of $`F`$ of modulus $`m\mathbb Z[i]`$. The composite lies in the ray class field $`E`$ of modulus $`L\mathbb Z[i]`$. Since the Gaussian class number is one, $`[E:F]\le |(\mathbb Z[i]/L\mathbb Z[i])^\times|\le L^2`$. This proves the upper bound for the degree. [Main theorem of complex multiplication, Proposition 4.3](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/682500C9495E2426FA1FDC8F0B5B72B2/S0013091510001094a.pdf/algebraic-integers-as-special-values-of-modular-units.pdf#page=9)

At every finite place over a rational prime $`p`$, normalize $`v(p)=1`$. For the cyclic isogeny from $`E_i`$ to $`E_{mi}`$ induced by multiplication by $`m`$ on the complex coordinate, let $`c`$ be its pullback coefficient in generating invariant differentials after both curves acquire good reduction. These curves have integral singular moduli. The isogeny and its dual extend, and their differential coefficients multiply to $`m`$. Comparing the unit-valued discriminants on the two good models with the complex lattice discriminants gives

~~~math
   v(Z_m)=12(v(c)-v(m)),\qquad
                -12v(m)\le v(Z_m)\le0 .                           \tag{2}
~~~

Indeed the analytic map pulls the target coordinate differential back to $`m`$ times the source coordinate differential. If the generators of the good models are $`a\,dz`$ and $`a'\,dz`$ respectively, then $`c=ma'/a`$ and their discriminant ratio is $`Z_m(a/a')^{12}`$. That ratio is a unit. In particular all $`Z_m`$ with $`p\nmid m`$ are units. [Isogenies, discriminants and differentials](https://arxiv.org/pdf/1208.5519#page=20)

For the archimedean places, let $`C=\sup_{z\in\mathfrak H}(\mathrm{Im}\,z)^6|\Delta(z)|/|\Delta(i)|<\infty`$, using modular invariance and decay at the cusp. Every conjugate of $`Z_m`$ has modulus at most $`Cm^{-6}`$. Indeed complex multiplication with class number one gives the value of a modular-function conjugate at $`i`$. The rational Fourier expansion is fixed by the diagonal determinant action, so it suffices to evaluate $`f_m(\gamma i)`$ with $`\gamma\in\mathrm{SL}_2(\mathbb Z)`$. For lower row $`(c,d)`$, the imaginary part of $`m\gamma i`$ is $`m/|ci+d|^2`$, while $`|\Delta(\gamma i)|=|ci+d|^{12}|\Delta(i)|`$. These two factors cancel. The original values are real, so embeddings acting on $`F`$ by complex conjugation give the same bound. [Shimura reciprocity and the action on modular functions](https://pure.uva.nl/ws/files/3264826/16630_UBA002000333_05.pdf#page=2)

Summing over active $`m\gg D^{1/4}`$ now gives $`\max_\sigma |\sigma X|\ll D^{-5/4}`$. At every finite place (2) gives $`v(X)\ge-12v(L)`$. Hence $`h(X)\le12\ln L+O(1)`$, as asserted.

## The valuation at an inert prime

Fix $`p\in\mathcal P`$ with $`p>11`$. At every place over $`p`$ the unique summand $`Z_{m_p}`$ has valuation

~~~math
                              v(Z_{m_p})=-12p/(p+1).                 \tag{3}
~~~

The additional dyadic factor is a unit at $`p`$ by applying the isogeny comparison (2) to the degree-$`2^v`$ isogeny started at $`pi`$. Thus it suffices to compute $`v(Z_p)`$.

Use $`y^2=x^3-x`$ for the source square lattice, up to complex homothety. Its model has good reduction over $`\mathbb Z_p`$. This reduction is supersingular when $`p\equiv3\pmod4`$. Indeed the contributions of $`x`$ and $`-x`$ to its quadratic-character sum cancel, giving trace zero. The formal multiplication series $`[p](T)`$ has linear coefficient $`p`$, integral coefficients divisible by $`p`$ in degrees below $`p^2`$ beyond the linear term, and a unit in degree $`p^2`$, since the reduced formal group has height two. All nonzero geometric $`p`$-torsion lies in the formal group. Its parameter has valuation $`1/(p^2-1)`$, by the Newton polygon of $`[p](T)/T`$. [Supersingular reduction at 1728](https://www.tandfonline.com/doi/abs/10.1080/10586458.2021.1926009) · [Formal isogenies and invariant differentials](https://arxiv.org/abs/1703.02148)

After a finite extension, use good models for the quotient isogeny and its target. In the special fiber its kernel is connected of order $`p`$ and the parameter map begins in degree $`p`$. By Weierstrass preparation its power series is a unit series times the monic degree-$`p`$ polynomial whose roots are the kernel parameters. One root is zero, and the remaining $`p-1`$ roots have the valuation just calculated. Thus the linear coefficient, which gives the valuation of the pullback on generating differentials, has valuation $`(p-1)/(p^2-1)=1/(p+1)`$. This holds for every cyclic subgroup on the source, so the choice of a complex identification and of an embedding into the local closure gives the same value. Equation (2) proves (3).

All other summands are integral at $`p`$, giving $`v(X)=v(Z_{m_p})`$. In particular each $`p\in\mathcal P`$ larger than eleven contributes $`12p\ln p/(p+1)`$ to the absolute logarithmic height. The prime number theorem in the two reduced classes modulo four gives $`\sum_{p\in\mathcal P}\ln p=(47/600+o(1))U`$. This proves the height lower bound.

## Independent ramification in the field of the sum

For $`p\in\mathcal P`$, let $`J_p`$ be the inertia group at $`p`$ in $`E/F`$. The extension is abelian. Its inertia is tame since the ray modulus contains the prime above $`p`$ just to the first power, so $`p\nmid |J_p|`$. In particular its local fixed field is unramified and has integer valuation group. Define

~~~math
                Y_p=X-\frac{1}{|J_p|}\sum_{\sigma\in J_p}\sigma X .
~~~

The field $`F(X)`$ is Galois over $`F`$ because $`E/F`$ is abelian, so $`Y_p\in F(X)`$. Every summand of $`X`$ other than $`Z_{m_p}`$ lies in a ray field unramified above $`p`$ and is fixed by $`J_p`$. Consequently $`Y_p`$ is obtained by subtracting the inertia average of $`Z_{m_p}`$ from $`Z_{m_p}`$ itself. This average has valuation at least the value in (3), since the averaging denominator is a unit. Its valuation is an integer or infinity, whereas (3) is nonintegral for $`p>11`$. It follows that $`v(Y_p)=-12p/(p+1)`$. Moreover $`Y_p`$ belongs to the ray field of modulus $`2^v p\mathbb Z[i]`$, so it is unramified at every other odd prime.

When adjoining the $`Y_p`$ successively, the field generated by the earlier terms is unramified above the next $`p`$. The value group after adjoining $`Y_p`$ has denominator divisible by $`(p+1)/\gcd(12,p+1)`$ there. Hence the relative degree at that step is at least $`(p+1)/12`$. Multiplication gives

~~~math
 [\mathbb Q(X):\mathbb Q]\ge [F(X):F]
       \ge\prod_{\substack{p\in\mathcal P\\p>11}}\frac{p+1}{12}.
~~~

Taking logarithms and using $`|\mathcal P|=O(U/\ln U)`$ proves the degree lower bound.

## A prime-field bound from one place

Either local hypothesis of (1) forces $`\ell\mid L`$ by (2) and the ray-field inclusion. Some active odd part is therefore a multiple of $`\ell`$. Its width is at least $`64\ell^4`$ and less than $`17D/6`$, giving $`D>(384/17)\ell^4`$. At width $`D/2`$ the benchmark is attained. The score-to-subset theorem gives the desired strict growth through $`32(D/2)=16D`$, which implies (1). More generally, $`v_\ell(X)<-12(j-1)`$ for an integer $`j\ge1`$ forces $`\ell^j\mid L`$, upgrading the right side of (1) to $`(6144/17)\ell^{4j}`$. [One score comparison and the finite growth bound](ordinary-subset-growth-far-beyond-one-certified-score-width.md)

An independent upper bound $`B`$ for the field degree would now bound a possible first drop by $`O((1+\ln B)^4)`$. The estimates above relate the height and degree to the first drop. An absolute upper bound for either invariant of the actual value remains open.
