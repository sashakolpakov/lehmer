# A uniform resultant bound for sparse polynomials at slow binary multipliers

Let $P$ be the minimal polynomial of a nontorsion algebraic unit, of degree $d$ and logarithmic Mahler measure $H$. Let $F$ be an integer polynomial coprime to $P$ with $k\ge2$ nonzero coefficients. Remove its initial monomial so its degree $b$ equals its exponent span. Write $m(F)=\ln M(F)$ and $t=bH/d$. For absolute constants $C_0,t_0>0$ and $0<t<t_0$,

~~~math
 \frac{\ln|\mathrm{Res}(P,F)|}{d}
 \ \le\ m(F)+\frac{C_0 k^2}{(\ln(1/t))^{1/k}}.                       \tag{1}
~~~

The comparison uses the measure of the particular test polynomial. Its coefficients can be arbitrarily large and its span can exceed $d$. The error tends to zero uniformly if $t\to0$ and $k\ln(2k)=o(\ln\ln(1/t))$. The estimate bounds the upper deviation.

## What this gives in a finite cyclic group

Let $x\in\mathbb F_p^\times$ have order at least $n=\lceil\log_2p\rceil$. Let $Y_n(x)$ count the ordinary subset sums of the first $n$ powers, including the empty sum. Choose any nonempty collection of nonzero collision differences of width at most $n$ with at most $J$ signed sites each. Trim and normalize each difference. In their monic rational gcd retain the monic irreducible reciprocal nontorsion unit factors $P$ reducing to zero at $x$.

Suppose that for each retained factor there is a coprime integer polynomial $F$ with two to $k$ nonzero coefficients and exponent span at most $Ad$, such that for a finite set of prime powers with distinct underlying primes,

~~~math
       \frac1d\sum_\ell\ln
       \left|\ker\left(F:(\mathbb Z/\ell^{e_\ell}\mathbb Z)[T]/(P)
                    \longrightarrow(\mathbb Z/\ell^{e_\ell}\mathbb Z)[T]/(P)\right)\right|
                     \ge m(F)+\delta .                                  \tag{2}
~~~

The arrow is multiplication by $F$. Then $Y_n(x)\ge\exp(cn)$ at every sufficiently large prime, for fixed $J,k,A,\delta>0$ with $J,k\ge2$. One can equally use the log absolute resultant itself on the left after division by $d$. Taking $F=T^a-1$, or $F=1+T^a+T^{2a}$, makes the threshold $m(F)$ zero. A common monic divisor of degree $r_\ell$ modulo $\ell^{e_\ell}$ contributes at least $e_\ell r_\ell\ln\ell$ to the sum. Thus even common degrees of order $\sqrt d$ can certify growth using precision of order $\sqrt d$. [Local kernel calculation and two-prime examples](ordinary-subset-growth-from-trinomial-resultants-at-two-prime-powers.md#certifying-the-resultant-with-local-data)

Indeed put $g=(\ln Y_n(x))/n$. For sufficiently small $g$, the all-prime inverse theorem supplies a marked nontorsion unit factor with $H\le2g$ which divides every such collision with at most $\exp(c_1/g)$ signed sites for absolute $c_1>0$. The factor is reciprocal by the nonreciprocal measure gap. Thus it is on the retained list once $g$ is small in terms of $J$. If the list is empty this already proves growth. Otherwise the Smith invariants of its multiplication matrix bound the sum in (2) by $\ln|\mathrm{Res}(P,F)|$. Combining with (1) shows, for $0<\delta\le1$ and an absolute $C_1$, that

~~~math
 g\ \gg\ \min\left\{1,\frac1{\ln(2J)},
                 \ \frac1A\exp\!\left[-(C_1 k^2/\delta)^k\right]\right\}.
~~~

If $t\ge t_0$, the same conclusion follows from $2Ag\ge t_0$ in the small-$`g`$ range, by adjusting constants. The constants are independent of the coefficients of $F$. It remains open whether such a certificate must exist for every potentially slow multiplier. [All-prime marked inverse, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

The binary words here are exactly the evaluations of zero-one polynomials of integer degree at most $\log_2p$ for odd $p$. Their supports are nested with the degree. The published ordinary formulation requires that for every $\epsilon>0$ there be some $\delta>0$ with $O_\epsilon(X^\epsilon)$ primes through $X$ admitting a multiplier of order at least $(\log_2p)\log_2\log_2\log_2 p$ with all these supports at most $p^\delta$. The tests above do not give the required count of primes outside their hypotheses. [Breuillard and Varjú, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)

## The angular estimate for powers of the unit

For a nontorsion algebraic unit $\beta$ denote its absolute logarithmic height by $v$, its degree by $D$ and its conjugates by $\beta_i=r_i e^{i\theta_i}$. First, with an absolute constant, as $v\downarrow0$,

~~~math
                   \left|\frac1D\sum_i e^{i\theta_i}\right|\ll v^{1/5}.   \tag{3}
~~~

Put $z_i=e^{i\theta_i}\min(r_i,r_i^{-1})$ and $R_i=\max(1,r_i)$. One has $|\beta_i-\beta_j|\le R_i R_j |1-z_i\overline{z_j}|$. For opposite sides of the unit circle this is equality. For two points in the closed disk it follows from $|1-z\bar w|^2-|z-w|^2=(1-|z|^2)(1-|w|^2)\ge0$, and two exterior points reduce to this case by reflection. For $0<\rho<1$ and $|w|\le1$ we also have $|1-w|\le\rho^{-1/2}|1-\rho w|$. The discriminant of the monic minimal polynomial has absolute value at least one. Apply these bounds to its ordered product of root differences. Expanding the logarithm of $|1-\rho z_i\overline{z_j}|$ over all pairs gives $-\sum_{m\ge1}(\rho^m/m)|\sum_i z_i^m|^2$. Removing the diagonal costs at most $D\ln(1/(1-\rho))$. Keeping just $m=1$ gives

~~~math
 \rho\left|D^{-1}\sum_i z_i\right|^2
 \le 2v-\tfrac12\ln\rho+D^{-1}\ln\!\frac1{1-\rho}.
~~~

The mean difference between $z_i$ and $e^{i\theta_i}$ in absolute value is at most $D^{-1}\sum_i|\ln r_i|=2v$. Voutier's degree bound gives $v\gg D^{-2}$ for nontorsion units. Take $\rho=1-1/D$. Then $(\ln D)/D\ll\sqrt v\ln(1/v)$ for small $v$, since $D\gg v^{-1/2}$. Taking a square root and absorbing the logarithm proves (3). [Voutier, theorem and Corollary 2](https://arxiv.org/pdf/1211.3110#page=2)

Let $\alpha$ be a root of $P$ and $\mu$ the probability measure on the arguments of its conjugates. For any positive integer $j\le Kb$, the unit $\alpha^j$ has height at most $Kt$. Its conjugates occur with equal multiplicity in the powered list. Thus every nonconstant Fourier coefficient of $\mu$ through absolute frequency $Kb$ has magnitude $\ll(Kt)^{1/5}$ once $Kt$ is small.

## Uniform approximation on the circle

Write $`f=F/\|F\|_1`$. Both sides of (1) change by the same additive constant under this normalization. For a conjugate $z=r e^{i\theta}$ and $R=\max(1,r)$ we have

~~~math
       |R^{-b}f(z)-f(e^{i\theta})|\le b|\ln r|.
~~~

The normalized radius of the monomial of degree $a$ is $r^a/R^b$, in $[0,1]$ and within $b|\ln r|$ of one. For $0<\varepsilon<1$ the function $v\mapsto\ln\max(\varepsilon,|v|)$ on the complex plane is $1/\varepsilon$-Lipschitz. Taking the conjugate mean gives

~~~math
 \frac1d\ln\left|\prod_{P(z)=0} f(z)\right|
 \le t+2t/\varepsilon+
       \int\ln\max(\varepsilon,|f(e^{i\theta})|)\,d\mu(\theta).
~~~

For normalized Lebesgue measure on the circle, Dobrowolski's sublevel estimate gives $\Pr(|f|\le s)\le 6k(ks)^{1/(k-1)}$. Its height parameter is the largest coefficient magnitude, at least $1/k$ after normalization. Integrating against $ds/s$ from zero to $\varepsilon$ shows that the circle mean of the clipped logarithm exceeds $m(f)$ by at most $12k^2\varepsilon^{1/(k-1)}$. [Dobrowolski, A Note on Lawton's Theorem, Theorem 1.1](https://doi.org/10.4153/CMB-2016-066-X)

To compare the two means, approximate the even, $\pi$-periodic function $\psi(s)=\ln\max(\varepsilon,|\cos s|)$ by convolving it with the probability density proportional to $|\sum_{j=0}^{K-1}e^{ijs}|^4$ on the circle, for $K\ge2$. On $[-\pi,\pi]$ the unnormalized density is $O(\min(K,1/|s|)^4)$, and it is $\gg K^4$ on $|s|\le1/K$ by the sine formula. Its normalized first absolute moment is therefore $O(1/K)$. Since $\psi$ is $1/\varepsilon$-Lipschitz, the approximation error in supremum norm is $O(1/(K\varepsilon))$.

The approximant is a cosine series of even frequencies through $2K-2$, each coefficient of magnitude at most $2\ln(1/\varepsilon)$. At $s=\arccos |f(e^{i\theta})|$, the term $\cos(2js)$ is the Chebyshev polynomial $T_j(2|f(e^{i\theta})|^2-1)$. This gives a trigonometric polynomial in $\theta$ of degree at most $Kb$. The sum of the absolute Fourier coefficients of $U=2|f|^2-1$ is at most three. This norm is submultiplicative, so $T_{j+1}(U)=2UT_j(U)-T_{j-1}(U)$ bounds the norm of $T_j(U)$ by $7^j$. The difference between the two means of the entire approximant is therefore $O(7^K\ln(1/\varepsilon)(Kt)^{1/5})$ by (3).

Take $K=\lfloor\ln(1/t)/(16\ln 7)\rfloor$ and $\varepsilon=K^{-(k-1)/k}$. For sufficiently small absolute $t_0$ we have $K\ge2$. The two main errors, $1/(K\varepsilon)$ and $k^2\varepsilon^{1/(k-1)}$, sum to $O(k^2K^{-1/k})$. The radial and Fourier errors are $O(K^{-1})$ uniformly in $k\ge2$. Restoring the coefficient norm proves (1).

## A power saving from the additive structure of the Fourier support

The right side of (1) can be sharpened to
~~~math
                     m(F)+C k^2 t^{1/(8k^2)}.                           \tag{4}
~~~
In particular the error tends to zero uniformly when $k^2\ln(2k)=o(\ln(1/t))$. Under the local certificate (2), for $0<\delta\le1$, this improves the lower bound for the original subset-sum exponent to
~~~math
       g\gg \min\left(1,\frac{1}{\ln(2J)},
                    \frac1A\left(\frac{\delta}{C k^2}\right)^{8k^2}\right).
~~~

Indeed, write $\mathcal A$ for the exponent set of $F$, translated to contain zero. The trigonometric polynomial obtained by substituting $2|f|^2-1$ in the Jackson approximation above has frequencies in the $K$-fold sum of $\mathcal A-\mathcal A$. Each frequency is a sum of integer multiples of the $k-1$ positive exponents, with coefficients between $-K$ and $K$. Consequently there are at most $(2K+1)^{k-1}$ frequencies. On the circle the approximant has magnitude at most $\ln(1/\varepsilon)$, because the original convolution kernel is positive of integral one and its input takes values between $\ln\varepsilon$ and zero. Parseval and Cauchy–Schwarz bound the sum of the absolute Fourier coefficients by $(2K+1)^{(k-1)/2}\ln(1/\varepsilon)$. Coincidences of frequencies only reduce the count.

Use $K=\lfloor t^{-1/(8k)}\rfloor$ and $\varepsilon=K^{-(k-1)/k}$. When $K\ge3$ the frequency factor is at most $K^{k-1}$. By (3) the Fourier comparison costs at most $C t^{3/40}\ln(1/t)$, and the radial error is $O(tK)$. Both are $O(t^{1/(8k^2)})$ uniformly in $k\ge2$. The clipping and approximation errors are $O(k^2K^{-1/k})$, proving (4). If $K<3$, integrate the stated circle sublevel bound all the way up to one to get $-m(f)\le12k^2$. The resultant for normalized $f$ has log per degree at most $t$, and $t^{1/(8k^2)}>3^{-1/k}$. Enlarging the absolute constant proves (4) also in that range. The subset-sum assertion follows from $t\le2Ag$ in the marked-factor argument for (2).

### Two terms give a nearly quadratic dependence on the local excess

For a binomial $F=A+B T^b$ with $AB\ne0$ and $t$ sufficiently small the bound improves further to
~~~math
                d^{-1}\ln|\mathop{\mathrm{Res}}(P,F)|
       \le \ln\max(|A|,|B|)+C\sqrt t\,\ln^{5/2}(e/t).                 \tag{5}
~~~
Consequently (2) for two terms gives the bound above for $g$ with its last entry replaced by $c\delta^2/(A\ln^5(e/\delta))$. This applies in particular to local common factors with $T^b-1$, where the baseline term vanishes.

Let $\beta=\alpha^b$, with absolute height $t$ and degree $D$, where $\alpha$ is any root of $P$. The conjugate mean is unchanged by passing from the field of $\alpha$ to that of $\beta$. Exchange the two coefficients by replacing $\beta$ with its inverse if necessary. This costs zero in the log norm because $\beta$ is a unit. After division by the larger coefficient we may write $1-c\beta$ with $|c|\le1$ and real $c$. At a conjugate $w$ fold its radius to obtain $z=e^{i\arg w}\min(|w|,|w|^{-1})$. Then $|1-cw|\le\max(1,|w|)|1-cz|$. For an exterior point square the two sides after division by $|w|$. The difference of the squares is $(1-c^2)(1-|w|^{-2})\ge0$.

Take $\rho=1-t$ and let $s_j$ be the mean of $z^j$ over these conjugates. The discriminant computation above, retaining every frequency, gives
~~~math
             \sum_{j\ge1}\frac{\rho^j}{j}|s_j|^2
        \le 2t-\tfrac12\ln\rho+D^{-1}\ln(1/t).
~~~
Voutier gives $D^{-1}\ll t\ln^3(e/t)$. For $D\ge1/t$ this is immediate, and otherwise use $Dt\ge2/\ln^3(3D)$. Bound $|1-cz|\le\rho^{-1/2}|1-\rho c z|$, expand the smooth logarithm, and apply Cauchy–Schwarz with the displayed energy. The other squared factor is at most $\sum_{j\ge1}\rho^j/j=\ln(1/t)$. Adding the radial cost $t$ proves (5). Inverting the increasing small-$`t`$ majorant gives $t\gg\delta^2/\ln^5(e/\delta)$ when the excess is at least $\delta$. This follows also by substituting a sufficiently small absolute constant times that expression into (5). [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)
