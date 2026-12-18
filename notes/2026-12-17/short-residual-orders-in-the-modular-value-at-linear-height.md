# Short residual orders in the modular value at linear height

Let $`P`$ be the monic minimal polynomial of a nontorsion algebraic unit of degree $`d`$ and log Mahler measure $`0\lt H\le B`$ for fixed $`B`$. Write $`C_t=|\mathrm{Res}(P,\Phi_t)|`$, $`c_{\ell,t}=v_\ell(C_t)`$, $`b_\ell=\lfloor\log_2\ell\rfloor`$, $`f(u)=\ln(1+e^{-u})`$, and $`A_X=\sum_{m\ge1}m f(m/X)`$. At an integer order cutoff $`J`$ take any set of primes $`S`$, and put

~~~math
  L_J(S,X)=(\ln2)\sum_{t\le J}\sum_{\ell\in S}b_\ell c_{\ell,t}
                     \sum_{\substack{k\ge1\\\ell\nmid k}} f(kt/X).
~~~

Only finitely many primes contribute. This is a log value of one modular unit, with its leading monomial removed. Each order contributes positively even if the least common multiple of the levels is enormous.

Fix $`\lambda>0`$ and set $`X=\lambda d`$, $`J/X\to\infty`$. Take all primes occurring in the sampled norms except an arbitrary set with total log-prime weight $`o(\ln d)`$. Uniformly along such sequences,

~~~math
 \max\left\{1-\frac{\pi^2}{18\zeta(3)\lambda},
       \frac{f(2/\lambda)}{8A_0\lambda^2 I_1}\right\}
 \le\liminf\frac{L_J(S,X)}{A_X H}
 \le\limsup\frac{L_J(S,X)}{A_X H}\le1,                         \tag{1}
~~~

where $`I_1=3\zeta(3)/4`$ and $`A_0=\prod_{\ell\ {\rm prime}}(1+1/(\ell(\ell-1)))`$. At $`X=d`$ the first term gives more than 54 percent of the measure. There is a positive lower bound at every fixed $`\lambda`$. The same bounds hold for the original local modular product with all layers at the retained primes. They give uniform coverage relative to $`H`$. An absolute positive lower bound on $`L_J(S,X)/A_X`$ for arbitrary small-measure inputs remains open. [Original modular product, cusp divisor and finite upper bound](a-first-drop-bound-from-the-cusp-pole-orders-of-modular-units.md)

## Positive factors by order

Write $`V_\ell(m)=v_\ell|\mathrm{Res}(P,T^m-1)|=\sum_{t\mid m}c_{\ell,t}`$. The exponent in the local product after doubling the modular argument is

~~~math
        V_\ell(m)-\mathbf1_{\ell\mid m}V_\ell(m/\ell)
             =\sum_{\substack{t\mid m\\\ell\nmid m/t}}c_{\ell,t}.
~~~

Set $`U_t(z)=\Delta(2tz)/\Delta(tz)`$ and $`q=e^{2\pi iz}`$. Removing its initial power of $`q`$ leaves $`\prod_{k\ge1}(1+q^{kt})^{24}`$. Thus the factor $`U_t/U_{\ell t}`$ retains exactly the multiples $`kt`$ with $`\ell\nmid k`$. The product of these quotients raised to $`b_\ell c_{\ell,t}`$, evaluated at $`z=i/(2\pi X)`$, has normalized logarithm $`24 L_J(S,X)/\ln2`$ after division by its initial monomial. These are weight-zero modular units at a common level divisible by the individual levels $`2\ell t`$. The finite sum is bounded above by the corresponding all-layer local modular value by positivity. [Discriminant quotient and original local Euler exponents](a-first-drop-bound-from-the-cusp-pole-orders-of-modular-units.md#the-cusp-divisor-inequality)

Put $`\sigma_X(t)=\sum_{k\ge1}f(kt/X)`$ and $`I_0=\int_0^\infty f(u)\,du=\pi^2/12`$. Monotonicity of $`f`$ gives

~~~math
       \sum_{\ell\nmid k,\ k\ge1}f(kt/X)\ge(1-1/\ell)\sigma_X(t),
       \qquad t\sigma_X(t)\le X I_0 .
~~~

The first bound compares each multiple of $`\ell`$ with the preceding block of $`\ell`$ terms. The second follows by integral comparison. Also $`\sum_{t\ge1}\varphi(t)\sigma_X(t)=A_X`$ by the divisor sum for $`\varphi`$. Expanding the alternating logarithm series and applying a Riemann sum gives $`A_X\sim I_1X^2`$, since $`I_1=\int_0^\infty u f(u)\,du`$.

The all-layer upper bound is $`A_XH+O(d\ln(2X))`$ for $`X\ge1`$ by the convex-weight Vandermonde inequality. It is uniform in the chosen prime set. Since $`H\gg(\ln(3d))^{-3}`$, the error is $`o(A_XH)`$ for $`X=\lambda d`$. [Finite upper bound](a-first-drop-bound-from-the-cusp-pole-orders-of-modular-units.md#the-cusp-divisor-inequality) · [Voutier's degree-height bound](https://arxiv.org/abs/1211.3110)

## Unconditional coverage at linear scale

Fix $`0<\epsilon\lt C`$. In the interval $`\epsilon d\le t\le Cd`$ there are $`o(d)`$ orders affected by the omitted prime set or by any prime $`\ell\le\sqrt{\ln d}`$. Indeed the union of these primes has total log weight $`o(\ln d)`$, using even the trivial bound for the added primes. For $`\ell\mid C_t`$ we have $`t=r\ell^v`$ where $`r`$ is the order of a residual root of $`P`$ at $`\ell`$. The number of exponents per fixed $`r,\ell`$ in this interval is $`O_{\epsilon,C}(1)`$. Residual roots with order $`r=1`$ or $`\mathrm{ord}_r(\ell)\le\ln d/(2\ln\ell)`$ have $`r\le\sqrt d`$. This accounts for at most $`O_{\epsilon,C}(\sqrt d\,\ln d)`$ orders across all these primes. Each other $`r`$ consumes a distinct irreducible residue factor of degree greater than $`\ln d/(2\ln\ell)`$. Summing the degree bound over the primes gives another $`o_{\epsilon,C}(d)`$ orders. At each unaffected order only retained primes larger than $`\sqrt{\ln d}`$ occur. Their factor $`(\ln2)b_\ell(1-1/\ell)/\ln\ell`$ is $`1-o(1)`$ uniformly.

For each fixed $`\eta>0`$ the number of orders across *all* positive integers with $`\ln C_t<(1-\eta)\varphi(t)H`$ is at most $`c(P)/2+O_\eta(D_d)`$, where $`c(P)`$ counts the conjugates of modulus one and

~~~math
             D_d=\frac{\sqrt d\,\ln^4(3d)}{(\ln\ln(3d))^3}.
~~~

In particular $`D_d=o(d)`$. [Exceptional-order theorem, equation (1)](../../research/lehmer-mahler-measure/only-unit-circle-conjugates-contribute-a-linear-exceptional-order-count.md)

All other unaffected orders in the interval contribute at least $`(1-o(1))(1-\eta)H\varphi(t)\sigma_X(t)`$. The cost in predicted weight of the discarded orders within the interval is at most $`(d/2+o_{\eta,\epsilon,C}(d)) X I_0`$. The excluded interval $`t<\epsilon d`$ costs at most $`\epsilon d X I_0`$. The tail above $`Cd`$ costs at most $`\sum_{m>Cd}m f(m/X)`$, which, divided by $`A_X`$, tends to $`I_1^{-1}\int_{C/\lambda}^\infty u f(u)\,du`$. Eventually $`J\ge Cd`$. Letting $`d`$ grow first and then $`\eta,\epsilon`$ decrease to zero and $`C`$ grow gives the first lower bound in (1), since $`I_0/(2I_1)=\pi^2/(18\zeta(3))`$.

For the second lower bound retain the interval $`[d,2d]`$. At least $`(1/2-o(1))d`$ good, unaffected orders survive there for each fixed $`\eta`$. For their set $`G`$, Cauchy–Schwarz gives

~~~math
       \sum_{t\in G}\varphi(t)
       \ge\frac{(\sum_{t\in G}\sqrt t)^2}{\sum_{t\le2d}t/\varphi(t)}
       \ge(1-o(1))\frac{d^2}{8A_0}.
~~~

Indeed $`t/\varphi(t)=\sum_{s\mid t}\mu^2(s)/\varphi(s)`$ gives $`\sum_{t\le2d}t/\varphi(t)\le2d A_0`$. Every such $`\sigma_X(t)\ge f(2/\lambda)`$. Divide by $`A_X`$ and let $`\eta\downarrow0`$.

## Fewer conjugates on the unit circle

In the first lower bound of (1), the same proof replaces $`1/\lambda`$ by $`\limsup c(P)/X`$. There is also an estimate allowing genuinely sublinear $`X`$. Here keep all prime factors in the sampled orders. For any $`X/D_d\to\infty`$ with $`J/X\to\infty`$ one has

~~~math
 \liminf\frac{L_J(S,X)}{A_XH}\ge
 \frac{2\ln2}{3\ln3}
 \max\left(0,1-\frac{\pi^2}{18\zeta(3)}
                          \limsup\frac{c(P)}X\right).               \tag{2}
~~~

At every prime $`(\ln2)b_\ell(1-1/\ell)/\ln\ell\ge2\ln2/(3\ln3)`$. Check two and three directly. For primes at least five the two factors are at least $`2/3`$ and $`4/5`$, respectively. Thus keep every order $`t\le CX`$ outside the exceptional set at tolerance $`\eta`$, with no need to remove orders supported at small primes. The missing main weight there is at most $`(c(P)/2+O_\eta(D_d))XI_0`$. The normalized tail bound is now $`I_1^{-1}\int_C^\infty u f(u)\,du`$ in the limit. These estimates give (2) by the same successive limits. The upper ratio is still at most $`1+o(1)`$ since $`d\ln(2X)/(X^2H)\to0`$ in this range, using the degree-height bound and eventual decrease of $`\ln(2X)/X^2`$. In particular when $`c(P)=o(X)`$ at least $`2\ln2/(3\ln3)`$ of the height survives at these scales. The argument permits reciprocal inputs with few unit-circle conjugates. For Salem inputs $`c(P)=d-2`$.

## Reading the factors at a prime-field multiplier

Let $`n=\lceil\log_2p\rceil`$ and let $`x`$ in the multiplicative group of the prime field have order at least $`n`$. Write $`Y_m(x)`$ for the number of subset sums of its first $`m`$ consecutive powers starting at one. Choose $`j\to\infty`$ with $`j^2=o(n)`$ and suppose $`Y_j(x)\le e^{j/4}`$. At every sufficiently large such input the degree-box measurement gives a marked unit polynomial $`P`$ of degree $`d\lt j`$ and $`H<3/5`$. For $`W=\lfloor\ln p/(32j)\rfloor`$ the local counts give every $`V_\ell(m)`$ through $`W`$. Divisor inversion gives the $`c_{\ell,t}`$ for $`t\le W`$. This determines the modular unit used in $`L_J`$ for $`J\le W`$, including the contributions of its multiples above the measured window. [Digit-box measurements and exact valuations](reading-the-local-modular-forms-from-membership-in-prime-field-digit-boxes.md#faithfulness-of-the-cyclic-counts)

With $`X=\lambda d`$, use for example $`J=\min(W,\lceil X\ln(2X)\rceil)`$, so $`J/X\to\infty`$ whenever $`d\to\infty`$. If the measured statistic has $`\liminf L_J/A_X\ge h>0`$ along such inputs, the finite upper bound gives $`\liminf H\ge h`$. Consequently

~~~math
      \liminf\frac{\ln Y_n(x)}n\ge I(h),\qquad
      I(h)=s\,\mathrm{arctanh}(s)-h,\qquad s=\sqrt{1-e^{-2h}}.
~~~

This uses the native lower bound $`I(H)`$ at the marked unit and faithfulness for the full prime-field binary word. Conversely, (1) ensures that a positive gap supplies a uniform positive lower bound on the statistic throughout the growing-degree domain. If the gap fails, fixed units with log measure tending to zero admit sufficiently large prime reductions satisfying the early-width hypothesis successively, and the upper bound forces the statistic to tend to zero there. Bounded marked degrees cannot contribute to a zero gap by bounded-degree finiteness. Thus the equivalence uses the original finite-field first word and its measured local data at one scale proportional to the marked degree. The missing estimate is absolute positivity for that statistic. [Quantifiers for the reduction](reading-the-local-modular-forms-from-membership-in-prime-field-digit-boxes.md#quantifiers-for-a-positive-gap)
