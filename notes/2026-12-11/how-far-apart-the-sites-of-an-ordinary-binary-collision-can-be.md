# How far apart the sites of an ordinary binary collision can be

Let $`n=\lfloor\log_2p\rfloor`$, let $`x\in\mathbb F_p^*`$ have multiplicative order at least $`\kappa n`$, and put $`h=-n^{-1}\ln\max_y\Pr(\sum_{i=0}^{n-1}\xi_i x^i=y)`$ for independent fair bits. Write $`F(t)=t^{3/2}/\sqrt{\ln t}`$ for $`t\ge3`$. There is $`C_\kappa`$ such that for every sufficiently large prime and every sufficiently small $`h`$, the binary map on **every** subset of $`[0,n-1]`$ with successive gaps at least

```math
                    C_\kappa\frac{nh^2}{F(\ln(1/h))}
                                                                         \tag{1}
```

is injective. The positions can be irregular, and the number of positions and the prime are unrestricted within these hypotheses. The same conclusion at the same form of threshold holds with $`h=n^{-1}\ln|S_n(x)|`$, since the normalized negative log largest atom is at most that exponent.

Consequently, if just one actual binary collision at $`x`$ changes sites whose minimum pairwise gap is $`\Delta`$, then, as $`u=\Delta/n`$ tends to zero, uniformly

```math
           h\gg_\kappa
               \sqrt{u}\,\frac{(\ln(1/u))^{3/4}}{(\ln\ln(1/u))^{1/4}}.
                                                                         \tag{2}
```

For a fixed positive lower bound on $`\Delta/n`$ the conclusion is a uniform positive lower bound on $`h`$. This is a bound for the ordinary binary sum at the original multiplier.

## One conjugate separates all the chosen sites

The every-prime refined inverse gives a nontorsion algebraic unit $`\alpha`$, with minimal polynomial vanishing at $`x`$ modulo $`p`$, such that, writing $`d=\deg\alpha`$ and $`H=\ln M(\alpha)`$,

```math
                   d\ll_\kappa nh/F(\ln(1/h)),\qquad H\ll_\kappa h.
```

For the house $`R=\max_\sigma|\sigma\alpha|`$, the one-sided quadratic height inequality gives $`(6+10d\ln R)H\ge1`$. Taking $`h`$ small, we obtain $`\ln R\gg_\kappa F(\ln(1/h))/(nh^2)`$. [Refined inverse at every prime, equation (2)](how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier) · [One-sided quadratic house bound](../../solved-conjectures/research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md).

Suppose a word on $`s\ge2`$ of the separated sites gives a nontrivial return. Trim its signed difference $`W`$ by an initial monomial. From (1) its number of terms satisfies $`s\le1+n/\Delta\le1+C_\kappa^{-1}F(\ln(1/h))/h^2`$. In particular $`\ln s\ll\ln(1/h)`$ for small $`h`$. If $`W(\alpha)`$ is nonzero its norm is a nonzero integer divisible by $`p`$ and has logarithm at most

```math
         d\ln s+(n-1)H\ll_\kappa n h\left(1+
             \frac{\ln(1/h)}{F(\ln(1/h))}\right)<\ln p .
```

Thus $`W(\alpha)=0`$. Choose $`C_\kappa`$ large enough that $`R^\Delta\ge2`$. At a conjugate attaining the house the magnitude of the top term strictly exceeds the sum of the magnitudes of the remaining terms. After division by the top magnitude, the latter sum is at most $`\sum_{j=1}^{s-1}R^{-j\Delta}\le\sum_{j=1}^{s-1}2^{-j}<1`$. This excludes the return and proves (1).

For (2), a collision implies $`u<C_\kappa h^2/F(\ln(1/h))`$ when $`h`$ is small. If $`h\ge u^{1/3}`$ the asserted lower bound already holds for small $`u`$. Otherwise $`\ln(1/h)>\tfrac13\ln(1/u)`$, and monotonicity gives $`F(\ln(1/h))\gg F(\ln(1/u))`$. This gives (2).
