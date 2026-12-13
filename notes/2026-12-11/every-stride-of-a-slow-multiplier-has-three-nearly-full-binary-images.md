# Every stride of a slow multiplier has three nearly full binary images

Put $`n=\lfloor\log_2p\rfloor`$. For two independent fair binary polynomials $`P,Q`$ on sites $`0,\ldots,n-1`$, let $`K_2(y)=1/\Pr(P(y)=Q(y))`$. One may take $`c=10^{-4}`$. There are an absolute constant $`A>0`$ and a set of primes of relative natural density one on which the following holds. At every sufficiently large such prime, take any $`x\in\mathbb F_p^\times`$ of order greater than $`n^2`$ with $`K_2(x)\le p^c`$. Then simultaneously for every integer

```math
  1\le k\le J(p)=\exp(\ln p/\ln\ln p),\qquad
  R\in\{1+T,1-T,T+T^{-1}\},
```

one has

```math
            K_2(R(x^k))\ge p\exp(-A\ln p/\ln\ln p).                    \tag{1}
```

This gives the estimate at the specified stride itself. Reversal of the original words preserves their collision probability after replacing $`x`$ by $`x^{-1}`$, so (1) also covers every negative stride in the same range of absolute values. [Earlier square-root threshold and two-stride estimate](when-the-traces-of-a-high-order-multiplier-force-square-root-binary-growth.md)

## The two conjugate bounds cover all powers

There is an absolute $`\kappa>0`$ such that for every nontorsion algebraic unit $`z`$ of absolute logarithmic Weil height $`h(z)\le\kappa`$, each of the three maps has a conjugate value $`w`$ with $`0<|w|<1/2`$. Indeed the maps have zeros at $`-1,1,i`$, respectively. Take a small open neighborhood of the appropriate zero on which the modulus is less than $`1/2`$. A sequence of nontorsion units of height tending to zero has conjugates equidistributing on the circle, so eventually it meets the neighborhood. The conjugate value cannot be zero because the three zero sets consist of roots of unity. Take the minimum of the three height thresholds. Any two distinct binary words have different evaluations at $`w`$, since after removing the lowest differing power the leading constant of their difference dominates the sum of all higher terms. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf#page=2)

Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d`$, with $`H=\ln M(\alpha)`$ and house $`r=\max_\sigma|\sigma\alpha|`$. Dimitrov's theorem applied to the reversed monic minimal polynomial gives $`d\ln r\ge(\ln2)/4`$. Its constant term is one. Set $`H_0=\kappa/8`$. If $`H\le H_0`$ and $`kH/d\le\kappa`$, apply the small-height result to $`z=\alpha^k`$. If $`kH/d>\kappa`$, then

```math
          k\ln r>\frac{\kappa\ln2}{4H}\ge\ln4 .
```

At a conjugate of $`\alpha^k`$ of modulus above four all three images have modulus above two, by the reverse triangle inequality. Here the highest differing digit separates every pair of binary words. Thus all three transformed native word maps are injective at every width and every positive stride. [Dimitrov, *The Schinzel–Zassenhaus conjecture*](https://annals.math.princeton.edu/articles/22975)

## A numerical threshold for the three maps

The small-height claim holds at $`\kappa=4\cdot10^{-7}`$ using the one-sided quadratic house bound $`(6+10D\ln r)H\ge1`$ for a unit of degree $`D`$, house $`r`$ and log measure $`H`$. Indeed $`\ln r\le H=Dh`$, so $`6Dh+10D^3h^2\ge1`$. For $`D\le7000`$ and $`h\le\kappa`$ the left side is at most $`0.5656`$, hence all units under consideration have $`D>7000`$. [Quadratic house bound](../../solved-conjectures/research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md)

Let $`u_i`$ be the conjugates folded into the unit disk by inversion in the circle, and $`v_i`$ their unit phases. With $`b_j=D^{-1}\sum_i u_i^j`$ and $`V=(\ln(2D)+1/2)/D+2h`$, the folded discriminant at radius one gives

```math
       \sum_{j\ge1} e^{-j/D}|b_j|^2/j\le V.
```

This retains the $`2(D-1)H`$ term in the logarithmic kernel bound. The normalized means of $`v_i^j`$ and $`u_i^j`$ differ by at most $`2jh`$ since $`1-e^{-j|\ln r|}\le j|\ln r|`$. [Folded discriminant inequality before (A)](bounded-mahler-polynomial-count-for-the-prime-stride-proof.md#fold-the-roots-outside-a-variable-circle)

At each center $`\xi=-1,1,i`$ use the periodic triangular function $`g(\theta)=(1-|\theta|/a)_+`$ for angular displacement $`|\theta|\le\pi`$, with $`a=0.24`$. Its Fourier coefficients are $`g_0=a/(2\pi)`$ and $`g_j=(1-\cos(ja))/(\pi a j^2)`$ for $`j\ne0`$. The bound $`g_j\le\min(a/(2\pi),2/(\pi a j^2))`$ gives

```math
 E=\sum_{j\ge1}jg_j^2\le36(a/(2\pi))^2+2/(64\pi^2a^2)<0.108
```

by splitting at eight. Set $`J=1024`$. Cauchy–Schwarz for the folded Fourier sum, the phase replacement, and the Fourier tail respectively give
```math
 \left|\frac1D\sum_i g(\arg(v_i/\xi))-g_0\right|
 \le 2\sqrt{e^{J/D}EV}
       +\frac{8h(1+\ln J)}{\pi a}
       +\frac4{\pi aJ}<0.0321 .
```

The last inequality already holds at $`D=7000,h=\kappa`$. The mean of $`g`$ is therefore above $`0.006`$, while at most $`400h\le0.00016`$ of the conjugates have $`|\ln|z_i||>0.005`$. Since $`0\le g\le1`$, there is a conjugate with both angular distance at most $`0.24`$ and log radius at most $`0.005`$ in absolute value. Its distance to $`\xi`$ and its inverse's distance to $`\xi^{-1}`$ are below $`0.246`$. This gives the required modulus below $`1/2`$ for all three maps.

For the original source the same quadratic house bound allows $`H_0=0.00015`$. If $`H\le H_0`$ and $`kH/d>\kappa`$, then $`k\ln r>\kappa(1-6H)/(10H^2)\ge1.776>\ln4`$. Thus the native separation proof works with these numerical constants. The qualitative all-strides argument above uses Dimitrov alone for the house step. Using Dimitrov alone in both numerical degree and house estimates also works with $`\kappa=10^{-9}`$ and $`H_0=\kappa/8`$, since $`Dh\ge\ln r\ge(\ln2)/(4D)`$ then already forces $`D>7000`$.

## Transfer to all marks and strides together

Use the marked-factor estimate from the earlier proof. On density-one primes a mark of order above $`n^2`$ with $`K_2(x)\le p^{1/4}`$ admits a marked nontorsion unit $`\alpha`$ of degree $`d\lt n`$ with $`nI(H)\le\ln(2K_2(x))`$, where

```math
 I(H)=\sum_{j\ge1}\frac{(1-e^{-2H})^j}{2j(2j-1)} .
```

This function is strictly increasing on $`H\ge0`$. One may use any $`c\le\min(1/4,I(H_0)/(2\ln2))`$, including $`10^{-4}`$ since $`(1-e^{-2H_0})/(4\ln2)>0.000108`$. Then $`I(H)\le c\ln2+O(1/n)\lt I(H_0)`$ at all sufficiently large eligible primes. [Marked factor and collision-entropy estimate](when-the-traces-of-a-high-order-multiplier-force-square-root-binary-growth.md#the-algebraic-source-at-the-square-root-threshold)

For clarity, on a dyad $`X\lt p\le2X`$ put $`L=\ln X`$. There are at most two widths and at most $`\exp(BL/\ln L)`$ monic irreducible labels of degree below the larger width and measure at most $`e^{H_0}`$ for an absolute $`B`$. For each such nontorsion unit label, each $`k\le\lceil J(2X)\rceil`$ and each map, put $`t=R(\alpha^k)`$. Every nonzero signed binary difference $`W`$ has $`W(t)\ne0`$ by the native result. Its nonzero integer field norm satisfies

```math
  \ln|N_{\mathbb Q(\alpha)/\mathbb Q}(W(t))|
          \le d\ln n+(n-1)(d\ln2+2kH).
```

Indeed $`\ln^+|\sigma t|\le\ln2+k|\ln|\sigma\alpha||`$, and the sum of the last absolute logarithms is $`2H`$ for a unit. If the two words collide at a marked reduction, $`p`$ divides this norm. Each norm has at most its logarithm divided by $`L`$ dyadic prime divisors, each with at most $`d`$ marked roots. Average over the fair word pairs with distinct polynomials, counted with their unconditioned probabilities. Summing over labels, widths, strides and maps gives a total excess over the identical-word probability $`2^{-n}`$ of at most $`\exp(B'L/\ln L)`$ for an absolute $`B'`$. The factor from summing the norm bound over stride is $`O(J(2X)^2)`$ times a polynomial in $`L`$, which fits this estimate. Thus the number of primes admitting any excess above $`X^{-1}\exp((B'+2)L/\ln L)`$ is $`o(X/L)`$. Since $`2^{-n}\le2/p`$, this proves (1) on summing dyads. [Squarefree bounded-measure census](bounded-mahler-polynomial-count-for-the-prime-stride-proof.md) · [Original excess-collision sieve](when-the-traces-of-a-high-order-multiplier-force-square-root-binary-growth.md#which-indices-give-nearly-full-binary-growth-after-transformation)

More generally, for any fixed $`a>0`$ the same conclusion holds for order at least $`an`$ with a sufficiently small $`c_a>0`$. The inverse estimate at a slow multiplier of this order supplies a nontorsion marked factor with $`H\ll_a h`$ and $`d=O_a(n)`$ whenever the ordinary largest atom is at least $`e^{-nh}`$ for sufficiently small $`h`$. That atom is at least $`1/K_2(x)`$, so choose $`c_a`$ small enough to force $`H\le H_0`$. The same dyadic sum then applies, allowing $`A`$ to depend on $`a`$. [All-order marked-factor inverse bound](how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier)
