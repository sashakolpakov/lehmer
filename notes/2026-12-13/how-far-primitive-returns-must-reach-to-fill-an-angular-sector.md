# How far primitive returns must reach to fill an angular sector

Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d`$ and log Mahler measure $`H`$. For a primitive signed zero sum on the powers through exponent $`n-1`$, write $`R_B(Z)=\sum_{j\in B}r_jZ^j`$, $`r_j\in\{-1,1\}`$, and let $`b(B)=\max B-\min B`$ be its span. The following bound detects all conjugates in a short radial interval, even when their angles cluster. It uses radians and normalized angular integration $`d\theta/(2\pi)`$.

Suppose nonnegative weights give a density

```math
 f(\theta)=\frac1n\sum_B q_B|R_B(e^{i\theta})|^2,\qquad
 0\le f\le1,\qquad \int(1-f)\,\frac{d\theta}{2\pi}=\epsilon .
```

The primitive covariance construction supplies such weights at every retention probability $`0<z\le1`$, with $`q_B\le (z/2)^{|B|-1}`$ and $`\epsilon\le 2F_n/(nz)`$, where $`F_n`$ is the Shannon entropy of the fair signed sum in nats. Its overall measure on the primitive supports gives $`B`$ mass $`\mu(B)=q_B|B|/n`$, and has total mass $`1-\epsilon`$. [Primitive covariance and its angular density](primitive-switches-preserve-the-binary-fiber-marginals.md#a-regularized-count-in-each-angular-sector)

For an integer $`s\ge1`$ and an arc $`I`$ of angular length $`|I|`$ let $`D_s(I)`$ count the conjugates with argument in $`I`$ and $`|\ln|\beta||\le 1/(100s)`$. Let $`f_{>s}`$ keep the terms with $`b(B)>s`$. There is an absolute $`c>0`$ such that

```math
 \int_I f_{>s}(\theta)\,\frac{d\theta}{2\pi}
 \ \ge\ c\min\{|I|,D_s(I)/s\}
               -\int_I(1-f(\theta))\,\frac{d\theta}{2\pi}.                \tag{1}
```

In particular for the full circle, at every integer $`s\ge d`$,

```math
 \sum_{b(B)>s}\mu(B)
 \ \ge\ c\,\frac{D_s}{s}-\epsilon
 \ \ge\ c\,\frac d s-200cH-\epsilon .                                  \tag{2}
```

In the Salem case the first lower bound is at least $`c(d-2)/s-\epsilon`$ for every such $`s`$. No separation estimate for conjugate angles appears in these inequalities.

## Counting nearby zeros within a sublevel interval

The truncated $`g=f-f_{>s}`$ has trigonometric degree at most $`s`$, takes values in $`[0,1]`$, and extends analytically to the complex angle. Each term there is $`R_B(e^{it})R_B(e^{-it})`$. Consequently $`g(\arg\beta-i\ln|\beta|)=0`$ for every conjugate. If $`g`$ vanishes identically then the left side of (1) plus the integral of $`1-f`$ is simply the normalized arc length.

A trigonometric polynomial of degree at most $`s`$ and supremum norm at most one on the real axis satisfies $`|g(t+iy)|\le e^{s|y|}`$ for real $`t,y`$. Multiply the Laurent polynomial by the $`s`$th power of the disk variable and apply the maximum principle inside the disk; use the reversed Laurent polynomial outside. By Cauchy's estimate on a circle of radius $`1/s`$, its derivative on $`|y|\le 1/(100s)`$ has modulus at most $`s e^{1.01}`$. Every conjugate counted in $`D_s(I)`$ therefore has $`g(\arg\beta)<1/4`$.

If $`g<1/2`$ throughout the arc, then the integral of $`1-g`$ on it is at least half its normalized length. Otherwise split the sublevel set $`g<1/2`$ in the arc into its interval components. Each component containing a counted angle has some endpoint $`t_0`$ in the closed arc with $`g(t_0)=1/2`$, including a component ending at one of the arc's endpoints. For the entire circle one may cut at a point with $`g\ge1/2`$. Suppose such a component has length $`l`$ and contains $`k`$ counted conjugate angles, counted separately even if different roots have the same argument. All $`k`$ complex zeros lie within $`l+1/(100s)`$ of $`t_0`$ with the appropriate angle lifts. The same estimate holds for components adjacent to an included endpoint of the arc.

If $`l+1/(100s)\le k/(4\mathrm e s)`$, center a disk of radius $`k/s`$ at $`t_0`$. On its boundary $`|g|\le e^k`$. Dividing by the disk Blaschke factors of the $`k`$ indicated zeros and applying the maximum principle at the center gives $`|g(t_0)|\le e^k(1/(4\mathrm e))^k\le1/4`$. This contradicts the endpoint value. Thus $`l\ge(1/(4\mathrm e)-1/100)k/s`$. Summation over the components bounds below the integral of $`1-g`$ and proves (1). The full-circle version (2) uses $`\sum_\beta|\ln|\beta||=2H`$ for an algebraic unit, so at most $`200 Hs`$ conjugates miss the radial interval.

## A necessary distribution of spans

Suppose a sequence of nontorsion units has $`H\to0`$. Take full retention $`z=1`$ and for each source choose widths tending to infinity with $`F_n/n\le2H`$. These exist by the ordinary lattice entropy upper bound. At all such widths put $`\epsilon\le4H`$ in (2). For absolute constants $`c_0,c_1>0`$ and every integer $`d\le s\le c_0d/H`$,

```math
 \sum_{b(B)>s}\mu(B)\ \ge\ c_1 d/s .
```

Taking $`c_0`$ sufficiently small absorbs both error terms in (2). The trace-weighted mean span is therefore at least $`c_2 d\ln(1/H)`$. For each fixed real $`a>1`$, the trace-weighted $`a`$th moment is at least $`c_a d^a H^{1-a}`$. Integrate the tail bound (or sum it at integer thresholds); for the latter estimate just use one threshold of order $`d/H`$. The same lower bounds hold if the masses are divided by their total. More generally one may replace $`H`$ in the scale and moment conclusions by $`H+\epsilon`$ when this tends to zero. [Entropy rate at a unit](one-sided-signed-representations-that-detect-the-full-mahler-measure.md#constructing-the-integer-ensemble-from-binary-fibers)

These estimates impose a cost even if arbitrarily many long words are available. They apply to the actual covariance weights on all primitive returns. Equation (1) localizes the mass required of the long returns to each individual sector containing conjugates.

## A finite certificate at the original prime width

Take $`n=\lceil\log_2p\rceil`$ and retain multipliers whose additive power-jump graph has $`2n`$ distinct neighbors of zero and distance more than $`n^3`$ from zero to $`1/2`$. At every sufficiently large retained prime, all signed binary equalities through width $`n`$ agree with those at a nontorsion unit of some degree $`d`$ and log Mahler measure $`H`$. Thus the same Fourier densities and weighted primitive supports, including the caps at $`z=1`$, are available on this single prime. Put $`h=F_n/n`$ from the observed finite sum.

For $`h\le1/4`$ one has $`H\le2h`$. Indeed the normalized conditional first-sign variance $`C_{00}`$ is at most $`e^{-2H}`$ by the native mean-polynomial bound and the primitive first-column construction. The posterior mean squared is consequently at least $`1-e^{-2H}`$. The binary information bound and the decreasing first-bit entropy increments give $`2h\ge1-e^{-2H}`$. Taking logs yields the stated inequality. [Faithful reduction and first-column estimates](primitive-switches-preserve-the-binary-fiber-marginals.md#an-exact-path-cover-on-the-tail-cube)

If the trace-weighted mean primitive span at full retention is at most $`Ad`$, then $`|\Sigma_n|\ge\exp(c_A n)`$ for a positive $`c_A`$ depending only on $`A`$. Indeed the frame has $`\epsilon\le2h`$. For $`h`$ small apply (2) up to $`c_3d/h`$ as in the preceding section to obtain mean span at least $`c_4d\ln(1/h)`$. The bound can be tested on any valid primitive covariance decomposition; finding one with this mean bound suffices. Proving a degree-normalized upper bound on the span for all retained marks remains open.

## Sharpness from the angular zeros alone

The order $`d/s`$ and the logarithmic mean-span cost can occur simultaneously for trigonometric sums of squared ternary polynomials if one keeps only the common circle zeros and the upper bound by one. For a positive integer $`D`$ take all $`D`$th roots of unity as the common zeros. With $`u=e^{iD\theta}`$ and $`m=2^j`$ define

```math
 A_m(u)=m^{-1}\sum_{b=0}^{m-1}u^b,\qquad
 |A_m(u)|^2-|A_{2m}(u)|^2
 =\left|\frac{(1-u^m)\sum_{b=0}^{m-1}u^b}{2m}\right|^2 .
```

Sum over $`m=1,2,\ldots,2^{k-1}`$ in dyadic order. The sum telescopes to $`1-|A_{2^k}(u)|^2`$, a density in $`[0,1]`$ of deficit $`2^{-k}`$. The ternary numerator at scale $`m`$ has span $`(2m-1)D`$ and contributes integrated mass $`1/(2m)`$. Thus for $`D\le s\le D2^{k-2}`$ the mass from spans exceeding $`s`$ has order $`D/s`$, and the integrated mass times span summed over all scales has order $`Dk`$. The words with $`m>1`$ have proper zero subsums at these roots. The example isolates the gain that an improvement on (2) must extract from the arithmetic of the zeros, primitivity, or the coefficient caps. It does not establish the required uniform Mahler gap.
