# The volume of periodic rows of binary powers at a Salem number

Fix a Salem number $\lambda$ of degree $d$, an integer stride $b\ge1$, and an integer $k\ge1$ with $\beta^k<\sqrt2$, where $\beta=\lambda^b$. Take a mask $J$ in $`\{0,\ldots,b-1\}`$ containing zero. Repetitions are allowed and specify independent copies of a row. Write $r=|J|$, $u=d-2$, and
```math
 A_m=\left\{\sum_{t=0}^{m-1}\epsilon_t\beta^t:\epsilon_t\in\{0,1\}\right\},
 \qquad Y_J(m)=\left|\sum_{j\in J}\lambda^j A_m\right|.
```
Each count is of distinct values. Put $O_b=\mathbb Z[\beta]$, $L_J=\sum_{j\in J}\lambda^j O_b$, $h_J=[L_J:O_b]$, and $S_\pm=\sum_{j\in J}\lambda^{\pm j}$. Distinct conjugates of a Salem number have distinct positive integer powers. Otherwise an automorphism sending one colliding conjugate to $\lambda$ would send another to a distinct conjugate of the same modulus. Thus $O_b$ and $L_J$ are full lattices in the same field. In real coordinates at the two real places and real and imaginary parts at each complex pair, put $`\Delta_b=\mathop{\mathrm{covol}}(O_b)=2^{-u/2}\sqrt{|\mathop{\mathrm{disc}}(\min_\beta)|}`$.

Let $I=[0,\beta/(\beta-1)]$. In the $u$ neutral real dimensions define the convex body $Z$ by the support function $h_Z(w)=\frac12\mathbb E|\langle w,U\rangle|$ for a vector of independent uniform circular phases $U$ and the real scalar product. The outer lattice count has leading term
```math
 D_J(m)=\frac{h_J}{\Delta_b}\,\beta^{m-1}m^u\,|I|^2 S_+S_-\,r^u\mathop{\mathrm{vol}}(Z).
```
For $k\ge2$ put $\delta=1/k$. For $k=1$ we can take $\delta=1-\eta_\beta$ with a fixed $0<\eta_\beta<1$ specified by an inner box below. Then
```math
 (1-\delta/r)^u\ \le\ \liminf_{m\to\infty}Y_J(m)/D_J(m)
 \ \le\ \limsup_{m\to\infty}Y_J(m)/D_J(m)\ \le\ 1.                 \tag{1}
```
In particular the loss $1/(kr)$ suffices in each neutral dimension for every admissible $k$. All limits take the width to infinity at the fixed source and stride.

## Filling the periodic mask

Multiply every word by the same unit $\beta^{-L}$, with $L=\lfloor m/2\rfloor$, $R=m-1-L$. The centered row exponents run from $-L$ to $R$. Normalize the two real coordinates by $\beta^R,\beta^L$, respectively, and each neutral coordinate by $m$. The limiting outer hull is $S_+I\times S_-I\times r Z$. Indeed, one row has limiting hull $I^2\times Z$, and multiplication by $\lambda^j$ scales the two intervals by $\lambda^{\pm j}$ and rotates the neutral coordinates separately, preserving $Z$. The one-row limit follows by assigning the two ends of the time interval to the real coordinates and averaging the neutral support function over the phase torus. For Salem numbers the neutral phases are multiplicatively independent modulo torsion: in any such relation send the phase from one chosen conjugate pair to $\lambda$ by a field embedding of the splitting field and take absolute values. Its exponent must vanish. [One-row limiting body and inner coverage](../../research/lehmer-mahler-measure/how-many-order-points-inside-the-salem-binary-zonotope-are-represented.md)

In fact every point of $L_J$ whose normalized coordinates lie in a fixed compact subset of
```math
     \mathop{\mathrm{int}}(S_+I)\times\mathop{\mathrm{int}}(S_-I)
                           \times\mathop{\mathrm{int}}((r-\delta)Z)           \tag{2}
```
is represented for all sufficiently large $m$. Reserve one entire row of offset zero. For $k\ge2$, the one-row theorem represents all $O_b$ points on compact subsets of $`\mathop{\mathrm{int}}(I)^2\times\mathop{\mathrm{int}}((1-\delta)Z)`$. The next paragraph supplies this input also for $k=1$.

For $\beta<\sqrt2$, the single-window covering theorem gives constants $C,v,c>0$ such that the row on $[-h,h]$ represents every order point whose two real coordinates are within $v\beta^h$ of $C\beta^h$ and whose neutral norm is at most $ch$, for all sufficiently large $h$. Choose $\eta_\beta>0$ small enough that $\eta_\beta Z$ lies in the ball of radius $c/4$ and $\eta_\beta<1$. To cover arbitrary compact real interiors, put $h=\min(L,R)-J_0$ and leave the two outer wings of lengths $J_0$ or $J_0+1$ free. A wing read in its growing real coordinate, divided by $\beta^{h+1}$, is an ordinary binary word of that length $j$. Subtract the desired central value $C\beta^h$ first. If the normalized target real coordinate stays in a fixed compact subinterval of $`\mathop{\mathrm{int}}(I)`$, the resulting wing target in these units stays a distance at least $\epsilon\beta^j$ from both ends of $[0,\sum_{i<j}\beta^i]$, for some $\epsilon>0$ and all large $J_0$. The finite real mesh estimate, derived from Feng's gap theorem, approximates all such targets to the fixed accuracy $v/(4\beta)$ once $J_0$ is sufficiently large. Fix $J_0$ and choose the two wings independently. Each wing contributes $o(\beta^h)$ to the opposite coordinate and $O_\beta(J_0)$ to the neutral norm at fixed $d$. The remaining point lies in the central box since $m/h\to2$. This proves the one-row claim with $1-\delta=\eta_\beta$. [Finite real mesh and single-window box (5)](../../research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md)

For the other $r-1$ rows first set aside finitely many labeled positions $E$ whose subset sums cover $L_J/O_b$. The classes of $\lambda^j\beta^t$ with $j\in J$ and $0\le t<d$ generate this finite additive quotient. Offset zero contributes only the zero class. Multiplication by $\beta$ permutes the quotient because $\beta$ is a unit of $O_b$ stabilizing $L_J$. Each required generator therefore occurs at arbitrarily many distinct positive positions. Reserving copies up to its additive order minus one realizes all its multiples, and hence all cosets together.

In each unreserved row, omitting its part of $E$, the normalized binary points approximate any compact subset of its full open limiting body to $o(1)$ uniformly. To verify this, take the first and last $\lfloor\sqrt m\rfloor$ positions. Since $1<\beta<2$, the infinite geometric real subsums fill $I$ by overlap of consecutive tail intervals. Their truncations approximate any prescribed real target with error $O_\beta(\beta^{-\lfloor\sqrt m\rfloor})$. These two blocks have $o(1)$ opposite-coordinate and normalized neutral contributions. The remaining middle positions, with the finite omissions, have normalized neutral zonotope tending to $Z$ by equidistribution and uniform convergence of support functions. An interior neutral target, after the end choices, belongs to that middle zonotope for all sufficiently large $m$. At an extreme point of its real digit fiber at most $u$ digits are fractional. Round those digits to bits. The unscaled neutral error is at most $u\sqrt{u/2}$, and the middle real contributions tend uniformly to zero after normalization. Apply the fixed scalings and rotations for each offset to obtain the asserted approximation.

To finish (2), assign to every labeled row of offset $j$ the fractions $\lambda^{\pm j}/S_\pm$ of the respective real targets. Assign $1/(r-\delta)$ of the neutral target to each free row and $(1-\delta)/(r-\delta)$ to the reserved row. All assigned targets stay in compact interiors of the corresponding bodies. Approximate the free rows as above. Choose bits on $E$ to put the residual in $O_b$. This correction changes each normalized coordinate by $o(1)$, so the exact residual remains in the one-row covering region. The reserved row represents it. For $r=1$ the one-row claim directly gives (2).

The rescaled fundamental cells of $L_J$ have diameter tending to zero. Therefore the full outer hull has lattice count asymptotic to $D_J(m)$, using $L+R=m-1$ and $`\mathop{\mathrm{covol}}(L_J)=\Delta_b/h_J`$. Exhaustion of (2) by compact inner products gives (1). The index $h_J$ can also be computed without embedding coordinates. In the power basis of $\mathbb Z[\lambda]$ form the integer matrix $V_J$ with columns $\lambda^{j+bt}$, $j\in J$, $0\le t<d$. Let $V_0$ use only $j=0$. Then $h_J=|\det V_0|/g$, where $g$ is the greatest common divisor of the full-size minors of $V_J$, by Smith normal form.

## Row gains and prime-field counts

Set $Y_0(m)=|A_m|$ and $G_J=h_JS_+S_-r^u$. Comparing (1) for the mask and for a single row gives
```math
  (1-\delta/r)^u
   \le \liminf_{m\to\infty}\frac{Y_J(m)}{G_JY_0(m)}
   \le \limsup_{m\to\infty}\frac{Y_J(m)}{G_JY_0(m)}
   \le (1-\delta)^{-u}.                                               \tag{3}
```
For the two-row test $A_m+\lambda^j A_m$ the factor is $`h_{\{0,j\}}(1+\lambda^j)(1+\lambda^{-j})2^{d-2}`$. For repeated offset zero the slope is exactly $1$, $h_J=1$ and $G_J=2^d$. In that case, at $k\ge2$,
```math
  2(1-1/(2k))^{u/d}
    \le \liminf_m (|A_m+A_m|/|A_m|)^{1/d}
    \le \limsup_m (|A_m+A_m|/|A_m|)^{1/d}
    \le 2(1-1/k)^{-u/d}.
```
Thus, if Salem sources with $b\ln\lambda\to0$ exist, the degree-normalized ordinary doubling tends to $2$ after taking the width limits first. This follows by choosing admissible $k\to\infty$ and is uniform in $d$ at this stage.

At any prime where $\lambda$ has a reducing root $x$, center the modular rows by multiplying by $x^{-bL}$. A nonzero native difference of two centered mask sums has absolute norm at most $C_{\lambda,b,J}\beta^{m-1}m^u$, by the two real intervals and the neutral radii. If this is smaller than $p$, the modular subset-sum partitions and all displayed counts agree exactly with the native ones. This applies at the original width $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$ to the $m=\lfloor a/b\rfloor$ complete periods, and even at $m=\lceil\log_2 p\rceil$ for fixed data here since $\beta<2$. Every such $x$ also has order at least $\lceil\log_2 p\rceil$ for sufficiently large $p$: for $1\le v<\lceil\log_2 p\rceil$ the nonzero norm of $\lambda^v-1$ is $O_\lambda(\lambda^v)<p$. Width limits at a fixed Salem source supply no uniform onset across varying sources.

## Rational slopes and the minimum over all slopes

For relatively prime positive integers $s,t$, let $Y_{s/t}(m)=|t A_m+s A_m|$. Its outer leading count is $`(s+t)^d D_{\{0\}}(m)`$. Indeed its lattice is $tO_b+sO_b=O_b$, and summing the scaled rows expands every limiting coordinate by $s+t$. Reserve the row with the smaller coefficient $v=\min(s,t)$. The other row supplies coset corrections modulo $vO_b$ by the same finite-position argument, since the two coefficients are relatively prime. Its ends and middle approximate its full limiting body. The reserved row therefore supplies compact interior coverage with neutral dilation $s+t-\delta v$. Consequently
```math
  (1-\delta v/(s+t))^u\le\liminf_m\frac{Y_{s/t}(m)}{(s+t)^d Y_0(m)}
  \le\limsup_m\frac{Y_{s/t}(m)}{(s+t)^d Y_0(m)}\le(1-\delta)^{-u}.
```
Changing one coefficient's sign translates the set, since $-A_m$ is a translate of $A_m$. Thus for any nonzero reduced rational slope, dividing the degree-normalized mixed growth by its absolute numerator plus its positive denominator gives width-limit bounds tending to one as $b\ln\lambda\to0$. The estimates hold for every fixed choice of coefficients at the width-limit stage. For an example of the separate arithmetic index in the power-row formula, at Lehmer's degree-ten Salem number and $b=2$, $`J=\{0,1\}`$, the columns $1,\lambda^2,\ldots,\lambda^{18}$ have determinant of absolute value $3$ in the ordinary power basis. Here $L_J=\mathbb Z[\lambda]$ and $h_J=3$.

Let $T_m$ be either the ordinary doubling count $|A_m+A_m|$ or the minimum of $|A_m+cA_m|$ over all nonzero scalars in a characteristic-zero field containing $\beta$. The discrete Brunn–Minkowski estimate gives $T_m\ge 2^d Y_0(m)-C_d Y_0(m)^{1-1/d}$ simultaneously for all slopes. The upper bound for slope one applies to both choices. Thus
```math
  2^d\le\liminf_m T_m/Y_0(m)
  \le\limsup_m T_m/Y_0(m)\le 2^d(1-\delta)^{-u}.                      \tag{4}
```
At reducing primes the minimum over *all* modular slopes also agrees with the native minimum once $(2m^2)^d\beta^{2m-2}<p$. A minimizing slope has a collision of two distinct endpoint pairs since slope one does. It is a ratio of two nonzero signed differences. Each further equality can be cross-multiplied to a polynomial of degree at most $2m-2$ and coefficient one-norm at most $2m^2$. The displayed bound on its nonzero norm ensures exact transfer in both directions, and also preserves the nonzero denominators. Conversely each colliding native slope arises from such a ratio and reduces with all equalities preserved. The condition holds at both prime widths above because $\beta^2<2$. [Sharp lower bound for every nonzero slope, equations (1) and (4)](the-sharp-degree-cutoff-for-bounded-two-row-growth.md#why-the-error-has-a-larger-radius-of-convergence)

The same two-sided bounds hold for the lower and upper radial limits of the quotient
```math
      \mathcal K(t)=\frac{\sum_{m\ge1}T_m t^m}{\sum_{m\ge1}Y_0(m)t^m},
                     \qquad 0\lt t<1/\beta.
```
Indeed (1) gives $Y_0(m)\asymp_\beta \beta^m m^u$, so the denominator diverges as $t\uparrow1/\beta$. For each fixed tolerance, (4) bounds all sufficiently late coefficient ratios, and the initial terms have vanishing weight in the normalized quotient. With $H_b=b\ln\lambda$ choose $k=\lceil(\ln2)/(2H_b)\rceil-1$ for sufficiently small $H_b$. For both definitions of $T_m$ this yields
```math
  2^d\le\liminf_{t\uparrow 1/\beta}\mathcal K(t)
  \le\limsup_{t\uparrow1/\beta}\mathcal K(t)
  \le 2^d\exp\!\left[(2/\ln2+O(H_b))(d-2)H_b\right].
```
The error constant is absolute. The same refinement of the upper bound applies to (4).
