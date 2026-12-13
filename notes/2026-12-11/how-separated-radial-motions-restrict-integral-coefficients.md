# How separated radial motions restrict integral coefficients

Fix $`M\ge1`$. Write the nonzero roots of a degree-$`d`$ integer polynomial as $`e^{u_j+i\theta_j}`$, and suppose its Mahler measure is at most $`M`$. Work first with positive leading coefficient $`a`$ and nonzero constant coefficient. Put $`v=1/d`$, $`W=\max_j|u_j|`$ and let $`P_0(z)=\prod_j(z-e^{i\theta_j})`$ be the monic polynomial of the projected roots. For $`0\lt t\le1`$ let $`B(t)`$ be the maximum, over circular intervals of angular length $`t`$, of the number of indices in the interval for which $`|u_j|\ge t`$. Let $`B_0`$ be the largest number of all arguments in an interval of length $`v`$. All counts include multiplicity. With normalized circle norms and an absolute $`C`$ one has

```math
  \ln\|P\|_2\le \ln\|P_0\|_2+O_M(1)
                +C B_0+C\int_v^1 B(t)\,\frac{dt}{t}.                   \tag{1}
```

The bound measures the largest local concentrations of radial displacements at each scale. Integrality turns it into a bound on the number of possible polynomials. In particular, fix $`m,B,A`$ and $`0\le b\lt\pi/(2m)`$. Consider polynomials whose arguments form $`m`$ lists of sizes $`n_1,\ldots,n_m`$. Each list can be matched to a rotated regular $`n_j`$-gon with angular error at most $`b/n_j`$. Suppose $`B(t)\le B`$ for every $`1/d\le t\le1`$ and $`W\le A\ln(2d)/d`$. Their number, through degree $`d`$, is at most

```math
                   \exp\big(O_{M,m,b,B,A}((\ln(2d))^{1+C B})\big).     \tag{2}
```

This applies to perturbed versions of the two angular lists in the [real reciprocal construction with many separated exterior profiles](counting-polynomials-of-small-log-mahler-measure.md#how-many-angular-profiles-the-filter-must-distinguish), including perturbations of all the unit roots that preserve the angular and radial bounds. The lists can have different sizes and independent rotations. With $`W=d^{-1+o(1)}`$ and the other parameters fixed, the logarithm of the count is $`d^{o(1)}`$.

## Comparing each displaced root on an outer circle

Write $`w_j=|u_j|`$. For the two moduli $`e^{u_j}`$ and $`1`$, compare the factors on $`z=e^{v+i\theta}`$. Write $`x\in[-\pi,\pi]`$ for the angular difference from $`\theta_j`$. Squaring the moduli gives the exact quotient

```math
     \frac{|e^{v+i\theta}-e^{u_j+i\theta_j}|^2}
          {|e^{v+i\theta}-e^{i\theta_j}|^2}
       = e^{u_j}\frac{\cosh(v-u_j)-\cos x}{\cosh(v)-\cos x}.
```

The numerator in the fraction is at most $`\cosh(v+w_j)-\cos x`$. Integrating the logarithmic derivative, the log modulus of the quotient of the factors is at most

```math
         \frac{u_j}{2}+\frac12\int_0^{w_j}
             \frac{\sinh(v+t)}{\cosh(v+t)-\cos x}\,dt .               \tag{3}
```

If a factor vanishes, the upper bound follows directly. For $`0\le t\le1`$ the integrand is at most $`C(v+t)/((v+t)^2+x^2)`$. For $`t\ge1`$ it is bounded absolutely, since $`\sinh y/(\cosh y-1)=\coth(y/2)`$. Write $`H=\ln M`$. The total positive radial displacement is at most $`H-\ln a`$. The sum of all $`u_j`$ is $`\ln|P(0)|-\ln a`$, with $`|P(0)|\ge1`$. Thus $`\sum_j w_j\le2H`$ and the full contribution from $`t\ge1`$ is $`O_M(1)`$.

To sum (3) at $`v\le t\le1`$, keep only the roots with $`w_j\ge t`$. Group each side of $`\theta`$ in successive arcs of length $`t`$. Each arc contains at most $`B(t)`$ active roots. The kernel on the arc at distance between $`kt`$ and $`(k+1)t`$ is at most $`C/[t(1+k^2)]`$. Its sum over roots and arcs is at most $`CB(t)/t`$. At $`0\le t\le v`$ use arcs of length $`v`$ and the bound $`CB_0/v`$. Summing and integrating yields the claimed right side of (1) as an upper bound for $`\ln |P(e^{v+i\theta})/P_0(e^{v+i\theta})|+\ln\|P_0\|_2`$, up to the constant $`O_M(1)`$.

For a degree-$`d`$ polynomial $`Q`$, Parseval gives $`\|Q\|_2\le\|Q(e^v\,\cdot)\|_2\le e^{dv}\|Q\|_2=e\|Q\|_2`$. Applying the pointwise quotient bound and these two inequalities proves (1).

## The projected polynomial on a perturbed regular polygon

Take one projected list of size $`n`$, with points $`z_1,\ldots,z_n`$, and put $`G(z)=\prod_{j=1}^n(z-z_j)`$. The polynomial $`Q(z)=G(z)-z^n`$ has degree less than $`n`$. Its values at the $`n`$ points have modulus one. The finite Kadets theorem of Marzo and Seip, applied with $`p=2m`$, gives $`\|Q\|_{2m}\le C_{m,b}`$. Indeed their permitted displacement is $`2\pi\delta/n`$ for $`\delta\lt1/(2\max(p,p/(p-1)))`$, giving precisely $`b\lt\pi/(2m)`$. Rotation of all the points preserves the estimate. Thus $`\|G\|_{2m}\le1+C_{m,b}`$. Hölder applied to the product of the $`m`$ polynomial factors gives $`\|P_0\|_2\le(1+C_{m,b})^m`$. The separation of distinct angles in each list is at least $`(2\pi-2b)/n`$, so $`B_0=O_m(1)`$. [Marzo and Seip, Theorem 1.1](https://www.mscand.dk/article/download/15100/13095#page=1)

With the stated bounds on $`B(t)`$, (1) now gives

```math
                    \|P\|_2^2\le C_{M,m,b}(1+dW)^{C B}.                 \tag{4}
```

Absorb the case $`W\lt v`$ in the constant. If the right side of (4) is $`J`$, the integer coefficients $`c_j`$ of $`P`$ satisfy $`\sum_j|c_j|\le\sum_j c_j^2\le J`$. Every such coefficient vector is a sum of at most $`\lfloor J\rfloor`$ signed coordinate vectors. Including a zero choice gives at most $`(2d+3)^{\lfloor J\rfloor}`$ descriptions. Substituting the bound on $`W`$ proves (2) at exact degree, and summing over smaller degrees preserves the estimate. A power of $`X`$ factors out at a logarithmic cost if zero roots are also allowed and the geometric hypotheses are imposed at the remaining degree.

For the two-list example, the projected arguments consist of one regular $`N`$-gon and one list with error at most $`1/(10k)`$ from a regular $`k`$-gon. The nonzero displacements have magnitude $`3\lfloor(\ln d)/16\rfloor/d`$. The moved pairs at distinct angles are separated by at least $`c/k`$, and $`k=O(d/\ln d)`$. Consequently $`B(t)=O(1)`$ for all $`t\ge1/d`$. The count (2) applies also to integer polynomials satisfying these same geometric inequalities with arbitrary real rotations, radial displacements of either sign and no prescribed roots.

More generally, under the angular matching and $`W\le A\ln(2d)/d`$, there is an absolute $`c>0`$ such that the subclass with $`\sup_{v\le t\le1}B(t)\le c\ln d/\ln\ln d`$ has logarithmic count $`O_{M,m,b,A}(d^{1/2}\ln(2d))`$. This follows by substitution in (4), since $`\ln(1+dW)\le(1+o(1))\ln\ln d`$. Thus, in this geometric range, a family with logarithmic count comparable to $`d/\ln d`$ must contain polynomials with at least $`c\ln d/\ln\ln d`$ roots radially displaced by $`t`$ or more in a common arc of length $`t`$. The hypotheses on projected arguments and local radial counts have not been established for general irreducible integer polynomials of bounded Mahler measure.
