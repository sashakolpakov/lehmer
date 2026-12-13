# Counting the dilations that put the power orbit in a short arc

Write $`X=\log p`$ and $`m=\lfloor X/(2\log2)\rfloor`$. At $`y\in\mathbb F_p^\times`$ with $`y\ne1`$, let $`C_N(y,a)`$ be the number of $`h\in\mathbb F_p`$, including zero, for which $`h,hy,\ldots,hy^{N-1}`$, divided by $`p`$ on the unit circle, fit inside some closed arc of length $`e^{-a}`$. The arc can depend on $`h`$. For $`N\asymp X`$ and $`C_0\log X\le a\le X`$, one has at every sufficiently large prime

```math
 \log C_N(y,a)=\left(X-\inf_P\big[N\log M(P)+(\deg P)a\big]\right)_+
                   +O\left(\frac{X}{a}\log X\right).                      \tag{1}
```

The infimum ranges over positive-degree primitive irreducible integral polynomials $`P`$ with $`P(y)=0`$ modulo $`p`$. The constant $`C_0`$ is sufficiently large, depending only on the bounds for $`N/X`$. An earlier count treated a centered arc at $`a=\sqrt X+O(1)`$ and $`N=\lceil\log_2p\rceil`$. Here the aperture varies all the way from inverse polynomial size in $`X`$ to one residue. No order or binary support hypothesis is needed for (1). [Earlier fixed-aperture count](../../solved-conjectures/research/lehmer-mahler-measure/recovering-a-common-integer-recurrence-from-one-narrow-orbit.md#counting-all-starts-in-the-same-box)

There is a sharper form at a given marked algebraic unit $`u`$ of degree $`d`$ and $`H=\log M(u)`$. Assume $`d\log X=o(X)`$ and $`NH\le(1-\eta)X`$ for fixed $`\eta>0`$. For all the indicated apertures,

```math
              \log C_N(y,a)=(X-NH-da)_++O_\eta(d\log X).                  \tag{2}
```

The same result holds for the count $`B_N(y,a)`$ requiring all phases to have distance at most $`e^{-a}`$ from zero.

## A discrete Gaussian at the tested aperture

For the centered count, use the integral values $`j`$ with weights $`e^{-j^2/(2\sigma^2)}/D_\sigma`$, where $`D_\sigma`$ denotes their unnormalized sum. Its characteristic function $`G_\sigma(t)`$ in turns is nonnegative, and satisfies $`G_\sigma(t)\ge e^{-2\pi^2\sigma^2\|t\|^2}`$. Both follow from the Poisson sum: pair opposite shifts in the numerator and use $`\cosh\ge1`$. At $`n\asymp X`$ consecutive sites and aperture $`e^{-v}`$ put $`\sigma=e^v/\sqrt n`$. The product of these characteristic functions is at least $`e^{-2\pi^2}`$ on the centered event. Its full-field average is the modular return probability of the independent Gaussian digits.

Let $`P`$ be a marked candidate of degree $`d\le n`$ and bounded $`H=\log M(P)`$. With $`u`$ its root, the corresponding native return is at most

```math
             D_{\sigma e^{-H}}^{\,n-d}/D_\sigma^n
                   \le \exp[-nH-dv+O(d\log X)] .                        \tag{3}
```

For the first bound, the integral relations are the polynomials $`P Q`$ with integral $`Q`$ of degree below $`n-d`$, including zero, by primitivity and Gauss's lemma. Reflect the roots of $`P`$ inside the unit circle to their inverse conjugates, with the factors scaled to keep their magnitude on the circle. The resulting polynomial has constant coefficient of magnitude $`M(P)`$ and preserves the Euclidean coefficient norm of every product by Parseval. Keep only the first $`n-d`$ coefficients in that norm. Their dependence on the coefficients of $`Q`$ is triangular with diagonal of magnitude $`M(P)`$. Summing the Gaussian from the last coefficient of $`Q`$ backwards costs at most $`D_{\sigma e^{-H}}`$ for each, since an integer Gaussian sum is largest at zero shift. Conjugate pairing permits real coefficients in the reflected polynomial. The argument also applies to nonmonic $`P`$. For $`v\ge2\log X`$ the theta errors in $`D_s=\sqrt{2\pi}s(1+O(e^{-c s^2}))`$ contribute $`O(1)`$ uniformly in the given range. [Rank-sensitive native Gaussian comparison](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

Take $`T=\lceil 5\sigma\sqrt X\rceil`$. The probability that any digit is larger than $`T`$ in absolute value is at most $`O(ne^{-25X/4})`$ by the Gaussian tail bound. On the remaining event the absolute resultant of a nonzero native word and $`P`$ is at most $`(nT)^d e^{(n-1)H}`$. A modular zero forces divisibility by $`p`$. Consequently, with a sufficiently large fixed $`c_1`$, if

```math
                     nH+dv\le X-c_1d\log X,                              \tag{4}
```

the modular return exceeds the bound in (3) by at most the tail probability. This gives $`\log B_n(y,v)\le X-nH-dv+O(d\log X)`$ in (4).

For the lower bound put $`E_n=\sum_{i<n}\mathbb Z u^i`$. Its evaluation onto $`\mathbb F_p`$ is well-defined even for nonmonic $`P`$, because every integral relation is divisible by $`P`$. Divide its real and complex embedding coordinates by $`\max(1,|\sigma' u|)^{n-1}`$. Its covolume becomes $`2^{-r_2}\sqrt{|\mathop{\mathrm{disc}} P|}e^{-(n-1)H}`$, where $`r_2`$ is the number of complex pairs. Indeed the index from the power-basis lattice at width $`d`$ is the absolute leading coefficient of $`P`$ to the power $`n-d`$. The Euclidean dual of the scaled index-$`p`$ evaluation kernel therefore has covolume at most $`2^{r_2}e^{(n-1)H}/p`$. Average translates of a cube of coordinate half-width $`e^{-v}/(8d)`$ and subtract a point in a successful translate. The resulting differences have pairings of magnitude at most $`e^{-v}/2`$ with every scaled power, whose coordinates have magnitude at most one. Their frequency classes are distinct, since equality would make the difference of all those pairings integral of magnitude less than one, and the scaled powers span. Their number is at least the cube volume divided by the covolume. Together with the zero frequency this yields

```math
        \log B_n(y,v)\ge(X-nH-dv)_+-O(d\log(2d)).
```

In fact these starts already fit in an arc of length $`e^{-v}`$. Conversely, successive differences from any affine arc give centered phases of magnitude at most $`e^{-v}`$ at $`n-1`$ sites after the bijection $`h\mapsto(y-1)h`$. These comparisons pass both inequalities to $`C_n`$. [Normalized covolume for a nonmonic recurrence](how-a-short-circular-interval-forces-an-integral-unit-recurrence.md#the-same-cutoff-at-widths-m-and-2m)

## Passing the saturation threshold

For (2) in the upper bound use $`n=N-1`$ for affine arcs, or $`n=N`$ for centered arcs. In (4) use the smaller of $`a`$ and $`(X-nH)/d-c_1\log X`$. Both are at least $`2\log X`$ by the fixed slack and $`d\log X=o(X)`$. Enlarging the aperture increases the count. Above the cutoff the upper logarithm is $`O(d\log X)`$, and below it the displayed bound gives the claimed exponent.

For (1) the lower bound just proved applies to every candidate of cost below $`X`$, where $`d\le X/a\lt N`$ and $`H=O(1)`$. If there are no nonzero starts this already suffices. Otherwise the integer Hankel construction from the successive differences in a successful arc, using degree ceiling $`D=\lceil2X/a\rceil`$, gives a recurrence $`Q`$ of degree $`r\le D`$ and an integer $`k=N-O(D)`$ with

```math
               r a\le X-k\log M(Q)+O(r\log(2r)).
```

Indeed the differences are bounded by $`p e^{-a}`$, and every $`(D+1)`$-minor is divisible by $`p^D`$ and strictly smaller in absolute value by Hadamard when $`C_0`$ is large. The two shifted recurrence windows give the displayed inequality. Its marked irreducible factor shows that the infimum is at most $`X+O(D\log X)`$. A minimizing candidate exists by bounded-degree and bounded-measure finiteness, and itself has $`d=O(D)`$ and $`H=O(1)`$. [Hankel recurrence and shifted determinant](how-a-short-circular-interval-forces-an-integral-unit-recurrence.md#an-annihilating-polynomial-without-a-coefficient-bound)

Put $`\epsilon=c_2\log X/a`$. Take $`n=\lfloor(1-\epsilon)(N-1)\rfloor`$ and $`v=(1-\epsilon)a`$. Choose $`c_2`$ large enough compared with the previous absolute constants and then $`C_0`$ large enough that $`\epsilon\le1/2`$. When the minimizing cost is at least $`X/2`$, this relaxation saves at least a sufficiently large constant times $`D\log X`$ and brings it into (4). Cost below $`X/2`$ already satisfies (4), enlarging $`C_0`$ if needed. The loss in the exponent from the relaxation is $`O(D\log X)`$. The original affine event is bounded by the relaxed centered event at $`n,v`$ after taking successive differences. This proves (1).

## Doubling the width and squaring the multiplier

Suppose $`A=\log(p/L_m(y))\ge(\log X)^5`$, where $`L_m`$ is the shortest circular interval size for a nonzero dilation, and $`\mathop{\mathrm{ord}}_p(y)>50(X/A)^2`$. On a sequence where the ordinary binary support has $`\log|A_m(y)|=o(m)`$, the short-arc construction gives a marked unit $`u`$ with $`H\to0`$, $`d=O(X/A)`$, $`dA=X-mH+o(mH)`$, and $`\log|A_m(y)|=(1+o(1))mH`$. In particular $`d\log X=o(mH)`$ uniformly. [Degree and rate from the observed shorter arc](reading-the-slow-subset-sum-rate-from-two-circular-intervals.md#recovering-the-leading-rate)

At any fixed $`0<\theta<1`$, (2) gives the following two statements with the observable aperture $`a=\theta A`$:

```math
       C_m(y,a)=p^{1-\theta+o(1)},\qquad
       \frac{C_{2m}(y,a)}{C_m(y,a)}
                       =\exp[-mH+O(d\log X)]=|A_m(y)|^{-1+o(1)}.        \tag{5}
```

Thus, even when the ordinary growth is subexponential, the loss of dilations on doubling the width measures that growth at its own scale.

There is also a count at the aperture selected by the longest observed word. Put $`a_*=\log(p/L_{2m}(y))`$ and fix $`1\le t\le3`$. The same two-width estimates give $`d a_*=X-2mH+o(mH)`$ and $`a_*\sim A`$. Uniformly in this range, (2) gives
```math
         \frac{\log C_{\lfloor tm\rfloor}(y,a_*)}{\log|A_m(y)|}
                              =(2-t)_++o(1).
```
In particular the number of shorter dilations fitting into the optimal arc for twice as many sites is $`|A_m(y)|^{1+o(1)}`$. For any fixed $`t>2`$ in this range even a single nonzero dilation is impossible eventually. If one survived, the Hankel bound at that aperture would give a marked factor of degree $`O(X/a_*)=O(d)`$ with bounded log measure. It must equal the marked $`P`$ for $`u`$: the resultant of two distinct such factors is nonzero and divisible by $`p`$, whereas the discriminant bound on their squarefree product gives log absolute resultant $`O(d\log(2d))=o(X)`$. The determinant inequality would imply $`d a_*+\lfloor tm\rfloor H\le X+O(d\log X)`$, contradicting $`d a_*=X-2mH+o(mH)`$. At exactly $`2m`$ a nonzero dilation exists by definition.

For a positive integer $`j`$ put $`e_j=[\mathbb Q(u):\mathbb Q(u^j)]`$. The power has degree $`d/e_j`$ and log measure $`jH/e_j`$. At $`a=A/2`$, for $`j=2`$,

```math
 C_m(y^2,a)=p^{1-1/(2e_2)+o(1)},\qquad
 \#\{h:h\text{ passes the even and odd lanes separately}\}
                         =p^{1/2+o(1)}.                                 \tag{6}
```

Passing the two lanes means that both $`h`$ and $`yh`$ qualify for the length-$`m`$ arc test at multiplier $`y^2`$, possibly with different arcs. The count is at least the centered count over $`2m`$ powers at aperture $`e^{-a}/2`$. Taking consecutive differences inside each lane and multiplying by $`y^2-1`$ bounds it above by the centered count over the first $`2m-2`$ powers. This scalar is nonzero by the order assumption. Formula (2) gives both sides with logarithm $`X-2mH-da+O(d\log X)`$. The even lane alone has logarithm $`X-(2mH+da)/e_2+O(d\log X/e_2)`$. If $`e_2=1`$, adding the odd lane costs at most $`O(d\log X)`$ in the logarithm of the count. If $`e_2=2`$, it costs $`(1/4+o(1))\log p`$. Thus even a vanishing ordinary rate leaves two different powers of $`p`$ visible in the Fourier modes after squaring.

More generally use the difference of two aperture counts at the same width,

```math
             V(z)=\log C_m(z,A/4)-\log C_m(z,A/2).
```

Whenever $`y^j\ne1`$ and $`m jH/e_j\le X/3`$, both counts for $`y^j`$ remain above saturation, since $`dA=X-mH+o(mH)`$. Then (2) gives

```math
             \frac{V(y)}{V(y^j)}
                  =e_j\left(1+O\left(\frac{\log X}{A}\right)\right).     \tag{7}
```

All constants are uniform in eligible $`j`$, since the degree and log measure of $`u^j`$ obey the hypotheses of (2) with the same slack. For dyadic $`j`$ the relative degree $`e_j`$ is a power of two by the successive squaring tower. Rounding (7) to the nearest power of two on the logarithmic scale recovers $`e_j`$ exactly, even if it grows. In particular all dyadic $`j`$ with $`jH=o(1)`$ and nontrivial marks are in this range. The profile does not exclude a sequence of slow high-order marks.

In fact all **integer** powers in a growing range have exactly recoverable relative degree. Write $`R=\log(L_{2m}/L_m)/A`$, so $`H\sim2(\log2)R`$. For every $`1\le j\le\lfloor1/(8R)\rfloor`$ we have $`jH<1/4`$ eventually. Dobrowolski gives $`1/H\ll(\log(3d))^3`$. Hence $`e_j\le j=O((\log X)^3)`$ and the absolute error in (7) is $`O((\log X)^4/A)=o(1)`$. Ordinary nearest-integer rounding recovers each $`e_j`$ exactly from the same two aperture counts. These marks are distinct and have order at least $`\mathop{\mathrm{ord}}_p(y)/j\gg d^2/(\log(3d))^3`$, because $`d\sim X/A`$ and the starting order exceeds $`50(X/A)^2`$.

This also bounds how isolated a slow multiplier can be within its own power orbit. Uniformly for any $`1\le j\le J`$ with $`J R\to0`$,

```math
          \log|A_m(y^j)|=(1+o(1))\frac{j}{e_j}\log|A_m(y)|.
```

Indeed $`H(u^j)=jH/e_j=o(1)`$, its binary partitions transfer by the absolute norm estimate, and the finite maximum-atom bound is $`H(u^j)-O(H(u^j)^2)`$ per site. The embedding upper bound costs $`O((d/e_j)\log X)=o(mjH/e_j)`$ uniformly. For any fixed small $`\delta>0`$, the same upper bound alone gives at least $`c\delta/R`$ distinct high-order powers at this prime with $`\log|A_m(y^j)|\le\delta m`$, taking $`1\le j\le c\delta/R`$ for a sufficiently small absolute $`c`$.
