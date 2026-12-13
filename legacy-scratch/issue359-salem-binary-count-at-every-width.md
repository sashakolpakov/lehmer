# A degree-uniform count for binary sums at every width of a small Salem number

Let $`1\lt\beta\le 11/10`$ be a Salem number, with degree $`d`$, $`H=\ln\beta`$ and $`u=d-2=2s`$. Put $`S_n(t)=\{\sum_{i=0}^{n-1}e_i t^i:e_i\in\{0,1\}\}`$. For every $`n\ge1`$, every prime $`p`$ and every root $`x\in\mathbb F_p`$ of its minimal polynomial, with absolute implied constants,

```math
 \begin{split}
 \ln |S_n(\beta)| &= nH+u\ln n+O(d\ln(2d)),\\
 \ln |S_n(x)| &=\min\{\ln p,nH+u\ln n\}+O(d\ln(2d)).
 \end{split}                                                         \tag{1}
```

The constants are independent of the angles, the width, and the order of the reduction. The [fourth-moment steering estimate](../research/lehmer-mahler-measure/a-degree-uniform-steering-radius-for-binary-sums-at-a-small-salem-number.md) gives a larger neutral target ball with an error depending on a four-angle denominator. Here each neutral coordinate has its own final error.

## A block with three choices of the balancing residue

Choose one root $`z_j`$ from each neutral conjugate pair. Let $`\delta_j`$ be the minimum of one and its distances to all other neutral roots, including its inverse. The inverse has the same nearest-neighbor distance. Use the real Euclidean structure on $`\mathbb C^s`$. Signs will be assigned at all positions. In Horner order a block with local polynomial $`F`$ of width $`W`$ sends the real state to $`\beta^W y+F(\beta)`$ and the neutral vector to $`z^W Z+F(z)`$, coordinatewise.

Put $`\rho=\beta^3`$. Choose the least nonnegative multiple $`M`$ of three with

```math
 A=\beta^M\ge \frac{\beta+\beta^2}{1-(\rho-1)\beta^2},\qquad R=A\beta^2 .
                                                                            \tag{2}
```

We have $`R\lt7`$ and $`M\ll1/H`$. The denominator is positive and $`(\rho-1)\beta^2(1+\beta^4)\lt1`$ throughout the range, by monotonicity and substitution of $`1.1`$. The factor $`\rho`$ lost in rounding up in (2) therefore gives $`(\rho-1)R\le1+\beta`$. Also $`A\ge(\rho-1)R+\beta+\beta^2`$.

Fix a nonempty set of active conjugate pairs with $`\delta_j\ge\delta`$, and an integer $`b\ge1000d(M+\delta^{-1})`$. A block has $`W=3b+M`$ sites. For a chosen residue $`j\in\{0,1,2\}`$, each group $`0\le i\lt b`$ uses two freely assigned signs at $`3i+\ell`$ with $`0\le\ell\le2,\ \ell\ne j`$, and one balancing sign at $`3i+j+M`$. The following two steps fill every position and keep $`|y|\le R`$ at block ends.

* First process $`M/3`$ triples using, in each, the two signs of residues other than $`j`$. Choosing them equal updates the real state to $`\rho y\pm B_j`$, where $`1+\beta\le B_j=\sum_{\ell\ne j}\beta^\ell\le\beta+\beta^2\le R`$. Since $`(\rho-1)R\le B_j`$, one choice stays in the interval. The subsequent $`b`$ groups shift this preliminary polynomial by exactly $`3b`$, so its sites lie among the top $`M`$ positions of the actual block.
* Process the $`b`$ groups in descending order. Form $`v=\rho y+\sum_{\ell\ne j}e_\ell\beta^\ell`$ with the two freely chosen signs. When $`3i+j\lt M`$, fill the additional low position $`3i+j`$ with a sign so $`|v\pm\beta^j|\le\max(|v|,\beta^j)`$. In either case the preliminary magnitude is at most $`R+A\beta^j`$ by (2). The high sign of magnitude $`A\beta^j\le R`$ keeps the final state in the interval.

The high signs occupy all sites of residue $`j`$ starting at $`j+M`$. Together with the extra low signs and upper guard this exhausts the block without overlap. Between complete blocks, a single sign can keep the same real interval because $`(\beta-1)R\le1`$.


For a unit vector $`w`$ in the active coordinates let $`f_h=\langle w,z^h\rangle`$ on those coordinates. Its exponential expansion over the active roots and their inverses has coefficient square sum $`1/2`$ and absolute coefficient sum at most $`\sqrt d`$. The ratio of any distinct frequencies has distance at least $`\delta`$ from one. Geometric summation of the cross terms gives

```math
 \frac1{3b}\sum_{h=0}^{3b-1}|f_h|^2\ge\frac12-\frac{2d}{3b\delta}
 \ge .49,\qquad
 \frac1{3b}\sum_{h=0}^{3b-1}|f_h|\ge\frac{.49}{\sqrt d}.              \tag{3}
```

For each candidate residue choose both free low signs in every group to minimize their final projection onto $`w`$. Bound every balancing sign by its absolute contribution. Averaged over the three choices of high residue, the free signs contribute $`-(2/3)\sum_{0\le h\lt3b}|f_h|`$. The higher signs contribute at most $`(1/3)\sum_{M\le h\lt 3b+M}|f_h|`$, and the extra low and guard sites together contribute at most $`M\sqrt d`$. Shifting the sum by $`M`$ increases it by at most $`M\sqrt d`$. By (3) some choice gives the active displacement $`U=F(z)`$ with

```math
 \langle w,U\rangle\le-g,\qquad g=b/(4\sqrt d),\qquad
 \|U\|\le K=4b\sqrt d .                                                \tag{4}
```

This holds from every real starting state in the interval. Select $`w=z^W Z/\|Z\|`$ when the active residual $`Z`$ at the start of a block is nonzero, and any unit direction otherwise. Squaring the new norm gives a decrease by at least $`g/2`$ whenever $`\|Z\|\ge T=K^2/g=64 b d^{3/2}`$. Below $`T`$ the increase is at most $`K`$. Thus the ball of radius $`T+K`$ is invariant at block ends.

## Successively ending the control of individual coordinates

Take targets $`|\theta|\le R\beta^n`$ and $`|\eta_j|\le n/(1000d)`$. Initialize at $`y=-\beta^{-n}\theta`$ and $`Z_j=-z_j^{-n}\eta_j`$. At a stage with $`N`$ remaining sites put $`N'=\lfloor N/2\rfloor`$. Use the next $`N-N'`$ sites and retain at this stage exactly the pairs satisfying

```math
       N\ge 10^{13}d^3(M+\delta_j^{-1}).                              \tag{5}
```

These sets decrease. At the start of each stage their Euclidean residual norm is at most $`N/(1000\sqrt d)`$, initially by the target radii. To see the induction, if the set is nonempty choose $`b=\lfloor N/(10^9d^2)\rfloor`$ and let $`\delta`$ be its smallest gap. The block size hypothesis holds by (5). Fill the remainder of length below $`W`$ first with individual signs balancing the real state. This adds at most $`K`$ to the active norm. There are at least $`N/(9b)`$ complete blocks since $`W\le4b`$ and $`N/b\ge10^9d^2`$. Unless the invariant ball is reached, the total decrease is at least $`N/(72\sqrt d)`$, larger than the available initial norm plus $`K`$. At the stage end the active norm is at most $`68 b d^{3/2}\le N'/(1000\sqrt d)`$. Restrict to the next active coordinates to continue. Once none remain active, fill the remaining sites by ordinary real balancing.

When a pair first fails (5), its residual magnitude is at most $`N/(1000\sqrt d)`$ by the preceding stage, also valid initially from the target. Later digits rotate that coordinate without mixing it with any other coordinate, and each remaining sign increases its magnitude by at most one. Its final error therefore satisfies

```math
       |Z_{j,\mathrm{final}}|\le E_j=2\cdot10^{13}d^3(M+\delta_j^{-1}). \tag{6}
```

The final real error is at most $`R`$. These are the errors in the target coordinates since the initial residual evolves by exactly $`n`$ Horner steps. All positions carry one sign, so signed endpoints are an affine image of binary endpoints by multiplication by two and a single fixed translation. Comparing the product volume of the target interval and discs with its cover by the error interval and discs gives

```math
       |S_n(\beta)|\ge\beta^n\prod_{j=1}^s
                      \left(\frac{n}{1000d E_j}\right)^2.              \tag{7}
```

## The product of the errors and reduction modulo a prime

Each unit-circle root has a nearest unit-circle neighbor adjacent to it around the circle. Keep the adjacent edges of length below one. They split into at most three matchings, and a chosen nearest edge is counted at most twice by its endpoints. For any such matching $`\mathcal M`$ take the Vandermonde matrix of all $`d`$ conjugates. For each edge $`a,b`$ subtract the column at $`b`$ from the column at $`a`$. This makes a column of norm at most $`d^{3/2}|a-b|`$. Every other column at $`z`$ has norm at most $`\sqrt d\max(1,|z|)^{d-1}`$. The absolute determinant is at least one by the nonzero integer discriminant. Hadamard's inequality gives

```math
 \sum_{\{a,b\}\in\mathcal M}\ln\frac1{|a-b|}
    \le (d/2+|\mathcal M|)\ln d+(d-1)H .
```

Consequently $`\sum_j\ln(1/\delta_j)\ll d\ln(2d)+dH`$. Dobrowolski's lower bound for nontorsion algebraic integers gives $`\ln(2/H)\ll\ln(2d)`$ with an absolute constant. Since $`M+\delta_j^{-1}\le(1+M)/\delta_j`$, (6) now gives $`\sum_j\ln E_j=O(d\ln(2d))`$. Equation (7) proves the native lower bound. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401).

Finally any nonzero difference of binary endpoints has contracting absolute value at most $`2/H`$ and neutral absolute values at most $`n`$. If it vanishes at a reducing root $`x`$, its nonzero integral norm is divisible by $`p`$. The expanding values in one residue fiber are thus separated by at least $`pH/(2n^u)`$ in an interval of length at most $`\beta^n/H`$. The maximum fiber size is at most $`1+2\beta^n n^u/(pH^2)`$. Using one in place of $`p`$ gives the native upper bound $`1+2\beta^n n^u/H^2`$. These two inequalities, the trivial finite upper bound $`p`$, (7), and $`\ln(2/H)\ll\ln(2d)`$ give (1).
