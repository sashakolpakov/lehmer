# The volume of the folded binary support at a Salem number

Let $\beta$ be a fixed Salem number of degree $2s+2$ and let $\iota\beta=\beta^{-1}$. Center the $n=2m+1$ ordinary binary sites at zero. Write $`S=\{\sum_{j=-m}^m b_j\beta^j:b_j\in\{0,1\}\}`$, $K_n=|S|$, and $B_m=(1+\iota)S$. Suppose an integer $k\ge2$ satisfies $\beta^k<\sqrt2$, and put $u=1-1/k$. There is an explicit positive constant $R_\beta$ such that

```math
 u^{2s}R_\beta\ \le\ \liminf_{m\to\infty}\frac{|B_m|^2}{K_{2m+1}}
 \ \le\ \limsup_{m\to\infty}\frac{|B_m|^2}{K_{2m+1}}
 \ \le\ u^{-2s}R_\beta .                                                \tag{1}
```

In particular, along *any hypothetical sequence* of Salem numbers tending to one, with the width limit taken first at each base,

```math
 \lim_{\beta\to1}\frac1s\ln\!\left(\liminf_m\frac{|B_m|^2}{K_{2m+1}}\right)
 =\lim_{\beta\to1}\frac1s\ln\!\left(\limsup_m\frac{|B_m|^2}{K_{2m+1}}\right)
 =\ln4 .                                                               \tag{2}
```

This conditional growth exceeds the inverse-logarithmic lower bound from counting center directions. In fact Dobrowolski's lower bound gives $\ln(1/\ln\beta)=o(s)$ along such a sequence. Formula (1) uses a separate width limit at each base. [Center directions for folded words](exceptional-projections-of-the-forward-and-reverse-binary-subset-sums.md) · [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

## Counting both images in their order lattices

Use the two real embeddings and one complex embedding from each of the $s$ other reciprocal pairs, taking real and imaginary parts as the coordinates in each complex plane. Scale the two real coordinates by $\beta^{-m}$ and all complex coordinates by $1/n$. Set $I=[0,\beta/(\beta-1)]$. For independent uniform circular phases $V=(V_1,\ldots,V_s)$ let $Z\subset\mathbb C^s$ have support function $h_Z(w)=\tfrac12\mathbb E|\mathop{\mathrm{Re}}\sum_j\bar w_jV_j|$, and put $Z_R=\mathop{\mathrm{Re}} Z\subset\mathbb R^s$. The limiting convex hull of the scaled ordinary words is $I^2\times Z$. Every point of the correspondingly scaled power order $O=\mathbb Z[\beta]$ in a fixed compact subset of $\mathop{\mathrm{int}}(I^2\times uZ)$ is represented for all sufficiently large $m$. The geometric data in this assertion use ordinary bits before folding. [Native interior coverage and volume, equations (2) and (4)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-order-points-inside-the-salem-binary-zonotope-are-represented.md)

Put $t=\beta+\beta^{-1}$, $F=\mathbb Q(t)$, and $D=\mathbb Z[t]$. Since $\beta^{-1}\in O$ and $\beta^2=t\beta-1$, we have $O=D\oplus\beta D$. The relative trace lattice is $J=2D+tD$, of index $e\le2$ in $D$. Indeed, if $Q$ is the minimal polynomial of $t$, then $D/J\simeq\mathbb F_2[T]/(T,Q(T))$. In coordinates the trace map is exactly

```math
       (x_+,x_-,z)\longmapsto(x_++x_-,2\mathop{\mathrm{Re}}z).
```

It commutes with scaling the one real output by $\beta^{-m}$ and the $s$ remaining real outputs by $1/n$. Every scaled $J$-point in a fixed compact subset of the interior of $(2I)\times(2uZ_R)$ eventually belongs to the scaled $B_m$. To justify the lattice lift, the image of an open convex body under a surjective linear map is open and equals the interior of its image. Cover the compact subset by finitely many such images of balls whose closures have positive distance to the boundary of $I^2\times uZ$. Shrink the balls in this cover before taking their images, so the preimages needed for the compact set keep a uniform interior margin. Any scaled trace-lattice point has an arbitrary order lift. The kernel lattice $O\cap\ker(1+\iota)$ has full rank in the real kernel, since the map is rational on the orders. Subtract a vector from this kernel lattice to reach within $O_\beta(\max(\beta^{-m},1/n))$ of the chosen real preimage in scaled coordinates, by rounding in an unscaled fundamental parallelepiped. Native interior coverage gives an ordinary binary lift. The outer convex hull gives the reverse containment up to a neighborhood tending to zero.

Write $\Delta,\Delta_J$ for the respective covolumes of $O,J$ in these coordinates. For the full hull the leading ordinary-point count is $A_m=\beta^{2m}n^{2s}|I|^2\mathop{\mathrm{vol}}(Z)/\Delta$. For the folded hull it is $`C_m=\beta^m n^s\,2|I|\,2^s\mathop{\mathrm{vol}}(Z_R)/\Delta_J`$. Both estimates follow by counting shrinking fundamental cells in convex bodies with boundary of measure zero. The inner products just proved give lower limits $u^{2s}$ for $K_n/A_m$ and $u^s$ for $|B_m|/C_m$. Both upper limits are at most one. This proves (1) with $R_\beta=C_m^2/A_m$.

The power-order discriminant identity gives $|\mathop{\mathrm{disc}} O|=|\mathop{\mathrm{disc}} Q|^2|Q(2)Q(-2)|$. Indeed the relative basis $1,\beta$ has discriminant $t^2-4$, whose absolute norm is $|Q(2)Q(-2)|$. Thus $\Delta=2^{-s}|\mathop{\mathrm{disc}} Q|\sqrt{|Q(2)Q(-2)|}$ and $\Delta_J=e\sqrt{|\mathop{\mathrm{disc}} Q|}$. In particular

```math
 R_\beta=4\,2^s\frac{\sqrt{|Q(2)Q(-2)|}}{e^2}
                          \frac{\mathop{\mathrm{vol}}(Z_R)^2}{\mathop{\mathrm{vol}}(Z)} . \tag{3}
```

## The dependence on dimension

An elementary lower bound in (3) follows from $Z\subseteq Z_R\times Z_R$ in real and imaginary coordinates. The two projected bodies agree by rotation invariance, and $Q(2)Q(-2)$ is a nonzero integer. Hence already $u^{2s}R_\beta\ge[2(1-1/k)^2]^s$.

For the exponential rate, the full neutral volume lies between $2^{-2s}/s!$ and $2^{-s}/\sqrt{(2s)!}$. The projected body contains the Euclidean ball of radius $1/(2\sqrt\pi)$ by the same Steinhaus inequality as the full body, so its volume is at least $2^{-s}/\Gamma(1+s/2)$. Its volume is at most $2^{-s/2}/\sqrt{s!}$. Indeed it is $1/s!$ times the expected absolute determinant of $s$ independent columns distributed as $\mathop{\mathrm{Re}}V$. Each column has covariance $I_s/2$, and expanding the square of that determinant gives expectation $s!2^{-s}$. These bounds yield

```math
 \frac{2^{-s}\sqrt{(2s)!}}{\Gamma(1+s/2)^2}
 \le \frac{\mathop{\mathrm{vol}}(Z_R)^2}{\mathop{\mathrm{vol}}(Z)}\le 2^s .   \tag{4}
```

Stirling's formula makes the logarithm in (4) equal to $s\ln2+O(\ln(2s))$. [Full neutral volume and determinant identity, equation (5)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-order-points-inside-the-salem-binary-zonotope-are-represented.md#evaluating-the-geometric-factor-to-exponential-order) · [Sawa's Steinhaus inequality](https://doi.org/10.4064/sm-81-1-107-126)

For every bounded sequence of Salem numbers with degrees tending to infinity we have $\ln|Q(2)Q(-2)|=o(s)$. The absolute logarithmic heights $\ln\beta/(2s+2)$ tend to zero, and the normalized conjugate measures converge to uniform circular measure by Bilu's theorem. If $P$ is the minimal polynomial of $\beta$, then $P(X)=X^{s+1}Q(X+X^{-1})$, so $|P(\pm1)|=|Q(\pm2)|$. The normalized log of each of these nonzero integers is nonnegative. Its upper limit is at most zero by testing equidistribution against $\max(\ln|\pm1-z|,-L)$ on a fixed compact set containing the conjugates and then taking $L\to\infty$. The logarithmic integral on the unit circle is zero. Formula (3) therefore gives $\ln R_\beta=s\ln4+o(s)$ for these sequences. For (2), bounded-degree finiteness forces $s\to\infty$, and one may choose integers $k\to\infty$ satisfying the hypothesis, which makes $2\ln u=o(1)$. [Bilu, *Limit distribution of small points on algebraic tori*](https://doi.org/10.1215/S0012-7094-97-08921-3)

## An unbounded family of actual Salem numbers

A different use of the two ordinary bits at each positive trace index gives, for **every** fixed Salem number $1<\beta<\sqrt2$, absolute constants $c,C>0$ in

```math
 \liminf_{m\to\infty}\frac{|B_m|^2}{K_{2m+1}}
       \ge c(1+s)^{-C}\exp(c s(\ln\beta)^2).                            \tag{5}
```

In particular there is no degree-independent upper bound on this ratio, even after taking the width limit separately at each base in a compact subinterval of $(1,\sqrt2)$. Salem's construction gives distinct Salem numbers converging to the plastic number $\theta=1.32471\ldots$, the real root of $T^3-T-1$. Bounded-degree finiteness forces their degrees to tend to infinity, so (5) gives exponential growth in the degree along this unconditional family. Near the plastic number even $k=2$ fails the condition in (1). More generally (5) diverges along any growing-degree sequence below $\sqrt2$, since Dobrowolski's estimate gives $s(\ln\beta)^2/\ln(2s)\to\infty$. [Salem's construction from Pisot numbers](https://webhomes.maths.ed.ac.uk/~chris/papers/Salem_survey290115.pdf#page=6) · [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

### The exact corrections from one positive trace layer

Write $T_j=\beta^j+\beta^{-j}$. For all large odd $L$ the single copy of each $T_j$ at $1\le j\le L$ represents every element of $J$ in a box

```math
 |w_0-D_L|\le b_1\beta^L,\qquad \|w_{\rm neu}\|\le b_2L,
 \qquad D_L=C_0(\beta^L+\beta^{-1}),                                  \tag{6}
```

with $C_0,b_1,b_2>0$ depending only on $\beta$. For $L=2q+1$, centered ordinary bits on $[-q,q]$ represent every order point with real coordinates in $[(C_0-b_0)\beta^q,(C_0+b_0)\beta^q]$ and neutral norm at most $c_0q$, for suitable positive constants. Multiplying by $\beta^{q+1}$ rotates the neutral coordinates and puts the bits on $[1,L]$. In the new expanding coordinate the center and radius are $C_0\beta^L,b_0\beta^L$. In the contracting coordinate they are $C_0/\beta,b_0/\beta$. [Native full-lattice box, equation (5)](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#completing-an-arbitrary-residue-class)

Given a target $w\in J$ in (6), take a real vector projecting to it with contracting coordinate $C_0/\beta$, expanding coordinate $w_0-C_0/\beta$, and neutral coordinates $w_{\rm neu}/2$ with imaginary parts zero. To lift this vector to an order element of exactly the same trace, start from any order lift of $w$ and round the difference using a fixed full-rank sublattice in the trace kernel. The rounding error can be made less than $b_0/(2\beta)$ in each real coordinate, with a fixed finite bound in all neutral coordinates. Indeed $t=\beta+\beta^{-1}$ has degree $s+1\ge2$, so $\mathbb Z+\mathbb Zt$ has arbitrarily small nonzero elements in the distinguished embedding. For one such $v$, the $s+1$ vectors $(\beta-\beta^{-1})vt^i$, $0\le i\le s$, span the real kernel and belong to $O$. Their two real coordinates are opposites, and the sum of their absolute values in one real coordinate can be made smaller than $b_0/\beta$. Use their centered fundamental parallelepiped. Choosing $b_1,b_2$ small enough, the rounded point is in the shifted native box for every sufficiently large $L$. Its ordinary word gives (6) upon taking its trace.

### Half the neutral radius with both real endpoints retained

With the normalization of (3), every scaled $J$-point in a fixed compact subset of $\mathop{\mathrm{int}}((2I)\times Z_R)$ belongs to the scaled $B_m$ for all sufficiently large $m$. Here the available positive indices each have **two** copies of $T_j$. Set the center bit to zero. Fix an integer $j_0>0$ and let $L$ be the largest odd integer at most $m-j_0$. Reserve one copy at every $1\le j\le L$ for (6). Write $`h=m-L\in\{j_0,j_0+1\}`$. After dividing the real coordinate by $\beta^m$, the reserved center is $D_L/\beta^m=C_0\beta^{-h}+O_\beta(\beta^{-m})$ and the radius is at least $`b_* = b_1\beta^{-j_0-1}>0`$.

For real targets a distance at least $\eta>0$ from both ends of $2I$, take $j_0$ large enough that $C_0\beta^{-j_0}$ and $|I|\beta^{-j_0}$ are less than $\eta/4$. The idealized free coefficients, read from the high end, are $\beta^{-l}$ once for every $l\ge0$, and a second time for $0\le l<h$. Their infinite sum is $(2-\beta^{-h})|I|$. Their subsums fill that full interval: the remaining single-layer geometric tail at each last copy is $\beta^{-l}/(\beta-1)>\beta^{-l}$. In particular the real target minus the reserved center lies in the interval for all large $m$. Choose $D>j_0+2$ such that $`2|I|\beta^{-D}<b_*/4`$. Select only the leading $D$ free positions according to one subsum giving the target minus the center. Truncation costs at most $2|I|\beta^{-D}$. The smaller $\beta^{-j}$ terms of the actual $T_j$ add a total $O_\beta(\beta^{-m})$ after normalization, even if all are used. The free digits selected subsequently change the normalized real value by at most another $2|I|\beta^{-D}+O_\beta(\beta^{-m})$. Thus the residual stays within (6), whatever these later choices are.

The remaining free positions $1\le j\le m-D$ each have one copy of $T_j$. Their neutral columns are $2\mathop{\mathrm{Re}}(\zeta_1^j,\ldots,\zeta_s^j)$, with $\zeta_i$ the chosen circular conjugates. Dividing by $n=2m+1$, their continuous binary zonotope converges to $Z_R$. Indeed its support function is a sum of positive parts, and its limit is $\mathbb E|\sum_i w_i\mathop{\mathrm{Re}}V_i|/2$ by torus equidistribution; convergence is uniform in unit directions by equicontinuity. The leading digits change the unscaled neutral target by only $O_\beta(D\sqrt s)$. Fixed compact subsets of the limiting interior therefore lie in the translated free zonotope for large $m$. Choose real digits there and round an extreme point of their fiber. At most $s$ digits are fractional, since their columns would otherwise be dependent, so the unscaled neutral error is at most $2s\sqrt s$. The residual is a trace-lattice point satisfying both bounds of (6). Its exact correction completes the ordinary folded word.

Counting compact subsets exhausting $(2I)^\circ\times Z_R^\circ$ now gives $\liminf_m |B_m|/C_m\ge2^{-s}$. The full real interval in this count removes any source-dependent real factor. For the denominator, the ordinary binary missing-volume estimate gives $\limsup_m K_{2m+1}/A_m\le\exp(C-cs(\ln\beta)^2)$ with absolute constants, by setting its digit cap to one. Its normalization agrees with $A_m$, since $\beta^{2m}|I|^2=\beta^{2m+1}\beta/(\beta-1)^2$. Hence the ratio is at least $4^{-s}R_\beta\exp(cs(\ln\beta)^2-C)$ in the lower limit. Equations (3) and (4), $e\le2$ and $|Q(2)Q(-2)|\ge1$ give $4^{-s}R_\beta\gg (1+s)^{-C}$, proving (5). [Binary missing-volume estimate, equation (2)](../../solved-conjectures/research/lehmer-mahler-measure/the-exact-volume-constant-and-missing-binary-words-at-a-salem-number.md) · [Related folding and digit-cap bounds](how-folding-and-increasing-the-digit-cap-count-dimension-at-a-salem-reduction.md)

At fixed $1<\beta<\sqrt2$, (5) transfers to every sufficiently large reducing prime. Take $n_p=\lfloor\log_2 p\rfloor$, $m=\lfloor(n_p-1)/2\rfloor$, and any root $y$ of the Salem polynomial modulo $p$. A nonzero difference of centered ordinary words has absolute norm $O_\beta(\beta^{2m}m^{2s})<p$. A nonzero folded difference in $D$ has absolute norm $O_\beta(\beta^m m^s)<p$, since its distinguished real coordinate is $O_\beta(\beta^m)$ and its other real coordinates are $O(m)$. A difference vanishing under reduction would have norm divisible by $p$. Both finite-field counts at width $2m+1$ therefore equal the native counts. The ordinary support at width $n_p$ costs at most another factor of two. High-order marks in this conclusion exist at a positive dyadic proportion of primes for each fixed source: among completely split primes in $[X,2X]$, remove divisors of the product of $|N(\beta^j-1)|$ over $j\le(2X)^{1/3}$. Its log is $O_\beta(X^{2/3})$, so the removed set has density zero there. [Earlier norm-to-prime comparison](../../solved-conjectures/research/lehmer-mahler-measure/many-distinct-binary-sums-at-every-prime-reduction-of-a-salem-number-below-the-square-root-of-two.md)
