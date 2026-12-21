# Averaging the position of the rounding error in a binary word

Let $\beta$ be a nontorsion algebraic unit, $P$ its minimal polynomial of degree $d$, $H=\ln M(\beta)$ and $O=\mathbb Z[\beta]$. Write $`S_m`$ for the natural log of the number of distinct binary sums on $1,\beta,\ldots,\beta^{m-1}$. Identify $O$ with $\mathbb Z^d$ in the power basis and work in its real span. Let $`V_m`$ be the $d$ by $m$ matrix with columns these powers. Put

```math
 F_m=\tfrac12\ln\det(V_m V_m^{\mathsf T}),\qquad
 Z_m=\mathop{\mathrm{vol}}_d(V_m[0,1]^m).
```

Write $h$ for the number of roots of $P$ off the unit circle, counting both members of complex pairs. For their distances $`u_i=|\ln|z_i||`$ put

```math
 W=\sum_{\mathrm{off}}\ln(1/u_i),\qquad
 W_m=\sum_{\mathrm{off}}\ln\min(m,1/u_i),\qquad
 R_m=\sum_{i=1}^d\ln(1+\min(m,1/u_i)/d),
```

with $1/0=+\infty$. In particular

```math
           R_m=(d-h)\ln m+W_m-d\ln d+O(d)
```

for $m\ge d$ and $H\le1$, since $`\sum_i u_i=2H`$.

## A saving of the logarithm of the width

Fix $\delta>0$ and an integer $b\ge2$. Assume $h\le b$, $d$ sufficiently large and $H$ sufficiently small in terms of $b,\delta$. Suppose

```math
                         \ln m\ge\delta d\ln d .
```

**Theorem.** With constants depending only on $b,\delta$, and $`x_+=\max(x,0)`$,

```math
 \begin{gathered}
   \ln Z_m=F_m+\tfrac12 R_m+O_{b,\delta}(d),
   \\ -O(d)\le\ln Z_m-S_m\le O_{b,\delta}(d)+
    \left(\tfrac12(d\ln d-\ln|\mathop{\mathrm{disc}}P|-W)
                -\ln m+C_{b,\delta}d(\ln\ln d+H\ln d)\right)_+ .
                                                                    \tag{1}
 \end{gathered}
```

For example, for each fixed $\epsilon>0$, if $\ln m\ge(1/2+\epsilon)d\ln d$, then

```math
                     S_m=\ln Z_m+O_{b,\epsilon}(d)
```

for sufficiently small $H$ depending on $b,\epsilon$. There is no required decay rate of $H$ with $d$. For much smaller measures a [different argument gives much shorter widths](a-shorter-width-for-comparison-with-the-full-zonotope.md#a-uniform-range).

In (1) we save $\ln m$ inside the positive part by rounding toward many different cuts of the word. The unused bits change with the cut. A telescoping bound on their Fourier transforms allows a simultaneous estimate even though the rounding errors can lie in different sets at every cut.

## Two complementary sets of positions

All constants in the proof may depend on $b,\delta$. Choose a fixed large prime $q$ such that all the $`q`$th powers of the conjugates are distinct. We may take $q$ as large as needed in terms of $b,\delta$ and still bounded in those parameters. Indeed, a coincidence gives a quotient of order $q$. Applying a field automorphism taking the first root to an expanding root exhibits the same order on two expanding roots. Thus at most $b^2$ primes are forbidden. Use the first available prime above the constant specified below.

Split the $q$ residue classes into two consecutive runs of sizes $\lfloor q/2\rfloor,\lceil q/2\rceil$. At any cut $j$ divisible by $q$ between $m/3$ and $2m/3$, **retain** the first run on $[0,j)$, the other run on $[j,m)$. The remaining sites are free. Write $`I_j`$ for the retained positions. For every complex row

```math
            f(l)=\sum_{i=1}^d c_i z_i^l,\qquad 0\le l\lt m,
```

we claim

```math
                \sum_{l\in I_j}|f(l)|^2\gg\sum_{l\lt m}|f(l)|^2.        \tag{2}
```

Here and below a sum over sites starts at zero unless otherwise indicated.

Mark as exceptional the $h$ off-circle roots and all neutral roots whose $`q`$th power has distance at most $m^{-1/4}$ from any other $`q`$th power. The number $`b_0`$ of exceptional roots is bounded solely in terms of $b,\delta$, with a bound independent of the fixed choice of $q$ once $d$ is sufficiently large. Indeed the powered polynomial has nonzero integral discriminant and log measure $qH$. For any $k$ disjoint pairs at distance at most $2m^{-1/4}$, [Vandermonde row subtraction](a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-cost-of-close-pairs) gives

```math
             1\le d^{d/2}(2d m^{-1/4})^k e^{2dqH}.
```

Thus $`k=O_\delta(1)`$. In a maximal such matching each endpoint can have at most one unmatched neighbor within $m^{-1/4}$, proving the assertion. We take the runs longer than this bound on $`b_0`$.

Write $`f=f_0+f_1`$ for its exceptional and remaining parts. On any single residue in either half the remaining modes have squared norm for their combination equal to

```math
       \big(N+O(d m^{1/4})\big)
                    \sum_{i\ {\rm remaining}} |c_i|^2 ,
```

where $N\asymp m$ is the number of sites in that residue there. This follows by geometric summation. On each such residue the two parts are nearly orthogonal, as we verify next.

Let $g$ be the restriction of $`f_0`$ to this progression, with indices $0,\ldots,N-1$. Let $\lambda$ be any remaining powered root. For each exceptional powered root $w$ take $a=w/\lambda$ if $`|w|\le1`$, and $a=\lambda/w$ otherwise. Then $`|a|\le1`$ and $`|1-a|\ge m^{-1/4}/2`$. The geometric series shows that some $`1\le t_w\le\lceil 10m^{1/4}\rceil`$ has $`|1-a^{t_w}|\ge1/2`$. The polynomial

```math
 D(X)=\prod_w \frac{X^{t_w}-w^{t_w}}{\max(1,|w|^{t_w})}
```

has bounded coefficient one-norm and $`|D(\lambda)|\gg1`$. Its degree $l$ is $O(m^{1/4})$. Apply it in the forward shift to $g$ on the first $N-l$ sites, where the result is zero. Sum against $\bar\lambda^i$. Reindexing each shifted sum to run from $0$ to $N-1$ changes it by at most $`O(\sqrt l)\|g\|_2`$ by Cauchy–Schwarz. Thus

```math
         \left|\sum_{i\lt N}g(i)\bar\lambda^i\right|
                         \ll m^{1/8}\|g\|_2 .
```

Summing with the coefficients of $`f_1`$ costs at most $\sqrt d$ times their two-norm. The resulting bound is $o(1)$ times the product of the two restricted norms. Hence on each progression the squared norm of $f$ is comparable to the sum of the two squared norms.

The norm of $`f_1`$ on the retained sites controls its full norm by the geometric sum estimate. The same holds for $`f_0`$ by its order-$`b_0`$ recurrence in the original sites. In every complete block of $q$ there are $`b_0`$ consecutive retained sites. These determine all entries at distance at most $2q$ with bounded coefficients, since all root moduli and their inverses are at most $e^H$. Each retained site is used only boundedly many times, including for the final incomplete block. This proves (2).

## Volumes at all the cuts

Let $M$ be the maximum absolute $d$-rowed minor of $`V_m`$ and let $`Z(I_j)`$ be the volume on the retained columns. The [radial minor estimate (6) and the width estimate after (8)](the-radial-contribution-and-the-largest-folded-minor.md#retaining-the-radial-factors) give

```math
                      \ln M\le F_m-\tfrac12 R_m+O(d).
```

Indeed take the extension length $m$, for which $`F_{2m}-F_m-mH=O(d)`$ by $m\ge d^2$. The conjugate rows span the row space of $`V_m`$. By (2) the Gram matrix on the retained columns dominates a constant times $`V_m V_m^{\mathsf T}`$. By Cauchy–Binet, the zonotope formula and the definition of $M$,

```math
       M Z(I_j)\ge \det(V_{I_j}V_{I_j}^{\mathsf T})
                     \ge\exp(2F_m-O(d)).
```

In particular $`\ln Z_m\ge \ln Z(I_j)\ge F_m+R_m/2-O(d)`$.

For the reverse bound, take an orthonormal basis of the row space of $`V_m`$. The sum of its absolute maximal minors equals $`Z_m e^{-F_m}`$. Use the [estimate by row one-norms](a-single-binary-partition-and-the-number-of-roots-off-the-unit-circle.md#packing-by-minors-of-an-orthogonal-projection) with the off-circle rows having $`m u_i\ge A d\ln(2d)`$ for a sufficiently large absolute $A$. Their Gram–Schmidt one-norms in decreasing order of $`u_i`$ are $`O(\sqrt{d\ln(2d)/u_i})`$ by the [two endpoint calculation](a-strict-lower-bound-at-each-even-cutoff-of-the-binary-partition.md#the-cost-of-all-the-off-circle-rows). That calculation uses only the power rows, integrality of the discriminant and $m\gg d\ln d$. If $a$ rows are used, the remaining factor is at most $\binom m{d-a}^{1/2}$. Each omitted off-circle row has $`\ln\min(m,1/u_i)\ge\ln m-O(\ln d)`$. Since $h$ is bounded, the resulting upper bound is $`F_m+R_m/2+O(d)`$ for $`\ln Z_m`$. Finally adding the unit cell on the initial $d$ columns to every binary sum gives $`S_m\le\ln Z_m+d\ln2`$.

## Rounding into a short interval

Put $t=\lceil A d\ln(2d)\rceil$ with a sufficiently large constant $A$. At each cut choose a uniform distribution $`T_j`$ on a set of points in $O$ of cardinality at least $`64^{-d} Z(I_j)`$ such that, up to a common translation in the real space, they belong to

```math
           \sum_{i\in I_j}[1/2-1/64,1/2+1/64]\,\beta^i .
```

Indeed averaging the number of lattice points over translates of this body gives $`32^{-d}Z(I_j)`$. We may adjust the translation once more after rounding.

On each retained residue on the left process the sites in increasing order, and on the right in decreasing order. The corresponding powers, up to a fixed common multiplier on the progression, are successive powers of $\beta^q$ or $\beta^{-q}$. For either progression there is a real relation on its first $t$ sites with first coefficient one and squared tail norm at most $1/100$. Indeed its log measure is $qH$, and the last log Gram increment for fitting shifts at width $t$ is at most

```math
                \frac{tqH+(d/2)\ln t}{t-d}.
```

The squared norm including the first coordinate of the minimizing relation is the exponential of twice the increment, by reversal and Gram–Schmidt. See the [endpoint calculation](a-uniform-width-for-the-rank-of-the-binary-relations.md#removing-one-residue-class-without-losing-the-exponential-rate). Take $H$ small enough and $A$ large enough.

Form a unit lower triangular matrix on each progression with the fitting translates of this relation as columns, and coordinate vectors in the remaining columns. Apply the [triangular rounding theorem (2)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) to twice the centered real coefficients of each target. After returning from signs to bits, the error on the progression is a real combination of its final $t-1$ powers, with coefficient magnitudes at most $25$. Indeed all the fitting relation columns evaluate to zero. For each target choose one such binary reading $y$ on $`I_j`$.

The common translation can now be removed. Choose one target and shift all targets together so that this one equals its rounded reading. This preserves membership in $O$ since differences of the targets belong to $O$. Continue to call their uniform law $`T_j`$. The integral errors $w=x-y$ for $x$ in its support thus belong to

```math
       O\cap \sum_{j-qt\le i\lt j+qt}[-50,50]\beta^i .
```

Write $E$ for a common upper bound on their number at each cut. We can use

```math
    \ln E\le \tfrac12(d\ln d-\ln|\mathop{\mathrm{disc}}P|-W)
                              +O\big(d(\ln\ln d+H\ln d)\big).         \tag{3}
```

Since $d>b\ge h$, the minimal polynomial has a unit-circle root. Irreducibility and conjugation make it reciprocal, as needed for the paired-row estimate. To prove (3), multiply by a power of the unit to start the interval at zero. Attach disjoint fundamental cells in the first $d$ directions and use the volume of the resulting enlarged zonotope as an upper bound. At width $N=2qt$ this gives $`101^d Z_N`$. By the [paired-row determinant estimate in (6)](a-strict-lower-bound-at-each-even-cutoff-of-the-binary-partition.md#a-determinant-at-a-separate-length), before passing to binary counts,

```math
      2\ln Z_N\le 2NH+d\ln d-\ln|\mathop{\mathrm{disc}}P|-W
                            +2d\ln(N/d)+h\ln N+O(d).
```

This proves (3).

## Paying for an error using the free positions

Each such $w$ is an integer combination of all the powers in its error interval, with coefficient magnitudes at most $`50+\|P\|_1\le50+2^d e^H`$. In fact there is an integral representation on its first $d$ sites since those powers are an integral basis. After translating the interval to start at zero, subtract the real representation from the integral one. The difference is a real multiple of $P$ since it vanishes at every conjugate. Round the coefficients of the multiplier to the nearest integers and subtract the resulting integral multiple from the integral representation. This gives the bound.

On each residue class modulo $q$, all sites in the error interval can be expressed integrally using the $d$ nearest free sites of that class on its free side of the cut. To see the coefficient bound, write $`P_q`$ for the minimal polynomial of $\beta^q$. In the quotient by $`P_q`$, reducing a power of exponent between $-2t$ and $2t$ to the first $d$ positions costs at most

```math
                       \exp\big(O(d\ln\ln d+tH)\big)
```

in coefficient one-norm. For nonnegative exponents use the generating series of the powers in this quotient. Its denominator is $`\prod_i(1-z_i^q X)`$ and its numerator has degree below $d$ with coefficient one-norm at most $`d\,2^d e^{qH}`$ by multiplying the first $d$ terms by the denominator. The reciprocal denominator has coefficients through $2t$ bounded by $\binom{2t+d}d e^{2tqH}$ by multiplying geometric series. For negative powers reverse the basis by dividing by the last basis power and use the same calculation at the inverse with exponents through $2t+d$. This proves the bound.

Let $`J_j`$ consist of the specified nearest $d$ free sites in every residue. For a character $\theta$ on $O$, write $\theta(x)$ in turns and $`\|\cdot\|`$ for distance to an integer. Thus for $e(u)=\exp(2\pi i u)$,

```math
 \max_{w}\left|1-e(\theta(w))\right|^2
        \le \exp\big(O(d\ln\ln d+tH)\big)
                            \sum_{i\in J_j}\|\theta(\beta^i)\|^2 .     \tag{4}
```

Let $`X_j`$ denote the law of the sum of independent fair bits on all free positions. Choose the cuts at multiples of $2qd$ in $[m/3,2m/3]$, giving $l\gg m/d$ cuts. Then at every frequency

```math
          \sum_j |\widehat X_j(\theta)|^2
                    \sum_{i\in J_j}\|\theta(\beta^i)\|^2\ll1.         \tag{5}
```

Indeed $`|\widehat X_j|^2`$ is bounded above by $`\exp(-c\sum_{i\ {\rm free}}\|\theta(\beta^i)\|^2)`$ for an absolute $c>0$, by the squared cosine formula. In a residue free on the left, run through the cuts in increasing order. The sums over the nearest $d$ free sites there give nonnegative numbers $`x_j`$. The entire free set at the current cut contains the disjoint sets from all preceding cuts in this residue as well as the current one. The contribution is therefore at most

```math
              \sum_j x_j\exp\left(-c\sum_{k\le j}x_k\right)\le1/c
```

by integration. On residues free on the right take the reverse order. This proves (5). The change of free positions is essential to this estimate.

## The Fourier average

For each cut partition the law $`T_j`$ into subprobabilities $`T_{j,w}`$ where the error equals $w$. Let $`Y_j`$ be the law of the rounded readings. The probability

```math
               \mu=\frac1l\sum_j X_j*Y_j
```

is supported on the binary sums of the original $m$ powers. Let $`\xi=l^{-1}\sum_j X_j*T_j`$ and put $`B_0=64^{-d}\min_j Z(I_j)`$. Since $`T_j`$ is uniform on at least $`B_0`$ points, $`\|\xi\|_2\le B_0^{-1/2}`$ by the triangle inequality. The disjoint partition also gives $`\sum_w\|T_{j,w}\|_2^2\le1/B_0`$.

Take Fourier transforms with positive sign. By Cauchy–Schwarz over pairs $(j,w)$,

```math
 \begin{aligned}
   |\widehat\mu-\widehat\xi|^2
   &=\frac1{l^2}
        \left|\sum_{j,w}\widehat X_j
                      \big(e(-\theta(w))-1\big)\widehat T_{j,w}\right|^2
   \\ &\le \frac{E\,\exp(O(d\ln\ln d+tH))}{l^2}
                             \sum_{j,w}|\widehat T_{j,w}|^2 .
 \end{aligned}
```

Here the squared norm of the first factor in Cauchy–Schwarz was bounded using (4) and (5), since there are at most $E$ values of the error per cut. Integrate over the dual torus with Haar probability and apply Parseval. This yields

```math
         e^{-S_m}\le\|\mu\|_2^2
           \le \frac2{B_0}
               \left(1+\frac{E\,\exp(O(d\ln\ln d+tH))}{l}\right).
```

Since $`\ln B_0\ge\ln Z_m-O(d)`$ and $\ln l=\ln m-O(\ln d)$, (3) gives (1). All estimates at the cuts used binary sums on disjoint sets of positions. In particular the final probability does not require any digit beyond one.
