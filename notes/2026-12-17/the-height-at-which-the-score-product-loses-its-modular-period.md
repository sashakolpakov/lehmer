# The height at which the score product loses its modular period

A first missing score index can be located to within a constant factor by measuring a period on one fixed geodesic. The measurement uses a local average of the actual score bits. Its definition uses neither the missing index nor a degree cutoff.

Let $`G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1`$ over minimal polynomials of nontorsion algebraic units, where the roots of $`P^{[m]}`$ are the $`m`$th powers, with multiplicity. Write $`I_N=\{m\ge1:N\nmid m\}`$. We use the following two choices of the retained indices $`S\subset I_N`$.

- For $`N=31`$, retain the indices where $`G_{64m^6}/1024`$ is odd. The full set occurs precisely when the degree-ten benchmark has least Mahler measure. In every other case $`S`$ has a first omission $`M`$ from $`I_N`$ and $`\max S\lt(17/6)^{1/6}M`$. The score tested at this omission has width $`64M^6`$. [Arithmetic comparison for the first drop](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)
- For $`N=2`$, fix $`0<t\le\ln2`$ and retain the odd indices with $`G_m\ge e^{mt}`$. Write $`h=\inf_P\ln M(P)`$, where $`M(P)`$ denotes Mahler measure. The full set occurs precisely when $`t\le h`$. Otherwise $`\max S\lt2M`$ for the first missing odd index $`M`$. Indeed a winner of degree $`d`$ and log measure $`H`$ at $`M`$ satisfies $`d\ln2\lt M(t-H)`$. Its score at $`m\ge2M`$ is at most $`4^d e^{mH}\lt e^{mt}`$. Conversely a single unit of log measure below $`t`$ eventually forces an omission by the same upper bound. [Odd-index scores and the degree inequalities](../2026-12-16/where-the-odd-index-score-selector-ends-in-a-moving-window.md)

## The measurement

For definiteness take $`\psi(u)=\max\{(u-1/2)(3-u),0\}^3`$. At every real $`x\ge1`$ put

~~~math
 w(x)=\frac{\sum_{m\in S}\psi(m/x)}{\sum_{m\in I_N}\psi(m/x)},\qquad
 H_w(z)=-(N-1)z+\frac{24}{2\pi i}
             \sum_{m\in I_N}w(m)\log(1-e^{2\pi i m z}).
~~~

The logarithms are defined by their power series in the upper half-plane. The denominator is positive since the interval $`(x/2,3x)`$ contains an eligible integer. Write $`H_I`$ for the same expression with all weights one. Then $`\exp(2\pi iH_I(z))=\Delta(z)/\Delta(Nz)`$. For the integral matrix $`\gamma`$ and its larger eigenvalue $`\lambda`$, set

~~~math
 \gamma=\begin{pmatrix}1&2\\N&2N+1\end{pmatrix},\qquad
 \lambda=N+1+\sqrt{N(N+2)},\qquad z_0=i\sqrt{2/N},\qquad z_j=\gamma^j z_0,\qquad y_j=\Im z_j .
~~~

The point $`z_0`$ lies on the invariant semicircle $`|z+1|^2=1+2/N`$. The full period is $`H_I(\gamma z)-H_I(z)=-3(N-1)`$. Indeed translation by one gives period $`-(N-1)`$ from the defining logarithm. Fricke inversion $`Wz=-1/(Nz)`$ gives $`H_I(Wz)+H_I(z)=\mathrm{constant}`$ by discriminant inversion, so $`WT^{-1}W^{-1}`$ has that same period. The matrix above represents $`WT^{-1}W^{-1}T^2`$. [Dedekind transformation law](https://dlmf.nist.gov/23.18.E5) · [Earlier level-31 period and derivative test](a-hyperbolic-orbit-sign-test-for-the-score-product.md)

Let $`J`$ be the first $`j\ge0`$ for which the complex increment $`H_w(z_{j+1})-H_w(z_j)`$ differs from this full period by at least half its magnitude. Put $`J=\infty`$ if this never happens.

**Theorem.** On the full set $`J=\infty`$. For every finite first omission,

~~~math
                 y_J\asymp_N M^{-2},\qquad
                 J=\frac{\ln M}{\ln\lambda}+O_N(1).
~~~

The constants are uniform in the arithmetic selector, including in the threshold $`t`$. Thus a signal at circuit $`J`$ gives $`M\asymp_N\lambda^J`$ and, at level 31, a sampled score width comparable to $`64\lambda^{6J}`$. The index $`M`$ refers to the sampled parity bits at level 31. The theorem does not identify the first dyadic width with $`64M^6`$.

## The period above the transition

We give the proof for large $`M`$. At bounded $`M`$ there are only finitely many possible finite sets, and each logarithm extends across the irrational endpoint, so increasing the constants covers them. The function $`w`$ equals one for $`x\le M/3`$ and zero for $`x\ge4M`$. On the transition interval its derivatives through order two satisfy $`|w^{(s)}(x)|\ll_N M^{-s}`$. In fact the denominator is comparable to $`x`$ by summing on a fixed interior interval of the support of $`\psi`$. Differentiating any numerator or denominator $`s`$ times costs $`O_N(x^{1-s})`$, and division gives the claim.

Let $`\alpha=-1+\sqrt{1+2/N}`$ be the attracting fixed point of $`\gamma`$. The other fixed point is $`\beta=-1-\sqrt{1+2/N}`$. The coordinate $`(z-\alpha)/(z-\beta)`$ is multiplied by $`\lambda^{-2}`$ under $`\gamma`$. It follows that $`y_j\asymp_N\lambda^{-2j}`$, consecutive heights are comparable and $`|\Re z_j-\alpha|\ll_N y_j`$.

Fix a cone $`|\Re z-\alpha|\le A\Im z`$ containing the orbit and disks about its points of radius $`y_j/4`$. Write $`y=\Im z`$ and $`e(z)=e^{2\pi iz}`$. Uniformly in this cone,

~~~math
                |1-e(lz)|\gg_A \|l\alpha\|\qquad(l\ge1),
~~~

where the double bars denote distance to an integer. Indeed the left side dominates a constant times $`\min(1,ly)`$ by its radial part. If $`ly`$ is much smaller than $`\|l\alpha\|`$, the real part of $`lz`$ remains at distance comparable to $`\|l\alpha\|`$ from the integers and $`|e(lz)|`$ is bounded below. Since $`\alpha`$ is quadratic irrational, $`\|l\alpha\|\gg_N1/l`$, by evaluating its integer quadratic polynomial at the nearest rational with denominator $`l`$. For fixed $`c=1,N`$ the points $`ck\alpha`$ modulo one with $`K\le k\lt2K`$, together with zero, are separated by $`\gg_N 1/K`$. Sorting by distance to zero gives

~~~math
             \sum_{K\le k\lt2K}|1-e(ckz)|^{-2}\ll_{A,N}K^2 .
~~~

Apply two backward differences to $`a_l=1-w(cl)`$, extended by zero on $`l\le0`$. Their absolute sum is $`O_N(1/M)`$ by the derivative bound. They vanish below $`M/(3c)`$. Summation by parts gives

~~~math
 \left|(1-e(ckz))^2\sum_{l\ge1}a_l e(cklz)\right|\ll_N M^{-1}e^{-c_0 Mky}
~~~

for an absolute $`c_0>0`$. The ineligible multiples of $`N`$ are removed by subtracting the progression $`c=N`$ from $`c=1`$. Expand the logarithms in $`H_w-H_I`$, group their harmonic index $`k`$ into dyadic intervals and apply the spacing bound. The result, for all $`y>0`$ in the cone, is

~~~math
 |H_w(z)-H_I(z)|\ll_{A,N}
 \frac1M\sum_{K=1,2,4,\ldots} K e^{-c_0 MKy}
 \ll_{A,N}\frac1{M^2y}.
~~~

In particular every circuit beginning at $`y_j\ge C_N/M^2`$ has period error strictly below half the full magnitude, for sufficiently large $`C_N`$.

## The period below the transition

Choose an orbit point $`z_a`$ of height comparable to $`M^{-2}`$. The last estimate on the disk of radius $`y_a/4`$ and Cauchy's derivative estimate give $`|(H_w-H_I)'(z_a)|\ll_N M^2`$. Differentiating the constant period yields $`|H'_I(z_a)|=|H'_I(z_0)|\Im(z_0)/y_a`$ by the weight-two transformation. Hence $`|H'_w(z_a)|\ll_N M^2`$.

For any point $`z`$ of the cone with $`y\le M^{-2}`$, we have $`|z-z_a|\ll_{A,N}M^{-2}`$. Subtract the two logarithmic derivatives of the finite product. The numerators satisfy $`|e(mz)-e(mz_a)|\le2\pi m|z-z_a|`$. Both denominators dominate $`\|m\alpha\|`$. Consequently

~~~math
 |H'_w(z)-H'_w(z_a)|
 \ll_{A,N} M^{-2}\sum_{m\le4M}\frac{m^2}{\|m\alpha\|^2}
 \ll_{A,N}M^2 ,
~~~

using the same spacing bound up to $`4M`$. Integration over the straight segment between consecutive orbit points, which stays in the cone and has length $`O_N(y_j)`$, gives $`|H_w(z_{j+1})-H_w(z_j)|\ll_N M^2 y_j`$ when both heights are at most $`M^{-2}`$. Thus every circuit sufficiently far below $`c_N/M^2`$ misses the full period by more than half its magnitude. Together with the estimate above the transition and the bounded ratio of consecutive heights, this proves the theorem.

## Recovering a positive threshold from a single circuit

At level two set $`b(X)=\min(\ln2,\min_{m\le X,\ m\ {\rm odd}}(\ln G_m)/m)`$ for $`X\ge1`$. Include $`t=0`$ using the full set. Let $`t_j`$ be the supremum of the thresholds in $`[0,\ln2]`$ for which the increment on the $`j`$th circuit is within $`3/2`$ of $`-3`$. For some absolute $`0<a<B`$ and all sufficiently large $`j`$,

~~~math
                    b(B/\sqrt{y_j})\le t_j\le b(a/\sqrt{y_j}).
~~~

Every $`t\le b(B/\sqrt{y_j})`$ retains the odd indices through $`B/\sqrt{y_j}`$, so the estimate above the transition applies for $`B`$ large. Every $`t>b(a/\sqrt{y_j})`$ in the tested interval misses an odd index at most $`a/\sqrt{y_j}`$, so the estimate below the transition applies for $`a`$ small. This argument allows the period error to vary nonmonotonically with $`t`$. The score bounds for each fixed unit give $`(\ln G_m)/m\to h`$ and $`(\ln G_m)/m\ge h`$. Also $`h\lt\ln2`$ by the degree-ten benchmark. Hence $`t_j\to h`$. A positive lower bound on $`t_j`$ along any unbounded sequence of circuits would prove a uniform Mahler-measure gap.

The smoothing takes place in the score index before the Euler logarithm is formed. It preserves the full modular product exactly. For the raw bits the previous winding test still distinguishes the two cases. The arithmetic question is whether the actual scores can lose the modular period at all at level 31, or whether they preserve it at level two for at least one positive threshold. These statements remain open.
