# An arithmetic progression for obstructions to sparse recovery

## A dichotomy

Let $\alpha$ be a nontorsion algebraic unit with log Mahler measure $H$ sufficiently small, $L=\ln(1/H)$. Take

~~~math
    \epsilon=10^{-6},\qquad \kappa=10^{-3},\qquad
    a=4\epsilon,\qquad T=H^{5/3-\epsilon}.
~~~

Use the independent Poisson counts $`N_i`$ of common mean $`0<t\le CT`$ on $[0,n)$ and $`Z=\sum_i N_i\alpha^i`$, with $C>0$ fixed.

**Theorem.** At least one of the following holds.

* At every width and every such mean,

~~~math
                       \mathsf H(N\mid Z)\ll_C nt/L^2.                \tag{1}
~~~

* The contracting conjugates have the following concentration property. For some integer $q\ge1$ and a conjugation-invariant subset of roots carrying at least $cH$ of the log measure, write each selected root as $`z=e^{-h_z+2\pi\mathrm i\theta_z}`$ and let $b(z)$ be the nearest integer to $`q\theta_z`$ modulo $q$. With absolute implied constants,

~~~math
   \boxed{\begin{aligned}
     \max_z\|q\theta_z\|_{\mathbb R/\mathbb Z}
         &\ll H^{5/6-\epsilon-2a},
      \\ q\max_{b\bmod q}\sum_{b(z)=b}h_z
         &\ll H^{1-a}.
   \end{aligned}}                                                   \tag{2}
~~~

In particular $\gg q H^a$ cells are occupied. The grid comes from a progression of almost maximal correlations. We give its length and density below. In [the stronger version](#narrower-cells-and-many-roots-in-each) the selected roots in every occupied cell number at least $H^{-139/1000}$. They must also obey a common upper bound on mass in every short arc.

The power in (1) would improve on [the unconditional sample size](sparse-recovery-by-recording-pairs-at-exceptional-distances.md#how-many-occurrences-the-sum-determines). The alternative (2) is a genuine restriction in the argument. This dichotomy alone gives no uniform bound on the number of ordinary binary sums.

## Detecting the obstruction

Use the [contracting projection identities](counting-possible-replacements-of-one-sparse-digit-at-once.md#a-deterministic-bound-for-a-group-of-sites) and the [two tests](sparse-recovery-by-recording-pairs-at-exceptional-distances.md#two-tests-from-one-list-of-coefficients) in their notation. In particular

~~~math
 \begin{gathered}
       U(\alpha^i)=u_i=A^iu_0,\qquad v_i=\langle u_i,u_0\rangle,
       \qquad \|u_0\|=1,\quad (1-e^{-2H})\sum_{i\ge0}u_i u_i^*=I,
       \\ \|w\|^2-\|Aw\|^2=(e^{2H}-1)|\langle Aw,u_0\rangle|^2,
       \\ E_b=\{h\ge0:v_h\ge b\},\qquad
       g_b(i)=\sum_{h\in E_b}v_{i+h}.
 \end{gathered}
~~~

Write $`P_y=E_{1-y}`$. The second identity implies $`|P_y|\ll 1+y/H`$ for $`y<1/4`$ by telescoping up to its last member. We prove (1) unless

~~~math
       \boxed{|P_y|\ge H^a y/H
                \quad\text{for some }H^{1/3+2\epsilon}
                   \le y\le 32H^\kappa.}                              \tag{3}
~~~

We need a version of the [projection separating large coefficients](../2026-12-22/detecting-one-sparse-digit-by-a-low-rank-projection.md#a-projection-separating-large-coefficients) with a moving lower cutoff. Put $b=H^\kappa/100$, $\Delta=H^{1/24}$. There is an orthogonal projection $Q$ of rank $O(b^{-16}\Delta^{-4})$ such that

~~~math
    \sup_w\#\{i\in E_b:\|Qu_i-w\|\le c b^4\Delta\}
                          \le\Delta/H.                              \tag{4}
~~~

Here and below $c$ can denote different small absolute constants. To see the powers, keep the eigenspaces of $`\sum_{i\in E_b}u_i u_i^*`$ of eigenvalue at least $c^2 b^{14}\Delta^4/H$. The trace is $O(1/(Hb^2))$. For $m>\Delta/H$ indices $S$ in a projected ball, the dilation Gram matrix $`(v_{|i-j|})`$ has sum at least $b^2m^2$ over $S^2$, by projecting the vector sum onto the initial unit vector. Thus $\gg b^2m^2$ pairs $`i<j`$ have $`v_{j-i}\ge b^2/2`$. There are $O(b^{-4}/H)$ such differences. Retain differences $l$ having at least $`c_1 b^6\Delta^2/H`$ pairs for small absolute $`c_1`$. There are $\gg b^2m$ retained differences.

On any subset $R$ of $S$ of this minimum size or larger the average of $`u_i`$ has component outside $Q$ of norm at most $`c b^7\Delta^2/\sqrt{H|R|}`$ by the spectral cutoff. Thus all these averages are within $O(c b^4\Delta)$ of the full average $`w_S`$. Apply $A^l$ to the average over $S\cap(S-l)$ to get $`\|A^l w_S-w_S\|\ll c b^4\Delta`$ for every retained difference. Hence $`\langle A^l w_S,u_0\rangle\ge b/2`$. The squared norm drop up to the largest retained difference is $\gg Hb^4m$ by telescoping. This contradicts the last closeness estimate for small $c$, proving (4).

## Tests at several thresholds

Assume (3) fails throughout its range. Use the [exceptional distance argument](sparse-recovery-by-recording-pairs-at-exceptional-distances.md#recording-the-exceptional-occurrences) with the changes below. Write

~~~math
  y_0=H^{1/3+2\epsilon},\qquad K=H^{-2/3+2\epsilon},
       \qquad G=H^{-2/3-5\kappa},\qquad \eta=t/T.
~~~

Use all $`z=2^k y_0`$ for integers $k\ge0$ with $z\le H^\kappa$. Define

~~~math
 D(E,B)=\{d\in\mathbb Z:\sum_{h\in E}|v_{h+d}|>B\},
                  \qquad |D(E,B)|\ll |E|^2/(HB^2),
~~~

where $v$ is zero on negative indices. The estimate is the triangle inequality in $\ell^2$. Form a symmetric set $D$ by including zero, the following sets and their negatives,

~~~math
       D(E_{b/4},G),\qquad
       D(P_{16z},zK/(10^4L))\quad\text{for every }z.
~~~

Then with $\lambda=t/H$,

~~~math
       t|D|\ll t+\lambda\left(b^{-4}H^{-2}G^{-2}
                         + L^3 H^{2a-2}K^{-2}\right)
          \ll_C \eta H^{2\epsilon}.                               \tag{5}
~~~

Indeed the two powers of $H$ after taking out $\eta$ are $6\kappa-\epsilon$ and $2a-5\epsilon$ before logarithms. Mark every position with another occurrence at a distance in $D$, including repeats. As before, the entropy of all marks is $`O_C(nt/L^2)`$.

In each suffix write $`Y=\sum_{j=1}^l N_j\alpha^j`$ and $`W_f=\sum_{j=1}^l f(j)(N_j-t)`$ for any observable scalar or vector list $f$. At the observation $`Y+N_0`$ test the centered reading against $f(0)$, so under $`N_0=1`$ the error vector is $`W_f`$. Use the following tolerances in absolute value or norm,

~~~math
 \begin{array}{c|c}
          f(i) & \text{tolerance}\\ \hline
          v_i & H^\kappa/4
          \\ Q u_i& c b^4\Delta
          \\ g_{b/2}(i)&G
          \\ g_{1-4z}(i)& zK\quad\text{for each }z .
 \end{array}
~~~

Require also that no position of $`E_b\cap[1,l]`$ be marked. Given $`N_0=1`$ the total failure probability is $`O_C(\eta H^{2\epsilon})`$. Indeed the mark test costs $`O(t|E_b|)`$, the first two rows cost

~~~math
           O\left(\lambda H^{-2\kappa}
                    +\lambda b^{-24}\Delta^{-6}\right)
~~~

by the frame bound and (4)'s rank estimate. The remaining rows cost at most the right side in (5) by the same $\ell^2$ estimate as for $D$.

In the separate early-site comparison take the positive indices in $`P_{y_0}`$ and the first $\lceil 4K\rceil$ positive indices of each $`P_{2z}`$, restricted to the suffix. There are $O(KL)$ sites. The [comparison (9)](sparse-recovery-by-recording-pairs-at-exceptional-distances.md#recording-the-exceptional-occurrences) gives error at most

~~~math
                O(tKL\lambda\ln(\mathrm e/t))
                   \ll_C t\sqrt\eta/L^3 .
~~~

Here $K T/H=H^\epsilon$. The overlap estimate only uses the unit and does not require the tests to be independent.

### One occurrence close to the origin in the projection

It remains to bound false positives with no early occurrence. Suppose there is an occurrence at $i\ge1$ with $`v_i\ge 1-H^\kappa`$. Choose $z$ with $`z\le 1-v_i\le 2z`$. Then

~~~math
       g_{1-4z}(0)-g_{1-4z}(i)\ge 2z\,r_{P_{2z}}(i)\ge 8zK,
        \qquad r_E(i)=|E\cap[0,i)|.
~~~

This is [the one-index estimate (5)](sparse-recovery-by-recording-pairs-at-exceptional-distances.md#two-tests-from-one-list-of-coefficients) with the positive part above $1-4z$. Also $`i+P_{4z}\subseteq P_{16z}`$ by applying contraction and the triangle inequality in the isometric dilation. In detail the distance at $i+h$ in the dilation is at most $\sqrt{4z}+\sqrt{8z}$, whose square is below $32z$.

After weighting by $`N_i`$ and removing one occurrence, the residual $`W_g`$ at $`g=g_{1-4z}`$ must exceed $6zK$. Every site with $`|g(j)|>B=zK/(10^4L)`$ is vacant in the residual word since $j-i\in D$ and $i$ was unmarked. Their centering costs at most $`t\sum_j g(j)^2/B=o(zK)`$ by (5)'s estimates. On the remaining sites the log moment generating function at $s=3\ln(1/t)/(zK)$ is at most

~~~math
      O(t s^2 e^{sB}\sum_j g(j)^2)=o(1).
~~~

Indeed $t\sum g(j)^2/(zK)^2\ll\eta H^{2a-5\epsilon}$, and $e^{sB}=t^{-3/(10^4 L)}$ costs at most an absolute constant times $\eta^{-3/(10^4 L)}$. Thus even a deviation of $2zK$ costs $O(t^6)$. The factor from removal is $t$, and summing over the $O(1/H)$ positions and the thresholds is harmless.

### Two occurrences further away

If there is no such near occurrence, there must be two occurrences in $`E_b`$ except at probability $O(t^3)$. Otherwise the centered sum for $`v_i<b`$ must exceed $H^\kappa/2$. As in [the two-occurrence tail bound](sparse-recovery-by-recording-pairs-at-exceptional-distances.md#controlling-false-positives), at $s=\ln(1/t)/(4b)$ the log moment generating function is $O(t^{3/4}/(Hb^2))=o(1)$.

Remove a pair of occurrences, at $`i<j`$ as the marks forbid repetitions. This costs $t^2$ per pair. By [the two-index estimate (6)](sparse-recovery-by-recording-pairs-at-exceptional-distances.md#two-tests-from-one-list-of-coefficients) with cross threshold $G$, the test for $`g=g_{b/2}`$ requires

~~~math
          (b/2)r_{E_b}(i)\le |W_g|+O(G/b).
~~~

Consequently for a fixed residual word the number of possible $i$ is $`O(|W_g|/b+G/b^2)`$, of expectation $`O_C(G/b^2)`$ by (5)'s variance calculation. For each such $i$, the test for $Q$ puts $`Qu_j`$ in one ball of radius $c b^4\Delta$. Thus (4) bounds the number of $j$ by $\Delta/H$. The error for pairs is at most

~~~math
        O_C(t^2 G\Delta/(Hb^2))
             \ll_C t\eta H^{1/24-7\kappa-\epsilon}.
~~~

This second count is needed even though the first index is already restricted by rank.

Combining the tests gives a probability of error $`O_C(t\sqrt\eta/L^3)`$ for positivity, allowing $O(t^2)$ for repeated counts at zero. The [entropy and resampling argument](sparse-recovery-by-recording-pairs-at-exceptional-distances.md#entropy-and-resampling) proves (1) and the fixed-count estimates at this new $T$.

## The progression and its step

Suppose (3) holds. Put $`M=\max P_y`$ and $`q=\gcd P_y`$, so $M\ge1$. Telescoping the squared norm gives

~~~math
             \sum_{j=0}^M v_j^2\ll y/H,                              \tag{6}
~~~

because $`\|u_M\|\ge 1-y`$ and $y/H\to\infty$. The isometric dilation gives a translation invariant distance between indices $`d(i,j)=\sqrt{2(1-v_{|i-j|})}`$, allowing zero distances. In particular an integer combination of members of $`P_y`$ with sum of absolute coefficients $r$ has distance at most $r\sqrt{2y}$ from zero. Use the triangle inequality on nonnegative translates of the path to see this for either sign.

Pass to the group generated by $`P_y`$ modulo $M$, of order $N=M/q$. Use the residues of $`\pm P_y`$ as generators. Every element within $r$ steps of zero has representative in $[0,M)$ given by at most $2r+1$ signed terms from $`P_y`$, since reducing the sum subtracts at most $r+1$ copies of $M$. For $r\le c/\sqrt y$ the representative has $`v_j\ge 1/2`$. Thus by (6) these balls have size $O(y/H)$.

On a shortest path out to distance $r$, the balls of radius one about every third vertex are pairwise disjoint. Each contains at least $`|P_y|-1`$ residues. Using the ball bound at $r+1$ forces $r\ll H^{-a}$ for $r+1\le c/\sqrt y$. Since $H^{-a}=o(1/\sqrt y)$, the entire group has diameter $O(H^{-a})$. This proves

~~~math
   \boxed{\begin{gathered}
         H^a y/H\ll N\ll y/H,\qquad P_y\subseteq\{0,q,\ldots,Nq\},
         \\ 1-v_{qj}\ll \rho=y H^{-2a}\qquad (0\le j\le N).
   \end{gathered}}                                                    \tag{7}
~~~

The bound for $j=N$ uses the definition of $M$.

## From the progression to the roots

Let $B$ be the finite Blaschke product on the contracting roots with $B(0)=\gamma=e^{-H}$. On the circle in turns put

~~~math
        F(x)=|1-B(e^{2\pi\mathrm i x})|^2,\qquad
        d\nu(x)=\frac{F(x)}{2(1-\gamma)}\,dx.
~~~

By [the projection and Fourier identities](../2026-12-19/a-grid-piece-from-a-large-fourth-moment.md#from-the-projection-to-additive-energy), $\nu$ is a probability measure with real Fourier coefficients $`\widehat\nu(j)=(1+\gamma)v_j/(2\gamma)`$ for $j\ge1$. From (7),

~~~math
  \int \min(1,N^2\|qx\|_{\mathbb R/\mathbb Z}^2)\,d\nu(x)\ll\rho .
~~~

Indeed the integrand is bounded by a constant times the mean of $1-\cos(2\pi jqx)$ for $1\le j\le N$. For distances at most $1/N$ use the first half of the indices, and beyond $1/N$ use the geometric series.

Take $`W=C_1\sqrt\rho/N`$ with a sufficiently large absolute $`C_1`$. On the union of arcs $`I_b`$ of radius $W/q$ centered at $b/q$ the mass of $\nu$ is at least $9/10$. Note $W\ll H^{1-2a}/\sqrt y\le H^{5/6-\epsilon-2a}$ up to an absolute factor. A separate bound comes from the early coefficients in (6),

~~~math
                 \sum_{b\bmod q}\nu(I_b)^2
                      \ll \frac{y}{HM}\ll\frac{H^{-a}}q .             \tag{8}
~~~

To see this, integrate the nonnegative Fejér kernel of order $M$, normalized to have integral one, against $d\nu(x)d\nu(x')$ at $x-x'$. The Fourier series gives an upper bound $O(y/H)$ by (6). For two points in the same arc the kernel is at least $cM$, since $MW/q=NW=o(1)$.

Enlarge the radii to $`C_2W/q`$, where $`C_2`$ is a large absolute constant. Discard cells whose enlarged arc contains log mass greater than $`C_3H^{1-a}/q`$ in contracting roots. At most $`qH^a/C_3`$ cells are discarded. By (8) and Cauchy–Schwarz they cost at most $1/10$ in $\nu$ mass on the original short arcs when $`C_3`$ is large.

Take the roots in the retained enlarged arcs. They carry $\gg H$ mass. Indeed on the union $I$ of the retained short arcs the [boundary estimate (5)](../2026-12-19/a-grid-piece-from-a-large-fourth-moment.md#returning-from-the-boundary-to-the-zeros) for the product $`B_{\rm far}`$ on all other roots gives

~~~math
                \int_I |1-B_{\rm far}|^2\ll H/C_2 .
~~~

For clarity the proof with these two radii bounds the total variation of $`|1-B_{\rm far}|^2`$ over retained arcs of radius $`C_2W/(2q)`$ by $`O(qH/(C_2 W))`$ by integrating the individual factor derivatives. The global integral is at most $2H$. Bound the value in each short arc by the mean on the corresponding intermediate arc plus its variation, then multiply by the short arc length and sum. This gives the claimed estimate. Normalize both factors to be positive at zero. Since $`\int_I F\gg H`$, for $`C_2`$ large the other factor has squared distance from one of integral $\gg H$. Its total integral of that squared distance is at most twice the selected log mass. The retained set respects conjugation, proving (2).

## Narrower cells and many roots in each

Take $\xi=1/1000$. In fact if we allow the recovery alternative (1), we can require the stronger conclusions

~~~math
 \boxed{\begin{gathered}
   \|q\theta_z\|_{\mathbb R/\mathbb Z}\le H^{1-\xi},\qquad
      q h_z\le H^{1+7/50}\quad\text{for every selected root},
   \\ H^{1+\xi}\le q\sum_{b(z)=b} h_z\ll H^{1-a}
                             \quad\text{in each occupied cell}.
 \end{gathered}}                                                     \tag{9}
~~~

In particular each occupied cell now needs at least $H^{-139/1000}$ selected roots. The selected mass is still $\gg H$.

### A test for angular displacement

In (3) take $y$ to be the largest scale in the stated range with the displayed inequality. It exists since the conditions use closed thresholds and only finitely many indices enter. Run the preceding suffix argument with just the dyadic scales $z=2^k y$ up to $H^\kappa$. It treats all positions with $`1-v_i>y`$, including the case where the scale list is empty and the two-occurrence test applies. Indeed the bounds involving $`P_{16z}`$ use only larger scales, so they hold by maximality. The early comparison uses the first $\lceil4K\rceil$ positive indices of each $`P_{2z}`$ and can also include the first $\lceil 10K\rceil$ positive multiples of $q$.

To see precisely how the cases are used, on a word passing with no early occurrence, first treat any occurrence in $`P_y`$ as below. If none occurs but some $`1-v_i\le H^\kappa`$ occurs, use the corresponding scale $z$ and the one-occurrence bound. Otherwise use the two-occurrence bound.

If the selected roots violating the angular bound in (9) have mass at least $H^{1+\xi/2}$, take one sign and one dyadic range of angular displacements of mass $h'\gg H^{1+\xi/2}/L$. Say in radians the signed displacements $`w_z`$ from the grid after multiplication by $q$ are between $W$ and $2W$ in magnitude, with common sign. Then

~~~math
      W\gg H^{1-\xi},\qquad W\ll H^{1-2a}/\sqrt y,\qquad NW=o(1).
~~~

We describe a real additive reading $f(i)$ for the powers with

~~~math
 \begin{gathered}
       f(0)=0,\qquad f(qj)\ge jW/2\quad(1\le j\le N),
       \\ \sum_{d\in\mathbb Z}
          \max_{0\le j\le N}|f(d+qj)|^2\ll 1/h',
                \qquad f(i)=0\quad(i<0).
 \end{gathered}                                                       \tag{10}
~~~

The zero extension here concerns only the coefficient list.

Use the [continuous Gram coordinates](../2026-12-19/the-critical-pressure-from-a-moving-gaussian-covariance.md#coordinates-at-the-grid-spacing) over the complex numbers on these roots. In each cell $b$ write the diagonal entries of $`D_b`$ as $`qh_z-\mathrm i w_z`$, so that $`z=e^{2\pi\mathrm i b/q}e^{-(qh_z-\mathrm i w_z)/q}`$. Put

~~~math
  G_b=\int_0^\infty e^{-rD_b}\mathbf1\mathbf1^*e^{-rD_b^*}\,dr,\quad
  A_b=G_b^{-1/2}D_bG_b^{1/2},\quad e_b=G_b^{-1/2}\mathbf1.
~~~

Let $A$ be their direct sum in this subsection and $`e(s)=(e^{2\pi\mathrm i bs/q}e_b)_b/\sqrt{2qh'}`$. Then $e(s)$ is a unit vector, $`A_b+A_b^*=e_be_b^*`$ and $`\|A\|\ll W`$ by (2). In a unitary upper triangularization the diagonal squared components of $`e_b`$ are $`2qh_z`$ in the order of the eigenvalues. The strictly upper entries of $`A_b`$ agree with those of $`e_be_b^*`$, hence their contribution to $`e_b^*A_be_b`$ is real. It follows that $`|\Im(e(0)^*A e(0))|\ge W`$. Take $f(i)$ to be the imaginary part of

~~~math
                     e(0)^* e^{-(i/q)A} e(i\bmod q)
~~~

with the sign giving positive derivative at zero along multiples of $q$. This is observable by linear combination of the root evaluations. The Taylor error for $f(qj)$ is $O((jW)^2)$, proving the first line in (10).

For the second line, for any vector $w$ write $`F_s(r)=w^* e^{-rA}e(s)`$. Orthogonality and the Gram integral give

~~~math
 \sum_{s\bmod q}\int_0^\infty |F_s(r)|^2\,dr
            =\|w\|^2/(2h'),\qquad
 \sum_s\int_0^\infty |F_s'(r)|^2\,dr\ll W^2\|w\|^2/h' .
~~~

At the points $r=l+s/q$ for integers $l\ge0$, each absolute square is bounded by its integral on $[r,r+1]$ plus the integral of $`2|F_s F_s'|`$ there. To take the maximum over the next $N$ steps add the same variation on $[r,r+N]$. For $`-N\le l<0`$ the possible nonnegative points start at $s/q$. Bound their absolute squares by the integral on $[0,1]$ and the variation on $[0,N+1]$. For these negative starts replace the repeated first integral by $N$ times the variation on $[0,\infty)$, since $`F_s`$ tends to zero. Summing and using Cauchy–Schwarz bounds the result by $`O((1+NW)\|w\|^2/h')`$. This gives (10) with $w=e(0)$.

Add $f$ to the tests with tolerance $WK$, and add to $D$ both signs of each distance where the maximum in (10) exceeds $WK/(10^4L)$. The additional mark and variance costs before taking entropy are bounded by

~~~math
               O\left(\frac{t L^2}{h'W^2 K^2}\right)
                         \ll \eta L^3 H^{3\xi/2-5\epsilon}.
~~~

If a positive position of $`P_y`$ is occupied and is outside the early list, it is some $qj$ with $`10K<j\le N`$. Removing one occurrence forces a residual fluctuation of magnitude at least $4WK$. Every coefficient of magnitude above $WK/(10^4L)$ is excluded by the mark test on this occurrence. The same centering estimate and exponential moment bound as in the one-occurrence argument apply with $zK$ replaced by $WK$ and (10) replacing the bound on $\sum g^2$. This proves (1) in this case. Otherwise discard the violating roots at cost $o(H)$.

### Cells containing an individual root of appreciable weight

Among the remaining cells, suppose at least $q H^{1/100}$ cells each contain some root with $`qh_z>H^{1+7/50}`$. Choose one in each. By (2) we can retain $\gg qH^{1/100}/L$ choices with $`qh_z`$ in a common interval $[h,2h]$, $h\ge H^{1+7/50}$. Apply [the partial grid theorem (2)](sparse-recovery-on-a-partial-angular-grid.md#reading-the-counts) at $m=q$ with density $\sigma\gg H^{1/100}/L$ and $R=\max(1,2\pi H^{1-\xi}/h)$. Its allowed mean is at least

~~~math
   \frac{h\sigma^5}{\max(R,\sigma^{-1})^3\ln^{110}(1/h)}
                 \ \gg\ H^{1+7/50+5/100+3(7/50+\xi)}/L^{115}
                 \ \gg\ T .
~~~

The ratio to $T$ tends to infinity. This gives (1) at every required width and mean.

Otherwise delete these cells. Their log mass is $O(H^{1+1/100-a})$ by (2).

### An upper bound on mass in every short arc

We can impose another condition simultaneously in every remaining cell using [approximate evaluations from a cluster](sparse-recovery-on-a-partial-angular-grid.md#approximating-an-evaluation-from-a-cluster). With $`r_0=H^{1+7/50}`$, for every arc $J$ of radius $r/q$ radians in that cell require

~~~math
                q\sum_{z:\arg z\in J} h_z\le 2 H^{-\xi}r
                              \qquad (r\ge r_0).                     \tag{11}
~~~

This concerns the selected roots. For $r\ge H^{1-\xi}$ the bound holds automatically by (2). Otherwise round $r$ up to the next member $h$ of the sequence $`2^j r_0`$ for integers $j\ge0$. Failure implies a cluster of radius $h/q$ with scaled mass above $H^{-\xi}h$.

If at least $qH^{1/100}$ cells fail, a common $h$ works in $\gg qH^{1/100}/L$ cells. Take one target point per such cell, at its cluster center with modulus $e^{-h/q}$. The centers are within $O(H^{1-\xi}/q)$ radians of the grid. Since the individual scaled log masses are at most $`r_0\le h`$, the [Blaschke factor calculation](sparse-recovery-on-a-partial-angular-grid.md#a-consequence-for-many-thin-roots) gives product modulus $\le\exp(-cH^{-\xi})$ at each target using the actual roots. This suffices for the approximation condition (17) there whenever $H^2\le t\le CT$. The partial grid estimate applies as above with $R=\max(1,O(H^{1-\xi})/h)$ using a sufficiently large fixed constant and the same permitted mean lower bound. For smaller $t$ use [unconditional recovery](sparse-recovery-by-recording-pairs-at-exceptional-distances.md#how-many-occurrences-the-sum-determines). Thus we get (1).

In the other case discard the failing cells, at cost $O(H^{1+1/100-a})$. Finally delete cells with remaining mass below $H^{1+\xi}/q$, losing at most $H^{1+\xi}$. All these deletions respect conjugation. We have retained $\gg H$ mass and all the properties of (9) and (11).

## Covering all but a vanishing fraction of the mass

With a smaller improvement in the exponent there is a simultaneous conclusion. Set $\nu=\epsilon/4$. At mean $`0<t\le C H^{5/3-\epsilon/2}`$ either (1) holds uniformly, or one can partition all but at most $H^{1+\nu}$ of the contracting log mass into $O(L)$ disjoint sets of roots. Each set obeys (9) and (11) with its own grid, with the parameter $H$ in those conditions replaced by some $`H_0`$ between $H^{1+\nu}$ and $H$.

Indeed the proof applies to any conjugation-invariant subcollection with log mass $`H_0`$ in that range, observing the original sum at $\alpha$. The frame identities use the space of the subcollection and $`1-e^{-2H_0}`$. Every linear test there is still available. The prescribed shift bound for $\alpha$ costs $O((t/H)\ln(\mathrm e/t))$, which is at most the bound needed with $`H_0`$. The partial grid and approximate evaluation arguments apply unchanged to the selected readings. For $`t<H_0^2`$ in the approximate evaluation argument one can use unconditional recovery at the original unit since $`H_0^2\le H^2`$. Finally

~~~math
                 (1+\nu)(5/3-\epsilon)<5/3-\epsilon/2 .
~~~

Thus if (1) is unavailable at the indicated means, take the structured alternative on the remaining roots, removing at least a fixed fraction of their current total log mass each time. Stop at the stated residual mass. The same proof applies separately to the inverse expanding roots by reversing the word.

## What a failure on the prime cycle would require

In the [prime cycle test](sparse-recovery-by-recording-pairs-at-exceptional-distances.md#a-test-in-the-prime-cycle) replace the sample size by

~~~math
                  j=\min\{n,\lceil Cn s^{5/3-\epsilon}\rceil\}.
~~~

Here $s$ is the log count of ordinary sums divided by $n$. On long reductions of any sequence of units with $H\to0$ for which the simultaneous conditions (7), (9) and (11) fail, the same argument gives $`R_j\ll_C L_s^{-2}`$. In particular if a lower bound $`R_j\ge c/L_s`$ holds on all sufficiently large prime inputs but uniform exponential growth fails, **every** sufficiently small unit must admit the progression (7) and the same grid with (9) and (11). This uses the freedom to take arbitrarily long reductions of each unit along the sequence.

There are two outstanding issues in this approach. The asserted lower bound for $`R_j`$ has not been established, and the proof gives no recovery estimate at this new rate when a substantial fraction of the mass is distributed among very light roots as in (9) and (11).
