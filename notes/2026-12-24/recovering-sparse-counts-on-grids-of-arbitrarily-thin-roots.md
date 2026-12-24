# Recovering sparse counts on grids of arbitrarily thin roots

## One band of small radial displacements

We give a sufficient condition for recovery in the [many-root alternative (9)](an-arithmetic-progression-for-obstructions-to-sparse-recovery.md#narrower-cells-and-many-roots-in-each). It works even if the individual radial displacements are smaller than every power of the total log measure. It uses angular separation at the scale of those displacements.

Let $H>0$ be sufficiently small, $L=\ln(1/H)$ and $W=10H^{0.999}$. Use radians for all angles and shortest circular distance for their differences. Let $q\ge1$ be an integer and let a set $S$ of $D$ distinct points in the open disk satisfy

~~~math
 \begin{gathered}
 z=\exp\big(\mathrm i\theta+2\pi\mathrm i b_z/q
                    +\mathrm i\omega_z/q-h_z\big),\qquad
        b_z\in\{0,\ldots,q-1\},\qquad |\omega_z|\le W,
 \\ \rho\le h_z\le2\rho,\qquad q\rho\le H^{1.14},\qquad D\rho\ge H^{1.01},
 \qquad
         |\arg z-\arg z'|_{\rm circ}\ge \rho\quad(z\ne z').
 \end{gathered}                                                       \tag{1}
~~~

The center $\theta$ is arbitrary. Let $N$ consist of $n$ independent Poisson counts $`N_j`$ of mean $t$ for the integers $`0\le j<n`$. Set $`Z_S=(\sum_j N_jz^j)_{z\in S}`$.

**Theorem.** Uniformly in $n$, the grid and $S$, in nats,

~~~math
       \boxed{\displaystyle
          \mathsf H(N\mid Z_S)\ll nt/L^2
                       \qquad (H^2\le t\le H^{1.45}).}               \tag{2}
~~~

If $S$ consists of conjugates of a nontorsion unit of log Mahler measure $H$, the same holds at its single algebraic reading for **all** $`0<t\le H^{1.45}`$ by [unconditional recovery below the stated range](sparse-recovery-by-recording-pairs-at-exceptional-distances.md#how-many-occurrences-the-sum-determines). Inverse expanding conjugates work after word reversal. As in [the fixed-count argument](counting-possible-replacements-of-one-sparse-digit-at-once.md#every-position-at-fixed-sample-size), for $j\le nH^{1.45}/8$ uniform draws with replacement, the sum at the unit then gives conditional count entropy $O(j/L^2)$ and expected posterior variance $O(j/(nL^2))$ at every site. The same conclusions hold in a prime field whenever equality of the readings lifts to the unit.

Two features of the argument handle small $\rho$. The number of tested time intervals grows like $1/\rho$, but the fraction of directions lost to earlier unknown positions can be bounded at all times together. To separate two neighboring times in a residue class we use the spread of the angles. The radial difference alone can be arbitrarily small.

## Preparing the set

First pass to a most populated interval of length $\rho L^{-6}$ in $[\rho,2\rho]$ and call its lower endpoint $\rho$ again. Thus $`h_z/\rho\in[1,1+L^{-6}]`$, the angular separation is at least $\rho/2$ and $q\rho\le2H^{1.14}$. With the new $D$, the quantity $\tau=D\rho$ is at least $H^{1.011}$ for sufficiently small $H$.

We can arrange

~~~math
  \tau\ge H^{1.012},\qquad
  \left|\frac1D\sum_z e^{2\pi\mathrm i b_z r/q}\right|
                            \le 1-H^{0.03}\quad(q\nmid r).            \tag{3}
~~~

Indeed while $\tau\ge H^{1.012}$, the mass of any one label $b$ in the uniform distribution is at most $C W/(q\tau)\le C H^{-0.013}/q$ by separation. If (3)'s phase bound fails, $99/100$ of the terms lie on an arc of length $O(H^{0.015})$ by the squared distances to the direction of the mean. The phases are on a grid of order $d=q/\gcd(q,r)\ge2$, each of mass at most $C H^{-0.013}/d$. Hence

~~~math
               0.99\le (1+O(dH^{0.015})) C H^{-0.013}/d,
~~~

so $d\ll H^{-0.013}$ and the arc contains only one phase. Keep its residue class modulo $d$, divide $q$ by $d$, adjust $\theta$ and divide all remaining $`\omega_z`$ by $d$. Separation is preserved. Each step retains at least $99/100$ of the mass $\tau$. The number of steps is at most $`1+\log_{1.98}(C H^{-0.013})`$. Indeed every retained label belongs to a single old label, and the ratio of its updated probability to $1/q$ decreases by a factor of at least $1.98$ at each step. This ratio is initially at most $C H^{-0.013}$ and its maximum over current labels is always at least one. Since $`0.013|\ln0.99|/\ln 1.98<0.001`$, $\tau$ stays above the required threshold and (3) follows.

## Column estimates

For real $s$ and $`0\le r<q`$ put

~~~math
  F_r(s)=D^{-1/2}
    \left(e^{2\pi\mathrm i b_z r/q}
               e^{(\mathrm i\omega_z-q h_z)s}\right)_z,\qquad
  A(s)=\|F_r(s)\|,\qquad \psi_r(s)=F_r(s)/A(s).
~~~

Thus at a position $j$, putting $s=j/q$ and $r=j\bmod q$, the observation column divided by $\sqrt D$ is $`e^{\mathrm i j\theta}F_r(s)`$. We use complex inner products. Set

~~~math
     U=L^4,\quad \Delta=\lceil H^{-0.96}\rceil,\quad
     \epsilon=H^{-0.95},\quad d_0=H^{0.08}.
~~~

On $0\le s\le U/(q\rho)$ the component magnitudes of $`\psi_r(s)`$ lie between $1/(2\sqrt D)$ and $2/\sqrt D$. Also $e^{-q\rho s}/2\le A(s)\le e^{-q\rho s}$ and $-(\ln A)'$ is between $q\rho$ and $2q\rho$.

We need three estimates.

**A sum over all times.** For every unit vector $w$,

~~~math
      \sum_{j\ge0}|\langle w,F_{j\bmod q}(j/q)\rangle|^2\ll1/\tau.
                                                                         \tag{4}
~~~

By duality use a polynomial $P$ of squared coefficient norm one. The disks about the points of radius $\rho/10$ are disjoint and lie in an annulus of width $O(\rho)$ inside the disk. The mean value inequality and the bound one for the circular mean of $`|P|^2`$ give $`\sum_z |P(z)|^2\ll1/\rho`$. This proves (4) after normalization. On restricting $`j\ge j_*`$ the right side gains a factor $`e^{-2\rho j_*}`$ by shifting the exponents. On restricting to $`j<U/\rho`$, the estimate for the normalized directions is

~~~math
     \sum_{0\le j\lt U/\rho}
                  |\langle w,\psi_{j\bmod q}(j/q)\rangle|^2
                      \ll U^2/\tau.                                   \tag{5}
~~~

Apply the disk argument to $z e^{\rho(1-1/U)}$ using disks of radius $\rho/(10U)$. The normalization remaining on the indicated interval is bounded by an absolute constant.

**Separation at a distance.** Consider integer positions $j,k$ in $[0,U/\rho)$ whose scalar times $s=j/q$, $s'=k/q$ differ by at least $\epsilon$, with $`|j-k|\le H^{0.04}/\rho`$. Then

~~~math
          |\langle\psi_{j\bmod q}(s),\psi_{k\bmod q}(s')\rangle|
                                     \le 1-c d_0^2.                   \tag{6}
~~~

In fact set $`l=|j-k|`$. For any direction, the number of points with $l\arg z$ within $`d_0`$ of that direction is at most

~~~math
                        C(lW+q)(1+d_0/(l\rho)).
~~~

There are $O(1+lW/q)$ relevant arcs in each grid cell, each of length $`O(d_0/l)`$, and we have angular separation $\rho/2$. Dividing by $D$ gives

~~~math
   O\big((H^{0.04}W+q\rho+d_0(W+\epsilon^{-1}))/\tau\big)=o(1).
~~~

Since each absolute product of normalized components is at least $1/(4D)$, the real part after rotating to the best direction loses at least $`c d_0^2`$ from the sum of the absolute products, which is at most one.

For $`|s-s'|\le2\epsilon`$ and different residues the same conclusion holds. First compare the two rows at the same time. By (3) and the lower bound on the squared component weights there is a gap $H^{0.03}/4$. Changing one time by $2\epsilon$ costs $O(W\epsilon)=o(H^{0.03})$ by differentiating the normalized column.

**Separation within one residue and bin.** On a time interval of length at most $\Delta$, for any one row and two times $s,s'$ therein,

~~~math
 \min_{|\zeta|=1}
       \|\psi_r(s)-\zeta\psi_r(s')\|\ \gg\ H^{1.02}|s-s'| .            \tag{7}
~~~

Indeed for any real $y$ at most $C(q+H^{1.02}/\rho)=o(D)$ points have $`|\omega_z-y|\le H^{1.02}`$, by the angular separation and $q\rho\le2H^{1.14}$. The mean squared difference of two independent displacements is thus $\gg H^{2.04}$. Since $W\Delta=o(1)$, the normalized phases at time difference $s-s'$ have mean squared pairwise chord distance $`\gg H^{2.04}|s-s'|^2`$. The component lower bound passes this to the claimed distance. More explicitly, $`|ae^{\mathrm i u}-be^{\mathrm i v}|^2\ge ab|e^{\mathrm i u}-e^{\mathrm i v}|^2`$ for nonnegative $a,b$, and mean squared distance to any fixed phase bounds half the pairwise mean squared distance below.

## Blocks, time bins and exceptional projections

Take blocks of length

~~~math
                   n_0=q\Delta\lfloor U/(q\rho\Delta)\rfloor.
~~~

It suffices to prove (2) on multiples of this length by [concatenation](sparse-recovery-on-a-partial-angular-grid.md#dividing-the-word-and-the-time-interval). At each block use the chain rule with earlier blocks known, subtract them and shift the powers back to index zero. Divide the block into bins of length $q\Delta$ sites. In each bin the time $s=j/q$ lies in an interval of length $\Delta$. Give all counts in the last $\lceil 30L/(q\rho\Delta)\rceil$ bins and remove their columns. This costs $`O(n_0t/L^2)`$ by the geometric entropy bound, since $q\rho\Delta\ll H^{0.18}$ and the disclosed fraction is $O(L/U)$. Subsequent blocks remain as independent noise.

A slot $a$ consists of one of the $q$ residues in one of the undisclosed bins. It has $\Delta$ positions and expected count $t\Delta$. Write $`J_a`$ for those positions, $`I_a`$ for the time interval of its bin and $r(a)$ for its residue. Let $`S_a`$ be the span of the Taylor coefficients of $`F_{r(a)}`$ around the first time of the slot through order $\lceil1000U\rceil$. It has dimension $O(U)$. For any unit $w$, with $`E_j`$ denoting the Taylor error at each position, we have

~~~math
      \sum_j|\langle w,E_j\rangle|^2\ll e^{-100U}/\tau,\qquad
                            \max_j\|E_j\|\le e^{-100U}.                \tag{8}
~~~

Here and below the sum over $j$ in a slot calculation uses the undisclosed part of the block. For each Taylor order $l$, pair with $w$ after transferring the diagonal multiplier $`(\mathrm i\omega_z-qh_z)^l`$ to that vector. Each anchor occurs $\Delta$ times, so (4) bounds the square root of the sum by $O(\sqrt{\Delta/\tau})(2W\Delta)^l/l!$. Sum the tail and use $W\Delta=o(1)$ and $\ln\Delta=O(L)$. The norm bound follows from the same series.

For an orthogonal projection $P$ of rank $d$ put

~~~math
   B_a(P)=\sup_{s\in I_a}
        \left(\|P\psi_{r(a)}(s)\|^2+W^{-2}\|P\psi_{r(a)}'(s)\|^2\right).
~~~

We claim

~~~math
                      \sum_a B_a(P)\ll \frac{dU^2}{\tau\Delta}.        \tag{9}
~~~

Indeed for a unit vector $w$, at any one position $j$ of a slot expand from its normalized column to all times in the same bin. The normalization ratio $A(j/q)/A(s)$ is bounded by two. With $`D_0`$ diagonal of entries $`(\mathrm i\omega_z-qh_z)/(2W)`$, the supremum of the scalar product with $w$ is bounded by

~~~math
        2\sum_{l\ge0}\frac{(2W\Delta)^l}{l!}
              |\langle w,D_0^l\psi_{j\bmod q}(j/q)\rangle| .
~~~

For the derivative divided by $W$ use also the same sum with the power increased by one, up to absolute constants, since $`|A'/A|\le2q\rho`$. As $`\|D_0\|\le1`$, squaring and summing over all $j$ costs $O(U^2/\tau)$ by (5) and the triangle inequality. Divide by $\Delta$ and sum over an orthonormal basis of the range of $P$. This proves (9).

Call a slot bad if $`B_a(P_a)>H^{0.34}`$, where $`P_a`$ projects onto the sum of $`S_b`$ for occupied slots in earlier bins. We also use the same definition with $`P_a`$ taken over **all other** occupied slots. In both cases $`P_a`$ is independent of the counts in $a$. It is bounded by the projection onto the spaces of all occupied slots, of mean rank $`O(Un_0t)`$. By (9), the total expected count in bad slots in either experiment is

~~~math
     t\Delta\sum_a\Pr(B_a(P_a)>H^{0.34})
                 \ll n_0 t\,\frac{tU^3}{\tau H^{0.34}}
                 \ll n_0t/L^5 .                                      \tag{10}
~~~

Here $t/\tau\le H^{0.438}$. This summation over all times avoids any dependence on the number of bins per residue.

## Recovering the slot counts

Use the chain rule on bins in order. Give each bin's slot counts, and give the positions of the occurrences in any slot with count at least two. The latter additional cost is $`O(n_0t^2\Delta L)`$ by the second factorial moment, since each position costs at most $\ln\Delta$. Conditional on this information from earlier bins, the positions of their single occurrences are independent and uniform within their slots.

For each slot $a$ in the next bin use the earlier-bin choice of $`P_a`$ above and put $`Q=I-P_a`$. Subtract the known positions, the conditional means from earlier slots, and the original means of the current and later slots and later blocks. Call the normalized reading after subtraction $Y$, with the same $1/\sqrt D$ scaling as for the columns. Given the earlier information the residual $`Y_{\rm ext}`$ from earlier slots and later blocks satisfies

~~~math
    \mathbb E|\langle Qw,Y_{\rm ext}\rangle|^2
                           \ll \tau^{-1}e^{-2U}                       \tag{11}
~~~

for every unit $w$ chosen given that information. Indeed $Qw$ annihilates the earlier Taylor spaces, so (8) bounds the conditional variance there. For later blocks use (4) with $`j_*=n_0`$ and $`\rho n_0\ge U-1`$.

In a bad slot predict zero. In a good slot let $`s_*`$ be the right endpoint of $`I_a`$ and form

~~~math
                  M_a=\max_{j\in J_a}
                  |\langle Q\psi_{r(a)}(j/q),Y\rangle|/A(s_*).
~~~

Predict one if $`M_a\ge1-c_0 d_0^2`$, otherwise zero, for a sufficiently small absolute $`c_0>0`$. The contribution of $`Y_{\rm ext}`$ to this maximum is at most $`c_0d_0^2/10`$ except at probability $O(e^{-50L})$ by (11), the guard bins, $`A(s_*)\ge e^{-U+30L}/2`$ and a union bound over $\Delta$ positions.

Consider one occurrence in a remaining slot. Its uncentered contribution has the following bounds.

* In $`J_a`$, test at that position itself. The result is at least $1-H^{0.34}$.
* For $`|j-k|\le H^{0.04}/\rho`$ between the tested position $j$ and the occurrence $k$, (6) gives a maximum per test of $`1-3c_0d_0^2`$ except for positions in the same row in the **next** bin with $`0\le k/q-s_*\le\epsilon`$, or the slot itself. Indeed dropping $`P_a`$ changes the inner product by at most $`H^{0.17}=o(d_0^2)`$ and the amplitude ratio is at most $`\exp(2q\rho\Delta)=1+o(d_0^2)`$.
* Beyond this distance the later occurrence has amplitude ratio at most $\exp(-H^{0.04}+2q\rho\Delta)$, also giving the desired gap.

The next-bin exceptions contribute at most $`O(n_0t\epsilon/\Delta)`$ to the total error over all slots. We describe how to control the other occurrences simultaneously within a slot.

Write $`c_{kj}`$ for the complex response at test $j$ to an occurrence at $k$, including its phase and the normalization by $`A(s_*)`$. Uniformly over the earlier information,

~~~math
          \sum_k \max_{j\in J_a}|c_{kj}|^2\ll 1/\tau                   \tag{12}
~~~

where $k$ ranges over the current and later slots. To see this, expand the test vector within $`I_a`$ as in (9) from the first time of the slot, applying $Q$ to every Taylor direction. Each such direction has norm at most one, so the tail form of (4) applies starting at the left endpoint of the current bin in site units. The exponential decay there cancels the denominator $`A(s_*)`$ up to an absolute constant, using $`h_z/\rho\le 1+L^{-6}`$ and $`\rho n_0\le U`$. Sum the series by the triangle inequality as for (9).

Put $\lambda=t/\tau$. Call $k$ significant if $`\max_j |c_{kj}|>\gamma`$ for a sufficiently small fixed $\gamma>0$. The total significant count has mean $O(\lambda)$ by (12), the probability of at least two is $O(\lambda^2)$, and its deterministic centering at any test costs $`O(\lambda)=o(d_0^2)`$. Write $`W_j`$ for the centered response from the other positions. It is independent of the significant counts. By (12),

~~~math
        \mathbb E\max_j |W_j|^2\ll\lambda,\qquad
                  \Pr\left(\max_j|W_j|>1/2\right)\ll e^{-10L}.         \tag{13}
~~~

For the first estimate apply the same expansion used for (12), bounding each centered Taylor response in mean square by $O(\lambda)$ before taking the maximum. For the second, a real or imaginary part at a fixed test has log moment generating function at $\pm s$ bounded by $C s^2 e^{s\gamma}\lambda$. Take $s=100L$, $\gamma=10^{-4}$ and use $\lambda\le H^{0.438}$. The log bound is $o(1)$, and a union bound over at most $\Delta$ tests suffices at threshold $1/4$ for each part.

With zero significant occurrences the test fails only in the stated tails. With exactly one, outside the next-bin exceptions, it suffices to have $`\max_j |W_j|\le c_0d_0^2/10`$ in addition. A true occurrence in the tested slot is always significant on a good slot. Thus the error probability per good slot apart from the next-bin exceptions is $`O(\lambda^2/d_0^4+e^{-10L})`$. Expected excess counts above one are bounded separately by the factorial moment. There are at most $`n_0/\Delta`$ slots and

~~~math
           \frac{\lambda^2}{d_0^4 t\Delta}
                  \ll H^{1.45-2.024-0.32+0.96}=H^{0.066}.
~~~

Using (10) and $\epsilon/\Delta\ll H^{0.01}$ gives total expected absolute count error $`O(n_0t/L^5)`$. Announcing the differences from the predictions costs $`O(n_0t/L^4)`$ by concavity of the entropy bound $(1+x)\ln(1+x)-x\ln x+x\ln2$ at mean absolute error $x$, averaging over at most $`n_0`$ slots. This bounds the chain rule cost of the counts.

## Resolving the remaining positions

All slot counts and the positions in slots of count at least two have now been given. For a singly occupied slot $a$ use $`P_a`$ projecting onto the sum of the spaces of all other occupied slots and again set $`Q=I-P_a`$. The expected entropy cost of giving the positions in the newly bad slots is $`O(n_0t/L^4)`$ by (10).

On a good slot, projected columns at distinct times are separated up to phase. In detail, for $`s,s'\in I_a`$ and any $`|\zeta|=1`$, suppress the row subscript and put $`d=|s-s'|`$. We have

~~~math
 \begin{aligned}
   \|P_a(\psi(s)-\zeta\psi(s'))\|
            &\le H^{0.17}(Wd+|1-\zeta|),
      \\ |1-\zeta|&\le \|\psi(s)-\zeta\psi(s')\|+C Wd .
 \end{aligned}
~~~

The first line follows from goodness by integration. Since $H^{0.17}W=o(H^{1.02})$, (7) gives

~~~math
                    \|Q(\psi(s)-\zeta\psi(s'))\|\gg H^{1.02}d .
~~~

Restoring the amplitudes costs at most an additional $O(q\rho d)=o(H^{1.02}d)$ after dividing by $`A(s_*)`$, since $\Delta q\rho=o(1)$. The bound holds in particular for the relative phase from $\theta$.

Project further onto $`QS_a`$, whose dimension is $O(U)$. By (8) the resulting actual columns are within $e^{-100U}$ of the columns after $Q$, so they have mutual distances at least $cH^{1.02}e^{-U+30L}$ on the possible positions, which are one time unit apart. Subtract all known repeated positions, the conditional means for all other single slots and the mean of the later blocks. In each unit direction of $`QS_a`$ the conditional variance of this residual noise is $O(\tau^{-1}e^{-2U})$ as in (11). This applies to a basis chosen from the slot counts, since the remaining positions are still independent and uniform within the given slots. The squared norm after projection has expectation $O(U\tau^{-1}e^{-2U})$. Choosing the nearest column therefore errs with conditional probability at most

~~~math
                         O(U\tau^{-1}H^{-2.04}e^{-60L})\ll H^{50}.
~~~

Announcing these errors and the correct choices on error costs $`o(n_0t/L^4)`$ by the binary entropy bound, since the expected number of single slots is at most $`n_0t`$ and each choice costs at most $\ln\Delta$. Summing over blocks proves (2).

## A packing condition for approximate evaluations

In (1) the points can also be targets for approximate readings. Let $`S_0`$ be the actual set of distinct points in the open punctured disk. Suppose

~~~math
        \prod_{w\in S_0}
           \left|\frac{z-w}{1-\bar w z}\right|
                          \le e^{-100U}\qquad(z\in S).               \tag{14}
~~~

Then (2) holds given $`Z_{S_0}`$. Use the [Hardy projection and randomized corrections](sparse-recovery-on-a-partial-angular-grid.md#approximating-an-evaluation-from-a-cluster) at every block start. The mean square error in each normalized component is at most

~~~math
              \frac{t e^{-200U}}{D(1-|z|^2)}
                    \ll\frac{t}{\tau} e^{-200U}.
~~~

Rounding the correction independently and without bias in each real component with step $e^{-20U}$ costs $`O(D e^{-70U})=o(n_0t/L^2)`$ in entropy. Indeed $D\ll1/\rho$ by separation and $`n_0\asymp U/\rho`$. The remaining centered rounding noise has conditional variance $O(e^{-40U})$ in every unit direction even given the full word. Hence it is absorbed in (11) and the final position test, whose directions depend only on the specified count disclosures.

For example, take disjoint or overlapping arcs of radius $\rho$ centered at separated angles as in (1). Suppose each contains actual points of log radial weights at most $\rho$ and of total log radial weight at least $C\rho L^4$ for a sufficiently large absolute constant $C$. The targets with these angles at modulus $e^{-\rho}$ satisfy (14) by the [Blaschke factor identity](sparse-recovery-on-a-partial-angular-grid.md#a-consequence-for-many-thin-roots). The scale $\rho$ can be arbitrarily small.

Thus for roots in the [grid of (9)](an-arithmetic-progression-for-obstructions-to-sparse-recovery.md#narrower-cells-and-many-roots-in-each) obstructing (2), for **every** $`0<\rho\le H^{1.14}/q`$ there are fewer than $H^{1.01}/\rho$ angularly $\rho$-separated points of radial weights between $\rho$ and $2\rho$. The same restriction applies to centers of the preceding clusters that meet the grid condition. This differs from a total mass bound in one cell, since the chosen points need not be in distinct cells. A distribution spread over many radial or cluster scales could still escape these tests. The proof gives no unconditional recovery estimate at the improved exponent.

## How many scales an obstruction requires

**Corollary.** Take the selected roots of the [many-root alternative (9)](an-arithmetic-progression-for-obstructions-to-sparse-recovery.md#narrower-cells-and-many-roots-in-each) with its [short arc bound (11)](an-arithmetic-progression-for-obstructions-to-sparse-recovery.md#an-upper-bound-on-mass-in-every-short-arc). Unless (2) holds at the unit throughout its stated range, their log mass admits the following partition by dyadic scales

~~~math
             \rho_j=2^{-j}H^{1.14}/q,\qquad j\ge0 .
~~~

Every root assigned to $j$ has $`h_z\le\rho_j`$. The total mass assigned to $j=0$ is $O(H^{1.009})$ and to each $j\ge1$ is $O(H^{1.01} L^4)$. In particular any fixed positive fraction of the selected mass needs $\gg H^{-0.01}/L^4$ scales. For some absolute $c>0$, roots with

~~~math
                    q h_z\le H^{1.14}\exp(-c H^{-0.01}/L^4)
~~~

still carry at least half the selected mass.

To construct the partition, in each cell use the angular coordinate in radians relative to its grid point. At level zero divide it into half-open intervals of length $`\rho_0`$ with endpoints in $`\rho_0\mathbb Z`$. At level $j$ consider an interval of length $`\rho_j`$ and the roots in it that remain unassigned. All have $`h_z\le\rho_j`$ by construction. Use the constant $C$ from the example following (14).

* If the remaining mass is at least $`C\rho_j L^4`$, assign all of it to $j$ and stop in this interval.
* Otherwise assign just the roots with $`h_z\ge\rho_j/2`$ to $j$. Pass the rest to the two halves at the next level.

Every root is eventually assigned since its weight is positive. For $j>0$ the mass assigned in any one interval is at most $`2C\rho_j L^4`$ by the decision at its parent. For $j=0$ the short arc bound gives at most $`2H^{-0.001}\rho_0`$ by centering an arc on any root in the interval.

For each level and each of the two rules separately, take one assigned root in every interval with a nonempty assignment under that rule. Sort these representatives by the parity of the integer index of their interval. Each parity gives angles separated by at least $`\rho_j`$, since different occupied cells are separated by far more than $`\rho_j`$ on the selected grid. Every representative lies within $2\pi H^{0.999}/q$ of its grid point. Under the first rule the arc of radius $`\rho_j`$ about the representative contains the entire assignment there, so (14) applies at scale $`\rho_j`$. Under the second rule the representatives themselves meet the radial and angular conditions at scale $`\rho_j/2`$. The two packing restrictions therefore give fewer than $`H^{1.01}/\rho_j`$ representatives per parity under the first rule and fewer than $`2H^{1.01}/\rho_j`$ under the second. Multiplication by the mass bound per interval proves the claim. The last conclusion follows by discarding level zero at cost $o(H)$ and the next $\lceil cH^{-0.01}/(L^4\ln 2)\rceil$ levels with $c$ sufficiently small, since the selected mass is $\gg H$.
