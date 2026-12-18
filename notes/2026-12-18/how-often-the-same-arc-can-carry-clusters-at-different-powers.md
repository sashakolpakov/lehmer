# How often the same arc can carry clusters at different powers

The [transfer of large clusters to every short power](the-chord-determinants-that-must-survive-at-all-short-powers.md) gives lower bounds for the separate lists of root directions. Here we put all these lists on **one circle** and bound their overlap. The proof uses integer resultants between the powered polynomials. In the regime of persistent clusters, a positive proportion of the lists must have linearly independent count vectors on a single partition. The large clusters at the original power cannot concentrate near rational angles of small denominator, even with a separate rational chosen for each cluster.

## The count matrix

Let $Q$ be the minimal polynomial of a nontorsion algebraic unit, of degree $d$, with no quotient of distinct conjugates a root of unity. For the gap question this restriction is available by [taking the product within each class of torsion quotients](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices). Write
~~~math
   H=\ln M(Q),\qquad U=H^{-1/3},\qquad L=\ln(1/H),\qquad
   B_1=1+d^{-1}\ln Z_1,
~~~
where $Z_1$ is the [chord determinant (3b)](one-chord-product-on-a-cycle-from-integer-counts-of-root-directions.md#summing-all-subsets-in-a-single-determinant) on $C_{2d}$. Take $H>0$ sufficiently small. Denote the root angles in turns by $\theta_i$, $1\le i\le d$.

Fix an integer $1\le X\le U$ and a sufficiently large absolute integer $A$. Take the list of $dX$ points
~~~math
                     q\theta_i\pmod1\qquad(1\le q\le X,\ 1\le i\le d).
~~~
Use any cut of the [binary arc tree](a-stopping-rule-for-binary-arc-counts-of-the-root-directions.md#the-finite-calculation) and cap $b=AdX^2$. In particular the first interval $I$ on a path with count greater than $b|I|/2$ is a leaf. Denote by $M_{Iq}$ the count on leaf $I$ from power $q$. Repeated point labels count separately.

**Theorem.** Uniformly for every real vector $c$,
~~~math
        \boxed{\displaystyle
           \sum_I\left(\sum_{q=1}^X c_q M_{Iq}\right)^2
                          \ll d B_1\sum_{q=1}^X c_q^2 .}              \tag{1}
~~~
In particular the sum of squared leaf masses of the combined list is $O(XdB_1)$. There is no factor $X$ in the squared operator norm.

Suppose $B_1\le K U$ for a fixed $K\ge1$. For a sufficiently small absolute $c_0>0$ and all sufficiently small $H$ in terms of $K$, throughout
~~~math
                        1\le X\le H^{-c_0/K},
~~~
every column has squared norm $\gg d U$. There is a subset $\mathcal Q$ of $\gg_K X$ powers on which
~~~math
       \sum_I\left(\sum_{q\in\mathcal Q} c_q M_{Iq}\right)^2
                       \asymp_K d U\sum_{q\in\mathcal Q}c_q^2 .         \tag{2}
~~~
We give a separate conclusion for rational angles in the last section.

## Charging all powers in one determinant

For a monic polynomial $F$, write $D_F(t)$ for the log volume of its first $t$ consecutive shifts, and $E_F(t)=D_F(t)-t\ln M(F)$. Let
~~~math
                   P_q(T)=\prod_i(T-\alpha_i^q)
~~~
for the roots $\alpha_i$ of $Q$. The assumption on the quotients means that each $P_q$ is the minimal polynomial of degree $d$. Distinct $q$ give coprime integer polynomials since the maximum root modulus increases strictly with $q$.

First, for $q\le X$,
~~~math
            D_{P_q}(b)\le D_Q(q(b+d))\ll d B_1\ln(2X).                \tag{3}
~~~
The first inequality is [coordinate restriction (6)](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#the-polynomials-for-a-single-prime), valid at any integer stride. Indeed restrict the multiples of $Q$ to the positions $0,q,\ldots,(b+d-1)q$. On removing the stride one gets precisely the multiples of $P_q$. Projection onto the unused coordinates has integer image of covolume at least one, proving the inequality. For the second inequality use $E_Q(Ad)+d\ll dB_1$ by the [cycle comparison (4)](one-chord-product-on-a-cycle-from-integer-counts-of-root-directions.md#comparison-with-a-determinant-at-width-proportional-to-the-degree), with concavity for any fixed change in $A$. The [comparison of widths (8)](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives
~~~math
       E_Q(q(b+d))\ll (E_Q(Ad)+d)\ln(2X).
~~~
Finally $q(b+d)H\ll d X^3H\le d$.

Normalize $\sum c_q^2=1$. Take positive integer multiplicities
~~~math
          a_q=\max(1,\lceil\sqrt X|c_q|\rceil),\qquad
          F=\prod_{q\le X} P_q^{a_q},\qquad D=\deg F .
~~~
Then $\sum a_q^2\le4X$ and $D\le2dX$. At common width $b$, the [resultant inequality (3)](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) gives
~~~math
  D_F(b-D)+\sum_{q\lt r}a_q a_r\ln|\mathrm{Res}(P_q,P_r)|
            \le \sum_q D_{P_q^{a_q}}(b-a_q d) .
~~~
The log resultants are nonnegative since the powers are distinct and the polynomials integral. The [finite Toeplitz bound (4)](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-finite-toeplitz-inequality-for-a-power-of-one-polynomial) bounds each term on the right by $a_q^2(D_{P_q}(b)+d/2)$, using monotonicity of the shift volumes. Thus
~~~math
                       D_F(b-D)\ll Xd B_1\ln(2X).                      \tag{4}
~~~

For the raw directions of $F$, at the same cut and cap $b$, the [leaf estimate (2)](a-stopping-rule-for-binary-arc-counts-of-the-root-directions.md#the-finite-calculation) gives
~~~math
            S_b(F)\ln(b/D)\ll D_F(b-D)+D.
~~~
This applies to repeated roots and uses only that the constant coefficient has modulus one. We took $A$ large enough that $b/D\ge AX/2$ exceeds the required constant. Since every $a_q\ge1$, each nonempty leaf $I$ of the original combined list is contained in a leaf for $F$, possibly itself. Squaring nonnegative masses therefore gives
~~~math
 X\sum_I\left(\sum_q c_q M_{Iq}\right)^2
       \le \sum_I\left(\sum_q a_q M_{Iq}\right)^2
       \le S_b(F)\ll XdB_1 .
~~~
This proves (1).

## Why many columns must be independent

Fix a power $q\le X$. For a cap $b_0=TAd$ with $T\ge1$, denote by $S(q,b_0)$ the sum of squares of the leaf counts at this cap for the list from $q$ alone, at any cut. The transfer argument gives
~~~math
             U\ll B_1\frac{\ln(2qT)}{L}
                            +\frac{S(q,b_0)}{d}.                      \tag{5}
~~~
Here is the change needed to allow $T>1$. At base cap $Ad$ on the original directions, take a cut minimizing the sum of squared split differences. Inside a base leaf of mass $m$ each descendant at depth $r$ maps to an arc of length at most $2q2^{-r}m/(Ad)$. Its group of size $m'$ qualifies for the [group estimate before (5)](the-chord-determinants-that-must-survive-at-all-short-powers.md#transferring-clusters-between-two-circles) at cap $b_0$ if $m'\ge16qT2^{-r}m$. Thus in [the proof of (7) there](the-chord-determinants-that-must-survive-at-all-short-powers.md#summing-the-deeper-levels) replace $q$ by $qT$ and $dC_q$ by $S(q,b_0)$. The base split and leaf costs are $O(dB_1)$. At the final width $\lfloor c dH^{-4/3}L\rfloor$ with sufficiently small fixed $c>0$, the fine split cost is $\gg dUL$ and the number of intervening levels before the geometric tail is $O(L)$. This proves (5).

Use $T=X^2$ and choose $c_0$ sufficiently small to absorb the first term for $B_1\le KU$. Each individual leaf is contained in a combined leaf at this same cap. Hence
~~~math
                       \sum_I M_{Iq}^2\ge S(q,b)\gg dU
~~~
for every column. In particular the trace of $G=M^{\mathsf T}M$ is $\gg XdU$ and its largest eigenvalue is $O(KdU)$ by (1).

To obtain (2), write $G_{qq}\ge a dU$ with $a>0$ absolute. All entries are nonnegative and their sum is at most $C K XdU$ by (1) at the all-ones vector. Choose each column independently with probability $\delta=\min(1/2,a/(8CK))$. The expected number chosen is $\delta X$ and the expected sum of selected off-diagonal entries is at most $\delta^2 C K XdU$. Delete every selected column whose selected off-diagonal row sum exceeds $adU/2$. The expected number left is at least $\delta X-2\delta^2 C K X/a\ge\delta X/2$. For a choice with at least this many survivors, the off-diagonal terms in the restricted quadratic form cost at most $adU/2$ times the squared vector norm, by $2|xy|\le x^2+y^2$. This proves (2).

## Excluding clusters near low-denominator rational angles

Partition any subset of the original labels into disjoint groups $G$ of sizes $m_G$. For each group choose its own rational angle $a_G/r_G$ with $r_G\ge1$. Suppose every direction in that group has circular distance at most $m_G/(16bX)$ from the chosen angle. Then
~~~math
           \boxed{\displaystyle
              \sum_G\frac{m_G^2}{r_G}\ll \frac{d B_1}{X}.}             \tag{6}
~~~
Indeed, for each group combine its copies with powers $q$ in each single residue class modulo $r_G$. If there are $t$ powers in this class, all $tm_G$ resulting points lie in one arc of length at most $m_G/(8b)$. These groups are disjoint as labeled points of the combined list. The [group estimate](the-chord-determinants-that-must-survive-at-all-short-powers.md#transferring-clusters-between-two-circles) bounds the sum of their squared sizes by four times the combined leaf sum. By (1) this is $O(XdB_1)$. Since $\sum t^2\ge X^2/r_G$ for each $G$, (6) follows.

For example take the original tree at cap $64bX$. By (5) with $q=1$ and $T=64X^3$, its leaf sum is $\gg d U$ under the hypotheses of (2), decreasing $c_0$ if necessary. A leaf of mass $m$ then has length less than $m/(32bX)$. If it meets the $m/(32bX)$ neighborhood of a rational with denominator at most $R$, it qualifies for (6). All such leaves together contribute only $O(RdB_1/X)$ to the sum of squares. Hence as $X\to\infty$ the fraction coming from these leaves tends to zero for $R=o(X)$ and fixed $K$. The estimates still allow the clusters to occur at other angles and to move to different arcs at different powers.
