# The loss at many strides of the same minimizing word

Take the [ordinary minimizing pairs](the-joint-count-at-two-consecutive-minima.md#a-test-using-only-finite-counts). At width $n=2^j$ we minimize the number $Y_n(x)$ of distinct subset sums of the first $n$ powers over primes of bit length $n^2$ and multipliers of order at least $n^2$. Keep any minimizing pair and write

~~~math
                 S_j=\ln Y_n(x),\qquad s_j=S_j/n,\qquad
                 b_j=1-\frac{\ln Y_{2n}(x)}{2S_j}.
~~~

For any nonempty finite set $I$ of positive integers use the same $n$ input bits for all the readings

~~~math
 \begin{aligned}
  V_j(I)&=\ln\#\{(W(x^v))_{v\in I}:
                W(T)=\textstyle\sum_{i=0}^{n-1}e_iT^i,\quad e_i\in\{0,1\}\},
  \\ d_j(I)&=1-\frac{V_j(I)}{S_j\sum_{v\in I}v}.
 \end{aligned}
~~~

All counts here are at the one selected prime. In particular $0\le d_j(I)\le1$ by splitting the dilated words into blocks.

## A simultaneous estimate

Suppose $s_j\to0$. Fix any positive $\eta(s)$ tending to zero at zero. Fix a sufficiently small absolute $c_0>0$. At indices with $0<b_j<\eta(s_j)$ take

~~~math
     Q_j=\left\lfloor c_0\min\{ b_j^{-1},s_j^{-1}\}\right\rfloor,\qquad
     \mathcal P_j=\{1,2\}\cup
                \{p^v\le Q_j:p\text{ odd prime},\ v\ge1\}.
~~~

Write $\mathcal L$ for those indices. Start all sums at a sufficiently large fixed index $j_0$, and set $t_N=\ln(s_{j_0-1}/s_N)$. We have $b_j>0$ eventually by the [two-block estimate (1)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md).

**Theorem.** There is an exceptional subset $\mathcal E\subseteq\mathcal L$ with

~~~math
        \sum_{\substack{j\le N\\j\in\mathcal E}} b_j=o(t_N)             \tag{1}
~~~

such that on $\mathcal L\setminus\mathcal E$, simultaneously for **every** nonempty $I\subseteq\mathcal P_j$ with $s_j\sum_{v\in I}v\le c_0$,

~~~math
       (2-o(1)) b_j\max\left\{0,1-\frac{C|I|}{\sum_{v\in I}v}\right\}
                 \le d_j(I)\le(2+o(1)) b_j .                           \tag{2}
~~~

In particular every such list of diverging average exponent, even a single growing odd prime power, measures the same loss up to relative error tending to zero. No degree hypothesis is imposed on the minimizing lift. There is a related assertion for **all** individual strides. On the same nonexceptional indices there are integers $1\le r_j(v)\le v$ for $1\le v\le Q_j$, with $r_j(v)=1$ on $\mathcal P_j$ and $r_j(v)\mid v$ throughout this range, such that

~~~math
      \boxed{\displaystyle
          1-d_j(\{v\})=\frac{1-2b_j+o(b_j)}{r_j(v)}
                                  +O(b_j/v).}                         \tag{3}
~~~

The error of order $b_j/v$ can be taken nonnegative. Thus when injectivity has not been established for a composite power, the leading coefficient still belongs to a discrete set. The error $o(b_j)$ is uniform.

## A polynomial valid over the whole range of widths

Use the lift $\alpha$ at $n$ and write $L_m=\ln Y_m(\alpha)$. The same partition works through width $Q_j n$ by the [norm comparison](long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#counting-the-long-words-at-the-same-multiplier), hence also for all these joint counts. Write $F$ for the full gcd for $\alpha$ at $n$ at threshold $\ln\sqrt2$, with nontorsion part $P$. Put $H=\ln M(P)$, $X=S_j-nH$, $a=X/S_j$ and $D=\deg P$. By [the two-block bound (21)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width), $a\le(2+o(1))b_j$.

Put $l_j=\lceil\log_2 Q_j\rceil$ and fix a sufficiently small absolute constant $\delta>0$. Make an exception precisely when

~~~math
                        s_{j+l_j+1}<(1-\delta)s_j .                  \tag{4}
~~~

At any other tested index, for $k=0,\ldots,l_j$ let $m=2^k n$. We have $L_m\le m s_j$ by concatenation and both native minima at $m,2m$ are at least $(1-\delta)s_j$ per bit. Thus the [previous-width theorem (1)–(2)](the-same-excess-at-the-previous-width-and-the-cost-of-changing-minimizers.md) applies at $m$. The nontorsion part of the full gcd at $m$ is the same as that at $m/2$. Iterating these exact identities gives the same $P$ at every such $m$. No error accumulates with the number of doublings. Also [equation (3) there](the-same-excess-at-the-previous-width-and-the-cost-of-changing-minimizers.md#two-finite-comparisons-at-a-change-of-minimizer) gives

~~~math
                              a=(2+o(1))b_j .                         \tag{5}
~~~

## The joint bounds

For each $v$ let $G_v$ have the roots $z^v$ for $P(z)=0$, taking the largest multiplicity in each fiber. By the [fiber theorem (1)–(3) and (11)](one-representative-per-power-fiber-at-a-binary-minimum.md), the nonempty fibers all have the same size $r_j(v)$ and the multiplicities in each fiber are equal. Indeed $Q_j a\le(2+o(1))c_0$, so the argument at the start of (11) applies. The [composite power theorem (12)](composite-powers-at-a-minimizing-multiplier.md#removing-squarefreeness-from-divisibility) gives divisibility throughout this range after decreasing $c_0$. The fiber theorem also proves injectivity at odd prime powers. At two, noninjectivity would give a full sign pairing, which is [excluded](one-representative-per-power-fiber-at-a-binary-minimum.md#excluding-the-sign-pairing) since $b_j\to0$ along the tested indices. Thus

~~~math
        h_v=\ln M(G_v)=\frac{vH}{r_j(v)},\qquad
             r_j(v)=1\quad(v\in\mathcal P_j).
~~~

For every $1\le v\le Q_j$, the [comparison at distinct powers (13)–(14)](one-representative-per-power-fiber-at-a-binary-minimum.md#comparing-two-powers) gives $E_{G_v}(n)+\deg G_v\ll X$ and pairwise coprimality. The [recurrence upper bound (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) for each $G_v$ therefore yields

~~~math
            V_j(I)\le n\sum_{v\in I}h_v+C|I|X                         \tag{6}
~~~

for every $I\subseteq[1,Q_j]$.

Conversely take any such nonempty $I$ with $`\sum_{v\in I}v\,s_j`$ sufficiently small. Work in the native joint relation kernel in width $n$. Its greatest-rank minimizer at threshold $u=\ln\sqrt2$ has all rows divisible by $\prod_{v\in I}G_v$. Indeed for each $v\in I$ send a row $W$ to $W(T^v)$ by isometric insertion of zeros in width $2^{l_j}n$. Its evaluation at $\alpha$ vanishes. Variational inclusion places the image lattice in the minimizing lattice for $\alpha$ there, so $P\mid W(T^v)$. Nonzero roots and the definition of multiplicity give $G_v\mid W$. Use pairwise coprimality.

The [joint projection and rounding bound (9)](the-joint-count-at-two-consecutive-minima.md#when-the-nontorsion-parts-are-disjoint) now gives

~~~math
                           V_j(I)\ge n\sum_{v\in I}h_v.                \tag{7}
~~~

For clarity, the target is a product of torsion-free additive groups, shifting a word acts invertibly on the product of the unit rings, and $V_j(I)/n\le s_j\sum_{v\in I} v$ is sufficiently small. If needed in the rounding argument, take the projection threshold $10^6 s_j\sum_{v\in I}v$ rather than an estimate computed from $V_j(I)$. This makes the half-width lattice active by the binary comparison, and dominates the log measure of the common divisor by a factor at least $10^6$. Its minimizing rows lie in the minimizer at $u$. The projection and rounding proof then applies verbatim, with the nonnegative codimension correction absorbed.

The smallness condition includes every singleton and all subsets of $\mathcal P_j$ with exponents at most $\min(Q_j,s_j^{-1/2})$ for large $j$. Indeed the sum of prime powers through $y$ is $O(y^2/\ln y)$ by the elementary prime count and the bound $O(\sqrt y\ln y)$ for the number of powers of exponent at least two. Equations (6) and (7) show that $d_j(I)$ differs from $a$ by an amount in $[-Ca|I|/\sum_{v\in I}v,0]$ for subsets of $\mathcal P_j$. Apply (5) for (2). The same calculation with $h_v=vH/r_j(v)$ proves (3).

## Summing the exceptions

Put $\delta_i=\ln(s_{i-1}/s_i)\ge0$. Every exceptional index satisfies

~~~math
         1\ll_\delta\sum_{i=j+1}^{j+l_j+1}\delta_i,\qquad
                          b_j\le2^{-(l_j-1)}.
~~~

For a given $l$ and a fixed $i$ there are at most $l+1$ possible $j$ charging this difference. For $l\ge L$ the total contribution through $N$ is thus at most

~~~math
 C_\delta \sum_{l\ge L}(l+1)2^{-(l-1)}(t_N+(l+1)\ln2),
~~~

using $s_{i-1}\le2s_i$. Since $l_j\to\infty$ along the tested indices, the other indices have bounded total for fixed $L$. Divide by $t_N\to\infty$, then let $L\to\infty$. This proves (1). The same argument or Abel summation of the partial sums gives the corresponding $o(\sum_i\delta_i r^i)$ bound for Abel sums.

In particular a sequence tending to zero in rate cannot owe a positive proportion of its accumulated log decrease to small-loss indices violating (2) by a fixed relative tolerance. This follows from $\delta_j\le(2+o(1))b_j$ by [the overlapping words estimate (11)](the-joint-count-at-two-consecutive-minima.md#how-much-of-a-divergent-abel-sum-must-come-from-the-large-joint-counts). The bound leaves open the accumulation of losses when the simultaneous estimate holds and the contribution of large individual losses.

## A single test on geometric records

We give a criterion using only counts in finite cyclic groups. Fix $1<\rho<2$ and $0<\epsilon<1$. The choice $\rho=4/3$ gives the fraction $1/6$ below. Take $\eta(s)=1/\ln(e/s)$, or any positive function tending to zero at zero.

Put $\lambda=2/\rho$. A record in this test is an index $j\ge j_0$ with $b_j>0$ and

~~~math
                  \lambda^j b_j\ge\max_{j_0\le i\lt j}\lambda^i b_i,          \tag{8}
~~~

with empty maximum zero. Equivalently, $2^j b_j$ exceeds or equals $\rho^h$ times $2^{j-h}b_{j-h}$ for every previous index $j-h\ge j_0$. In particular the positive values of $2^j b_j$ on these records grow geometrically. Keep every record with $b_j\ge\eta(s_j)$. For the other records apply the following three tests. Here $x_j$ denotes the chosen multiplier, and each sum is computed at the prime of its multiplier.

**Consecutive widths.** Put $g_j=\ln Y_{n/2}(x_j)-S_{j-1}$, $r_j=\ln Y_n(x_{j-1})-S_j$. Require

~~~math
      g_j+r_j\ge(1-\rho^{-1})b_j S_{j-1}.
~~~

For all binary polynomials $W$ of degree below $n/2$, including zero, the log number of distinct pairs $(W(x_{j-1}),W(x_j))$ must be at least $S_{j-1}+\ln Y_{n/2}(x_j)-\sqrt{b_j} S_{j-1}$.

**Earlier minimizing choices.** Put $`u_j=\lfloor\min\{j,\log_2(1/s_j),\log_2(1/b_j)\}/10\rfloor`$. For every $u_j\le h\le2u_j$, every $1\le q\le2^h$, and **every** minimizing multiplier $y$ at $i=j-h$, take $W$ through the binary polynomials of degree below $m=2^i$, including zero. Require

~~~math
  S_i+\ln Y_m(x_j^q)-\ln\#\{(W(y),W(x_j^q))\}
                           \le\epsilon(g_j+r_j).
~~~

**Readings at many strides.** Put $`A_j=\lfloor\min\{1/b_j,1/s_j\}^{1/2}\rfloor`$. Take every nonempty subset $I$ of $1,2$ and the odd prime powers through $A_j$ whose average is at least $\sqrt{A_j}$. Require

~~~math
                  (2-\epsilon)b_j\le d_j(I)\le(2+\epsilon)b_j .
~~~

For definiteness omit these three tests when $u_j<1$ or $A_j<9$. Otherwise the third test includes the singleton consisting of the largest power of three at most $A_j$. Write $\mathcal D$ for the retained records. All decisions through index $N$ use only the minimizing choices through $N$, the finite comparisons above and the count at twice each chosen width.

**Record theorem.** Uniform exponential growth of ordinary subset sums at every sufficiently large prime, at its own bit length and for every multiplier of order at least that length, is equivalent to

~~~math
                         \sum_{j\in\mathcal D} b_j<\infty .             \tag{9}
~~~

More precisely, whenever $s_j\to0$, with no assumption on the individual losses, put $T(z)=\sum_{j\ge j_0}\delta_j z^j$. Then

~~~math
 \boxed{\begin{aligned}
   \sum_{\substack{j\le N\\j\in\mathcal D}} b_j
        &\ge \left(\frac{2-\rho}{4}-o(1)\right)t_N,
   \\ \sum_{j\in\mathcal D} b_j z^j
        &\ge \left(\frac{2-\rho}{4}-o(1)\right)T(z)
                   \qquad(z\uparrow1).
 \end{aligned}}                                                        \tag{10}
~~~

### Proof of the record theorem

First use all records, before the three tests. Let $M_{j_0-1}=0$ and $`M_j=\max\{b_j,M_{j-1}/\lambda\}`$. At a record $M_j=b_j$. Else $M_j\le(\rho/2)M_{j-1}$. Summing gives

~~~math
    \sum_{\substack{j_0\le j\le N\\ j\text{ a record}}} b_j
        \ge (1-\rho/2)\sum_{j=j_0}^N M_j
        \ge (1-\rho/2)\sum_{j=j_0}^N b_j.                              \tag{11}
~~~

Under $s_j\to0$ the last sum of losses is at least $(1/2-o(1))t_N$ by the overlapping words estimate above. We prove that the three tests discard only $o(t_N)$ in total loss.

It suffices to consider records in $\mathcal L\setminus\mathcal E$ by (1). Along these indices $s_{j-1}/s_j\to1$ since $\delta_j\le(2+o(1))b_j$. By (4) with its inequality reversed the rates stay within the required small fixed tolerance through $j+2$. Here and below take $\delta$ in (4) sufficiently small compared with the tolerance of the [crossed comparison (12)](the-same-excess-at-the-previous-width-and-the-cost-of-changing-minimizers.md#two-finite-comparisons-at-a-change-of-minimizer). Write $X_k=S_k-2^k H_k$ with $H_k$ the log measure of the full gcd at the chosen minimum. Equations (5), (8) and the two-block estimate give

~~~math
       X_j=(2+o(1))S_j b_j,\qquad
       X_{j-1}\le(2+o(1))S_{j-1} b_{j-1}
                         \le(\rho^{-1}+o(1))X_j .
~~~

The crossed comparison yields

~~~math
 \begin{aligned}
      2g_j+r_j&=X_j-X_{j-1}+o(X_j),
      \\ (n/2)(H_{j-1}-H_j)&=g_j+r_j+o(X_j).
 \end{aligned}
~~~

By nonnegativity, $g_j+r_j\ge(2(1-\rho^{-1})-o(1))b_j S_{j-1}$. In particular $H_{j-1}>H_j$. The [overlap dichotomy (7)–(9)](the-joint-count-at-two-consecutive-minima.md#when-two-nontorsion-parts-meet) forces the large joint count in the first test. This dichotomy needs smallness only at the current index.

The record inequality actually forces the second test pointwise. For $1\le h\le2u_j$ and $i=j-h$, equations (7)–(8) of the [window estimate](the-joint-deficit-over-an-expanding-window-of-earlier-minima-and-strides.md#applying-the-comparison-at-many-powers) give $S_i/S_j=(1+o(1))2^{-h}$ uniformly. At the chosen earlier minimizer,

~~~math
       \frac{X_i}{X_j}\le (1+o(1))\,2^{-h}\frac{b_i}{b_j}
                  \le(1+o(1))\rho^{-h}.                               \tag{12}
~~~

At an arbitrary earlier tie replace its loss by the upper bound $\delta_{i+1}\le(2+o(1))b_{i+1}$ in terms of the fixed choices. The same calculation then gives $X_i/X_j\le(1+o(1))\rho^{1-h}$. If one chooses the maximum loss at every tie, (12) itself holds at all the earlier ties.

For $1\le q\le2^h$, use the [overlap argument (11)](the-joint-deficit-over-an-expanding-window-of-earlier-minima-and-strides.md#the-only-possible-overlap). All estimates through (11) there work for $1\le h\le2u_j$, since they use only the upper bounds on $h$. Any common nontorsion root forces $H_i=H_j$. In that case use the earlier minimizer at width $n$ and the [later-width estimate (24)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) to get

~~~math
                    X_j\le(1+o(1)(1+h))X_i .
~~~

This contradicts (12) uniformly, since $\rho^{-h}\le\rho^{-1}<1$ and $(1+h)\rho^{-h}$ is bounded. For an arbitrary tie the same contradiction works for $h\ge2$. Hence the [disjoint estimate (10)](the-joint-deficit-over-an-expanding-window-of-earlier-minima-and-strides.md#divisibility-and-support-at-the-chosen-stride) bounds the left side of the second test, denoted by $I_{j,h,q}$, by

~~~math
   \frac{I_{j,h,q}}{g_j+r_j}
     \ll_\rho \frac{X_i+\sqrt{X_i X_j}+o(X_j)}{X_j}
     \ll_\rho \rho^{-h/2}+o(1).                                       \tag{13}
~~~

This proves the test because $u_j\to\infty$. There is no additional exceptional sum for the windows.

Finally $A_j\to\infty$, $A_j\le Q_j$ eventually, and the sum of all allowed exponents times $s_j$ tends to zero by the prime power count after (7). Thus (2) gives the third test uniformly. This proves the partial sum bound in (10). Multiply by $(1-z)z^N$ and sum over $N$, using $t_N\to\infty$, to obtain the Abel bound.

If uniform growth holds, the [minimum comparison](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) gives a positive limit of $s_j$, and $b_j\le\delta_{j+1}$ gives convergence even over all indices. Otherwise $s_j\to0$ and (10) proves divergence in (9).

In particular, for $\rho=4/3$ it would suffice to bound the retained Abel sum above by $C+\theta T(z)$ for some $\theta<1/6$ along any sequence $z\uparrow1$. This upper bound remains open. Each record involves a finite experiment. The number of records to control is still unbounded.

## Reading the integer at every stride

There is a completely finite extension to composite strides. Keep the same hypotheses as (2), the same exception (4), and decrease $c_0$ by an absolute factor if necessary. Define $k_j(v)$ as the integer nearest to $`V_j(\{v\})/S_j`$, rounding ties up. For **every** $1\le v\le Q_j$, eventually,

~~~math
        \boxed{\displaystyle k_j(v)=\frac{v}{r_j(v)},\qquad
                  k_j(v)\mid v,\qquad
                  k_j(v)\gg\ln(1+v).}                                \tag{14}
~~~

Consequently for every nonempty $I\subseteq[1,Q_j]$ with $s_j\sum_{v\in I}v\le c_0$ and diverging average exponent,

~~~math
       \boxed{\displaystyle
           1-\frac{V_j(I)}{S_j\sum_{v\in I} k_j(v)}
                                  =(2+o(1))b_j .}                     \tag{15}
~~~

This includes a single arbitrary growing composite stride. In particular the test does not require deciding which power maps are injective.

Indeed (3) and divisibility show that the error in rounding to $v/r_j(v)$ is at most $(2+o(1))b_j v+O(b_j)<1/2$. For odd prime powers $p^d$ in range, $r_j(p^d)=1$. For powers of two we claim

~~~math
                            r_j(2^d)\le2.                             \tag{16}
~~~

Suppose $q=2^d$ is the first violation. We have $r_j(2)=1$ by exclusion of the sign pairing. Therefore $r_j(q)=4$, since each fiber is a union of at most two fibers at the preceding exponent. Label the occupied positions in a $q$-orbit by a four-element set $A\subseteq\mathbb Z/q\mathbb Z$. There is no antipodal pair in $A$, since that would be a collision at exponent two.

For $x\in A$ list its three differences $z-x$ with $z\ne x$. The [rotation counts (5) and (8)](composite-powers-at-a-minimizing-multiplier.md#correlations-of-differences) allow arbitrary shifts here, including nonunits. Indeed for each fixed shift the list of rotated polynomials is permuted under Galois action as the common multiplier runs over the units modulo $q$. Apply the count to those three differences. At $x$ the unit multiplier one works, so at every $y\in A$ some odd multiplier $u$ takes all three differences into $A-y$. Thus the affine permutations of $A$ are transitive.

An affine permutation $f(z)=uz+c$ with $u\equiv1\bmod4$ fixes every point of $A$. Otherwise for a moved point $z$ the nonzero displacement $f(z)-z$ has some valuation below $d-1$, or already gives its antipode. On squaring the permutation the displacement at $z$ is multiplied by $1+u$ of valuation one. Repeated squaring therefore reaches the antipode. This contradiction proves the assertion. The subgroup with multiplier one modulo four has index at most two, so transitivity on four points is impossible. This proves (16).

For $p^d\mid v$, a $v$-fiber contains at most $v/p^d$ fibers at $p^d$. Thus $k_j(v)\ge p^d/r_j(p^d)\ge p^d/2$. In particular $v$ divides $`\mathop{\mathrm{lcm}}(1,\ldots,2k_j(v))`$. Its logarithm is $O(k_j(v))$ by the elementary Chebyshev bound. Directly, the ratio of the lcms through $2m$ and through $m$ divides $\binom{2m}{m}$ by counting the prime powers in $(m,2m]$. Summing over doublings proves (14).

Finally (6)–(7) place $V_j(I)$ between $nH\sum_{v\in I}k_j(v)$ and this quantity plus $C|I|X$. The average of the $k_j(v)$ must diverge. If that average were bounded, at least half the indices would have bounded $k_j(v)$ and hence bounded $v$. Distinctness then bounds the size of the set, which in turn bounds every $k_j(v)$ and every $v$. Using (5) now proves (15).

## A combined test at all losses

Retain the records from (8)–(9) and make two additional checks, using any fixed $0<\epsilon<1$.

* At **every** record, including the large losses, require the [earlier-list comparisons (1)–(3)](ordinary-sums-and-the-large-record-losses.md#the-finite-test) at tolerance $\epsilon$.
* On the small-loss branch set $B_j=\lfloor\min(1/s_j,1/b_j)^{1/3}\rfloor$. For $B_j\ge4$, round at each $1\le v\le B_j$ as above. Require $k_j(v)$ to be a positive divisor of $v$, and for every nonempty $I\subseteq[1,B_j]$ with average exponent at least $\sqrt{B_j}$ require

~~~math
       \left|1-\frac{V_j(I)}{S_j\sum_{v\in I} k_j(v)}-2b_j\right|
                                                    \le\epsilon b_j.
~~~

Call the new set $\mathcal D'$. The equivalence (9) and both lower bounds (10) hold with $\mathcal D'$ throughout. For the first check the total discarded loss from index $J$ onwards is $O_\epsilon(J^{-2})$ under $s_j\to0$. For the second, $B_j\to\infty$ on the small-loss branch, $B_j\le Q_j$ eventually, and $s_j B_j(B_j+1)\to0$. Equations (14)–(15) therefore leave only finitely many failures outside (4). Those in (4) cost $o(t_N)$ by (1). Abel summation gives the second assertion of (10) as before.

Thus the remaining summability problem can be posed on records passing both checks. This still requires an upper bound on an infinite series.
