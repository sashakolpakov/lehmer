# Splitting the original binary count at every slow multiplier

## Loss relative to the two-block count

For an odd prime $p$, take $`n=\lceil\log_2p\rceil`$ and a multiplier $x$ of order at least $n$. Write

~~~math
       A_I=\sum_{i\in I}\{0,x^i\},\qquad S_I=\ln|A_I|,
       \qquad A_v=A_{[0,v)},\quad S_v=S_{[0,v)} .
~~~

Set $`S=S_n`$, $s=S/n$, $L=\ln(1/s)$ and $`Q=2S-S_{2n}`$. Use

~~~math
               P_r=S-\max_{I_1,\ldots,I_r\ \mathrm{disjoint}}
                                      \min_i S_{I_i}
~~~

for masks in the original $n$ positions.

**Theorem.** There are absolute $c,C>0$ such that whenever $s$ is sufficiently small, for every integer $2\le r\le c/s$,

~~~math
                  \boxed{\displaystyle
                     P_r\le C Q\frac{\ln r}{L}.}                     \tag{1}
~~~

One can partition the $n$ positions into $r$ sets, each of size at most $\lceil n/r\rceil$, meeting this bound individually. The same statement holds with $Q$ replaced by the possibly smaller scale $X$ in the [original prime estimates (4)](a-common-center-for-integer-combinations-in-the-overlap-at-every-prime.md#bounds-at-the-original-prime), namely $X=S-n\ln M(F)$ for the gcd $F$ of the minimizing relations at price $\ln\sqrt2$.

In particular the loss is $o(Q)$ for $\ln r=o(\ln(1/s))$ at **every** input as $s\to0$. For any fixed $\epsilon>0$ one can make $`s^{-c_\epsilon}`$ disjoint readings at a cost of at most $\epsilon Q$ per reading. There is no minimizing assumption or restriction on the speed at which $s$ tends to zero. The [earlier disjoint estimate (1)](../2026-12-19/disjoint-binary-masks-retaining-the-entire-common-measure.md) allows cost on the scale of $X$ even at fixed $r$. The [result for selected minimizing inputs](many-disjoint-binary-sets-retaining-the-two-block-loss.md#a-common-set-of-directions-at-the-original-prime) controls the sum of the losses in its stated range.

Combining (1) and the [lower bound at every prime (2)](the-cost-of-splitting-a-binary-sumset-at-every-prime.md#a-bound-for-all-partitions-at-once) gives a positive integer $`d_*`$ independent of the split such that, decreasing $c$ if necessary,

~~~math
        \tfrac12 d_*\ln r\le P_r\le C X\,\frac{\ln r}{L}
                           \qquad(2\le r\le c/s).
~~~

The two dimensions $`d_*`$ and $X/L$ need not be comparable by this argument. A positive absolute lower bound on $s$ remains open.

## Reserving a common final interval

Write $`B_t(v)`$ for the minimum of log covolume plus $t$ times codimension on sublattices of the integer evaluation kernel in width $v$. Recall from the [same estimates (4)](a-common-center-for-integer-combinations-in-the-overlap-at-every-prime.md#bounds-at-the-original-prime) that

~~~math
            L\ll X\le S,\qquad X\ll Q,\qquad
            B_u(v)\le vs+O(X)\quad(v\le n,\ u=\ln\sqrt2).
~~~

First let $2\le r\le s^{-1/32}$. We select a length $b$ in

~~~math
                      Xs^{-1/2}\le b\le Xs^{-3/4}
~~~

with $a=\lfloor b/r\rfloor$ and

~~~math
                  S_b-S_a\ll X\frac{\ln r}{L}.                        \tag{2}
~~~

Start with $`b_0=\lceil Xs^{-1/2}\rceil`$ and take successive multiples $`b_i=r^i b_0`$ through the upper endpoint. There are $\gg L/\ln r$ transitions. The [binary lattice comparison (1)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) gives $`S_{b_i}\le2 B_u(b_i)\ll X`$. Telescope and take the upper length of a cheapest transition. In particular $b=ra$.

We will give the exterior $[0,n-b)$ a coloring such that, if every color may use **all** of the last $b$ sites $U$, each log count is at least $S-O(X\ln r/L)$. We will also have

~~~math
                        \ln|A_U+A_U|\le S_b+O(X/L).                 \tag{3}
~~~

These facts suffice. Divide $U$ into consecutive subintervals $`U_i`$ of length $a$. For any exterior mask $J$ one has

~~~math
             |A_J+A_U|\,|A_{U_i}|
                 \le |A_J+A_{U_i}|\,|A_U-A_{U_i}| .                  \tag{4}
~~~

Choose one representation $`w=y_w+v_w`$ on the left and send $(w,t)$ to $`(y_w+t,v_w-t)`$. Addition recovers $w$, hence its chosen representation and $t$. Also $`|A_U-A_{U_i}|\le |A_U+A_U|`$ by inclusion and complementation. Since $`S_{U_i}=S_a`$ by translation of positions, (2) and (3) give the required loss on passing to each private interval.

## A recurrence for rounding toward the final interval

Use the [construction of a small integral neighborhood](a-common-center-for-integer-combinations-in-the-overlap-at-every-prime.md#a-small-integral-neighborhood-inside-the-binary-sums), with the earlier scale

~~~math
                       m=\lceil Xs^{-1/4}\rceil,\qquad
                       \lambda=s^{1/8}.
~~~

For $m\le v\le2m$, the greatest-rank optimizer at $\lambda$ has log covolume at most $`B_\lambda(v)\ll X`$ and codimension between one and $O(X/\lambda)=o(m)$. As there, at some $j\in[m,2m)$ it is the lattice of fitting multiples of a monic unit polynomial $G$ vanishing at $x$ modulo $p$, of degree $d\ll X/L$. Indeed the block bound uses $j/d\gg s^{-1/8}$. All nonzero rank-$`k`$ dual sublattices there have determinant at least $e^{-\lambda k}$ and every subsequent log determinant increment for this polynomial is at most $\lambda$.

Let $`v_i`$ be the columns of the powers in the power basis modulo $G$, $`V_E`$ their matrix on a set $E$ and put

~~~math
          Z_E=V_E[-1/2,1/2]^E,\qquad G_E=V_E V_E^\top .
~~~

We use $Z$ for the whole word. Since $j/b\ll s^{1/4}$, on $U$ the integral relation lattice covers its real span with sup radius $1.47$. Also, on each interval of length at least $2j+1$, every internal column has leverage at most $2\lambda$ by using a $(j+1)$-block at that site. A neighboring column has squared cost of representation at most $e^{2\lambda}-1\le3\lambda$, by the Gram determinant formula. Translation of a full block is unimodular, so these facts hold on the final interval.

As in (7) of the cited construction there is an integral $`z_U`$ with

~~~math
          z_U+\big(\mathbb Z^d\cap Z_U/50\big)
                           \subseteq V_U\{0,1\}^U.                   \tag{5}
~~~

Cover $`2Z_U`$ by $`C_0^d`$ translates of $`Z_U/100`$ by the standard packing argument, with $`C_0`$ absolute. Each ternary reading on $U$ has an integral lift in a fixed translate of $`2Z_U`$. Within any covering translate, subtract one such lift. All resulting differences lie in $`Z_U/50`$, so (5) bounds the number of distinct residues there by $`|A_U|`$. Summing proves (3).

## Extending all colors

Take $R$ the least power of two at least $r$. In Lewis coordinates for the whole list write $`T v_i=\omega_i u_i`$, $`\|u_i\|=1`$, and

~~~math
            C_E=\sum_{i\in E}\omega_i u_i u_i^\top,\qquad
            C_{[0,n)}=\mathrm{Id}.
~~~

The [Lewis leverage bound (5)](keeping-the-volume-in-many-colors-with-prescribed-sites.md#a-partition-estimate) gives $`\max_i\omega_i\le 2\lambda`$. Split the prefix into $R$ colors simultaneously in the next two systems, using the [signing at every cut](../2026-12-19/disjoint-binary-masks-retaining-the-entire-common-measure.md#a-partition-with-one-of-every-color-per-group).

* Take the prefix in reverse order, starting with covariance $`G_U`$. Every inclusive leverage is at most $2\lambda$.
* Use the rows $`\sqrt{\omega_i}u_i^\top`$ on the prefix, with fixed covariance $`C_U`$, for the final comparison only. Their full squared row norms are at most $2\lambda$.

Each split halves the artificial covariance in each system. In the second system whiten by the current total, including its artificial share, exactly as in the [simultaneous volume argument (5)](many-disjoint-binary-sets-retaining-the-two-block-loss.md#a-simultaneous-volume-and-rounding-estimate). Since $R\lambda\ll s^{3/32}$ the hypotheses hold. Require distinct colors within each successive group of $R$ prefix sites, padding the last group. For every resulting prefix color $J$ and every final segment $W$ of the prefix we have

~~~math
       G_U/R+G_{J\cap W}\succeq G_{U\cup W}/(2R),
                 \qquad C_U/R+C_J\succeq\mathrm{Id}/(2R).            \tag{6}
~~~

Let $E=U\cup J$. In particular $`G_E\succeq G_{[0,n)}/(2R)`$, so every column in $E$ has leverage at most $4R\lambda$ there. Also

~~~math
                    \mathop{\mathrm{vol}}Z_E
                          \ge (2\mathrm e R)^{-d}\mathop{\mathrm{vol}}Z. \tag{7}
~~~

Indeed in Lewis coordinates the sum of absolute full minors on $E$ is at least $`\det C_E\ge(2R)^{-d}`$. In each minor replace the absolute determinant of the unit directions by its square and use Cauchy–Binet. The full volume in these coordinates is at most $`(\sum_i\omega_i)^d/d!=d^d/d!\le e^d`$.

We claim that some integral $`z_E`$ satisfies

~~~math
                    z_E+\big(\mathbb Z^d\cap Z_E/200\big)
                           \subseteq V_E\{0,1\}^E.                   \tag{8}
~~~

Start at $U$ and add the sites of $J$ in decreasing order. The squared representation cost of each new site using those already present is at most $\xi=6R\lambda$ by the first part of (6), taking $W$ to be all prefix positions strictly to its right. The [outward rounding argument (9)](the-sharp-cost-of-partitioning-the-powers-of-a-unit.md#rounding-and-counting) uses exactly this bound, integral generation on the initial set and its kernel covering with radius $1.47$. Here $U$ contains a power basis and has that covering. With one copy of each column it gives all integral points of

~~~math
             V_E\mathbf1/2+(1-4.5\xi^{1/3})Z_J+0.02 Z_U .
~~~

In detail the exterior rounding leaves a correction in $`V_U(-0.01,0.01)^U`$. The remaining target has a real preimage within $0.02$ of the constant half on $U$ and is integral. The correction by a relation yields binary digits since $`1.47+0.02<1.5`$. As $\xi\to0$, this region contains $`V_E\mathbf1/2+0.02Z_E`$. The [projected cell estimate (7)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits) gives an integer $`z_E`$ within $`2\pi\sqrt{4R\lambda}\,Z_E`$ of its center. The multiplier tends to zero, proving (8).

Pack disjoint interiors of translates of $`Z_E/800`$ centered in $Z$. Their union lies in $2Z$, so (7) bounds the size by $`(C_1R)^d`$. For a maximal packing, the translates of $`Z_E/400`$ cover $Z$. Choose one integral binary lift of each full residue in the common translated copy of $Z$. Within any piece their differences lie in $`Z_E/200`$. By (8) each piece contributes at most $`|A_E|`$ residues. This proves

~~~math
                   S_E\ge S-d\ln(C_1R)\ge S-O(X\ln r/L).
~~~

Choose $r$ of the colors, give each its own subinterval of $U$ using (4), and distribute the unused prefix sites to balance the sizes. The original prefix colors each have at most $\lceil(n-b)/R\rceil$ sites. Hence we can keep each final size at most $a+\lceil(n-b)/r\rceil=\lceil n/r\rceil$.

## The remaining range

For $`s^{-1/32}<r\le c/s`$, again take the next power of two $R$ and apply the [disjoint reading estimate (1)](../2026-12-19/disjoint-binary-masks-retaining-the-entire-common-measure.md) at the original prime, grouping consecutive sites. Its log support lower bound for each color is

~~~math
             nH+\tfrac12 D_0\ln(1/(Rs))-O(D_0),
~~~

where $`D_0`$ is the codimension there and $H=\ln M(F)$ is the same measure used to define $X$. With $c$ sufficiently small this is at least $nH=S-X$. Since $\ln r>L/32$ this suffices. Retain $r$ colors and distribute the remaining sites as above. This proves (1) throughout the range with sizes at most $\lceil n/r\rceil$.
