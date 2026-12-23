# An Abel mean that detects the number of neutral roots

## A finite average of ordinary counts

Take an $N$-bit prime $p$ and a multiplier $x$ of order at least $N$. Put

~~~math
 S_j=\ln\#\left\{\sum_{i=0}^{j-1} b_i x^i\bmod p:b_i\in\{0,1\}\right\},
       \qquad s=S_N/N,\qquad B_j=S_j-js .
~~~

For an integer $2\le m\le N^{1/3}$ define the finite Abel mean

~~~math
      A_m=\frac1m\sum_{j=1}^N(1-1/m)^{j-1}B_j .                      \tag{1}
~~~

The subtraction uses the observed rate at the original prime. A single small value of (1) controls individual counts over the entire interval. There is also a converse using just $`B_m`$. We use these facts to get a [nearly linear saving in the log count](#a-short-average-and-a-nearly-linear-saving) on a family sufficient for the uniform exponential growth problem.

## From the average to every length

**Theorem.** There is an absolute $`s_0>0`$ with the following property. Suppose $`s\le s_0`$, $m\to\infty$ and

~~~math
          U\le(\ln m)^2,\qquad U=A_m\ \text{or}\ U=B_m.              \tag{2}
~~~

Then all equality tests on binary words through length $2N$ agree with those at a nontorsion algebraic unit $\alpha$. Its minimal polynomial vanishes at $x$ modulo $p$. Write $d$ for the degree, $H=\ln M(\alpha)$, and $\nu$ for the number of conjugates of modulus one. Uniformly,

~~~math
  \boxed{\begin{aligned}
     0\lt H&\le s,\qquad d\ln(1/H)\ll H^{1/3}(1+U),
     \\ S_j&=jH+\nu\ln j+O(d\ln(2d))\qquad(1\le j\le2N).
  \end{aligned}}                                                       \tag{3}
~~~

For **both** $`V=A_m`$ and $`V=B_m`$ one has

~~~math
 \boxed{\begin{aligned}
 c d H^{-1/3}\ln(1/H)+\nu\ln m-C\nu\ln(2\nu+2)-o(1)
       &\le V
       \\ &\le \nu\ln m+C d\ln(2d).
 \end{aligned}}                                                        \tag{4}
~~~

All constants are absolute. In particular, for any $m\le t\le N^{1/3}$ with $\ln t\gg(\ln m)^2\ln\ln m$ we have $`A_t=\nu\ln t+O(d\ln(2d))`$, and likewise for $`B_t`$. If $\ln t/((\ln m)^2\ln\ln m)\to\infty$, **rounding either ratio to the nearest integer recovers $\nu$**.

### Extracting one length

Subadditivity gives $`B_j\ge -Cj^2/N`$ for $j\le N/2$. Indeed, write $N=aj+b$, $`0\le b<j`$, and use $`a B_j\ge bs-S_b\ge-j\ln 2`$. For $j>N/2$ the same estimate follows by increasing $C$. The total negative contribution to (1) is therefore $O(m^2/N)=o(1)$ by the second moment of a geometric variable.

In the average case the interval $[m,2m]$ has weight bounded below, so some $j$ there has $`B_j\ll 1+U`$. In the pointwise case take $j=m$. Since $`B_{2j}\ge-O(m^2/N)`$,

~~~math
     T_j=2S_j-S_{2j}=2B_j-B_{2j}\ll 1+U,\qquad
                       S_j/j\le s+O((1+U)/m).
~~~

Apply the [common lift (1)](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) at width $j$, with the original prime. Choose $`s_0`$ sufficiently small throughout. Any marked factor supplies a nontorsion unit with $d\ll1+U$ and $`0<H<S_j/j`$. Consequently $`d\ln(2N)+2NH<\ln p`$. A difference of binary words through length $2N$ nonzero at $\alpha$ has nonzero integral norm of absolute value below $p$, so cannot vanish at $x$. The reverse implication follows by reduction.

The [uniform count with neutral conjugates (1)](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums) and the [full linear term](equal-steps-in-the-ordinary-counts-at-one-prime.md#a-fixed-number-of-copies) now give the second line of (3) and

~~~math
            0\le s-H\ll d\ln(2N)/N .
~~~

In particular replacing $js$ by $jH$ in either test at any $t\le N^{1/3}$ costs $o(1)$. For the geometric weights of mean $t$, the weighted average of $\ln j$ through $N$ equals $\ln t+O(1)$. The upper bound follows by Jensen, and the negative part of $\ln(j/t)$ contributes at most $`t^{-1}\sum_{j\le t}\ln(t/j)\le1`$. The discarded tail has exponentially small mass. This proves the upper bound in (4) and the rounding assertion.

### Keeping the degree term

By [the simultaneous annulus estimate (10)](counting-all-annuli-of-a-binary-recurrence-without-separating-the-roots.md#adding-the-degree-term-to-the-annulus-sum), for every $j\ge2d^2$,

~~~math
        S_j-jH\ge c_1 d H^{-1/3}\ln(1/H)
                    +\nu\ln j-C_1\nu\ln(2\nu+2).
~~~

This applies for $H$ sufficiently small by our choice of $`s_0`$. For $`j<2d^2`$ use $`S_j\ge jH`$. Since $d\ll1+U\ll(\ln m)^2$, the omitted initial segment has weight $O(d^2/m)=o(1)$, and its contribution to the weighted log term is $O(d^3\ln(2d)/m)=o(1)$. Retaining half of the degree term suffices. This proves (4) also for $`B_m`$ since $m\ge2d^2$. Finally $\ln m-C\ln(2\nu+2)>0$ for large $m$ by the preliminary degree bound. This gives the first line of (3).

## Exact cutoffs for the number of neutral roots

Fix $`0<\theta\le s_0/\ln2`$, decreasing $`s_0`$ if necessary. Use either $U$ in (2) and any $m=m(N)\to\infty$ with $m\le N^{1/3}$. For $b\ge0$ let $`R_N(b)`$ be the maximum of $`S_N/\ln p`$ over the eligible inputs subject to

~~~math
                 S_N\le\theta\ln p,\qquad U\le b ,
~~~

taking an empty maximum to be zero. Let $`\mathcal H_k`$ consist of $\ln M(\alpha)/\ln2$ for all nontorsion algebraic units with **at most** $k$ conjugates of modulus one. Use $k=\infty$ for all nontorsion units. For each fixed integer $k\ge0$ and each $`w_m\to\infty`$ with $`w_m=o(\ln m)`$,

~~~math
 \boxed{\begin{aligned}
   \lim_N R_N(k\ln m+w_m)&=\sup(\mathcal H_k\cap(0,\theta)),
   \\ \lim_N R_N((\ln m)^2)&=\sup(\mathcal H_\infty\cap(0,\theta)).
 \end{aligned}}                                                        \tag{5}
~~~

Use zero for the empty supremum. Indeed (3) gives $`H\le s<\theta\ln2`$ and $`S_N/\ln p=H/\ln2+o(1)`$. In the first line (4) forces $\nu\le k$ since $\ln(2\nu+2)=O(\ln\ln m)$.

Conversely take any fixed unit on the indicated right side. The [fixed-unit comparison](a-strict-saving-for-the-even-powers-at-every-prime.md#two-exact-limits-at-a-fixed-threshold) supplies a reduction at every sufficiently large bit length, retaining the log measure and the partitions of the resulting unit through $2N$. Taking the product within one class of conjugates modulo roots of unity can only decrease the number of neutral conjugates. For this fixed unit the [uniform count with neutral conjugates](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums) gives $`U=\nu\ln m+O_\alpha(1)`$ and $`S_N/\ln p\to H/\ln2`$. Thus both restrictions hold eventually. This proves (5).

There is a distinction at the exact boundary. If $U\le k\ln m+B$ for fixed $B$, then $\nu\le k$ eventually and **the slice $\nu=k$ has bounded degree**, by (4). It therefore has a positive gap by finiteness at bounded degree and bounded measure. The lower slices need not have bounded degree by this argument. For even $k$ the first limit in (5) also holds at the simple threshold $(k+1)\ln m$, because the neutral conjugates occur in nonreal pairs.

## A short average and a nearly linear saving

Here we can dispense with the cutoff on $`S_N`$ altogether. Set $r=1-1/m$. Use either one short word or its Abel average, with the following normalization,

~~~math
        V_m=\frac{S_m}{m}
        \qquad\text{or}\qquad
        V_m=\frac{\sum_{j=1}^N r^{j-1}S_j}
                   {\sum_{j=1}^N j r^{j-1}} .
~~~

In the second case $`A_m=(V_m-s)\sum_{j=1}^N j r^{j-1}/m`$.

**Theorem.** Uniformly for all sufficiently large $m$, $N\ge m^3$, all eligible inputs and all integers $q\ge278$,

~~~math
 \boxed{\displaystyle
     V_m\le\frac{\ln2}{q}
       \quad\Longrightarrow\quad
     \frac{S_N}{N}\le\frac{\ln2}{q}
              -c\,\frac{q^{1/3}(\ln q)\ln\ln m}{m}.}                  \tag{6}
~~~

Here $c>0$ is absolute. With $`C_1=\exp S_N`$ and $`C_2`$ the number of subset sums of the first $N$ even powers, the conclusion implies

~~~math
      \ln C_2\le2\ln C_1
          \le\frac{2\ln p}{q}-c\,\frac{N}{m}q^{1/3}(\ln q)\ln\ln m       \tag{7}
~~~

after decreasing $c$, since $`0<N\ln2-\ln p<\ln2`$. For $m=\lfloor\ln\ln N\rfloor$ the log saving at fixed $q$ is at least a constant times $N\ln\ln m/m$. This is $N^{1-o(1)}$. The premise using one prefix is exactly the integer comparison $`(\exp S_m)^q\le2^m`$.

### Finding a common unit

Some $j\in[m/2,2m]$ satisfies $`S_j/j\le3(\ln2)/q`$. Indeed for the Abel average the fraction of weight $j r^{j-1}$ on this interval tends to $`\int_{1/2}^2 t e^{-t}\,dt>1/3`$. For the single count take $j=m$. There is a collision at this length. Strip initial zeros from its difference polynomial and normalize the leading sign. Pick a monic irreducible factor $P$ vanishing at $x$ modulo $p$, and write $\alpha$ for a root. Its constant term is a unit and $d=\deg P\le2m$. It is noncyclotomic since a cyclotomic factor of order $a$ would have $a\ge N$, hence $d=\varphi(a)\gg N/\ln N$.

By Jensen and Parseval $`0<H=\ln M(P)\le\tfrac12\ln(2m)`$. Thus at length $j$ the norm bound $`d\ln j+jH<\ln p`$ gives exact transfer. As in [the short lift (3)](a-strict-saving-for-the-even-powers-at-every-prime.md#a-short-list-and-a-height-strictly-below-the-threshold), the first-bit prediction estimate gives

~~~math
        \tfrac12(1-e^{-2H})\le S_j/j\le 3(\ln2)/278 ,
~~~

so $`H<0.011`$ and $`d\ln(2N)+2NH<\ln p`$. We now have exact transfer through $2N$. The first $d$ powers are independent, so $`d\le S_j/\ln2\le6m/q<m`$. The full linear term gives $`H\le V_m\le(\ln2)/278<1/400`$. All these estimates are independent of the small constant $`s_0`$ in (2).

### Passing from the average to a degree bound

Put $`E_v=S_v-vH`$ for $1\le v\le2N$. The [rank and persistence bounds (3)](the-exact-scale-of-the-excess-for-every-integral-recurrence.md#earlier-distinct-remainders-persist) give

~~~math
       E_v\ge(\ln2-H)\min(v,d),\qquad
       E_u\le E_v+d\ln64 \quad(1\le u\le v\le2N).
~~~

Thus $`E_v\gg E_m`$ for $m\le v\le2m$. This interval carries a fixed positive fraction of the geometric weights and $`\sum_{j=1}^N j r^{j-1}\le m^2`$. In either definition of $`V_m`$,

~~~math
      d\ll E_m\ll m(V_m-H)\le m\big((\ln2)/q-H\big).                  \tag{8}
~~~

In particular the difference on the right is strictly positive.

For $q\to\infty$ put $`u=\min(m,\lceil qE_m\rceil)`$. Then $`u\asymp qE_m`$, $u/d\gg q$, and $`S_u\ll E_m`$ by persistence. Apply [the fourth root estimate (1)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) at $u$ to get

~~~math
       E_m\gg d^{3/4}u^{1/4}(\ln q)^{3/4},\qquad
       E_m\gg d q^{1/3}\ln q .                                       \tag{9}
~~~

The second bound also holds for bounded $q$ by (8).

Since $d\le m$, the degree bound (3) of the same reference gives $q\ll(\ln m)^3$, using finiteness for bounded degrees. If $(\ln2)/q-H\le m^{-1/2}$, the [integer norm estimate (7)](a-strict-saving-for-the-even-powers-at-every-prime.md#the-cost-of-calibrating-at-a-rational-power-of-two) gives

~~~math
       4^{1-2^d}\le 2-M(P)^q\le2q\,m^{-1/2},
       \qquad d\ge\log_2\ln m-O(1).
~~~

Together (8) and (9) give $(\ln2)/q-H\gg q^{1/3}(\ln q)\ln\ln m/m$. This holds immediately if the difference exceeds $m^{-1/2}$. Finally by packing and (8),

~~~math
      0\le S_N/N-H\le d\ln(1+2N)/N
            \ll (m\ln(1+2N)/N)\big((\ln2)/q-H\big).
~~~

The factor in parentheses multiplying the difference tends to zero. This proves (6).

## The remaining uniform bound

Fix **any** rule $m=m(N)\to\infty$ with $m\le N^{1/3}$, and either choice of $`V_m`$. Uniform exponential growth is equivalent to the following assertion. There exist a fixed integer $q\ge278$ and $\eta>0$ such that at infinitely many bit lengths every eligible pair satisfies

~~~math
         V_m\le(\ln2)/q
              \quad\Longrightarrow\quad S_N/N\le(\ln2)/q-\eta .     \tag{10}
~~~

Indeed, under uniform growth choose $q$ so large that the conclusion of (6) is below the uniform lower rate. Then the hypothesis is eventually impossible. If growth fails, the [powering argument after (10)](a-strict-saving-for-the-even-powers-at-every-prime.md#consequence-for-the-remaining-inequality) gives fixed units with positive log measure arbitrarily close to $(\ln2)/q$ from below. Each has eligible reductions at all large bit lengths. The individual count formula for each fixed unit gives $`S_N/N\to H`$ and $`V_m\to H`$ in either definition. Consequently any fixed $\eta$ fails eventually. The same equivalence holds with $`\ln C_2/(2N)`$ in the conclusion by using the units with distinct conjugate squares from that argument.

The normalized saving in (6) still tends to zero for every fixed $q$ and every divergent choice of $m$. Taking $m$ bounded would discard the fixed units that justify the converse.

## A Tauberian comparison up to the full length

We can drop the condition $N\ge m^3$ from the comparison of the two tests. Allow **all** sufficiently large $m\le N$ in (1), and put

~~~math
            M_m=\max_{1\le j\le m}|S_j-js|.
~~~

**Theorem.** For sufficiently small absolute $`s_0>0`$ and $`s\le s_0`$,

~~~math
 \boxed{\begin{aligned}
       A_m&\asymp M_m &&(m\le N),
       \\ S_m-ms&\asymp M_m &&(m\le\rho N)
 \end{aligned}}                                                        \tag{11}
~~~

with an absolute $\rho>0$. In particular the average is nonnegative. The second comparison needs a restriction at the right endpoint since $`B_N=0`$.

### Positivity for any subadditive sequence

Let $`F_k=\sum_{j=1}^k B_j`$. Subadditivity gives $`(k-1)B_k\le2F_{k-1}`$ for $2\le k\le N$ by summing over all splits. If some $`F_i<0`$ with $`i<N`$, every subsequent $`B_j`$ is strictly negative by induction, contradicting $`B_N=0`$. Also $`F_N=F_{N-1}`$. Thus

~~~math
       A_m=\frac{1}{m^2}\sum_{k=1}^{N-1}r^{k-1}F_k
                       +\frac{r^{N-1}}m F_N\ge0 .                    \tag{12}
~~~

Moreover $`B_v\le\lceil v/m\rceil M_m`$ by subadditivity, giving $`A_m\ll M_m`$. These facts hold at every rate. In particular the Abel choice of $`V_m`$ is always at least $s$.

### Why one value controls the preceding interval

Consider a length $j\le\rho N$. If $`S_j/j`$ is at least a fixed small constant $\tau$ and $s\le\tau/2$, then $`B_j\ge j\tau/2`$ already controls $`M_j`$. Otherwise use the [common lift (1) and (7)](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) at $j$, taking $\tau$ sufficiently small. Write $`h=H_G`$ for the log measure of the resulting polynomial and $`Y=S_j-jh>0`$. Reduction modulo $p$ can only decrease the count of remainders modulo $G$. Hence for all $v\ge1$,

~~~math
           S_v\le vh+C Y\big(1+\ln^+(v/j)\big).
~~~

Choose $\rho$ so small that $Ct(1+\ln(1/t))\le 1/2$ for $`0<t\le\rho`$. Taking $v=N$ gives

~~~math
                 B_j=Y+j(h-s)\ge Y/2 .
~~~

For every $v\le j$ we get $`B_v\le(v/j)(B_j-Y)+CY\ll B_j`$. To control the other sign, write $N=av+b$ with $`0\le b<v`$ and set $`B_0=0`$. Then $`0\le a B_v+B_b`$. This proves $`M_j\ll B_j`$ as claimed.

### Returning to the average

Take $k=\lfloor\rho m/4\rfloor$. Throughout $k\le j\le3k$ we have $`B_j\gg M_j\ge M_k`$. By positivity of $`F_{k-1}`$ this implies $`F_j\gg k M_k`$ for $2k\le j\le3k$. Keeping these terms in (12) gives $`A_m\gg M_k`$. Splitting each $v\le m$ into at most $\lceil m/k\rceil$ words gives $`B_v\ll M_k`$. Applying the same remainder argument at $N$ bounds the negative part as well. This proves (11).

## A saving at every averaging scale

There exists an absolute $`q_0`$ such that for $`q\ge q_0`$ the [saving (6)](#a-short-average-and-a-nearly-linear-saving) holds for **all** sufficiently large $m\le N$ in the Abel version, and $m\le\rho N$ in the single-word version. Formula (7) holds in these ranges as well, since the log saving tends to infinity even at $m=N$.

To see this, suppose $`V_m\le t=(\ln2)/q`$. For the Abel version $`s\le V_m`$ by (12). For the other version $`s\le(1+m/N)V_m`$ by splitting into words of length at most $m$, so $s$ is small enough to use (11), which then gives $`s\le V_m`$. In both cases, with $\delta=t-s$,

~~~math
                  M_m\ll m(V_m-s)\le m\delta .
~~~

Take $j=\lfloor\rho m/4\rfloor$. We have $`S_j/j\le s+O(\delta)\ll1/q`$. Use the lift at $j$ as above, and choose a marked factor $P$ of degree $d$ and log measure $H$. The [degree estimate (1)](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) gives

~~~math
       d q^{1/3}\ln q\ll Y\le2B_j\ll m\delta ,
       \qquad 0\lt H\le h\le S_j/j\ll 1/q .                             \tag{13}
~~~

Here $h$ denotes the measure in logs for $G$, which can exceed $H$. At length $N$, packing at the roots of $P$ and reduction give $s\le H+d\ln(1+2N)/N$. By (13) and $N\ge m$ we obtain

~~~math
              t-O(\delta\ln(2m))\le H\le t+O(\delta).
~~~

As before $q\ll(\ln m)^3$. If $\delta\le m^{-1/2}$, then $M(P)^q=2+O(q\delta\ln(2m))$, and **equality to two is impossible** since this is an algebraic unit. Its degree is at most $2^d$ and its conjugates have modulus at most $`M(P)^q<3`$. Taking the norm of the difference from two gives

~~~math
       5^{1-2^d}\le |2-M(P)^q|\ll q\delta\ln(2m).
~~~

Thus $`d\ge\log_2\ln m-O(1)`$, and (13) proves the asserted saving. Larger $\delta$ gives the result directly.

The equivalence (10) also extends to these ranges with $`q\ge q_0`$. The fixed-unit argument only needs $m\to\infty$ and $m\le N$ for convergence of $`V_m`$. In fact the truncated denominator is $\gg m^2$, while the weighted sum of the fixed-unit errors is $`O_\alpha(m\ln(2m))`$ by geometric summation. At $m=N$ the hypothesis uses the entire interval of lengths. The unresolved estimate is a positive constant in (10), uniform in the bit length.

## The series of averages at consecutive minima

Here is a way to isolate the remaining summability question. For $i\ge2$ let $n=2^i$. At this step use **$`n^3`$-bit primes** and multipliers of order at least $n^3$, minimizing the ordinary count at length $n$. Choose any minimizer, put $`s_i=S_n/n`$ and form

~~~math
     Z_i=\frac1{n S_n}\sum_{j=1}^n
                     (1-1/n)^{j-1}\left(S_j-j s_i\right).
~~~

All counts within one coefficient use the **same** prime and multiplier. Thus $`Z_i=A_n/S_n`$ with endpoint $n$ in (1). Ignore any initial missing inputs. The proof of (11) uses only $p>2^{n-1}$ and order at least $n$, so applies here.

At all sufficiently late indices with $`s_i`$ sufficiently small,

~~~math
     \boxed{\displaystyle
        \ln\frac{s_{i-1}}{s_i}\ll Z_i
                        \ll\ln\frac{s_i}{s_{i+1}}.}                    \tag{14}
~~~

Indeed the [transfer of the ordinary minimum](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units) identifies $`s_i`$ with the minimum log support per site for nontorsion algebraic units at length $n$. These minima decrease weakly on doubling by subadditivity. For any minimizing input at small rate, the marked factor of a first collision has degree at most $n$ and log measure at most $(\ln n)/2$. Its norm test applies simultaneously through $2n$ because the prime has $n^3$ bits, and its order precludes a cyclotomic factor. Hence $`S_{n/2}\ge (n/2)s_{i-1}`$ and $`S_{2n}\ge 2n s_{i+1}`$. By (11),

~~~math
       n(s_{i-1}-s_i)/2\le M_n\ll A_n .
~~~

For the upper bound take the common lift at width $n$. As in the proof of (11), $`S_v\le vh+O(Y)`$ for $v\le n$, where $`Y=S_n-nh>0`$. Thus $`A_n\ll Y`$, and by [the two-block bound (1)](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients),

~~~math
         Y\ll 2S_n-S_{2n}\le 2n(s_i-s_{i+1}).
~~~

Divide by $`S_n`$ and use $1-1/u\le\ln u\le u-1$ for $u\ge1$. This proves (14).

If $J$ starts a tail where (14) holds, then for $`1/2\le z<1`$,

~~~math
 \boxed{\displaystyle
       \sum_{i\ge J} Z_i z^{i-J}
        \asymp (1-z)\sum_{i\ge J} z^{i-J}\ln\frac{s_{J-1}}{s_i}
        \ll_J 1+\ln\frac1{1-z}.}                                    \tag{15}
~~~

The comparison follows by summing (14) and shifting one index. The upper bound uses $`s_i\gg(\ln i/i)^3`$ from the same transfer result and Jensen's inequality on $\ln i$ with geometric weights.

In particular uniform exponential growth is equivalent to the existence of an integer $q\ge1$ such that

~~~math
            \sup_{0\lt z<1}\ \sum_{i:\,q s_i\le\ln2}Z_i z^i<\infty .    \tag{16}
~~~

Under growth the sum is eventually empty for sufficiently large $q$ by the unit comparison. Under failure $`s_i\to0`$ and (15) diverges as $z\uparrow1$ for every starting point on the tail. Positivity (12) precludes cancellation.

There is a sparse version. For any prescribed increasing sequence of indices $`i_k`$, in (16) one may use only $`i=i_k`$ and multiply each retained coefficient by $`2^{i_k-i_{k-1}}`$ for $k\ge2$. Indeed at $`b=i_k`$, $`a=i_{k-1}`$, the same argument using the prefix of length $2^a$ gives

~~~math
              \ln(s_a/s_b)\ll 2^{b-a} Z_b
~~~

on the small-rate tail. Under failure the left sides sum to infinity, so the weighted series is unbounded by positivity. For bounded gaps no extra weights are needed. The unresolved part of (16) is replacing the growing upper bound in (15) by one independent of $z$.
