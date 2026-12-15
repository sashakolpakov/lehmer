# The exact overlap of two digit blocks at fixed prime-field radices

At an odd prime $`p`$ let $`n=\lceil\log_2p\rceil`$, and take all $`x\in\mathbb F_p^\times`$ of order at least $`n`$. Let $`A`$ be the distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$. Fix $`0<t<1`$, set $`J=2^{\lceil tn\rceil}`$, $`S=(J-1)A`$ and $`D=S-S`$. Here $`(J-1)A`$ is a sumset, whereas $`JD`$ denotes scalar multiplication. Define

~~~math
             F(t)=\liminf_{p\to\infty}\min_x
                       \frac{\log_2|D\cap JD|}{n}.
~~~

The minimum has **no condition on the doubling or size of $`A`$**. The same function is obtained using $`|S|^2/|S+JS|`$ in place of the intersection, the maximum number of representations as $`u+Jv`$ for $`u,v\in S`$, or the additive energy of $`S,JS`$ divided by $`|S|^2`$. All four formulas persist on any density-one set of primes.

Write $`v=\log_2\tau`$ for Lehmer's degree-ten number and $`w=\log_2\rho`$ for the plastic number, the real root of $`X^3-X-1`$. Throughout $`1/105\le t<1`$ the answer is as follows. In particular, at $`J=2^{\lceil n/100\rceil}`$ the smallest limiting growth base of the intersection is exactly $`\tau`$.

| Range of $`t`$ | $`F(t)`$ |
| --- | --- |
| $`1/105\le t\le a`$ | $`v`$ |
| $`a\le t\le b`$ | $`2v+20t-1`$ |
| $`b\le t\le c`$ | $`w`$ |
| $`c\le t\le2c`$ | $`2w+6t-1`$ |
| $`2c\le t<1`$ | $`1`$ |

The three constants are $`a=(1-v)/20`$, $`b=(1+w-2v)/20`$ and $`c=(1-w)/6`$. Numerically they are $`0.03828837\ldots`$, $`0.04686100\ldots`$ and $`0.09905246\ldots`$. The lower endpoint $`1/105`$ is a certified range of agreement. It need not be a breakpoint.

## A finite computation at every positive radix exponent

For a nontorsion algebraic unit of degree $`d`$ write $`h=\log_2 M`$. A single such unit contributes the function

~~~math
 f_{d,h}(t)=2\min(1,h+dt)-\min(1,h+2dt)
           =\min(1,\max(h,2h+2dt-1))\qquad (0\lt h<1).
~~~

For every $`t`$ the exact answer is

~~~math
       F(t)=\min\big(\{1\}\cup
                 \{f_{d,h}(t):d<1/t,\ 1\lt M<2\}\big).                    \tag{1}
~~~

For rational $`t>0`$ the formula uses a finite search of coefficient boxes $`|P_j|\le2\binom dj`$. Every comparison can be made with real algebraic numbers by taking powers of two and clearing rational exponents.

Here is why the search covers the prime-field minimum. When $`S`$ fills the field, the four quantities all equal $`p`$. Otherwise the missing-cap inverse at $`\log J-O(\log\log n)`$ produces a marked nontorsion unit polynomial with $`d\le1/t+o(1)`$ and $`M<2`$. The degree is bounded for fixed $`t`$, so a subsequence has a fixed polynomial $`P`$. A possible boundary degree $`d=1/t`$ has $`h+dt>1`$ and contributes only the value one. [Missing-cap inverse at the two digit blocks](overlap-between-two-adjacent-blocks-of-binary-digit-places.md)

Fix any such $`P`$ and any scalar reduction of a root $`\alpha`$ at a sufficiently large prime. For fixed $`s>0`$, at any integral cap $`T=2^{sn+o(n)}`$, the fixed-source cap estimate gives

~~~math
                \frac1n\log_2|TA|=\min(1,h+ds)+o(1).
~~~

Indeed the covering cap is comparable to $`(p/V)^{1/d}`$, where $`V\asymp_P n^\nu M^n`$ and $`\nu`$ counts the unit-circle conjugates. The occupied fraction at cap $`T`$ is comparable to the smaller of one and the $`d`$th power of the ratio to the covering cap. Apply this twice, since $`S+JS=(J^2-1)A`$ by the two-place representation of each digit. It follows that the normalized logarithm of $`|S|^2/|S+JS|`$ tends to $`f_{d,h}(t)`$. Completely split primes give a positive-density set realizing each fixed source. Every root there has order at least $`n`$ eventually, since the absolute norm of $`\alpha^k-1`$ for $`k<n`$ is nonzero and at most $`2^dM^k<p`$ for fixed $`M<2`$. [Fixed-source count through the covering cap, equation (3)](the-fraction-of-a-prime-cycle-filled-below-the-covering-digit-cap.md#counts-from-a-fixed-polynomial-up-to-the-covering-cap)

## Why the centered intersection has the same exponent

The ratio of cardinalities bounds the normalized energy from below by Cauchy–Schwarz, and the normalized energy is at most the largest representation count. Subtracting a fixed pair in a largest fiber shows that the intersection contains at least that many residues.

For the reverse estimate at a fixed $`P`$, work in the order $`\Lambda=\mathbb Z[\alpha]`$. At each embedding $`\sigma`$ set $`a_\sigma=\sum_{i<n}|\sigma\alpha|^i`$, and let $`\mathcal B`$ be the product of intervals and disks with these radii, using one disk at each nonreal conjugate pair. Thus $`V=\prod_\sigma a_\sigma`$, counting both complex embeddings. The norm of a nonzero element of the reduction kernel $`\Lambda_p`$ is divisible by $`p`$. This follows by taking its multiplication determinant on the power basis and reducing at the marked scalar root. Consequently two distinct points of $`\Lambda_p`$ are separated in the norm of $`\mathcal B`$ by at least $`(p/V)^{1/d}`$. In $`\Lambda`$ itself the separation is at least $`V^{-1/d}`$.

Choose one pair of native representatives $`a',b'\in\Lambda\cap J\mathcal B`$ for each intersection residue, with $`a'\equiv Jb'\pmod{\Lambda_p}`$. The difference $`e=a'-Jb'`$ lies in $`\Lambda_p\cap 2J^2\mathcal B`$. By packing disjoint norm balls around these differences, their number is $`O_d(1+J^{2d}V/p)`$. For each fixed $`e`$, the representative $`b'`$ lies in the translate $`\mathcal B-e/J`$. The second separation bound gives $`O_d(V)`$ possibilities, by the same packing argument and $`V\ge1`$. Each choice determines the intersection residue. We obtain the upper bound

~~~math
             |D\cap JD|\ll_d\min\{p, V(1+J^{2d}V/p)\}.
~~~

Its exponent is exactly $`f_{d,h}(t)`$. This proves (1) for the centered intersection and both intervening quantities, even when different native sums coincide after reduction at the larger cap.

## Which sources attain the displayed intervals

The function $`f_{d,h}`$ is nondecreasing in $`d`$ and $`h`$. One may restrict the search to units with no root-of-unity quotient between distinct conjugates. Otherwise multiply the members of each torsion-quotient class to obtain a unit with the same measure and lower degree. [Class-product reduction](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

In degrees 10 through 55 every measure is at least $`\tau`$. Thus the degree-ten source dominates those degrees. In degrees below ten the finite small-measure census and Smyth's nonreciprocal bound leave only the golden quadratic at degree two, the plastic cubic, and the octic with $`M=1.280638\ldots`$ as possible improvements on the degree-three branch. More precisely, a unit of degree at least three in this range and measure at least $`\rho`$ is already dominated by that cubic. The smallest quadratic has measure $`\phi=(1+\sqrt5)/2`$. [Mossinghoff, Rhin and Wu, Theorem 1 and Table 1](https://doi.org/10.1080/10586458.2008.10128872) · [Low-degree census and root comparisons](when-lehmer-subset-sums-become-fewer-than-plastic-subset-sums.md)

Write $`h_o`$ for the logarithm to base two of the octic measure. Since $`2(h_o-v)>4b`$, its affine expression exceeds that of the degree-ten source up to $`b`$. Its height is greater than $`v`$, so its branch cannot improve on the degree-ten branch there. At $`b`$ its affine expression is greater than $`w`$, and from $`b`$ onward its slope 16 exceeds the cubic's slope six. For the quadratic $`\log_2\phi-w>2c`$. It is above $`w`$ up to $`c`$, and on $`[c,2c]`$ its affine expression exceeds the cubic's. The quadratic has also saturated when the cubic saturates. For the numerical comparisons it suffices to use $`0.234<v<0.235`$, $`0.405<w<0.406`$, $`h_o>0.35`$ and $`\log_2\phi>0.69`$.

It remains to control $`d\ge56`$. At $`t=1/105`$ compare $`M`$ to $`\sqrt{2\tau}\,2^{-d/105}`$. At degree 56 the threshold is below $`1.05980`$, whereas the paired-conjugate determinant bound gives $`M>1.0605`$. At even degrees 58 through 64 the threshold is below $`21/20`$, the earlier certified lower bound there. At $`d\ge66`$ it is below one. Odd-degree units of measure below $`\rho`$ are excluded by reciprocity. Thus all larger degrees give at least $`v`$ at $`1/105`$ and subsequently. They have saturated by $`t=a`$ since $`56a>1`$. The minimum of the two surviving functions gives the table. In fact the same comparisons extend its first interval down to $`(1+v-2\log_2(1.0605))/112=0.009506636\ldots`$. [Paired-conjugate bound at degree 56](a-degree-56-measure-bound-from-weighted-confluent-rows.md) · [Certified degree-58 through degree-64 bound](../2026-12-14/the-exact-cubic-logarithmic-gram-margin-in-all-signatures.md)

The next exponent of the form $`1/k`$ leaves a single exact test. At $`t=1/106`$ a strict drop $`F(t)<v`$ occurs if and only if some degree-56 nontorsion unit has

~~~math
                    M<\sqrt{2\tau}\,2^{-56/106}=1.06349582\ldots .
~~~

At $`1/106`$ the degree-58 threshold is less than $`21/20`$, and the degree-66 threshold is below one. All smaller and odd degrees are covered as above. At this threshold the trace certificate leaves only Salem numbers up to sign and units with exactly one nonreal pair of expanding roots. Their degree-28 trace field must have class number one. [Two possible signatures and their endpoint resultants](the-two-trace-signatures-and-endpoint-resultants-below-1-0635.md)

The numerical comparisons follow using $`1.17628<\tau<1.17629`$ and integer powers: $`m>\sqrt{2\tau}\,2^{-d/k}`$ is equivalent to $`m^{2k}2^{2d}>(2\tau)^k`$.

## The slopes at zero and an exact last degree

Let $`h_*`$ be the infimum of $`\log_2 M`$ over nontorsion units. Formula (1) gives $`F(t)\downarrow h_*`$ as $`t\downarrow0`$ by taking each fixed source in turn. It makes $`F`$ continuous and piecewise affine on every compact subinterval of $`(0,1)`$. If a source attains $`h_*`$, and $`d_*`$ is the smallest such degree, the maximal initial interval on which $`F=h_*`$ ends at exactly $`(1-h_*)/(2d_*)`$. Indeed equality at positive $`t`$ requires an actual minimizing source there with $`h=h_*`$ and $`2dt\le1-h_*`$.

There is a quantitative alternative using the right derivative. If the infimum is attained then $`tF'_+(t)=0`$ near zero. If the infimum is unattained then

~~~math
                \limsup_{t\downarrow0}tF'_+(t)=1-h_* .                 \tag{2}
~~~

At each $`t<a`$ where $`F'_+(t)>0`$ the finite minimum is given immediately to the right by an affine part of some source of height $`h`$. Continuity gives $`tF'_+(t)=1+F(t)-2h`$, with $`h_*\le h\le F(t)`$. When the infimum is unattained these positive slopes must occur arbitrarily close to zero, since a constant initial interval would attain its value in a finite list. This proves (2).

In particular a proved bound $`tF'_+(t)<1-v`$ for every $`0<t<t_0\le a`$, with explicit $`t_0`$, determines the exact global minimum by a finite calculation. Since $`F\le v`$ there, every nonzero slope would have $`tF'_+(t)\ge1-F(t)\ge1-v`$. Thus the interval is constant. Evaluate (1) at any rational $`u\in(0,t_0)`$ to obtain $`h_*=F(u)`$, realized in degree at most $`\lfloor(1-F(u))/(2u)\rfloor`$. An estimate of this kind has yet to be proved on the remaining small radices.

There is a weaker integral target for a positive gap. Let $`W`$ be the logarithmic length $`\int dt/t`$ of the subset of $`(0,1/104)`$ where $`F'_+(t)>0`$. Unconditionally,

~~~math
 \ln\frac{1+v-2h_*}{1-h_*}\ \le W\le\ \ln\frac{1-h_*}{1-v}.
~~~

Indeed, on the rising intervals $`1-F\le tF'_+\le1+F-2h_*`$. Integrate with respect to $`F`$ from $`h_*`$ to $`v`$, first on compact intervals and then take the limit towards zero. Thus $`W\le B<\ln(1+v)`$ would give $`h_*\ge (1+v-e^B)/(2-e^B)>0`$. The current unconditional upper estimate is $`W\le-\ln(1-v)`$, about $`0.267`$. Under a vanishing gap the required lower estimate is about $`0.210`$. Controlling this remaining length, or the individual slopes in (2), would give an unrestricted conclusion.

## A discontinuity test for a specified gap

For $`0<y<1`$ let $`T(y)`$ be the supremum of the radix exponents $`t`$ at which $`F(t)<y`$, with supremum zero for an empty set. Equation (1) gives, when positive,

~~~math
              T(y)=\max_{h\lt y}\frac{1+y-2h}{2d}.
~~~

The maximum is attained because once a positive candidate is known, sufficiently large degrees give smaller values. Also $`T(y)\to0`$ as $`y\downarrow0`$: each bounded degree has a positive minimum, and the displayed upper bound tends to zero as $`d\to\infty`$, uniformly for $`y<1`$.

Fix a unit height $`0<y<1`$, and take the least degree $`d`$ attaining this height. Its first admission gives a right jump of size

~~~math
             \max(0,(1-y)/(2d)-T(y)).
~~~

To decide whether this is positive one needs only the earlier heights $`h'<y`$ in degrees $`d'<d(1+y)/(1-y)`$. Indeed outside that range $`(1+y-2h')/(2d')<(1-y)/(2d)`$ since $`h'>0`$. Only a finite initial segment can compete even close to the latter positive threshold. When $`y`$ is a strict degree record, all competitors of degree at most $`d`$ are already excluded. The relative width of the remaining degree interval is $`2y/(1-y)`$.

For any specified $`0<y_0<1`$, all nontorsion units satisfy $`h\ge y_0`$ **if and only if $`T`$ has no jump on $`(0,y_0)`$**. In fact any witness $`(d_0,h_0)`$ with $`h_0<y_0`$ forces such a jump in a calculable finite range. Minimize $`d/(1-h)^2`$ among sources of height $`h\le h_0`$. The given witness bounds this search by $`d\le d_0/(1-h_0)^2`$. Choose a minimizer. If an older $`h'<h`$ could mask its jump, the score comparison would imply

~~~math
           \frac{d'}{d}\le1+\frac{2(h-h')}{1-h}
                     <\left(\frac{1-h'}{1-h}\right)^2.
~~~

This would strictly improve the minimizing score. Thus a jump occurs at $`h\le h_0`$. The forward implication follows from $`T=0`$ on the indicated interval. This finite witness argument describes how to detect a drop once any smaller unit is given.

In particular, if the gap vanishes, this prime-field statistic must jump at infinitely many thresholds tending to zero. Each such threshold is the logarithm to base two of an actual unit measure. Continuity only at rational thresholds holds automatically in $`(0,1)`$: for every nonzero rational $`q`$, the number $`2^q`$ cannot be an algebraic unit, while every candidate measure in the formula is an algebraic unit. The missing continuity statement includes the irrational thresholds as well.

## A generating function with finite coefficients to compute

Set $`t_j=2^{-j}/104`$ for $`j\ge0`$, and let $`w_j`$ be the logarithmic length of the rising intervals in $`[t_{j+1},t_j]`$. Each $`w_j`$ can be computed with certified error from a finite list by (1). Intersections of two affine parts have endpoints given by rational linear combinations of logarithms to base two of algebraic numbers, so deciding their order reduces to comparing positive algebraic numbers. The length of each resulting interval $`(u,v')`$ is $`\ln(v'/u)`$.

The series $`G(z)=\sum_{j\ge0}w_jz^j`$ has nonnegative coefficients and $`G(1)=W`$. If the gap vanishes, its tails satisfy

~~~math
        \liminf_{j\to\infty}\left(\frac{j}{\ln j}\right)^3
                     \sum_{k\ge j}w_k\ge \frac{9}{4(\ln 2)^4}.
~~~

Indeed every source competing at $`t_j`$ has $`d<104\cdot2^j`$. Louboutin's degree lower bound, also valid for the running minimum, gives $`F(t_j)\ge(9/(4(\ln2)^4)-o(1))(\ln j/j)^3`$. Three powers of $`\ln2`$ come from the degree and one from the height in base two. The preceding integral bound with $`F(t_j)`$ replacing $`v`$ gives $`\sum_{k\ge j}w_k\ge\ln(1+F(t_j))`$ under a vanishing gap. [Running-minimum height bound](radial-increments-counting-only-new-record-measures.md#the-coefficient-and-the-finite-stopping-rule)

Even an explicit bound $`B`$ for the single weighted sum $`\sum_{j\ge0}c_jw_j`$, where $`c_j=(j+10)^3/\ln^4(j+10)`$, would give a terminating finite calculation of a positive gap. Put $`c_{-1}=0`$. By summation of nonnegative terms one has for every $`m`$

~~~math
 B\ge\sum_{j=0}^m(c_j-c_{j-1})
           \ln\frac{1+F(t_j)-2h_*}{1-h_*}.
~~~

At the trial value zero the finite right side eventually exceeds $`B`$. In fact the degree floor just used is unconditional, and $`c_j-c_{j-1}\sim3j^2/\ln^4 j`$, giving a divergent lower comparison with $`\sum 1/(j\ln j)`$. Compute the finite lists at successive $`m`$ until a strict excess is certified. By continuity and monotonicity in the trial value, a sufficiently small positive rational trial still gives an excess there and is a lower bound for $`h_*`$. The construction uses the actual finite-prime overlap profile. The bound on this weighted sum is unproved.

## A radial test using only values inside the disk

The radial test needs only the endpoints of each dyadic interval. Define $`q_j=F(t_j)-F(t_{j+1})`$, let $`Q(z)=\sum_{j\ge0}q_jz^j`$, and write $`Q_s=Q(e^{-s})`$. Its coefficients are nonnegative, their sum equals $`v-h_*`$, and the tail starting at $`j`$ equals $`F(t_j)-h_*`$. Thus at a vanishing gap this tail is at least $`(C-o(1))(\ln j/j)^3`$ for $`C=9/(4(\ln2)^4)`$. Use the four interior values

~~~math
                  E(s)=Q_s-3Q_{2s}+3Q_{3s}-Q_{4s}.
~~~

If the gap vanishes, then

~~~math
       \limsup_{i\to\infty}\frac{E(2^{-i})}{2^{-3i}(i\ln2)^4}
                  \ge\frac{3C}{4}=\frac{27}{16(\ln2)^4}.                 \tag{3}
~~~

Each observation has a certified finite-degree approximation at any prescribed accuracy. Its coefficients are $`q_j e^{-sj}(1-e^{-sj})^3`$, so truncating at index $`m`$ gives error at most $`v e^{-s(m+1)}`$.

For the proof define $`B(s)=\sum_{j\ge0}(1-e^{-sj})^3q_j`$. Write $`u_s(j)=(1-e^{-sj})^3`$. By summation of nonnegative terms, $`B(s)`$ is the sum over $`j\ge1`$ of $`(u_s(j)-u_s(j-1))\sum_{k\ge j}q_k`$. If the gap vanishes, the tail bound above gives, for every fixed $`0<\eta<1`$,

~~~math
 \liminf_{s\downarrow0}
       \frac{B(s)}{s^3\ln^4(1/s)}\ge\frac{3C}{4}\eta^4 .
~~~

Indeed for growing $`j\le s^{-\eta}`$ one has $`u_s(j)-u_s(j-1)=(3+o(1))s^3j^2`$. Use the lower bound $`(C-o(1))(\ln j/j)^3`$ for the tails and sum $`(\ln j)^3/j`$ up to $`s^{-\eta}`$. Taking $`\eta`$ to one proves the coefficient $`3C/4`$.

Set $`D(u)=\sum_{j\ge1}j^3q_j e^{-ju}`$. Integrating each nonnegative summand gives $`B(s)=\int_{[0,s]^3}D(a+b+c)\,da\,db\,dc`$. The same integral of $`D(s+a+b+c)`$ equals $`E(s)`$, so $`D(4s)\le E(s)/s^3\le D(s)`$. If the dyadic limsup in (3) is strictly below $`3C/4`$, choose an upper bound $`K<3C/4`$ valid from some index $`i_0`$. For small $`u>0`$ pick $`s=2^{-i}`$ with $`4s\le u<8s`$. Monotonicity now gives $`D(u)\le K\ln^4(8/u)`$. Integrating this over the cube using $`a+b+c\ge a`$ gives, for $`3s\le4\cdot2^{-i_0}`$ and $`s`$ sufficiently small,

~~~math
      B(s)\le U(s)=K s^3\sum_{k=0}^4\binom4k k!\,\ln^{4-k}(8/s).
~~~

The upper asymptotic coefficient is $`K`$, proving (3) by contradiction.

A proved $`K<3C/4`$ with explicit onset would leave a finite computation of a positive lower bound. Retain the terms $`1\le j\le m`$ in the sum for $`B(s)`$ and use the exact tail $`F(t_j)-h_*`$. This gives the numerical certificate

~~~math
       h_*\ge
       \frac{\sum_{j=1}^{m}(u_s(j)-u_s(j-1))F(t_j)-U(s)}{u_s(m)}.
~~~

Some finite dyadic $`s`$ and finite $`m`$ give a strictly positive numerator: the lower-coefficient calculation uses only the unconditional degree floor for $`F(t_j)`$ at the trial value zero. Enumerate such pairs and increase the precision of earlier comparisons as needed. Every term of this certificate uses degree less than $`1/t_m`$. The requisite uniform upper bound in (3) is open.

## The same test in the original degree variable

There is a direct version for polynomial degrees, with a rational critical constant. Let $`m_0=\tau`$ and let $`m_d`$ be the least of $`\tau`$ and all nontorsion unit measures through degree $`d`$. Set $`b_d=\ln(m_{d-1}/m_d)`$ and

~~~math
 R(s)=\sum_{d\ge1} b_d d^{-s},\qquad
 E_R(s)=R(s)-3R(2s)+3R(3s)-R(4s).
~~~

Only degrees that set a new strict record occur. Since $`\sum b_d\le\ln\tau`$, computing through degree $`D`$ approximates $`E_R(s)`$ within $`(\ln\tau)(D+1)^{-s}`$, using its nonnegative kernel $`d^{-s}(1-d^{-s})^3`$. For positive-gap certification the precise implication is

~~~math
    \inf_d m_d=1\quad\Longrightarrow\quad
    \limsup_{i\to\infty}
      \frac{E_R(2^{-i})}{2^{-3i}(i\ln2)^4}\ge\frac{27}{16}.           \tag{4}
~~~

To verify the normalization, give each point $`x=\ln d`$ mass $`b_d`$. Its mass strictly above $`x\ge0`$ is $`\ln m_{\lfloor e^x\rfloor}-H_*`$, where $`H_*=\inf_d\ln m_d`$. At the trial value $`H_*=0`$ this is bounded below by $`(9/4-o(1))(\ln x/x)^3`$ for large $`x`$. The proof of (3) applies verbatim with continuous integration of the tails against $`u'_s(x)=3s e^{-sx}(1-e^{-sx})^2`$. In particular integrating up to $`s^{-\eta}`$ gives the coefficient $`(3/4)(9/4)\eta^4`$. The passage from the cube containing zero to four interior evaluations uses only positivity of the masses.

For example, suppose an explicit $`i_0`$ and $`K<27/16`$ give an upper bound $`K`$ for the quotient in (4) for all $`i\ge i_0`$. Use the same $`U(s)`$ as above with this $`K`$. The lower bound for $`H_*`$ from the first $`D`$ degrees is

~~~math
 H_*\ge
 \frac{\sum_{d=1}^D [u_s(\ln(d+1))-u_s(\ln d)]\ln m_d-U(s)}
      {u_s(\ln(D+1))}.
~~~

Indeed this integrates the exact tail from zero through $`\ln(D+1)`$, using a constant running minimum on each interval. The degree floor ensures that for some finite $`i,D`$ the numerator is positive, because its lower asymptotic coefficient at trial height zero is at least $`27/16`$. The search can test all finite pairs with increasing precision. This certificate bounds the infimum even if higher degrees set more records. Proving the needed upper estimate on $`E_R`$ remains open.

The coefficient $`27/16`$ is sharp for the information supplied by monotonicity, finite prefixes and Louboutin's asymptotic degree floor. To see this, retain any given finite prefix of positive running log minima, keep its last value constant for a while, and at all sufficiently large $`d`$ put $`\ell_d=(9/4)(\ln\ln d/\ln d)^3`$. These are comparison data. Realization of the values as Mahler measures would be an additional arithmetic hypothesis. With $`b_d=\ell_{d-1}-\ell_d`$, differentiation gives

~~~math
 b_d\sim\frac{27}{4}\frac{(\ln\ln d)^3}{d(\ln d)^4},\qquad
 \sum_d b_d(\ln d)^3d^{-s}\sim\frac{27}{16}\ln^4(1/s).
~~~

For the second relation, integral comparison after $`x=\ln d`$ gives $`(27/4)\int e^{-sx}(\ln x)^3\,dx/x`$ above a fixed lower endpoint. Replacing $`e^{-sx}`$ there by the indicator of $`x\le1/s`$ costs $`O(\ln^3(1/s))`$ in the integral. Averaging this same transform at arguments between $`s`$ and $`4s`$ gives $`E_R(s)/s^3`$ by the cube identity. The quotient in (4) therefore tends to $`27/16`$ for these data. A strict improvement must use a further constraint on the arithmetic record sequence.

## What a Wilf-style recurrence would certify

For the endpoint series $`Q`$ defined above, the following are equivalent.

1. The unrestricted least measure is attained at a finite degree.
2. $`Q`$ is a polynomial.
3. The coefficients $`q_j`$ satisfy an eventual homogeneous linear recurrence with polynomial coefficients in $`\overline{\mathbb Q}[j]`$ and nonzero leading polynomial.

Attainment gives a constant initial interval for $`F`$, so $`q_j=0`$ eventually. A polynomial satisfies the stated recurrence. Conversely suppose the recurrence is given. Start beyond all integer roots of its leading coefficient. Forward substitution puts all $`q_j`$ in the algebraic span of a finite prefix. The same holds for $`F(t_j)=v-\sum_{i<j}q_i`$ after adjoining $`v`$. Every $`F(t_j)\ln2`$ is a real logarithm of an algebraic number by (1). Baker's independence theorem therefore puts these logarithms in the rational span of a finite initial list, including $`v\ln2`$. This argument also applies directly when the endpoint values have finite rational rank. [Independence argument for record measures](when-a-recurrence-for-record-measures-gives-an-exact-last-degree.md#from-the-recurrence-to-a-finite-field)

Form the field $`K`$ generated by the numbers $`2^{F(t_i)}`$ in that prefix and by $`\tau`$. For each $`j`$, some positive power of $`2^{F(t_j)}`$ belongs to $`K`$. A winning source at $`t_j`$ has either $`F(t_j)=h`$ or $`F(t_j)=2h+2dt_j-1`$, since $`F(t_j)\le v<1`$. As $`t_j`$ is rational, clearing denominators gives $`M^k\in K`$ for some $`k\ge1`$. Each such $`M`$ is a Perron unit: an embedding sends the product of the exterior conjugates, up to sign, to a product of the same number of conjugates, losing modulus strictly if it changes their set. Thus $`\mathbb Q(M^k)=\mathbb Q(M)`$ and $`M\in K`$. All its conjugates have modulus at most $`\tau`$, since $`h\le F(t_j)\le v`$. The bounded degree and coefficient box make these winning measures a finite list. Their heights lie between $`h_*`$ and $`F(t_j)\downarrow h_*`$, so one of them attains $`h_*`$.

With the recurrence and its valid range specified, $`b=[K:\mathbb Q]`$ can be bounded explicitly from the prefix. A unit measure of degree at most $`b`$ can be realized in source degree at most $`\binom{b}{\lfloor b/2\rfloor}`$ by the realization theorem of Dixon and Dubickas. This is a last degree for the **exact minimum**. The four-radius bound above only requires an inequality and gives a finite certificate for a **positive lower bound**. Neither the recurrence nor the strict upper bound is known for the unrestricted sequence. [Realization theorem and source-degree bound](https://people.math.carleton.ca/~jdixon/Mahler.pdf#page=2)

There is already a block of **78 exact zero coefficients** on the rational grid $`t=1/k`$. Put $`a_k=F(1/k)-F(1/(k+1))`$ for $`k\ge2`$. The table gives $`F(1/k)=v`$ for every $`27\le k\le105`$. Thus $`a_{27}=\cdots=a_{104}=0`$. A proof of any homogeneous linear recurrence of order at most 78 for $`a_k`$, valid for $`k\ge27`$ with nonzero leading coefficient at every such integer, would propagate these zeros indefinitely and give $`h_*=v`$ exactly. The same finite-rank proof applies to any eventual polynomial-coefficient recurrence on this rational grid, with the computable field bound above. An identity valid through finitely many indices cannot by itself propagate the block.

For a proved polynomial-coefficient recurrence on this grid there is a shorter cutoff using its trailing coefficient. Write the recurrence as $`\sum_{j=0}^r p_j(k)a_{k+j}=0`$ for $`k\ge k_0`$, with $`p_0`$ not identically zero after dropping initial zero coefficients and shifting the index. The finite-rank argument proves that $`a_k`$ is eventually zero. If $`L\ge k_0`$ is its last nonzero index, then $`p_0(L)=0`$ by evaluating the recurrence at $`L`$. Let $`N`$ be the maximum of $`2,k_0`$ and one more than each integer root of $`p_0`$ at or above $`k_0`$. We obtain the explicit conclusions

~~~math
             h_*=F(1/N),\qquad d_*\le
                          \left\lfloor\frac{N(1-F(1/N))}{2}\right\rfloor .
~~~

Here take $`N\ge 27`$ if necessary to ensure $`F(1/N)<1`$. In particular a recurrence of **any order**, valid by index 105 with a trailing coefficient having no integer root at or above 105, would already prove that the minimum equals $`\tau`$: use 105 as the start index of the recurrence. This criterion uses the algebraic nature of the actual coefficients in addition to the observed block.

The arithmetic also detects a first departure from that plateau. At a rational $`t\le a`$, if $`F(t)<v`$ then $`1,v,F(t)`$ are linearly independent over $`\mathbb Q`$. Otherwise (as $`v`$ is irrational) formula (1) would yield $`M^m=2^e\tau^k`$ for a winning measure and integers $`m>0,e,k`$. Taking absolute field norms gives $`e=0`$ since $`M`$ and $`\tau`$ are units, and then $`k>0`$. Strict Perron dominance puts $`M`$ in $`\mathbb Q(\tau)`$. There is no unit measure in this field strictly between one and $`\tau`$, whereas $`\log_2 M\le F(t)<v`$. [Finite enumeration in Lehmer's field](the-first-two-perron-numbers-in-the-field-of-lehmers-salem-number.md)
