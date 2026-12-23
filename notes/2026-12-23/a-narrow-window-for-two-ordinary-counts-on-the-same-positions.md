# A narrow window for two ordinary counts on the same positions

The [consecutive-length comparison](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-first-different-line) gives two ordinary counts within a factor $\sqrt2$ at one length. Here the factor tends to **one**. Both are actual numbers of distinct sums of the same powers at two multipliers of the same prime. We use a set of positions formed from separated intervals of lengths $m$ and $m+1$. The minimum is over **all** eligible primes and multipliers. In particular, a competitor is free to exploit collisions between different intervals.

We group the intervals at several spacings. Any collision produces a polynomial. If its degree is large, one of the groups already distinguishes all its words. If its degree is small, the total determines the reading in every interval separately.

## A finite question

Let $m$ be a large integer and $N=m^3$. Use all $N$-bit primes $p$ and multipliers $x$ of order at least $N$. For a finite set of nonnegative positions $I$, put

~~~math
 A_I(x)=\left\{\sum_{i\in I} b_i x^i\bmod p : b_i\in\{0,1\}\right\},
 \qquad D(I)=\min_{p,x}|A_I(x)|.
~~~

For two multipliers $x,y$ at one prime let $`Y_I(x,y)`$ be the number of pairs of outputs on the **same** bit assignment. Write $`A_j(x)`$ for $`A_{[0,j)}(x)`$ and $`D_m=D([0,m))`$. Put

~~~math
 \begin{gathered}
 s=\frac{\ln D_m}{m},\qquad a=\lceil\log_2 m\rceil,\qquad
 g=\max\left(2,\left\lfloor\frac{m}{8\lceil\log_2 D_m\rceil}\right\rfloor\right),
               \\ Q=\left\lfloor(m^2/a^{11})^{(g-1)/g}\right\rfloor .
 \end{gathered}
~~~

For $1\le t\le Q$ and $0\le b\le t$, use a set $I(t,b)$ made of $t$ intervals of consecutive positions. The first $b$ have length $m+1$, the rest length $m$. Their [starting positions](#the-starting-positions) are explicit integers determined by $`m,D_m,t`$ alone. All the positions lie below $N$.

**Theorem.** If uniform exponential growth of the ordinary binary sums at the full bit length fails, then $s\to0$ and for arbitrarily large $m$ the following holds. For **each** integer $1\le L\le Q$ there are $1\le t\le L$ and $0\le b\le t$ such that for $I=I(t,b)$, at each of at least $2^{N-O(m^2\ln m)}$ distinct primes there are eligible $x,y$ with

~~~math
 \boxed{\begin{aligned}
       |A_I(x)|&=D(I),\qquad |A_I(y)|^{L+1}\le 2D(I)^{L+1},
       \\ \ln Y_I(x,y)&=(2+o(1))\ln D(I),
       \\ x^u&\ne y^v\qquad (1\le |u|,|v|\le N^8).
 \end{aligned}}                                                       \tag{1}
~~~

The selected positions and primes can depend on $L$. The errors are uniform in $L$, and $`\ln D(I)=t(\ln D_m+O(1))`$. The two readings also have mutual information $o(\ln D(I))$ on independent fair bits.

With $L=Q$ the actual cardinalities satisfy

~~~math
       1\le\frac{|A_I(y)|}{D(I)}\le 2^{1/(Q+1)}
                         \le 1+m^{-2+o(1)}.                          \tag{2}
~~~

Indeed $g\to\infty$ under failure, so $Q=m^{2-o(1)}$. The last inequality applies however slowly $s$ tends to zero. It is a relative estimate on two integers before taking any roots or logarithms.

**Remaining inequality.** It would suffice to find $\epsilon>0$ such that for every sufficiently large $m$ with $s$ sufficiently small there is **one choice** of $L$ in this finite range for which every $I(t,b)$ with $t\le L$ and every pair passing the first and last lines of (1) satisfies

~~~math
                            Y_I(x,y)\le D(I)^{2-\epsilon}.
~~~

The choice $L=1$ uses just the two consecutive lengths. Larger choices narrow the window and admit more tests. The inequality remains open.

## The starting positions

Put $q=(m+1)a^4$, $c=\lceil Q^{1/(g-1)}\rceil$ and $k=\lfloor t/g\rfloor$. We place $g$ groups of $k$ intervals and then the $t-gk$ leftover intervals. If $k=0$ use only the leftover rule.

For $k>0$, put $`u_i=\min(k,c^i)`$ for $0\le i\le g-1$, so $`u_0=1`$ and $`u_{g-1}=k`$. Start the first group at zero. Within each group $`i<g-1`$ use the following rule.

1. Divide the $k$ intervals, in order, into batches of $`u_i`$ intervals, with the last possibly shorter. Within a batch the interval starts are spaced by $q$.
2. Space the batch starts by $`a^4 u_{i+1}q`$. The first batch starts at the beginning of the group.

In group $g-1$ use just one batch with starts spaced by $q$. Start each new group $q$ positions after the last interval start of its predecessor. Continue with spacing $q$ for the leftovers, starting at zero if there were no groups.

All starts differ by at least $q$. Each group with several batches, counting also a space of $q$ after its last start, fits in width

~~~math
       \left\lceil k/u_i\right\rceil a^4 u_{i+1}q
                              \le 2k c a^4 q .
~~~

Let $W$ be the last start plus $m+1$. The final group and leftovers give the same overall bound

~~~math
       W\ll t c a^4 q\ll Q^{g/(g-1)}m a^8\le m^3/a^3 .
~~~

In particular $W\ln W=o(N)$.

## When do all the intervals separate?

We first prove a dichotomy for **every** eligible input. Either

~~~math
              \ln|A_I(x)|\ge \frac{tm\ln 2}{2g},                     \tag{3}
~~~

or there is a nontorsion algebraic unit $\alpha$ of degree at most $m$ inducing precisely the same partition of the words on $I$, with equality of readings equivalent to equality on every interval separately.

When there is a collision take a ternary word difference witnessing it. Remove initial zero coefficients and normalize the sign. This gives a monic polynomial of degree below $W$, with constant term $\pm1$, vanishing at $x$ modulo $p$. Take a monic irreducible factor $P$ vanishing there and a root $\alpha$. For $d=\deg P$ and $H=\ln M(P)$,

~~~math
              d\lt W,\qquad H\le\tfrac12\ln W
~~~

by Parseval and Jensen. A cyclotomic factor of order $f$ would force $f\ge N$. But $`\varphi(f)\ge f/(1+\log_2 f)`$ since for the distinct prime factors in increasing order $`p_i\ge i+1`$, whence $`f/\varphi(f)\le\prod_{i\le\omega(f)}(i+1)/i=1+\omega(f)`$. This contradicts $`d<W`$ for large $m$.

For any ternary word difference of degree less than $W$ its evaluation at $\alpha$, if nonzero, has log absolute norm at most

~~~math
               d\ln W+W H\le\tfrac32 W\ln W < \ln p.
~~~

Thus no such evaluation can vanish upon reduction unless it already vanishes at $\alpha$. This transfers the entire partition.

We use a direct sum observation. Take up to $t$ blocks of width at most $v$ and starting positions at least $a^4 v$ apart. Whenever $d\le v$, $m\le v\le N$, their total at $\alpha$ determines every block reading. Indeed, suppose two totals agree and subtract. Keep the last block with nonzero difference, starting at position $l$. Then

~~~math
                      \alpha^l B(\alpha)=C(\alpha)\ne0
~~~

where $B$ is a ternary polynomial of degree less than $v$, and $C$ is ternary with at most $t v$ nonzero coefficients and degree less than $l-a^4 v+v$. At each expanding conjugate $z$, bound $`|B(z)|`$ by $`t v\, |z|^{v-a^4 v}`$ using the earlier blocks. On all others use $v$. As in the [spaced block norm argument (4)](../2026-12-11/how-many-ordinary-endpoints-survive-in-widely-spaced-copies-of-one-power-list.md#when-the-different-blocks-are-independent-over-a-number-field), this gives

~~~math
               1\le |N_{\mathbb Q(\alpha)/\mathbb Q}B(\alpha)|
                          \le (t v)^d \exp(-(a^4-1)vH)<1.
~~~

For the last inequality the [degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives $H\gg(\ln\ln m/\ln m)^3$ uniformly through degree $m^3$, while $\ln(t v)=O(\ln m)$. The observation applies to any such nontorsion unit.

If a collision occurs inside a single interval, then $d\le m$ and the observation at $v=m+1$ proves the separation assertion. Suppose therefore that no single interval has a collision. We may assume there is some collision on $I$, since otherwise (3) holds. For $`t<g`$ even one interval proves (3). Otherwise $k\ge t/(2g)$. We exhibit one group in which all binary words give distinct readings.

* If $`d\le u_1 q`$, use group zero. Every batch is a single interval and the observation with $`v=u_1 q`$ separates the batches.
* If $`u_i q<d\le u_{i+1}q`$ for $`1\le i<g-1`$, use group $i$. Each batch fits within width $`u_i q`$, so no two words in it can agree, by degree. The observation with $`v=u_{i+1}q`$ separates its batches.
* If $d>k q$, the last group is injective by degree alone.

These uses have $v\le kq\le N$ since $t\le Q$. The chosen group has at least $mk$ positions, proving (3).

## The exact minimum is a product of two consecutive counts

For an irreducible polynomial $P$ of a nontorsion algebraic unit write $`S_P(j)`$ for the log number of ordinary binary sums of length $j$ at a root, and $`B_j=\min_P S_P(j)`$. This minimum exists since there are finitely many binary partitions at each length. Work under failure, so that $`B_m=\ln D_m=ms=o(m)`$ and $`B_m\to\infty`$ by the [minimum over units](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units). For $0\le b\le t$ set

~~~math
     F_P(t,b)=(t-b)S_P(m)+b S_P(m+1),\qquad
                      D_{t,b}=\exp\min_P F_P(t,b).
~~~

We have $`t B_m\le\ln D_{t,b}\le t(B_m+\ln2)`$, by monotonicity and by testing a minimizer at $m$. In particular (3) would force a log count at least $`4t B_m`$ for all sufficiently large $m$ by the definition of $g$ and $s\to0$. Thus the dichotomy gives $`D(I)\ge D_{t,b}`$.

Conversely every polynomial minimizing $`F_P(t,b)`$ has $`S_P(m)\le B_m+\ln2=o(m)`$ and therefore has degree below $m$ by a binary collision, and log measure $o(1)$ by the [native bound (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). Realize this unit at an eligible prime by [the common-prime argument](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#one-prime-for-both-readings), with just one unit. The norm estimate above preserves the partition across the entire span. Since this unit separates all intervals, its log count is exactly $`F_P(t,b)`$. We have proved

~~~math
                      \boxed{D(I(t,b))=D_{t,b}.}                     \tag{4}
~~~

The argument also gives $`D_{t,b}=\min_{p,x}|A_m(x)|^{t-b}|A_{m+1}(x)|^b`$ **for arbitrary positive $t$**, without the spacing construction. Indeed any input competing with the displayed upper bound has a collision at $m$ and transfers through $m+1$ by the same norm argument.

## At a change of minimizer

We recall the needed facts about a change of algebraic line. Two polynomials belong to the same line if some nonzero powers of roots agree up to a root of unity, with conjugates allowed. Put $`\sigma_j=B_j/j`$. Choose arbitrarily large starting indices $n$ minimizing $`\sigma_j(\ln j)^3`$ on $j\ge n$, possible by the lower bound on $`\sigma_j`$. Fix a minimizing polynomial at $n$, with line $\mathcal L$ and log measure $H$. The [tail comparison (4)–(7)](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#starting-before-a-change) and the [line argument](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-first-different-line) give $`H\sim\sigma_n`$ and the following facts.

* On $\mathcal L$ every log measure is a positive integer multiple of $H$.
* Uniformly for $m\ge n$ put $`T_m=(n\sigma_n/\ln n)(1+\ln(m/n))`$. Then $`B_m\le mH+O(T_m)`$, $`T_m\to\infty`$, and $`T_m=o(mH)`$.
* Every nontorsion unit of degree at most $m$ has log measure much larger than $`T_m/m`$, with the ratio going to infinity.

If an outside line already ties at $n$, take $m=n$. Otherwise take $m+1$ to be the first later width with a minimizing polynomial outside $\mathcal L$. It exists since $`\sigma_j\to0`$ whereas a minimizing polynomial on $\mathcal L$ at a sufficiently large width has rate at least $H$ by the native bound.

For $u\in[0,1]$ define

~~~math
           f_P(u)= S_P(m)+u\big(S_P(m+1)-S_P(m)\big).
~~~

The two minima of $`f_P`$ over $\mathcal L$ and its complement are continuous since both use only finitely many affine functions. Their ordering at zero and one gives a common minimum at some $\theta\in[0,1]$, using zero for an initial tie. For any prescribed integer $L\ge1$ choose integers $1\le t\le L$ and $0\le b\le t$ with

~~~math
                          |t\theta-b|\le 1/(L+1).
~~~

Indeed among $0,\theta,\ldots,L\theta$ modulo one, two points have circular distance at most $1/(L+1)$ by comparing adjacent gaps. Subtract their indices and use a nearest integer.

Take an exact minimizer $P$ at $b/t$. From the common minimum at $\theta$ choose a polynomial $P'$ on the opposite side of the partition into $\mathcal L$ and its complement. Since both slopes belong to $[0,\ln2]$,

~~~math
       0\le F_{P'}(t,b)-F_P(t,b)
               \le |t\theta-b|\ln 2 \le\frac{\ln2}{L+1}.              \tag{5}
~~~

In particular there is no factor of $t$ left in the error. For $L>Q$ this still holds as a statement about the products of ordinary counts.

## The same words at two multipliers

Denote the two polynomials in (5) in the order inside and outside $\mathcal L$ by $U,V$. At width $m$ they both have log counts in $`[B_m,B_m+2\ln2]`$. In particular $`S_U(m)\le mH+O(T_m)`$, so by the native bound and the integer multiple property we have $`H_U=H`$, $`B_m\sim mH`$ and $`S_U(m)-mH\ll T_m`$.

For clarity, these are all the estimates required for the [joint reading proof](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-joint-reading). Indeed the [shift excess comparison (2)](the-exact-scale-of-the-excess-for-every-integral-recurrence.md#a-comparison-with-absolute-constants) gives a multiple $G$ of $U$ of degree at most $m$ with log measure $`H+O(T_m/m)`$ and log covolume of its first $m$ shifts less $`mH_G`$ bounded by $`O(T_m)`$. The third tail fact shows that $G/U$ is cyclotomic. By [cyclotomic removal (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison), $U$ itself has shift excess $`O(T_m)`$. It is coprime to $V$. Thus the [joint support and entropy estimates (1), (6)](removing-one-factor-from-a-joint-binary-reading.md#the-product-estimate) apply directly, giving joint log count $`(2+o(1))B_m`$ and mutual information $`o(B_m)`$ at width $m$. Going to $m+1$ changes any of the three log counts or entropies by at most $\ln2$.

Both polynomials have degree below $m$ and log measure $o(1)$. The [common-prime argument](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#one-prime-for-both-readings) supplies the asserted number of primes with simultaneous reductions and the power exclusions. The entire span transfers exactly for each polynomial by the norm bound in the dichotomy. At either reduction equality of two readings on $I$ is equivalent to equality in every interval separately. Thus the same is true for the pair. The log counts and also the mutual information for independent fair bits add over intervals. Combining these facts with (4)–(5) proves (1) and the mutual information claim, naming the reduction of $P$ first. All the estimates apply to every choice of the indicated polynomials, hence uniformly in $L$.

The two multipliers have the joint log count $`(2+o(1))\ln D_m`$ on the original consecutive interval of length $m$ as well. The narrower cardinality window in (1) concerns the specified union of intervals. It does not establish the same narrow window for a single interval.

## Other bit lengths

At the same change indices $m$, the conclusion (1) holds **simultaneously for every integer bit length $N\ge m^3$**, allowing the primes and chosen sets to depend on $N$. Keep the definition of $g$ and change

~~~math
      a=\lceil\log_2 N\rceil,\qquad
      Q=\left\lfloor\left(\frac{N}{m a^{11}}\right)^{(g-1)/g}\right\rfloor .
~~~

Use these in the starting positions above. As before, the first $m$ positions have global minimum $`D_m=\exp(B_m)`$ at this bit length by the same norm and degree-one prime arguments. Indeed $`\ln(|\Delta_E|[E:\mathbb Q]^{[E:\mathbb Q]})=O(m^2\ln m)=o(N)`$ for the joint field of the two minimizing polynomials, so the prime count remains at least $2^{N-O(m^2\ln m)}$. Excluding polynomially many primes in $N$ for the short power equations is harmless. For all competing inputs the span bound now gives $W\ll N/a^3$, and the uniform measure lower bound through degree $N$ is $\gg(\ln\ln N/\ln N)^3$. This suffices in the direct sum observation since $\ln(t v)=O(\ln N)$ and $(a^4-1)(\ln\ln N/\ln N)^3\gg (\ln N)(\ln\ln N)^3$. All subsequent estimates are on the two consecutive ordinary lengths $m,m+1$ and unchanged.

For example use $N=2^m$ and $L=Q$. Then $Q=2^{m-o(m)}$ and

~~~math
       \frac{|A_I(y)|}{D(I)}-1 \le 2^{-m+o(m)} .
~~~

This upper bound is smaller than $`D_m^{-C}`$ for every fixed $C>0$ since $`\ln D_m=o(m)`$. Here $m$ is the length of a short interval. The total number of positions in $I$ is $tm+b$ and can be much larger. Since $`|I|\le N`$, an upper bound $`1+|I|^{-1+\epsilon}`$ on the ratio, for any fixed $`0<\epsilon<1`$, still includes these examples.
