# Primitive returns beyond an exponential weight cutoff

At an odd prime $p$ put $n=\lceil\log_2 p\rceil$ and take $x\in\mathbb F_p^\times$ of order at least $n$. Let $Y_J(x)$ count the distinct subset sums of the powers $x^i$ with $i\in J$, and put

~~~math
 F=\{0,\ldots,n-1\},\qquad a=\frac{\ln Y_F(x)}n,\qquad L=\ln(1/a).
~~~

A **primitive return** is a nonempty signed sum of distinct sites vanishing at $x$ with no nonempty proper vanishing subsum using those signs. Its weight is the number of sites. Its span is the largest occupied exponent minus the smallest. A gap is the difference between two consecutive occupied exponents in increasing order. Let $P_t(D,N)$ count primitive returns in $F$ of weight $t$ having some gap at least $D$ and span strictly below $N$. Count the two opposite orientations once and count different translates separately.

For a set of sites $A\subseteq F$, let $Z_A(z)$ sum $`z^{|\mathrm{supp}\,v|}`$ over all signed returns $`v\in\{-1,0,1\}^A`$ at $x$, including zero and both orientations. Fix $0\lt\epsilon\lt 1/10$. At $\tau=\epsilon/8$ and $z=(1+\tau)a/2$ use two prefix lengths

~~~math
 \begin{aligned}
 W&=\min\{1\le j\le n:\ln Z_{[0,j)}(z)>\tau aj/8\}-1 ,
 \\ N&=\min\{1\le j\le n:\ln Z_{[0,j)}(z)\ge 7\tau aj/8\}.
 \end{aligned}
~~~

Thus $W$ is the last width before crossing the lower threshold and $N$ the first width reaching the higher one. Their existence for small $a$ follows below. Write $H_n$ for the least positive log Mahler measure of a nontorsion algebraic unit of degree at most $n$.

**Theorem.** Suppose $a\le5H_n/4$ and $a$ is sufficiently small in terms of $\epsilon$. For positive constants depending only on $\epsilon$, the cutoffs

~~~math
 D=\tau W/16,\qquad
 T=\exp\!\left(c_1\max\left\{(aL)^{-1/3},\frac{LW}{na^{1/3}}\right\}\right),
 \qquad U=(1+\epsilon)Na
~~~

satisfy

~~~math
 \boxed{\displaystyle
 \sum_{T\lt t\le U}P_t(D,N)\left(\frac{(1+\epsilon/8)a}{2}\right)^t
                      \ge c_2 na .}                                      \tag{1}
~~~

In particular, at some integer weight in this same range,

~~~math
               P_t(D,N)\ge n\left(\frac{2-\epsilon}{a}\right)^{t-1}.       \tag{2}
~~~

The [earlier primitive count](../2026-12-09/which-primitive-returns-meet-each-site-of-a-common-part-of-a-slow-power-list.md) used the collision rate and a lower weight cutoff polynomial in its logarithm. Here we use the ordinary log support rate, keep the original multiplier and force the count above an exponential cutoff. The cutoffs use only the original prime and multiplier. The assumption comparing $a$ with $H_n$ holds at [all minimizing pairs on the regular blocks](how-many-readings-of-one-binary-word-give-exponential-growth.md#choosing-the-starting-word-by-ordinary-counts-alone) if uniform exponential growth fails.

## Locating the first crossing

For any mask $A$ with $m$ sites, $Z_A(z)/(1+2z)^m$ is the collision probability of two independent binary sums on $A$ with a common bit bias $q$ chosen so that $q(1-q)=z/(1+2z)$. Such a bias exists for $0\le z\le1/2$. Cauchy–Schwarz gives

~~~math
            \ln Z_A(z)\ge m\ln(1+2z)-\ln Y_A(x)\ge m\ln(1+2z)-na .
~~~

At $A=F$ the right side is $(\tau-O(a))na$. This proves the existence of both indices for small $a$, with $1\le W\lt N\le n$ since a single site has no nonzero return.

The [single unit for every mask, (5)](finding-the-period-of-a-slow-word-from-its-residue-classes.md#passing-from-every-mask-to-one-unit) gives an algebraic unit $\alpha$ of degree $d\lt n$ whose minimal polynomial vanishes at $x$ modulo $p$. With $H=\ln M(\alpha)$ we have

~~~math
 \frac45a\le H_n\le H\le(1+o(1))a,\qquad
 \ln Y_J(x)\le\ln Y_J(\alpha)\le\ln Y_J(x)+o(a)|J|
                              \quad(J\subseteq F).                       \tag{3}
~~~

Here $Y_J(\alpha)$ counts distinct sums in the number field. The error is uniform as $a\to0$. The negative log peak of the fair sum at $\alpha$ on $F$ is at most $\ln Y_F(\alpha)$. The [degree bound (11)](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#consequences-at-small-rates) therefore gives

~~~math
                           d\ll na^{4/3}/L .                              \tag{4}
~~~

Choose $M=32/\tau$. Take a sufficiently small $c>0$ depending only on $M$ and set

~~~math
                  w=\lfloor c d\,a^{-4/3}L^{-1/3}\rfloor .
~~~

Then $w/d\to\infty$ and $w=o(n)$ by (4). At length $w$ the [fourth-root estimate (1)](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) gives

~~~math
 \frac{\ln Y_{[0,w)}(\alpha)}w
       \gg \left(\frac{\ln(w/d)}{w/d}\right)^{3/4}
       \gg c^{-3/4} a L .
~~~

Indeed $\ln(w/d)\sim 4L/3$ for fixed $c$. By (3) the same lower bound holds at $x$. Choose $c$ small enough that $\ln Y_{[0,w)}(x)>4MawL$. For every interval $J\subseteq F$ of length $1\le j\le w$, split the first $w$ sites into intervals of length at most $j$. Translation multiplies the sums by a nonzero scalar, so

~~~math
     4MawL<\ln Y_{[0,w)}(x)
             \le \lceil w/j\rceil\ln Y_J(x)\le(2w/j)\ln Y_J(x) .
~~~

Let $b_J$ be the maximum number of sites in $J$ on which all binary subset sums are distinct. Then $b_J\ge Maj$. Otherwise the [Sauer bound](what-survives-independent-hints-about-every-binary-position.md#sparse-samples-and-all-signed-relations) would give, for small enough $a$,

~~~math
 \ln Y_J(x)\le \ln\sum_{r=0}^{b_J}\binom jr
       \le b_J\ln(\mathrm e j/b_J)
       \le Maj\ln(\mathrm e/(Ma))\le 2MajL .
~~~

Since $J$ is an interval, the [translated dissociated set estimate (8)](what-survives-independent-hints-about-every-binary-position.md#sparse-samples-and-all-signed-relations) applies with width $j$. It yields

~~~math
            \ln Z_J(z)\le 4j^2 z^2/b_J\le 4j z^2/(Ma)\le\tau aj/8 .
~~~

Consequently

~~~math
                W\ge w\gg_\epsilon d\,a^{-4/3}L^{-1/3}.                  \tag{5}
~~~

## Keeping almost all sites and requiring a large gap

Divide the first $N$ sites into $\lceil N/W\rceil$ consecutive intervals with lengths differing by at most one. Omit the last $V=\lfloor \tau W/8\rfloor$ sites of each and call the remaining intervals the blocks $J$. For sufficiently small $a$ they all have lengths in $[W/3,W]$. Their union $I$ has size $m\ge(1-\tau/4)N$ since $\lceil N/W\rceil\le 2N/W$. Translating an interval leaves its signed returns unchanged up to translation. The definition of $W$ gives

~~~math
                 \sum_J\ln Z_J(z)\le \tau ma/8\le \tau Na/8 .           \tag{6}
~~~

A primitive return on $I$ meeting at least two blocks has a gap of size at least $V$, hence at least $D$. We claim that every such return has weight strictly greater than $T$. Indeed (5) and (4), respectively, give

~~~math
     \frac{aW}{d}\gg_\epsilon(aL)^{-1/3},\qquad
     \frac{aW}{d}\gg\frac{LW}{na^{1/3}} .
~~~

Choose $c_1$ small enough that $d\ln T\le Da/2$.

Suppose a primitive return of weight $t\le T$ has a gap $g\ge D$. Its signed polynomial $Q$ satisfies $Q(\alpha)=0$. Indeed, otherwise the nonzero integer norm of $Q(\alpha)$ is divisible by $p$ by the reduction to $x$, whereas

~~~math
 \ln |N_{\mathbb Q(\alpha)/\mathbb Q} Q(\alpha)|
       \le d\ln T+nH\le Da/2+nH=o(n)
~~~

by (3) and $D\le n$, contradicting $\ln p\sim n\ln2$. Any proper vanishing subsum at $\alpha$ would also reduce to one at $x$.

Write $Q=A+X^bB$ across the gap, with $\deg A=b-g$ and $B(0)\ne0$. The algebraic integer $B(\alpha)$ is nonzero by primitivity. At every conjugate $u$ with $|u|\le1$ we have $|B(u)|\le t$. At each exterior conjugate the identity $B(u)=-u^{-b}A(u)$ gives $|B(u)|\le t|u|^{-g}$. Taking the norm gives the [gap bound](../2026-12-13/periodic-masks-of-polynomial-density-with-no-short-signed-relations.md#the-two-length-bounds)

~~~math
                 d\ln t\ge gH\ge D(4a/5)>d\ln T ,
~~~

a contradiction. Only the returns of weight at most $T$ needed to lift in this argument.

## Truncating the total weight before decomposing a return

The signed partition of any set of sites at any target is at most its value at zero. Indeed its Fourier factors $1+2z\cos\theta$ are nonnegative. Adding one site therefore increases the zero partition by a factor of at most $1+2z$. Applying this to the $N-m$ omitted sites and using the definition of $N$ gives

~~~math
           \ln Z_I(z)\ge 7\tau Na/8-(N-m)\ln(1+2z)
                \ge \big(7/8-(1+\tau)/4\big)\tau Na .                  \tag{7}
~~~

Draw a signed return $v$ on $I$ with probability proportional to $`z^{|\mathrm{supp}\,v|}`$, and let $K$ denote its number of occupied sites. The probability of seeing prescribed signs on $r$ given sites is at most $z^r$. Indeed the partition on the remaining sites at the required target is at most the zero partition there, which in turn is at most $Z_I(z)$ by extension by zeros. Summing over the $2^r$ sign choices bounds the probability that all $r$ sites are occupied by $(2z)^r$. Expanding over subsets gives for $s\ge0$

~~~math
 \mathbb E e^{sK}\le(1+2z(e^s-1))^m
                      \le\exp\!\big((1+\tau)Na(e^s-1)\big).
~~~

Since $1+\epsilon>1+\tau$, taking a small fixed $s>0$ gives $\Pr(K>U)\le e^{-c_\epsilon Na}$ with $c_\epsilon>0$. Also $Na>Wa\gg_\epsilon d(aL)^{-1/3}\to\infty$ by (5). Thus the partition $Z_I^{\le U}(z)$ restricted to weights at most $U$ satisfies by (7)

~~~math
                    \ln Z_I^{\le U}(z)\ge\tau Na/2 .                     \tag{8}
~~~

Decompose each of these returns into disjoint primitive parts with the given signs by successively removing minimal nonempty vanishing subsums. Fix one decomposition per return. In each block record the union of the parts entirely in that block as a single signed return, possibly zero. Record every part meeting multiple blocks separately with its orientation. These records recover the original signed return and multiply its weights exactly. Each separately recorded part has weight in $(T,U]$ and some gap at least $D$. Let $Q_t$ count primitive returns of weight $t$ with such a gap on the first $N$ sites, up to simultaneous sign reversal. Dropping disjointness and allowing all choices for the block returns therefore gives

~~~math
 Z_I^{\le U}(z)\le
       \prod_J Z_J(z)\prod_{T\lt t\le U}(1+2z^t)^{Q_t} .
~~~

Taking logarithms and combining (6) and (8) gives $\sum_{T\lt t\le U} Q_t z^t\ge 3\tau Na/16$. Translating into $\lfloor n/N\rfloor$ disjoint intervals preserves primitivity and span, so $P_t(D,N)\ge \lfloor n/N\rfloor Q_t\ge nQ_t/(2N)$. This proves (1) with $c_2=3\tau/32$. If (2) failed throughout the range then the left side of (1) would be at most

~~~math
         nz\sum_{t>T}\big((1-\epsilon/2)(1+\tau)\big)^{t-1}=o(na) ,
~~~

since the ratio is strictly below one and $T\to\infty$.

The proof leaves open an upper bound on the contribution of these large primitive returns. For uniform growth it would suffice to rule out (2) throughout the stated weight range at the regular minimizing pairs, for any one fixed $\epsilon$.

## The least loss at any power bounds the upper cutoff

Write $S=na$, $S_q=\ln Y_F(x^q)$ and put

~~~math
             \Delta=\min_{q\ge2}\left(S-\frac{S_q}{q}\right).
~~~

This is a finite test since $S_q$ is periodic of period $r=\mathrm{ord}_p(x)$ and it suffices to check $2\le q\le r+1$. With the same hypotheses and constants depending only on $\epsilon$,

~~~math
 \boxed{\displaystyle
      d\ll \Delta a^{1/3}/L,\qquad
      U=(1+\epsilon)Na\ll_\epsilon \min\{\Delta,\ d\ln(2d/a)\}.}        \tag{9}
~~~

In particular we may increase the exponent in the definition of $T$ to

~~~math
        c_3\max\left\{(aL)^{-1/3},\frac{LWa^{2/3}}{\Delta}\right\}        \tag{10}
~~~

for sufficiently small $c_3=c_3(\epsilon)>0$. If desired take the larger of the two cutoffs. The estimate $d\ln T\le Da/2$ still holds by (5) and (9).

Indeed the [two-block estimate (6a)](what-nearly-maximal-binary-growth-at-a-stride-forces-at-the-original-multiplier.md#a-bound-down-to-stride-two) at a minimizing power gives, for every $1\le j\le n$,

~~~math
                \ln Y_{[0,j)}(x)\le aj+11\Delta .
~~~

In particular $\Delta\gg1$. At $j=\lceil\Delta/a\rceil\le n$ the native rate is $O(a)$ by (3). Its first $\min(j,d)$ powers give independent directions, so $d/j\to0$. Apply the same fourth-root degree bound as in (4) at this $j$ to obtain the first assertion of (9).

If $j=\lceil C_\epsilon\Delta/a\rceil$ fits in the word, the log support there is at most $(1+\tau/32)aj$ for $C_\epsilon$ large. Thus the collision lower bound in the first section gives $\ln Z_{[0,j)}(z)\ge7\tau aj/8$ for small $a$. If this $j$ does not fit, $N\le n<j$ already. In either case $Na\ll_\epsilon\Delta$.

For the other bound use the [embedding count](when-the-abel-limit-commutes-with-growing-prime-size.md),

~~~math
            \ln Y_{[0,j)}(x)\le jH+d\ln(C j).
~~~

For example, in the real and complex embeddings divide each real coordinate into intervals of length $1/3$. Distinct values cannot share a box by the integer norm. The side bounds are $2j\max(1,|u|^j)$ in each real direction for conjugate $u$, with two directions per complex pair. Since $H\le(1+o(1))a$, the same argument works with $j=\lceil C_\epsilon d\ln(2d/a)/a\rceil$. This proves (9).

## Deletions and a common set of sites

All the cutoffs can be fixed **before** discarding any sites. Use (10) and let $\rho=\tau/64$. After deleting any $\rho n$ sites or fewer, the remaining sites still satisfy (1) with $c_2=3\tau/64$, counting just the surviving returns. They also satisfy (2), possibly at a different weight. To prove this, take $\lfloor n/N\rfloor$ disjoint full tiles of length $N$. At least half of these tiles lose at most $\tau N/16$ sites, since $\lfloor n/N\rfloor\ge n/(2N)$. In each such tile apply the block construction above, omitting also the deleted sites. This can only reduce the left side of (6). Every primitive return crossing blocks still has the required gap. In (7) the lower bound becomes

~~~math
                \left(7/8-5(1+\tau)/16\right)\tau Na
                          > (1/2+1/32)\tau Na .
~~~

Thus (8) and the following product estimate still hold with the same constants per tile. Summing over at least $n/(4N)$ tiles proves the assertion.

In particular there is a common subset $J$ of more than $\rho n$ sites with the following property. For every $i\in J$ there is some $T<t_i\le U$ for which $i$ belongs to at least

~~~math
                        ((2-\epsilon)/a)^{t_i-1}
~~~

different primitive supports entirely inside $J$ of weight $t_i$, span below $N$ and gap at least $D$. On any primitive support the orientation is unique up to reversal, since the half-sum of two other orientations gives a proper vanishing subsum. To construct $J$, keep removing any site failing the assertion inside the current set. At each removal the discarded weight in (1) is at most

~~~math
                   z\sum_{t>T}\big((1-\epsilon/2)(1+\tau)\big)^{t-1}
                      =o(a).
~~~

Even $n$ removals cannot exhaust the initial weight. If the final set had at most $\rho n$ sites, the deletion estimate applied to its complement would give a positive multiple of $na$ in returns that were all discarded, a contradiction.

These bounds tie the primitive count to the ordinary power losses. In particular if the sign average nearly attains its cap, the first few power losses constrain $U$ by (9), even if the power attaining $\Delta$ is much later. A uniform upper estimate excluding these families of large primitive returns is still missing.

## One coefficient on an arbitrarily slowly growing interval

Here is a test with no comparison to a degree minimum. Choose **any** positive integer function $f(n)\to\infty$ with $f(n)\le n$. Let $B_t(f,x)$ count primitive signed patterns of weight $t$ with exponents in $[0,f(n))$, least exponent zero and coefficient there $+1$. Require a gap of at least $1/a$ somewhere in the pattern. Put

~~~math
    \mathcal B(y)=\sum_{t\ge2} B_t(f,x)y^{t-1}.
~~~

If uniform exponential growth fails, then at **every sufficiently large bit length** there are choices of $p,x$ with $a\to0$, $\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2$ and

~~~math
  \Delta/S\le e^{-1/(4a)},\qquad
  t>\exp((a\ln(1/a))^{-1/4}),\qquad
  [y^{t-1}]\mathcal B(y)\ge\big((2-\epsilon)/a\big)^{t-1}             \tag{11}
~~~

at some integer $t$. In particular $\ln(1+\mathcal B(a/(2-2\epsilon)))\gg_\epsilon t$ by this single coefficient. Taking $f$ to grow very slowly limits the span of every pattern being tested. It still allows the necessary weight to grow.

To prove this, note that (3) was the only use of the comparison with $H_n$. By the [growth equivalence](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md) and [removal of torsion quotients](the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#simultaneous-sharpness), take a fixed nontorsion unit $\alpha$ with no torsion quotient of distinct conjugates and arbitrarily small positive log measure $H$. Use [the fixed-field order interval](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md#putting-roots-in-the-order-interval) to choose its reduction $x$ at a prime of each sufficiently large bit length. The same choices work for the square since the nonzero norm of a difference at either $\alpha$ or $\alpha^2$ has log magnitude at most $d\ln n+2nH<\ln p$. All binary equality partitions on all masks of the original positions are therefore preserved.

The [native peak bound](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) and the embedding count give

~~~math
 H(1-Ce^{-c_0/H})\le a\le H(1+e^{-1/H}),\qquad
           S_2/(2n)\ge H(1-Ce^{-c_0/(2H)}),
        \qquad c_0=\pi^2/(4\mathrm e)
~~~

after increasing the length threshold for this fixed unit. Thus (3) holds with the lower comparison $4a/5\le H$ directly, omitting $H_n$, and $\Delta/S\le1-S_2/(2S)\le e^{-1/(4a)}$ for sufficiently small $H$. The proof of (9) bounds $N$ in terms of this fixed unit and $\epsilon$ alone. Hence we may impose $N\le f(n)$ at all sufficiently large lengths. By (5), $D\ge1/a$ for small enough $H$, and $T>\exp((aL)^{-1/4})$. Normalizing each pattern counted by (2) loses at most the $n$ choices of its first position. This proves (11) by taking a sequence of units with $H\to0$ and using the last unit whose increasing length threshold has been reached.

Thus it suffices to prove a strict reverse coefficient inequality for, say, $\epsilon=1/20$, at all sufficiently small $a$ on infinitely many bit lengths, with that order restriction, square loss at most $e^{-1/(4a)}$ as a fraction of $S$, and the stated lower cutoff on $t$. Indeed the examples just constructed meet even this square restriction. This is an open upper bound on one range of coefficients.
