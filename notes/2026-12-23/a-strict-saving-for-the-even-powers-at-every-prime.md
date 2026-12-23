# A strict saving for the even powers at every prime

## How much is saved

Let $p$ be an odd $N$-bit prime, $x$ have order at least $N$, and write

~~~math
         C_i=\#\left\{\sum_{j=0}^{N-1} b_j x^{ij}\bmod p:
                                             b_j\in\{0,1\}\right\},
              \qquad i=1,2 .
~~~

Splitting the even powers in two gives $`C_2\le C_1^2`$. The [fixed-stride problem](equal-steps-in-the-ordinary-counts-at-one-prime.md#keeping-just-the-first-two-strides) asks for a constant fractional saving in the exponent at some fixed cutoff.

**Theorem.** For all sufficiently large $N$, simultaneously for all integers $q\ge68$ and all eligible inputs,

~~~math
   \boxed{\displaystyle
       C_1^q\le p\quad\Longrightarrow\quad
       C_2\le \frac{p^{2/q}}
                   {(\ln N)^{c\,q^{1/3}\ln q}} }                     \tag{1}
~~~

for an absolute $c>0$. The saving in the log count is at least of order $\ln\ln N$ even for fixed $q$. For almost every real threshold $`0<\theta\le1/68`$ there is a stronger estimate, with the cutoff for $N$ allowed to depend on $\theta$,

~~~math
     C_1\le p^\theta\quad\Longrightarrow\quad
                     C_2\le p^{2\theta}N^{-c}.                        \tag{2}
~~~

The second result also holds outside a set of Hausdorff dimension zero if $c$ may depend on the threshold. The metric statement alone does not apply to the prescribed numbers $1/q$.

Write $`\Delta=2\ln C_1-\ln C_2`$. The two estimates concern different deficits. In (1) we bound
$`2\ln p/q-\ln C_2=\Delta+2(\ln p/q-\ln C_1)`$. The quantity $\Delta$ by itself controls the degree and the number of nearly neutral conjugates of an algebraic lift.

We will prove an exact limit at every threshold for the restricted families $\Delta\le(\ln N)^2$ and $\Delta\le\sqrt{\ln N}$. The first family already suffices for the full exponential growth problem. The second detects the case of units with no conjugate of modulus one. Neither (1) nor (2) supplies the required saving proportional to $\ln p$.

## A short list and a height strictly below the threshold

Use $`0<\theta\le1/68`$, with $`C_1\le p^\theta`$, and put

~~~math
           s=\ln C_1/N,\qquad B=1+\Delta,\qquad
                       D=2\theta\ln p-\ln C_2\ge\Delta.
~~~

We first assume $B\le\sqrt N$. We claim that $x$ is a root modulo $p$ of a monic irreducible polynomial $P$ of a nontorsion unit $\alpha$. With $d=\deg P$, $H=\ln M(P)$,

~~~math
 \boxed{\begin{aligned}
       d&\ll B,\qquad
       0\lt H\le s<\theta\ln2,\qquad
       0\le s-H\le d\ln(1+2N)/N,
       \\ P&\mid F\quad\text{for some nonzero ternary }F
                                      \text{ of degree }O(B).
 \end{aligned}}                                                       \tag{3}
~~~

Ternary means coefficients in $`\{0,1,-1\}`$. Moreover **all binary equality tests through length $2N$ are identical at $x$ and $\alpha$**, including those using only even positions.

Let $`S_m(x)`$ be the log binary support on the first $m$ consecutive powers. The [one-power estimate (2)–(3)](one-power-loss-controls-every-shifted-graph-on-the-binary-rows.md#two-scalar-consequences-of-the-power-loss) gives

~~~math
                       S_m(x)=ms+O(\Delta)\qquad(0\le m\le2N).
                                                                         \tag{4}
~~~

In fact at length $N$ the even and odd sublists each have log size within $\Delta$ of the full list. This bounds the log doubling by $O(\Delta)$, and comparison with the two-block addition map gives (4) by averaging over cuts. In particular at width $\lceil C B\rceil$ with a sufficiently large absolute $C$ there is a binary collision since $s\le(\ln2)/68$. Strip initial zeros from the difference and normalize its sign. Its leading and constant coefficients are units. Pick any irreducible factor $P$ vanishing at $x$ modulo $p$.

If $P$ is cyclotomic the argument needs care when $B$ is comparable to $\sqrt N$. A primitive root of order $a$ with $P(x)=0$ gives $a\ge N$. Since $d=\varphi(a)\gg a/\ln(2a)$, this is impossible for $d=O(\sqrt N)$ and $N$ large. For the bound, $a/\varphi(a)$ is at most an absolute constant times $`\prod_{l\mid a,\ l\ {\rm prime}}(1+1/l)\le\sum_{i\le a}1/i`$, by the convergent product of $(1-1/l^2)^{-1}$. Thus $H>0$.

At first $H\le\ln M(F)\le\tfrac12\ln(\deg F+1)$ by Jensen and Parseval. Take $m=\lfloor N/(10\ln N)\rfloor$. The binary equality tests at width $m$ lift exactly, because any nonzero difference at $\alpha$ has nonzero integer norm of log absolute value at most $`d\ln m+mH<\ln p`$ and vanishing at $x$ requires divisibility of the norm by $p$. The [first-bit prediction bound (9)](how-many-powers-of-an-entropy-minimizer-can-still-be-slow.md#counting-the-powers-and-their-entropies) on this algebraic word gives

~~~math
            \tfrac12(1-e^{-2H})\le S_m(x)/m\le(\ln 2)/68+o(1).
~~~

For the first inequality, the square of the distance of the first coordinate vector from the real space of fitting multiples of $P$ is at least $1-e^{-2H}$ by Jensen on a multiple normalized at its constant term. This squared projection onto the complementary space is the variance of the linear prediction of the first fair sign. Its mutual information is at least half that variance, and the entropy increments decrease to the last such information. Thus $`H<0.011`$ for all sufficiently large $N$. Now $`d\ln(2N)+2NH<\ln p`$, so the norm argument works through length $2N$.

Since $`0.011<\ln(49/48)`$, [triangular rounding and packing (6)–(7)](equal-steps-in-the-ordinary-counts-at-one-prime.md#a-fixed-number-of-copies) give $`NH\le\ln C_1\le NH+d\ln(1+2N)`$. This proves (3). The strict upper bound uses $`p<2^N`$, and holds even for thresholds which are themselves attained log measures divided by $\ln 2$.

## The cost of calibrating at a rational power of two

We will use two consequences of the degree estimates. In the regime of (3),

~~~math
              d\ll\frac{B s^{1/3}}{\ln(1/s)},\qquad
                     1/s\ll (\ln N)^3 .                              \tag{5}
~~~

The second estimate follows from $H\le s$ and the [degree lower bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) applied to $d\ll\sqrt N$. Bounded degree is covered by finiteness at bounded measure. For the first estimate it suffices to treat $s\to0$. Take $m=\lceil B/s\rceil\le N$ by the second estimate. Then $m/d\to\infty$ and $`S_m(\alpha)=S_m(x)\ll B`$ by (4). The [fourth-root estimate (1)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) implies

~~~math
         B\gg d^{3/4}m^{1/4}(\ln(m/d))^{3/4}.
~~~

Here the negative log collision probability is at most the log support, and $m/d\gg1/s$. Rearrangement proves (5).

Now put $\theta=1/q$. It suffices to work with $1+D\le\sqrt N$. Otherwise the desired log saving is automatic since $`C_1\ge2`$ gives $q\le N$. From (3),

~~~math
       0<\frac{\ln2}q-H
           \le \frac{\ln 2}{qN}+\frac{D}{2N}+\frac{d\ln(1+2N)}N .
                                                                         \tag{6}
~~~

The number $\lambda=M(P)^q$ is a positive algebraic unit. Indeed the exterior roots occur in conjugate pairs or are real, and their product up to sign is $M(P)$. A conjugate of $\lambda$ is a signed $`q`$th power of a subproduct of the $d$ roots, so the degree is at most $2^d$ and all conjugates have modulus at most two. Since $`\lambda<2`$, the norm of $2-\lambda$ is a nonzero integer. We obtain

~~~math
       4^{1-2^d}\le 2-\lambda\le 2q\left(\frac{\ln 2}q-H\right)
                             \ll q (1+D)\ln N/N .                    \tag{7}
~~~

By (5) we have $q\ll(\ln N)^3$. The last bound in (7) is at most $N^{-1/3}$ eventually. Thus $`d\ge\log_2\ln N-O(1)`$, so (5) forces

~~~math
                 1+D\ge B\gg q^{1/3}(\ln q)\ln\ln N.
~~~

This proves (1). The small-deficit assumption was used only to obtain the short lift. The final bound applies at every eligible input.

## Near the circle and away from it

For $B\le\sqrt N$, let $`L_1\ge\cdots\ge L_d`$ be the decreasing rearrangement over the roots $z$ of $P$ of $`\min(N,1/|\ln|z||)`$, using $N$ on the circle. Then

~~~math
      \boxed{\displaystyle
                \sum_{i=1}^d\big(\ln L_i-C\ln(2i)\big)_+\ll B .}      \tag{8}
~~~

Apply [the simultaneous annulus bound (1)](counting-all-annuli-of-a-binary-recurrence-without-separating-the-roots.md#the-support-gain) at width $m=\lceil\sqrt N\rceil$, with its version allowing an error $O(d)$. By (3)–(4),

~~~math
            S_m(\alpha)-mH\ll \Delta+d(\ln N)/\sqrt N\ll B .
~~~

The width-$`m`$ scales are $`\min(m,L_i)`$. For $`L_i\ge1`$, their logs are at least $`\tfrac12\ln L_i`$. This proves (8) with a change of absolute constant.

Thus even **one** conjugate within $`|\ln |z||\le N^{-\epsilon}`$ forces $`\Delta\gg_\epsilon\ln N`$ for fixed $`0<\epsilon\le1`$. For $B\le(\ln N)^A$ the number in that annulus is $`O_{A,\epsilon}(B/\ln N)`$, since $d\ll B$. In particular any input with $D=o(\ln N)$ must lift to a unit with no neutral conjugates, and every conjugate then has $`|\ln |z||\ge N^{-o(1)}`$. This conclusion concerns any sequence of such inputs, without assuming their existence.

## Varying the cutoff

Fix a dyadic interval $`2^a\le N<2^{a+1}`$ and take $`0<\delta<1`$. If (2) fails with exponent $\delta$, then $`D<\delta\ln N`$. By (3) the candidate $P$ divides a ternary polynomial of degree at most $C(1+\delta a)$. Over the **entire** interval of lengths and over all primes and multipliers together there are at most $`C_1\exp(C_1\delta a)`$ candidates, since each polynomial supplies at most its degree in distinct factors. As in (6) we get

~~~math
              0<\theta-H/\ln 2\ll (1+a)^2 2^{-a}.
~~~

Thus the exceptional thresholds at this scale lie in at most $`C_1\exp(C_1\delta a)`$ intervals of this length. For a sufficiently small absolute $\delta$ the sum of their lengths over $a$ is finite. This proves (2) by taking tails. For any $v>0$ we can instead make the sum of the $`v`$th powers of their lengths finite by taking $\delta$ sufficiently small depending on $v$. The thresholds failing for every positive exponent are in every such limsup set, proving the dimension assertion.

## Two exact limits at a fixed threshold

For $`0<\theta\le1/68`$ and any nonnegative sequence $`b_N`$ define

~~~math
    R_N(\theta,b_N)=\max
           \left\{\frac{\ln C_2}{2\ln p}:
                     C_1\le p^\theta,\ \Delta\le b_N\right\}.
~~~

Use the eligible pairs at length $N$ and give empty families value zero. Define two sets of real numbers

~~~math
    \begin{aligned}
       \mathcal H&=\left\{\frac{\ln M(\alpha)}{\ln 2}:
                           \alpha\text{ a nontorsion algebraic unit}\right\},
       \\ \mathcal H_0&=\left\{\frac{\ln M(\alpha)}{\ln 2}:
           \alpha\text{ such a unit with no conjugate of modulus one}\right\}.
    \end{aligned}
~~~

Take the supremum of an empty subset below to be zero. Then

~~~math
    \boxed{\begin{aligned}
       \lim_N R_N(\theta,(\ln N)^2)&=\sup(\mathcal H\cap(0,\theta)),
       \\ \lim_N R_N(\theta,\sqrt{\ln N})&=\sup(\mathcal H_0\cap(0,\theta)).
    \end{aligned}}                                                     \tag{9}
~~~

The first limit holds for any $`\ln N=o(b_N)`$ with $`b_N+1\le\sqrt N`$ eventually, and the second for any $`b_N\to\infty`$ with $`b_N=o(\ln N)`$. Only the coefficients and counts in the prime cycle are used to define the left sides.

For the upper bounds, (3) gives $`H/\ln2<\theta`$ and

~~~math
        \frac{\ln C_2}{2\ln p}\le\frac{Ns}{\ln p}
                \le\frac{H}{\ln 2}+O\left(\frac{(1+b_N)\ln N}N\right).
~~~

In the second range (8) rules out any neutral root. This proves both upper limits.

For the lower bounds take any fixed unit on the specified right side with log measure $`H<\theta\ln2`$. Replace it by the product of all conjugates in one class modulo root-of-unity quotients. The [fixed-unit comparison](../2026-12-18/the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#simultaneous-sharpness) gives the same log measure, no such quotients of distinct conjugates, and an eligible reduction at every sufficiently large bit length. This operation preserves absence of neutral roots, since the factors within each class have equal modulus. Write $\beta$ for the resulting unit.

At all these reductions the first $2N$ sites preserve the full equality partition, by $`2NH+O_\beta(\ln N)<\ln p`$. The log measures at $\beta$ and $\beta^2$ are $H$ and $2H$ by preservation of degree. Both are less than $\ln(49/48)$ since $`2\ln(2)/68<\ln(49/48)`$. Hence [the full linear term for binary support](equal-steps-in-the-ordinary-counts-at-one-prime.md#a-fixed-number-of-copies) and packing give

~~~math
                   iNH\le\ln C_i\le iNH+O_\beta(\ln N)
                                      \qquad (i=1,2).
~~~

With no neutral roots the error is $`O_\beta(1)`$ by the geometric sum at each embedding. Thus eventually the inputs meet both restrictions for the corresponding limit, and the normalized count tends to $H/\ln2$. Taking suprema proves (9).

## Consequence for the remaining inequality

In the [two-count problem](equal-steps-in-the-ordinary-counts-at-one-prime.md#keeping-just-the-first-two-strides) one can restrict attention to

~~~math
                 \boxed{\displaystyle
                    C_1^2\le C_2\exp((\ln N)^2).}                   \tag{10}
~~~

If growth fails, there exist nontorsion units of arbitrarily small positive log measure with no torsion quotient of distinct conjugates, by the cited fixed-unit comparison. The positive multiples of each such log measure are obtained exactly by powering the unit. Hence the first right side of (9) equals $\theta$ at **every** allowed threshold. A constant saving at any one prescribed $1/q$, even along a subsequence and restricted by (10), would contradict this. Conversely under uniform growth the eligible family with $`C_1^q\le p`$ is empty eventually for sufficiently large $q$.

For the smaller bound $\Delta\le\sqrt{\ln N}$, the same argument and the second limit in (9) give the corresponding equivalence with a gap for units having no conjugate of modulus one. The distinction is necessary in this argument. A fixed neutral contribution can have logarithmic cost, so dropping all those inputs would lose part of the original problem.

For a concrete version of (10), the pair of counts now determines a **finite search space for the lift**. At $\Delta\le(\ln N)^2$ one needs only factors of signed polynomials of degree $O((\ln N)^2)$ by (3), and (8) allows only $`O_\epsilon(\ln N)`$ conjugates with $`|\ln|z||\le N^{-\epsilon}`$. Alternatively [two sets of angular counts](frequency-boxes-after-keeping-either-parity-on-each-interval.md#recovering-the-marked-polynomial) recover the polynomial from the frequencies. These lists still grow with $N$. For fixed $q$ the guaranteed gain in (1) is sublinear in $\ln p$, leaving the uniform gap open.

## When the cutoff grows

There is a different lower bound for the **intrinsic** deficit $\Delta$, which does not include any unused part of the cutoff. Uniformly on the inputs in (1) as $q\to\infty$, put $Z=(9q/(4\ln2))^{1/3}$. Then

~~~math
 \boxed{\displaystyle
     \ln\Delta\ge Z\left(\ln Z+\tfrac12\ln\ln Z
                   +\tfrac12\ln(4/3)-\tfrac{25}{36}-o(1)\right).}       \tag{11}
~~~

For instance, if $q\sim(4\ln 2/9)\gamma^3(\ln N/\ln\ln N)^3$ with fixed $`0<\gamma\le1`$, then $\Delta\ge N^{\gamma-o(1)}$. For $\gamma>1$ there are eventually no such inputs since $\Delta\le2N\ln 2/q$.

Indeed $s\le(\ln 2)/q\to0$. Apply [the common lift (1)](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) at width $N$. It gives a nontorsion algebraic unit of degree $d$ and log measure $`0<H<s`$ with

~~~math
        d\ln(1/s)\ll s^{1/3}(2\ln C_1-S_{2N}(x))\le s^{1/3}\Delta .
~~~

There is no small-deficit assumption here. Write $L=\ln d$, which tends to infinity by finiteness at bounded degree and measure. The [degree lower bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) yields

~~~math
  L\ge Z\left(\ln L-\tfrac12\ln\ln L+\tfrac12\ln(4/3)-\tfrac{25}{36}-o(1)\right).
~~~

First $L\ge Z$ eventually, and then $L\ge (1-o(1))Z\ln Z$ by eventual monotonicity of the expression in $L$. Inserting this lower bound once more proves (11) since $\Delta\ge d$ eventually. The estimate concerns growing $q$ and leaves open a saving proportional to $\ln p$ at any one fixed $q$.

One also gets (8) for all the roots of the polynomial $G$ of the common lift in this range of $s$, without the condition $B\le\sqrt N$. Indeed [its support estimate (7)](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) gives $`S_G(N)-NH_G\ll 2\ln C_1-S_{2N}(x)\le\Delta`$. Apply the simultaneous annulus bound at the full width to $G$, including multiplicities.
