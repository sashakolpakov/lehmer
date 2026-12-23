# The loss on both sides of a retained length

## Two counts from the same multiplier

Take the [retained indices and near-minimum inputs](an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds). Thus $n=2^j$, the prime has $n$ bits, the order is at least $n$, and $`s_j`$ is the minimum normalized log binary count at this length. Suppose $`s_j\to0`$ and $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$. At a single input put

~~~math
 A_v=\sum_{h=0}^{v-1}\{0,x^h\},\quad
 S_v=\ln|A_v|,\quad s=S_n/n\le(1+O(1/j))s_j,\quad
 K=\ln\frac{|A_n+A_n|}{|A_n|}.
~~~

Use the two losses from joining equal halves and the scale $Z$ given by

~~~math
       Q_-=2S_{n/2}-S_n,\qquad Q_+=2S_n-S_{2n},
       \qquad Z=(9/(4s))^{1/3}.
~~~

All three counts are made at the same prime and multiplier. The estimate extends to the double length even though the multiplier was required to have order only $n$.

**Theorem.** There is an absolute $C$ such that, uniformly with the implied constant in the near-minimum condition fixed, for either sign and all sufficiently large indices,

~~~math
 \boxed{\displaystyle
      K\le
       \frac{2\ln 2}{Z(\ln Z+\tfrac12\ln\ln Z-C)}\,Q_\pm.}             \tag{1}
~~~

The two losses are asymptotically equal. In fact, for the degree $d$ and log Mahler measure $H$ of the lift from [the upper bound (1)](an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds), put

~~~math
  X=S_n-nH,\qquad r=\ln(1/s),\qquad W=Xs^{1/3}/r,\qquad
  L=\frac{dZ}{2}\left(\ln Z+\frac12\ln\ln Z+
                                  \frac12\ln(4/3)-\frac{25}{36}\right).
~~~

Then

~~~math
       X-O\left(\frac{(X-L)_+}{\ln j}\right)-o(X/r)
                   \le Q_\pm\le X+O(d),\qquad
                   Q_\pm\ge L-o(X/r).                                \tag{2}
~~~

Thus in the error on the lower side only the excess **above** the degree contribution $L$ pays the logarithmic loss. We use a difference estimate for the angular energy to obtain this refinement.

## Comparing three widths

Let $F$ be a monic integral unit polynomial of degree $f$. Use $`E_F(v)`$ for the log covolume of the first $v$ coefficient shifts minus $v\ln M(F)$. For $k\ge4f$, $t/(k+f)$ sufficiently large and $t\le v\le 5t$, we have

~~~math
 \boxed{\displaystyle
     E_F(v)-E_F(t)
       \ll f+\frac{E_F(t)-E_F(k)}{\ln(t/(k+f))}.}                      \tag{3}
~~~

This will be applied when the smaller-width cost is already large.

Use the smoothed polynomial from the [angular comparison](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#an-energy-gain-from-the-saturated-intervals), with folded root density $\mu$, circle kernel $`V(x)=-\ln|2\sin\pi x|`$ and energy

~~~math
             \mathcal E(u)=\sum_{l\ge1}|\widehat u_l|^2/l .
~~~

At width $t$ write $`\nu_t`$ for an optimizer of

~~~math
       \mathcal L(t)=
         \max_{0\le\nu\le t+f,\ \int\nu=f}
             \left(\int(V*\mu)\nu-\tfrac12\mathcal E(\nu)\right).
~~~

The [potential identities (4) and (7)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) give

~~~math
       E_F(t)\le\mathcal L(t)\le E_F(t)+f/2,\qquad
       \mathcal L(v)-\mathcal L(t)\le(v-t)\int h_t ,
~~~

where $`h_t\ge0`$ is continuous, $`\nu_t=t+f`$ on the open components $I$ of $`\{h_t>0\}`$ almost everywhere and $`\int_I h_t\ll (t+f)|I|^2`$. The determinant estimates at this stage are for the smoothed symbol. Testing the optimum against the feasible $`\nu_k`$ and using the first variation gives

~~~math
          \mathcal L(t)-\mathcal L(k)
                         \ge\tfrac12\mathcal E(\nu_t-\nu_k).
~~~

Write $b=t+f$. Let $`P_y`$ be Poisson smoothing with multipliers $`e^{-y|l|}`$. Since the two masses agree, Parseval gives

~~~math
          \mathcal E(\nu_t-\nu_k)
              =\int_0^\infty\|P_y(\nu_t-\nu_k)\|_2^2\,dy .
~~~

In the [saturated interval proof of (5)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#an-energy-gain-from-the-saturated-intervals), replace the constant background by $`P_y\nu_k\le k+f`$. For each $I$ use

~~~math
       |I|\le y\le cb|I|/(k+f),\qquad \mathop{\mathrm{dist}}(x,I)\le y
~~~

with a sufficiently small absolute $c$. Here $`b|I|\le f`$, so $y\le c$. The positive kernel gives $`P_y(b1_I)(x)\gg b|I|/y`$ and $`P_y(b1_I)(x)\ge 2(k+f)`$. Wherever at least one interval qualifies, the square of $`P_y(\nu_t-\nu_k)`$ bounds one fourth of the sum of the corresponding squares. This follows by positivity and disjointness of the original intervals. Integrating in $x,y$ yields

~~~math
        \mathcal E(\nu_t-\nu_k)
                    \gg b^2\ln(t/(k+f))\sum_I |I|^2.
~~~

Apply the estimates on $`h_t`$ and $\mathcal L(v)-\mathcal L(t)$ above, then the two determinant comparisons. The bound is independent of the smoothing parameter. Let the contraction tend to one to obtain (3).

## The projected volume at the half length

Let $P$ be the minimal polynomial of the lifted unit. By [the lift](an-upper-bound-on-doubling-at-the-retained-lengths.md#paying-for-the-initial-lift), $d\ll W$, $X\ll ns/j$, $H=s(1+O(1/j))$, $d\ln n=o(n)$ and $`E_P(n)\ll X`$. In particular $r=O(\ln j)$ by [the degree bound (4)](doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum). For each $v\le2n$, a nonzero binary difference at the unit has log absolute norm at most $2nH+d\ln(2n)=o(n)$. Thus all three counts agree with the counts at this unit. The [preservation estimate (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) gives, with $`X_v=S_v-vH`$,

~~~math
              X_{n/2}\le X+d\ln64,\qquad
                        X_{2n}\ge X-d\ln64 .                         \tag{4}
~~~

Set $w=n/2$. Use the [early multiple](an-upper-bound-on-doubling-at-the-retained-lengths.md#choosing-the-multiple-at-a-width-controlled-by-the-excess) $Q$ of degree $D=O(W)$ from the proof of the upper bound. It has only cyclotomic factors beyond $P$. For each monic multiple $B$ of $P$ with degree below $w$, write $`T_v^B`$ for its fitting shift lattice at width $v\ge w$ and $`D_v^B`$ for the log covolume. Write $`V_v^B`$ for the volume of the centered unit cube projected off the span of $`T_v^B`$, taken modulo the projection of $`T_v^P`$ into that orthogonal complement. Use ordinary Lebesgue measure on a fundamental domain there.

Take the greatest-rank minimizer $M$ at $w$ for the cost

~~~math
     \ln\det M+(\ln\sqrt2)(w-\mathop{\mathrm{rank}}M),\qquad M\subseteq T_w^P ,
~~~

and let $F$ be its monic gcd. We have $`T_w^Q\subseteq M`$. Indeed the defining optimality of the early shifts holds at threshold $`2H<\ln\sqrt2`$ before substitution. The residue classes in the substitution give isometric copies inside $`T_w^P`$, and every translate that fits is included by [nesting](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). More explicitly the early width $m$ satisfies $m\le w$ and contains all shifts of $Q$ by $0,\ldots,m-D-1$ from its residue classes. Sliding this width through $w$ gives every fitting shift. Consequently the codimension is at most $D$, and $P\mid F\mid Q$, so $f=\deg F\le D$ and $\ln M(F)=H$.

We claim

~~~math
     S_w=D_w^F+\ln V_w^F+O(W),\qquad
              \ln V_w^F\ge-O(W),\qquad E_F(w-f)\le X+O(W).          \tag{5}
~~~

Here are the details to keep the error quantitative. The [quotient volume formula (7)](an-upper-bound-on-doubling-at-the-retained-lengths.md#entropy-on-the-quotient) gives $`S_w=D_w^Q+\ln V_w^Q+O(W/r)`$. The change from orthogonal to power coordinates has absolute determinant $`e^{D_w^Q}`$ by the first $D$ columns, and identifies the projected lattice with the integral kernel of reduction from $Q$ to $P$.

Use the [projection estimate (15)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#passing-to-the-later-polynomial) with these $Q,F$. It gives

~~~math
            D_w^Q+\ln V_w^Q\ge D_w^F+\ln V_w^F-O(D).
~~~

In that proof the extra lattice is the projection of $`T_w^F`$ off $`T_w^Q`$. Its log covolume is $`D_w^F-D_w^Q`$, and the log determinant of each sublattice is at least $`D_w^F-D_w^Q-O(D)`$ by lifting to a trial at the displayed threshold and using (14) there. The projection estimate only needs this comparison, the two degree bounds and the codimension at most $D$. The [unit cell upper bound (5)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) gives the reverse inequality for $`S_w`$. Also the [small ball argument preceding (16)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#doubling-the-width) gives $`\ln V_w^F\ge-O(D)`$, since the projected kernel has all sublattice log determinants at least $-O(D)$. This proves the first two claims. The identity $`D_w^F=(w-f)H+E_F(w-f)`$ and (4) give the third.

## Keeping the degree contribution through the two joins

Take $k=\lceil X r/s\rceil$. Then $k\ll nr/j$, $k\gg W$ and $\ln((w-f)/(k+f))\gg\ln j$. Since $d\ll W$ and $H\sim s$,

~~~math
           \frac{kH}{dH^{-1/3}\ln(1/H)}\gg r\to\infty .
~~~

The [explicit second term in (2)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#optimizing-and-passing-to-later-widths) at width $k+f$ therefore gives

~~~math
             S_{k+f}-(k+f)H\ge L-o(X/r).
~~~

Indeed the degree term there is

~~~math
     \tfrac12\,12^{-1/3}d H^{-1/3}
        \big(\ln(1/H)+\tfrac32\ln\ln(1/H)
          +\tfrac32\ln(12^{1/3}/3)-25/12-o(1)\big).
~~~

Replacing $H$ by $s$ costs $O(X/j)$, and expanding with $r=3\ln Z-\ln(9/4)$ gives the stated $L$ to error $o(X/r)$. On the other side the count at $P$ is bounded by the count at $F$. Attaching a unit cell to each reading at $F$, using the zonotope volume formula and Cauchy–Binet as in [the half-length estimate (7)](doubling-near-the-smallest-ordinary-binary-count.md#comparing-consecutive-lengths), gives

~~~math
      S_{k+f}\le kH+E_F(k)+f\ln2+\tfrac12\ln\binom{k+f}{f}.
~~~

The last two terms are $O(W r)=o(X/r)$ since $f\ll W$ and $\ln(k/W)=O(r)$. Thus $`E_F(k)\ge L-o(X/r)`$. This lower estimate only needs a width much shorter than $n/2$.

For $v=n,2n$, (3) and (5) now give

~~~math
      E_F(v-f)-E_F(w-f)
           \ll W+\frac{(X-L)_+}{\ln j}+o(X/r).
~~~

In particular $`E_F(v-f)=O(X)`$. The [projected volume comparison (22)–(23)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) yields

~~~math
           \ln V_v^F-\ln V_w^F\ll f(1+\ln(1+X/f))
                                     \ll W r=o(X/r).
~~~

Combining the unit cell upper bound $`S_v\le D_v^F+\ln V_v^F+f\ln2`$ with (5) gives

~~~math
             X_v-X_w\le O((X-L)_+/\ln j)+o(X/r).
~~~

Since $`Q_-=2X_w-X`$ and $`Q_+=2X-X_{2n}`$, this and (4) give the first pair of bounds in (2). For the remaining claim use $X\ge L-o(X/r)$ directly from (5) and monotonicity of $`E_F`$, then absorb the term $`O((X-L)_+/\ln j)`$ against $`(X-L)_+`$.

Finally $K=d\ln2+O(W/r)$ by the [retained upper bound (1)](an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds). By (2), $`Q_\pm\sim X`$ and hence $`W\asymp Q_\pm/(Z\ln Z)`$. Substituting the lower bound in (2) for $L$ and absorbing the relative $O(1/r)$ error in the denominator proves (1).

## A bound in terms of the next minimum

Realizing the same unit at a prime of $2n$ bits as in the [prime comparison (6)](doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum) gives $`s_{j+1}\le S_{2n}/(2n)`$. The degree and norm hypotheses there hold since $d\ln n=o(n)$. Thus

~~~math
          Q_+\le 2n(s-s_{j+1})
                      \le 2n\left(s-\frac{j^3}{(j+1)^3}s_j\right).
~~~

For $`s\le(1+o(1/j))s_j`$ this gives $`Q_+\le (6+o(1))ns/j`$. In the particular range $s\sim (9/4)(\ln\ln n/\ln n)^3$, we have $Z\ln Z\sim\ln n$, and (1) yields

~~~math
     K\le (27(\ln 2)^2+o(1))
                   \frac{n(\ln\ln n)^3}{(\ln n)^5}.
~~~

The coefficient here is twice the lower threshold in [the necessary doubling bound (3)](doubling-near-the-smallest-ordinary-binary-count.md#the-necessary-growth-of-doubling). At slower rates of decay the factor $Z\ln Z$ can also be much smaller than $\ln n$. These estimates leave the general growth problem open.
