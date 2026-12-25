# Two separated lengths cannot both have small binary counts

## The two-length bound

Let $p>2^{N-1}$ be an odd prime and let $x$ have multiplicative order at least $N$. Write

~~~math
             A_v=\sum_{i=0}^{v-1}\{0,x^i\},\qquad S_v=\ln|A_v| .
~~~

Suppose $N=tm$ with $t\ge1$ and $m\ge2$ integers, and that the first $m$ powers give distinct readings with digits $0,\ldots,m^4$. Use the scale

~~~math
             X_r=m r^{1/4}\ln^{3/4}(2r)\qquad(r\ge1).
~~~

We know $S_{mr}\gg X_r$ [at each length separately](a-power-gain-for-dense-blocks-and-a-spacing-law-for-sparse-ones.md#power-growth-at-one-width). The following restriction concerns the **same** multiplier, prime and initial block at both lengths.

**Theorem.** For every fixed $\delta>0$ and $m t^{1/4+\delta}\le v\le N$,

~~~math
                \boxed{\displaystyle S_v S_N\gg_\delta X_t^2 .}       \tag{1}
~~~

For each fixed $C\ge1$ there is also a constant $r_0(C)$ such that for any integers $r_0(C)\le r\le t$,

~~~math
           S_{mr}\le C X_r,\quad S_{mt}\le C X_t
                            \quad\Longrightarrow\quad t/r=O_C(1).
~~~

In the other direction, if $S_v/v$ is sufficiently small at **any** $m\le v\le N$, let $y=S_v/m$, $\lambda=\ln(v/S_v)$ and $L=\ln(2t)$. Then

~~~math
     \boxed{\displaystyle S_N\gg m\sqrt{tL}\,
              \min\left\{\frac{\sqrt{L\lambda}}{y},
                            \ \left(\frac{\lambda}{y}\right)^{3/4}\right\}.}
                                                                         \tag{2}
~~~

In particular if a fixed integer $r\ge1$ gives $S_{mr}\le c mr$ for a sufficiently small absolute $c$, every $t\ge r$ in the hypotheses satisfies

~~~math
                   S_{mt}\gg_r m\sqrt{t\ln(2t)} .                    \tag{3}
~~~

Thus no fixed upper bound $C m\sqrt r$ can hold simultaneously for all integer $1\le r\le t$ along unbounded $t$. Indeed first take a fixed $r$ so large that $C/\sqrt r\le c$, then apply (3) at $t$. The length of the first drop below $c$ is allowed to grow in the original problem. The argument leaves open a lower bound $S_N\gg N$.

## What the prime lattice gives at two widths

Here the digit-box hypothesis can be omitted. Put $s=S_N/N$ and $\ell=\ln(1/s)$. For small $s$ take the polynomial $G_N$ in the [common lift construction](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree). Let $f$ be the total degree of its nontorsion part with multiplicities. For $v\le N$ with $S_v/v$ sufficiently small define $G_v$ in the same way. The polynomial at each width is the primitive gcd of the greatest-rank minimizing relation lattice at price $\ln\sqrt2$. Thus $G_N\mid G_v$ by [inclusion under padding by zeros](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans).

For $w=v,N$, the lift estimates (1) and (5) there give unit endpoints and

~~~math
       \deg G_w\ll S_w/\ln(w/S_w),\qquad t_w(G_w)\ll S_w ,
~~~

where $t_w$ is the log volume of the fitting shifts. Both degrees are less than half the corresponding width. Apply [the two-width determinant inequality (2)](a-two-width-bound-from-all-the-nontorsion-roots.md#the-inequality) with budgets sufficiently large fixed multiples of the two counts. These constant multiples preserve the logarithms up to absolute factors. Putting $U=\sqrt{N f\ell}/S_N$ gives

~~~math
       S_v\gg f\min\{U\ell,\ U\sqrt{\ell\lambda},
                                          \ U^{4/3}\lambda\}.           \tag{4}
~~~

The bound uses every nontorsion root. It still holds when $f$ is replaced in the definition of $U$ and the right side of (4) by any smaller positive number, by monotonicity in $f$.

Return to the digit-box assumption. Each marked irreducible factor of $G_N$ has degree at least $c_1m$ by the [integer norm packing argument](a-power-gain-for-dense-blocks-and-a-spacing-law-for-sparse-ones.md#power-growth-at-one-width). At least one such factor exists and every one is nontorsion. Thus we can use $m$ for $f$ up to constants in (4).

## Consequences for the two counts

For (1) it suffices to treat large $t$ and $0<\delta\le3/4$. The case $S_v\ge X_t$ follows from $S_N\gg X_t$. Otherwise $\lambda\gg_\delta L$ and the shorter count satisfies $S_v\gg X_{v/m}$ by taking the integer part of $v/m$. If $S_N\ge X_t^2/X_{v/m}$ this suffices as well. In the remaining range $`S_N\ll m\sqrt t\,L^{3/2}`$, so $\ell\asymp L$ using also $S_N\ge m\ln2$. With $f$ replaced by $m$,

~~~math
                 U\gg\frac{X_{v/m}}{m L}\gg_\delta 1
~~~

for large $t$. Thus (4) gives $S_v\gg_\delta m U L\gg_\delta X_t^2/S_N$, proving (1).

For the two upper bounds take $r$ above a sufficiently large cutoff depending on $C$. Since $S_{mr}\le C X_r$, we have $\lambda\asymp_C\ln(2r)$ at $mr$ by the single-length lower bound. At $mt$ the parameter $U$ in (4) with $f=m$ is $\asymp_C(t/L)^{1/4}$ since $S_{mt}\le C X_t$. Consequently

~~~math
          C X_r\gg_C m(t/L)^{1/4}\sqrt{L\ln(2r)} .
~~~

This already implies $t/r=O_C(1)$ since the fourth powers give $tL\ll_C r\ln(2r)$. The cutoff is essential to the argument since at $r=1$ we always have $S_m=m\ln 2$.

## Inverting the inequality

Assume $S_v/v\le c$ with $c$ sufficiently small. The single-length lower bound $S_v\gg X_{v/m}$ and the first $m$ binary positions give $y\gg1$, $\lambda\ll y$ and $\lambda\ll L$. If $S_N\ge m t^{3/4}$, (2) follows at once by boundedness of $(\lambda/y)^{3/4}$ and $\sqrt{tL}\ll t^{3/4}$. Otherwise $\ell\asymp L$ for large $t$ since $S_N\ge m\ln 2$. For bounded $t$ enlarge the implied constant. With $f=m$ up to constants, (4) now implies

~~~math
                      y\gg\min\{U\sqrt{L\lambda},U^{4/3}\lambda\}.
~~~

At least one entry is at most a constant times $y$. Solving for $S_N$ using $U=m\sqrt{t\ell}/S_N$ proves (2). Formula (3) follows by $y\le r\ln2$ and $\lambda\gg1$.

## Binary subsets in short intervals

If $S_N\le C X_t$, then $S_N\asymp_C X_t$. Put $B=X_t/\sqrt L$. For large $t$ and all $1\le v\le N$ we have

~~~math
                S_v\gg_C\min\left\{v,\ X_t,
                             \ B\sqrt{\ln(2+v/B)}\right\}.             \tag{5}
~~~

Indeed when $S_v/v$ is small, (4) gives $S_v\gg_C\min(X_t,B\sqrt{\lambda})$ since $U\asymp_C(t/L)^{1/4}$. This suffices if $v\le 2B$. For $v>2B$ either $S_v\ge\sqrt{vB}$, which suffices directly, or $\lambda\ge\tfrac12\ln(v/B)$.

In particular **every nonempty subset of sites** in any interval of length at most $B$ among the first $N$ powers has at least $\exp(c_C k)$ distinct subset sums, where $k$ is the number of selected sites. The most likely sum under fair independent binary choices has probability at most $\exp(-c_C k)$. Indeed use [the entropy covering argument (4)](a-power-gain-for-dense-blocks-and-a-spacing-law-for-sparse-ones.md#covering-one-list-of-powers-by-another) with the full list of $\lfloor B\rfloor$ powers as the first set and the selected powers as the second. There are at most $2\lfloor B\rfloor$ ratios, and the binary support and negative log peak are within an absolute factor of each other.
