# The minimum at every long width from one binary count

## Two order ranges and one formula

For each $N$ take all $N$-bit primes $p$ and all multipliers $x$ of order at least $N$ modulo $p$. At each such input put

~~~math
       S_m=\ln\left|\sum_{j=0}^{m-1}\{0,x^j\}\right|,\quad
       P=\ln p,\quad R=\mathrm{ord}_p(x).
~~~

Write $`s_N=\min S_N/N`$ for the minimum at the original bit length. The minimizing pair can change with the bit length. Let $q=m/N$ and let $\gamma$ denote Euler's constant.

**Theorem.** There is a set $\mathcal E$ of positive integers with $`\sum_{i\in\mathcal E}1/i<\infty`$ such that, for $`2^i\le N<2^{i+1}`$ with $i\notin\mathcal E$ and $N,q\to\infty$,

~~~math
 \boxed{\displaystyle
      \min_{p,x}\frac{S_m}{P}
       =\min\left\{
          1,\ \frac{q s_N}{\ln 2},
           \ \frac{e^{-\gamma}}{\ln2}
               \left(\frac12+\frac{\ln q}{\ln\ln N}\right)
                    \right\}+o(1).}                                   \tag{1}
~~~

There is no growth assumption. The stated additive error can also be made relative, and the exceptional set is independent of $m$. With the stronger order requirement $R\ge3N$ the last entry disappears, with the same $`s_N`$ as before. The second entry is controlled by the original binary minimum, the third by traversals of short cycles.

For instance, if $q=(\ln N)^{a+o(1)}\to\infty$ for fixed $a\ge0$, then the third entry tends to $e^{-\gamma}(1/2+a)/\ln 2$. If $`s_N=(\ln N)^{-\alpha+o(1)}`$, the second entry forces the minimum to tend to zero for $`a<\alpha`$, and drops out for $a>\alpha$. At equality the actual factor $`q s_N`$ matters.

## A lower bound with the full coefficient of the measure

The long-order part uses an estimate valid at **every** sufficiently large bit length. Let $`h_j`$ be the least log Mahler measure of a nontorsion algebraic unit of degree at most $j\ge2$. Put $L=\ln q$ and $`\epsilon_L=(1+\ln\ln L)/L`$ for $q$ large. There are absolute constants $c,C>0$ such that whenever $R\ge3N$ and $q$ is sufficiently large,

~~~math
    \boxed{\displaystyle
       S_m\ge\min\left\{(1-C\epsilon_L)P,
               \ \min_{2\le j\le N}\big(m h_j+c j q^{1/3}\ln q\big)
                      \right\}.}                                      \tag{2}
~~~

In particular the linear term $`m h_N`$ needs no relative error. The stronger form behind (2) compares a single prime input with a unit reducing to that multiplier. If $`S_m<(1-C\epsilon_L)P`$ there is such a unit $\alpha$ of degree $d\le N$ and log measure $H$, with

~~~math
             S_m-mH\gg S_m(\alpha)-mH\gg d q^{1/3}\ln q,              \tag{3}
~~~

where $`S_m(\alpha)`$ counts in characteristic zero, again with a logarithm. Constants are uniform. Thus the second entry of (2) also retains a positive proportion of the excess at a lift.

### Finding a polynomial before saturation

Use the [price notation and nesting](the-first-passage-of-ordinary-subset-sums-beyond-the-bit-length.md#a-price-depending-on-the-remaining-dimension) with $t=\ln\sqrt2$ and $`B=B_m(t)`$. The full kernel has cost $P$. The [binary entropy estimate (2)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers) gives

~~~math
                         B\le S_m+O(\epsilon_L P),                    \tag{4}
~~~

since $B/m\le P/m\le(\ln2)/q$ and log support dominates the negative log peak. Under the hypothesis of (3), $`B<P`$ with margin at least $`(C-C_0)\epsilon_L P`$ for an absolute $`C_0`$.

At the last consecutive equality of minimizing codimensions before $m$, say at $w,w+1$, the common codimension $k$ is at most $P/t$ and $m-w\le k$. Such a pair exists among the last $\lfloor P/t\rfloor+1$ widths by positivity and monotonicity. The optimizer at $w$ consists of the fitting multiples of a primitive $G$ of degree $k$ vanishing at $x$. Let $`f_G`$ denote log shift volume and $`E_G`$ its excess over the linear measure term as in [the prefix calculation](the-entire-prefix-count-from-the-divisors-of-one-recurrence.md#a-finite-minimum-at-every-later-width). Jensen gives $`H_G=\ln M(G)\le P/(w-k)\ll1/q`$, so $G$ has unit endpoints. Make it monic. The [disjoint bases bound](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) gives $k\ll P/L$.

Every irreducible factor of $G$ vanishing at $x$ is nontorsion. In fact a marked cyclotomic factor would have index at least $3N$. The first $3N-k$ shifts of $G$ on $3N$ positions would have log volume at least $(3N-k)(\ln2)/3$ by the [cycle bound (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle). Adjoining more shifts cannot decrease volume. The price $tk$ then brings $B$ above $P$.

Choose a root $\alpha$ of one marked factor and let $H=\ln M(\alpha)$. Put $D=B-mH$. We have

~~~math
 D\ge m(H_G-H)+E_G(w-k)+(t-2H_G)k .
~~~

All three terms are nonnegative for large $q$. Concavity from zero gives $`E_G(m)\le2E_G(w-k)`$. Hence the [recurrence volume upper bound (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) gives

~~~math
                      S_m(\alpha)-mH\ll D.                            \tag{5}
~~~

If $`D\ge2 C_0\epsilon_L P`$, (4) gives $`S_m-mH\ge D/2`$ as needed. The smaller values of $D$ need a different argument to keep the coefficient one.

### Paying for a more accurate projection

Suppose $`D<2 C_0\epsilon_L P`$. We claim $k L\ll D$. Use the disjoint bases bound again, now only on the first $v=k\lfloor\sqrt q\rfloor$ shifts. These fit since $k=O(P)$ and $w-k\ge m-2k$. Subtracting $`vH_G=O(k/\sqrt q)`$ from that bound gives

~~~math
              D\ge E_G(w-k)\ge E_G(v)\gg k L .
~~~

The codimension at width $m$ and price $t$ is some $`k_0\le k`$. Thus

~~~math
              k_0(1+\ln(m/k_0))\ll\epsilon_L P .
~~~

Indeed $z(1+\ln(m/z))$ is increasing up to $m$, and $`k_0\ll \epsilon_L P/L`$ while $m\asymp qP$.

Start the [halving procedure](the-first-passage-of-ordinary-subset-sums-beyond-the-bit-length.md#a-price-depending-on-the-remaining-dimension) at this width and price. It uses the successive prices $4+\ln(m/k')$ for current codimension $k'$. Its entire additional cost is $`O(k_0(1+\ln(m/k_0)))`$, since $k'$ at least halves between searches. Thus (4) and a sufficiently large absolute $C$ keep all costs strictly below $P$. This choice is noncircular since the last bound uses only $`C_0`$ and absolute constants.

The stopping polynomial $F$ is monic with unit endpoints and degree $`r\le k_0`$, with $`H_F\ll1/q`$ by Jensen. By nesting $F$ divides $G$ since the final optimizer contains every row of the optimizer at $w$ padded with zeros. In particular a factor of $F$ vanishing at $x$ again supplies a nontorsion unit $\beta$ of degree at most $N$. The [projection and overlap calculation](the-first-passage-of-ordinary-subset-sums-beyond-the-bit-length.md#recovering-the-projection-cost) uses $`k_0/m=o(1)`$ and $`H_F<1/50`$ and gives

~~~math
         S_m(\beta)\le S_m+r/100,\qquad
         S_m\ge mH_F+0.37r .
~~~

Consequently $`S_m(\beta)-m\ln M(\beta)\le(1+1/37)(S_m-m\ln M(\beta))`$. Use $\beta$ in (3) in this case.

### The degree contribution

In either case the unit now chosen has $`s=S_m(\alpha)/m\ll1/q`$ by (5) or the last projection estimate. For clarity, the [two-block gcd estimate (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) at this unit gives an integral monic multiple $A$ of its minimal polynomial with $`X=S_m(\alpha)-mH_A>0`$, $`d_A\ln(1/s)\ll X`$ and $`E_A(m)\ll X`$. Set $v=\lceil X/s\rceil\le m$. At width $v$ the recurrence volume bound gives $`S_v(\alpha)\ll X`$, since $`vH_A\le vs`$, $vs\asymp X$, and $`E_A(v)\le E_A(m)`$. Apply the [degree estimate at this shorter width](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree), which permits substitutions. It gives

~~~math
          d\ll v s^{4/3}/\ln(1/s)
                \ll X s^{1/3}/\ln(1/s).
~~~

Since $`X\le S_m(\alpha)-mH`$, this proves (3) and (2).

## Taking the minimum

For $R\ge3N$ the same argument gives a lower bound for the negative log peak of the fair sum $`Y_m`$, uniform at every sufficiently large bit length,

~~~math
        -\ln\max_y\Pr(Y_m=y)\ge
                    (1-O(\epsilon_L))\min(P,m h_N).                  \tag{6}
~~~

Indeed if $`B<P`$ the first polynomial construction through (5) gives $`B\ge m h_N`$ without any margin assumption on $B$. If $B=P$ use that directly. Now apply the relative version of the entropy estimate used in (4).

If uniform growth holds, the [unit criterion](doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum) gives a positive lower bound for $`h_N`$. Thus for $R\ge3N$ the normalized minimum tends to one, as does the minimum of the first two entries of (1), without any exceptions.

Suppose growth fails. Use $`V_i`$ and $l(i)$ from the [Abel comparison (3)](one-abel-sum-for-two-binary-counts-and-two-determinant-tests.md#four-interchangeable-inputs). Keep the entire band $`2^i\le N<2^{i+1}`$ when

~~~math
             V_{i+1}-V_{i-l(i)}\le i^{-1/2}.
~~~

The sum of those differences up to index $y$ is $O(\ln^2(2y))$ by telescoping with the largest lag, so the discarded indices have finite harmonic sum. On the retained bands uniformly,

~~~math
                         h_N\le s_N\le(1+o(1))h_N .                   \tag{7}
~~~

Indeed $`s_N\to0`$ and $`h_N\to0`$ by the unit criterion and fixed-unit realization. The first inequality follows from the one-in-sixty-eight bound. For the second realize the earlier minimum $`h_{2^{i-l(i)}}`$ at an $N$-bit prime using [the degree and prime estimate](one-abel-sum-for-two-binary-counts-and-two-determinant-tests.md#lower-bounds-on-all-four-ratios), valid throughout this band since the degree is at most $N/i^8$. It gives $`s_N\le h_{2^{i-l(i)}}+O(i^{-7})`$, and $`h_N\gg i^{-3}`$. The choice of band proves (7).

No winner for $`s_N`$ can have $R\le3N$ eventually, by the [full-cycle slope bound (5)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#exact-transfer-over-the-prime-field) and the binary count bound there. Indeed the first $N$ positions are distinct and give log count at least $N\min((\ln2)/3,P/R)/48$. Hence at a winner the elementary upper bound

~~~math
                      S_m\le\min(P,\lceil q\rceil N s_N)
~~~

provides the matching upper estimate in the large-order range. Together with (6) and (7), it yields

~~~math
    \min_{R\ge3N}\frac{S_m}{P}
        =(1+o(1))\min\left(1,\frac{q s_N}{\ln2}\right).
~~~

This comparison is multiplicative even if the minimum tends to zero. The negative log peak has the same asymptotic minimum, as do all Rényi entropies of orders at least one.

Combining this result with the [sharp short-cycle minima (6)](the-exact-cost-of-traversing-a-short-cycle-many-times.md#sharp-minima-at-each-bit-length) proves (1). In fact (1) is also multiplicative, since the short-cycle minimum stays bounded away from zero. For the normalized minimum of **any Rényi entropy of order at least one**, the only change in (1) is to replace $\ln q/\ln\ln N$ by $\ln q/(2\ln\ln N)$.

## When no exceptional lengths are needed

The proof works for all $N$ in the retained bands. If the [radial Abel difference](one-abel-sum-for-two-binary-counts-and-two-determinant-tests.md#abelian-comparison-and-a-tauberian-converse) has a finite limit, one can dispense with exceptions altogether. The Tauberian implication gives $`V_{\lfloor tx\rfloor}-V_{\lfloor x\rfloor}\to\alpha\ln t`$ for fixed $t>0$. Monotonicity then gives $`V_{i+1}-V_{i-l(i)}=o(1)`$ by squeezing with fixed dilations tending to one. This suffices in (7). The same conclusion holds without the Abel hypothesis along any sequence with this last small-difference condition.

One unconditional consequence at **all** sufficiently large bit lengths follows from the [degree lower bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). At

~~~math
             m=\left\lceil\frac{4\ln2}{9}N
                       \left(\frac{\ln N}{\ln\ln N}\right)^3\right\rceil
~~~

the log support and the negative log peak are both $(1-o(1))P$ at every eligible input. Indeed $`h_N\ge(9/4-o(1))(\ln\ln N/\ln N)^3`$ by that bound and finiteness in bounded degree. Apply (6) for $R\ge3N$ and the short-cycle minima for $N\le R\le3N$. This does not assert that every residue occurs.

The unresolved step is a uniform lower bound at $q=1$. The transition formula predicts the counts at long widths from $`s_N`$ but does not provide a positive lower bound for $`s_N`$ independent of $N$.
