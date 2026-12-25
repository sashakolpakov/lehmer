# A square root bound without a cutoff on the number of classes

## The binary estimate

Take an odd prime $p$, put $`n=\lceil\log_2 p\rceil`$ and call a multiplier $`x\in\mathbb F_p^\times`$ eligible if its order is at least $n$. For independent fair bits $`B_i`$ and positions $J\subseteq[0,n)$, write

~~~math
     Y_J=\sum_{i\in J}B_i x^i\bmod p,\qquad
     D_J=-\ln\left(\frac1p\sum_{\xi\bmod p}
                       \prod_{i\in J}|\cos(\pi\xi x^i/p)|\right).
~~~

Fourier inversion gives $`\ln|\mathop{\mathrm{supp}}Y_J|\ge-\ln\max_y\Pr(Y_J=y)\ge D_J`$. At this prime minimize

~~~math
      C(x)=\min_{M\subseteq\Lambda_x}
         \left(\ln\det M+\tfrac18(n-\mathop{\mathrm{rank}}M)\right),
      \qquad
      \Lambda_x=\left\{z\in\mathbb Z^n:\sum_{i=0}^{n-1}z_i x^i=0\bmod p\right\}
~~~

over eligible multipliers. Here $M$ ranges over sublattices, with Euclidean covolume in the span and $\det 0=1$. The [comparison at this price](arbitrary-rows-at-every-large-integer-stride.md#all-strides-on-a-minimizing-multiplier) bounds $C(x)$ above and below by absolute multiples of the full binary log count.

**Theorem.** Fix $`0<\eta<1`$. At every minimizing $x$, for all sufficiently large $n$, take **any integer** and **any number of classes** in the ranges

~~~math
               \exp((\ln n)^\eta)\le q\le n,\qquad 1\le m\le q .
~~~

Take any $m$ residue classes modulo $q$ and any nonempty $J$ in these classes. Then

~~~math
   \boxed{\displaystyle
     \frac{D_J}{|J|}\gg_\eta\frac{\ln(2m)}{\sqrt m},\qquad
     \frac{D_J}{|J|}\ge
         \left(\frac1{2\sqrt2}-o_\eta(1)\right)
                    \frac{\ln m}{\sqrt m}\quad(m\to\infty).}           \tag{1}
~~~

The limits are uniform in the classes and deletions. For example, when $q$ is near $\exp(\sqrt{\ln n})$ and $m$ near $(\ln n)^5$, each complete period with all its $m$ selected sites present contributes at least $(5/(2\sqrt2)-o(1))(\ln n)^{5/2}\ln\ln n$ to the lower bound for the log count.

The [previous arbitrary-class argument](two-positions-in-a-random-additive-relation.md#binary-counts-in-the-prime-cycle) cut off the factor $\sqrt m$ in the bound per period at a power of $\ln n$ and used $q\ge n^\eta$. The [new rank theorem](grouping-arbitrary-labels-by-conditioning-on-a-sum.md#a-square-root-rank-bound-at-every-fixed-power-of-the-logarithm) works at every fixed power of $\ln q$. An independent lower bound on the measure of a unit puts **every** putative violation in this range.

## The lattice estimate at a unit

Let $q\to\infty$, $L=\ln q$, and let $\alpha$ be a nontorsion algebraic unit satisfying, for some fixed $A\ge1$,

~~~math
                     b_q/q\ge L^{-A},\qquad b_k=\ln M(\alpha^k).
~~~

In particular $`b_Q/Q\ge L^{-A}`$ for every $Q\mid q$ by the scaling of absolute logarithmic height and inclusion of the fields. On any finite set of integer positions in $m$ classes modulo $q$, (1) holds with $`D_J/|J|`$ replaced by log covolume per rank of **every** positive-rank lattice of integer relations among the $\alpha^i$, allowing dependence on $A$. There is no bound on the number of periods.

Suppose along a sequence we have log covolume per rank less than

~~~math
               u=c\,\frac{\ln(2m)}{\sqrt m}.
~~~

For the first assertion take $c\to0$. For the second take $m\to\infty$ and any fixed $`0<c<1/(2\sqrt2)`$. Thus $u\to0$. The [leading coefficient bound](arbitrary-rows-at-every-large-integer-stride.md#a-larger-gain-above-the-square-root-range) gives $`L^{-A}\le b_1<u`$. Indeed one can take a basis with increasing leading degrees, orthogonalize against the preceding rows and use Jensen on each residual, which is divisible over the reals by the minimal polynomial and retains an integral nonzero leading coefficient. Consequently

~~~math
                 m\le L^{3A},\qquad mu\lt b_q
~~~

eventually. The first follows since $\ln(2m)/\sqrt m$ is decreasing for large $m$ and its value at $L^{3A}$ is $o(L^{-A})$.

By [the polynomial module and projection estimate](a-square-root-bound-on-arbitrary-rows-at-a-large-stride.md#a-lattice-bound-at-a-unit), which uses only $`mu<b_q`$ as [verified for composite strides](arbitrary-rows-at-every-large-integer-stride.md#a-lattice-estimate-with-all-divisors-available), some $t\le m$ of the labels support a column space $W$ over $\mathbb Q(T)$ containing their powers at $T=\alpha^q$. Its dimension $d$ and height $h$ satisfy

~~~math
        1\le d\lt t,\qquad d\ln(1/(2u))\le 2h\le 2u(t-d).                \tag{2}
~~~

In particular $t\to\infty$, $m\to\infty$ and $t\le m\le u^{-3}$ eventually. Since $\ln(1/(2u))\ge(1/2-o(1))\ln m$, we obtain

~~~math
        d\le(4+o(1))c\,t/\sqrt m,\qquad
        h\ll\sqrt t\ln L .
~~~

There is a fixed $\delta>0$ with $d\le(\sqrt2-\delta)\sqrt t$ in either case.

When $t\le L^{3/2}$ we have $d=O(L^{3/4})$. Apply the [integer stride lift (3)–(5)](arbitrary-rows-at-every-large-integer-stride.md#lifting-the-labels-without-a-primality-assumption) to the annihilator of $W$. With $s=\lceil L^{10(A+2)}\rceil$, partition each of the $d$ circles for the pivot differences and one extra label into $s$ intervals. Among multipliers $0,\ldots,s^d$ two lie in the same box. Their positive difference is at most $\sqrt q$ eventually, giving a divisor $Q\ge\sqrt q$ on division by the gcd with $q$. The height test holds because $`8(1+h+\ln(d+1))/\sqrt s<L^{-A}`$. This is impossible by (2), $t\le u^{-3}$ and $\binom{d+1}2\le(1-\delta')t$ for a fixed $\delta'>0$.

Otherwise put $C=\max(10,4A)$ and

~~~math
             D=\max\{L^{1/2},d,h/(\ln L)^C\}.
~~~

Now $D\le(\sqrt2-\delta/2)\sqrt t$ eventually. The [rank theorem (1)](grouping-arbitrary-labels-by-conditioning-on-a-sum.md#a-square-root-rank-bound-at-every-fixed-power-of-the-logarithm) gives $`2t\le(1+o_C(1))D^2`$, again impossible. This proves the unit estimate.

## Transfer and arbitrary multipliers

Use the [prime transfer at price one eighth](arbitrary-rows-at-every-large-integer-stride.md#removing-every-exceptional-stride). If $C(x)=n/8$, padding proves a lattice lower bound of $1/8$ on every subset. Otherwise that argument identifies all minimizing lattices at prices at most $1/8$ on every subset with lattices at a unit. For each eligible $x$ it splits the unit relations into separate summands along $i=r+aj$, for one $1\le a\le n$ independent of the subset and stride. The resulting unit in the variable $j$ satisfies the bound $`b_q/q\gg(\ln n)^{-3}`$ simultaneously for every $q$. At minimizing multipliers one has $a=1$. Since $L\ge(\ln n)^\eta$, the unit estimate applies with $A=4/\eta$.

Thus at arbitrary eligible $x$ the conclusion (1) holds if, separately for each $`0\le r<a`$, the selected $j$ in $i=r+aj$ lie in any $m$ classes modulo $q$. Apply the lattice bound in each summand and use projection and kernel to pass to their orthogonal direct sum. The classes can be padded to $m$ if fewer are used. The [absolute Fourier comparison (4)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#a-low-threshold-for-arbitrary-lists) converts the lattice estimate at a price tending to zero into the same lower bound per position for $`D_J`$ up to a factor $1-o(1)$. For bounded $m$, take the price sufficiently small to retain a factor at least $1/2$. This proves (1).

There is also a statement for **ordinary individual sites at any eligible multiplier**. For all but $`n^{o_\eta(1)}`$ integers $q\le n$, (1) holds on every choice of $m$ classes modulo $q$. In fact it suffices that $Q=q/\gcd(a,q)\ge\exp((\ln n)^\eta)$. Each allowed class of $i$ gives at most one class of $j$ modulo $Q$ in each summand. If $m>Q$, use $Q$ classes and monotonicity of the rate for large arguments. The number of exceptions is bounded by

~~~math
          \tau(a)\exp((\ln n)^\eta)=n^{o_\eta(1)},
~~~

where $\tau$ counts divisors, since $q$ is a divisor of $a$ times $Q$. For completeness, for each $\rho>0$ the factors $e+1$ of $\tau(a)$ at primes $p'$ with $p'^\rho\ge2$ are at most $p'^{\rho e}$, while each remaining prime costs a bounded additional factor depending on $\rho$. This gives $`\tau(a)\ll_\rho n^\rho`$.

## Charging the classes by their individual occupancies

There is a version sensitive to uneven deletions and biased digits. Work first at a minimizing multiplier and fix any permitted $q$. Let the bits have independent laws with $`\Pr(B_i=1)=p_i`$ and put

~~~math
       w_r=\sum_{i\in J,\ i\equiv r\bmod q}2\min(p_i,1-p_i).
~~~

Sort the $q$ weights in decreasing order as $`w_{(1)},\ldots,w_{(q)}`$. With $`D_J`$ now defined by the negative log of the mean absolute characteristic function for these laws,

~~~math
   \boxed{\displaystyle
        -\ln\max_y\Pr(Y_J=y)\ \ge D_J
                 \gg_\eta\sum_{k=1}^q w_{(k)}\frac{\ln(2k)}{\sqrt k}.} \tag{3}
~~~

For every eligible multiplier use the separate lists of $j$ above, sorting within each list and adding their right sides. One can choose a different permitted stride on each list.

To prove this, first take fair bits. At a unit as above let $`C_v(J)`$ be the same lattice cost on $J$ at a sufficiently small fixed price $`0<v\le1/8`$. The cost is translation invariant, increasing and submodular by the [lattice sum and intersection argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-first-change-of-slope-at-the-original-multiplier), which works on the unit relation lattice as well. For any finite list of sets $`E_i`$, submodularity gives

~~~math
           \sum_i C_v(E_i)\ge\sum_{l\ge1} C_v(\{z:\#\{i:z\in E_i\}\ge l\}).
~~~

Indeed insert one set into the nested level sets for the preceding list by taking the union at each level and passing the intersection down to the next.

Use the $N$ translates $J+jq$ for $`0\le j<N`$. If $`m_l`$ classes occur at least $l$ times in $J$, then the $l$-th level contains $`N-O_{J,q}(1)`$ full periods of these $`m_l`$ classes. This follows by taking the common interior of the $N$-term intervals of period indices from the individual sites. By the unit estimate the cost on these periods is at least

~~~math
               c_{A,v}(N-O_{J,q}(1))\sqrt{m_l}\ln(2m_l)
~~~

when $`m_l>0`$. In fact both the price and log covolume per rank dominate $`c_{A,v}\ln(2m_l)/\sqrt{m_l}`$. Divide by $N$ and let $N$ tend to infinity with the unit and $J$ fixed. Since $`\sum_{k\le m}\ln(2k)/\sqrt k\ll\sqrt m\ln(2m)`$, summing over levels gives the right side of (3) for the cost, with $`w_r`$ now ordinary occupancies. Transfer at this fixed price as above, using $`D_J\ge C_v(J)/2`$ for sufficiently small $v$. The full-cost alternative $C(x)=n/8$ gives the same conclusion directly.

For biased bits, independently activate each position with probability $`2\min(p_i,1-p_i)`$, using a fair bit if active and otherwise freezing the more likely value. Replace the weights $\ln(2k)/\sqrt k$ by the comparable decreasing sequence $f(k)=\ln(8k)/\sqrt k$. For each realization of the active set the fair estimate still holds with the classes in the prescribed order of the $`w_r`$, since sorting the realized occupancies maximizes their scalar product with $f$. By the triangle inequality the absolute Fourier average is bounded above by the expectation of the conditional averages. The latter bound factors over the sites, each site in class number $k$ contributing

~~~math
          1-2\min(p_i,1-p_i)(1-e^{-c_\eta f(k)}).
~~~

Take negative logs and use $`1-e^{-c_\eta f(k)}\gg_\eta f(k)`$ to prove (3).

On the full word $m=q$, the rate in (1) still tends to zero. The lattice proof also shows the limitation of this route. At $m=q$ its condition $`mu<b_q`$ would require $`u<b_q/q\le b_1`$. The bound on $`b_1`$ used here is itself allowed to vanish.
