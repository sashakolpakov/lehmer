# Retention at a constant times the log count

## What a short progression must retain

For an $n$-bit prime $p$ and a nonzero residue $x$ of order at least $n$, let $S(I)$ be the natural log of the number of distinct binary sums on the positions $I\subseteq[0,n)$ of the powers of $x$. Let $E(I)$ be minus the log of the largest atom for independent fair bits. Put

~~~math
             n=2^j,\qquad s_j=\min_{p,x} S([0,n))/n,\qquad S_j=n s_j .
~~~

Take $q$ to be the first prime above $n$. For a uniform nonzero step $a\bmod q$, a translate $u$ and $1\le t\le q$ put

~~~math
              P(u,t)=\{0\le i\lt n:i\bmod q\in u+a[0,t)\bmod q\},
                        \qquad \theta=t/q .
~~~

**Theorem.** Suppose uniform exponential growth fails. Then $`s_j\to0`$. There is a set of indices of natural density one on which the following holds for every minimizing pair. For every $`0<\epsilon<1/2`$, there is a finite constant $`C_\epsilon`$ such that, with probability at least $1-\epsilon$, simultaneously for **every** $t$ with $`\theta\ge C_\epsilon s_j`$, every translate and every nonempty $I\subseteq P(u,t)$,

~~~math
 \boxed{\begin{aligned}
           |P(u,t)|&=(1+o(1))\theta n,
           \\ E(I)&\ge(1-\epsilon)\frac{|I|}{\theta n} S_j,
           \\ (1-\epsilon)S_j &\le E(P(u,t))\le S(P(u,t))\le S_j .
 \end{aligned}}                                                       \tag{1}
~~~

The probability bound is uniform for each minimizing pair separately, for all sufficiently large indices in the set. Thus a single step retains a prescribed fraction of the full log count on $`O_\epsilon(S_j)`$ positions. For comparison, at least $`(1-\epsilon)S_j/\ln2`$ binary positions are necessary by counting words. Consequently, for any $`D_j\to\infty`$ the relative errors and failure probability tend to zero in the range $`\theta\ge D_j s_j`$.

The size and mask lower bounds hold for **every** eligible input on those same indices. The upper bound by $`S_j`$ uses minimality.

The key observation is that the cost of a full word gives an upper bound on an average of **reciprocals** of the masses in the interval test. Their first moment is controlled by dilation. A small random perturbation of the angle keeps track of coefficients beyond the last position of the word.

## A deterministic bound for the reciprocals

Use a nontorsion algebraic unit $\alpha$ of log Mahler measure $H>0$ and degree $d$. For any finite set of positions $A$ and $v\ge0$ let

~~~math
         B_v(A)=\min_{M}\big(\ln\det M+v(|A|-\mathop{\mathrm{rank}}M)\big)
~~~

over sublattices of the integer relations among the $\alpha^i$ for $i\in A$, with covolume in the span and $\det 0=1$. This cost is [increasing under inclusion](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-first-change-of-slope-at-the-original-multiplier). Use $`v_0=\ln\sqrt2`$. Let $\nu(j)$ on positive integers be the [Blaschke coefficient weights (4)](the-sharp-abel-constant-for-progressions-after-arbitrary-erasures.md#a-single-sequence-of-weights-for-all-the-masks), using all coefficients before any indicated truncation. Thus with $B$ the Blaschke product of the contracting conjugates,

~~~math
     g=1-\overline{B(0)}B,\qquad c=1-e^{-2H},\qquad
     \nu(j)=\frac{|g_j|^2}{c(1-c)},\qquad
     \sum_{j\ge1}\nu(j)=1 .
~~~

We use the full sequence, with $\nu(j)\le e^{2H}-1$ for every $j$.

Fix any real angle $\omega\bmod 1$, arc length $`0<\rho<1`$ and $`0\le s<\rho`$. Write

~~~math
           F_s(\omega)=\sum_{j\ge1}\nu(j)
                 \mathbf 1_{\{j\omega\bmod1\in[-s,\rho-s)\bmod1\}},
                   \qquad X_s=(F_s(\omega)+3H)/\rho .
~~~

Then for **every** angle, with no irrationality condition,

~~~math
              \boxed{\displaystyle
              \frac1\rho\int_0^\rho\frac{ds}{X_s}\le1.}              \tag{2}
~~~

Indeed fix an integer $m>d$ and a translation $u\bmod1$. Take $A$ to be the positions $`0\le i<m`$ for which $s=i\omega-u\bmod1$ lies in $[0,\rho)$. For a lattice realizing $`B_{v_0}(A)`$, echelon its integer basis by decreasing lowest exponent as in the [proof of (5)](the-sharp-abel-constant-for-progressions-after-arbitrary-erasures.md#a-single-sequence-of-weights-for-all-the-masks). For a pivot $i$ and its corresponding $s$, every allowed positive difference $j$ from $i$ has $j\omega\bmod1$ in the indicated interval. The orthogonal residual with that pivot therefore has log norm at least

~~~math
        \frac12\ln\left(1+\frac{e^{2H}-1}{F_s(\omega)}\right)
           \ge\frac{H}{F_s(\omega)+2H}\ge\frac{H}{F_s(\omega)+3H}.
~~~

Here $`F_s(\omega)=0`$ precludes such a pivot. A nonpivot costs $`v_0\ge 1/3\ge H/(F_s(\omega)+3H)`$. Summing gives a lower bound for $`B_{v_0}(A)`$, which is at most $`B_{v_0}([0,m))`$. Integrating over the translation makes $s$ uniform modulo one for each position. Thus

~~~math
              m\int_0^\rho\frac{H\,ds}{F_s(\omega)+3H}
                         \le B_{v_0}([0,m))\le mH+O_\alpha(\ln m).   \tag{3}
~~~

For the last inequality take the lattice generated by the first $m-d$ shifts of the minimal polynomial for $m>d$. Its covolume equals the row volume of the $d$ by $m$ matrix of remainders of the monomials in the power basis. In fact the shift lattice is the integer kernel of this matrix by monic division, and the first $d$ columns form the identity. For a matrix $`(I_d\mid C)`$ the complementary volumes agree since $`\det(1+CC^*)=\det(1+C^*C)`$. Premultiplication by the fixed invertible matrix of the embeddings gives rows $(1,\beta,\ldots,\beta^{m-1})$ at the conjugates. Their norms are at most $`\sqrt m\max(1,|\beta|)^m`$, giving the claimed estimate by Hadamard. Send $m$ to infinity at fixed $\alpha,\rho,\omega$ to obtain (2).

## Perturbing a rational angle

Take $H\le1$ and a prime $q>n$. Let $b$ be uniform on the nonzero residues modulo $q$. Fix $`0<\eta<1/4`$. Independently of $b$ take $U,V$ uniform on $[0,1]$, independently of each other, and put

~~~math
                z=\eta\rho(1+U+V)/3,\qquad \omega=(b+z)/q .
~~~

For every $`0\le s<\rho`$,

~~~math
           \mathbb E_{b,z}F_s(\omega)\le \rho+O_\eta(H+1/q).          \tag{4}
~~~

For $q\nmid j$, condition on $z$. The $q-1$ possible points for $j\omega$ are a shifted $q$-grid with one point removed, so the hit probability is at most $\rho+O(1/q)$.

For $j=lq$ the point is $lz\bmod1$. The terms $l\le4/\eta$ have total weight $`O_\eta(H)`$ by the atom bound. If $`4/\eta<l<1/(2\eta\rho)`$ then $`\rho<lz<1/2`$, which misses the interval containing zero since this range requires $`\rho<1/8`$. For $l\ge1/(2\eta\rho)$, the distribution modulo one of $l\eta\rho U/3$ has density $1+O(1/(l\eta\rho))$ by counting the integer translates of an interval. Convolving with the identical distribution for $V$ cancels both linear errors because each has mean zero. After the shift, the density is $1+O(1/(l\eta\rho)^2)$. The sum of the excess hit probabilities times their weights is at most

~~~math
       O\left(H\sum_{l\ge1/(2\eta\rho)}
                                \frac{\rho}{(l\eta\rho)^2}\right)
                            =O_\eta(H).
~~~

This proves (4). In particular, taking also $s$ uniform in $[0,\rho)$, independently of the other variables, (2) yields

~~~math
     \boxed{\displaystyle
     \mathbb E\frac{(X_s-1)^2}{X_s}
         =\mathbb E X_s+\mathbb E(1/X_s)-2
                    \ll_\eta (H+1/q)/\rho .}                         \tag{5}
~~~

## Intervals in the finite word

Let $`\mu_b`$ place mass $\nu(j)$ at $bj\bmod q$ for $`1\le j<n`$ only. For $`0<\gamma<1/2`$, $D\ge1$ and $\theta=t/q$ we claim

~~~math
   \Pr_b\{\exists J\ni0,\ |J|=t,
                        \ \mu_b(J)\ge (1+\gamma)D\theta\}
                 \ll_\gamma \frac{H+1/q}{D\theta}.                   \tag{6}
~~~

Here $J$ ranges over cyclic intervals. The event is empty unless $(1+\gamma)D\theta\le1$. Take $\rho=(1+\gamma/4)\theta$ and $\eta=\gamma/32$. Represent any witnessing interval after division by $q$ inside $[-u,\theta-u)$ with $0\le u\le(t-1)/q$. Every point arising from the truncated sequence shifts to the right by $jz/q\le\eta\rho$ since $`j<n<q`$. For every allowed $z$, all points originally in $J$ are still included in the arc $[-s,\rho-s)$ whenever

~~~math
                  u\le s\le u+\rho-\theta-\eta\rho .
~~~

This is a fraction $\gg\gamma$ of the possible $s$. On this set $`X_s\ge(1+\gamma)D\theta/\rho\ge(1+\gamma/2)D`$. Hence $`(X_s-1)^2/X_s\gg\gamma^2D`$. Now (5) proves (6). The infinite sequence was essential in (2), and only the first $n-1$ weights have been moved in this last comparison.

## Applying the bound to ordinary binary sums

Write $h=h(n)$ for the least positive log Mahler measure of an algebraic unit through degree $n$. We prove a pointwise estimate at **any** sufficiently large bit length, with $q$ any prime above $n$. For fixed $`0<\epsilon<1/2`$ and $`\theta_0\ge C_\epsilon' h`$, with $`C_\epsilon'`$ sufficiently large, the probability that there exist $`t/q=\theta\ge\theta_0`$, a translate and a nonempty $I\subseteq P(u,t)$ with

~~~math
                E(I)\le (1-\epsilon)\frac{h}{\theta}|I|
~~~

is at most

~~~math
                          O_\epsilon(h/\theta_0).                   \tag{7}
~~~

To see this, start with one length and put $w=(1-\epsilon)h/\theta$. If any mask of this rate exists in the word, the [common weights argument (3)–(5)](the-sharp-abel-constant-for-progressions-after-arbitrary-erasures.md#a-single-sequence-of-weights-for-all-the-masks) supplies a unit of degree at most $n$ and log measure $`h\le H\le v=(1+o_{w\to0}(1))w`$. The weights are independent of the step. For every witnessing mask, some pivot forces a length-$`t`$ interval containing zero with mass at least

~~~math
         \frac{e^{2H}-1}{e^{2v}-1}
                \ge(1+\epsilon/2)\frac{H}{h}\theta
~~~

after multiplication by $b=a^{-1}\bmod q$, for $w$ small enough in terms of $\epsilon$. Indeed all positive differences used by the pivot come from the mask, and multiplication by $b$ puts the mask in an interval. Subtract the position of the pivot within it. Use (6) with $D=H/h$ and $\gamma=\epsilon/2$. Since $1/q=o(h)$ by the [degree bound (1)](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime), the result is $`O_\epsilon(h/\theta)`$, even when $H/h$ is large.

Take a geometric grid of lengths from $`\lceil q\theta_0\rceil`$ to $q$ with ratio $1+\epsilon/4$ and include $q$. Rounding up costs a factor tending to one since $qh\to\infty$. Any witness still fits in the next larger interval and obeys the rate condition with $\epsilon$ replaced by $\epsilon/2$. The geometric sum proves (7).

Under failure, $`s_j\to0`$ by the [fixed-unit argument](an-abel-bound-for-the-first-slow-progression-of-rows.md#the-two-directions-of-the-test). We have $`s_j/h(2^j)\to1`$ on a set of natural density one by the [comparison of the two minima](retaining-the-binary-count-on-progressions-of-vanishing-density.md#why-the-reference-can-use-ordinary-subset-sums). On these indices apply (7) with tolerance $\epsilon/4$ and $`\theta_0=C_\epsilon s_j`$, with $`C_\epsilon`$ large enough for failure probability at most $\epsilon/2$. With $q$ the first prime above $n$, the [interval size estimate](retaining-the-binary-count-on-progressions-of-vanishing-density.md#why-the-reference-can-use-ordinary-subset-sums) gives

~~~math
             \mathbb E_a\sup_{u,t}
                     \left|\,|P(u,t)|/n-t/q\,\right|
                          \ll\ln q/\sqrt n=o(s_j).
~~~

This proves the first two conclusions of (1), with room in the error. At a minimizing pair padding gives $`S(P(u,t))\le S_j`$, proving the last one as well. For $`D_j\to\infty`$ one can apply the result successively to every fixed tolerance and let the tolerance decrease slowly.

## A finite counting criterion and the Abel limit

Here is a sufficient target using only the finite groups. Fix $`0<\epsilon<1/2`$ and a sufficiently large constant $C$ depending only on $\epsilon$. It would suffice to show that on a set of indices of **positive upper density**, either $`C s_j>1`$ or the following property holds at some minimizing input. A fraction at least $\epsilon$ of the steps admit a translate of length $`t=\lceil C q s_j\rceil`$ whose ordinary log count is at most $`(1-\epsilon)S_j`$. Indeed (1) with tolerance $\epsilon/2$ excludes this on a density-one set under failure when $`C\ge C_{\epsilon/2}`$. The first alternative also fails eventually under that hypothesis because $`s_j\to0`$.

For a two-way test one can use the [bounded series and Tauberian converse](retaining-the-binary-count-on-progressions-of-vanishing-density.md#a-bounded-series-and-its-tauberian-converse) at a freely chosen scale. Take **any** function $D(s)$ such that $D(s)\to\infty$ and $sD(s)\to0$ as $s\downarrow0$. Put

~~~math
   r_j=\min(1,s_j D(s_j)),\qquad w_j=\min(\lambda,s_j/r_j)
~~~

with $D(s)\ge1$ and fixed $\lambda>0$. For each step let $`J_a`$ be the first length admitting a nonempty mask on a translate with $`S(I)\le w_j|I|`$, with $`J_a=\infty`$ if none exists. Define the finite coefficient and its Abel mean by

~~~math
      B_j=\max_{p,x}\frac1{q-1}\sum_{a\ne0}
                    \exp\left(-\frac{J_a}{q r_j}\right),
                \qquad A(z)=(1-z)\sum_{j\ge4}B_j z^j .
~~~

If growth fails, then for **every** fixed cap $\lambda>0$,

~~~math
 \boxed{\displaystyle
             \lim_{z\uparrow1}A(z)
               =\lim_{m\to\infty}\frac1m\sum_{4\le j\le m}B_j
               =1/\mathrm e .}                                    \tag{8}
~~~

Indeed $`w_j=s_j/r_j`$ eventually. At minimizing inputs, averaging over translates and padding shows $`J_a\le\lceil q r_j\rceil`$ for every step. At every input the all-mask estimate (1) at length $`\lfloor(1-\tau)q r_j\rfloor`$ for fixed $`0<\tau<1`$ excludes all earlier hits with probability tending to one on the density-one indices. Here $`(1-\tau)r_j/s_j\to\infty`$, so the vanishing error conclusion applies. Since $`q r_j\to\infty`$, the bounded coefficients tend to $1/\mathrm e$ on those indices by sending $\tau$ to zero. The ordinary and Abel limits follow. The converse from the Abel limit to the ordinary mean uses only bounded nonnegative coefficients, as shown in the cited proof.

Under uniform growth a sufficiently small fixed cap excludes every mask at large indices by the [covering bound](the-sharp-abel-constant-after-shuffling-and-erasing.md#reducing-the-set-of-possible-witnesses), so both limits are zero. Thus a strict upper limit below $1/\mathrm e$ for one cap and one function $D$ is equivalent to uniform growth. The freedom to take $D$ diverging arbitrarily slowly still leaves the strict inequality open.
