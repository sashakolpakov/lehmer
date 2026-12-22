# A lower bound for the doubling loss with 63 copies

## Counting the whole sumset at the selected prime

Use the [single prime experiment](a-summable-comparison-on-a-single-prime-cycle.md#two-integer-minima-and-a-doubled-word). For $n=2^j$ take a prime $p$ of bit length $10n^2$ and a multiplier $x$ of order at least $10n^2$. For $m=n,2n$ write

~~~math
 \begin{aligned}
 A_m&=\left\{\sum_{i=0}^{m-1}\epsilon_i x^i:
                         \epsilon_i\in\{0,1\}\right\}\subseteq\mathbb F_p,
      & S_m&=\ln |63A_m|,
 \\ C_m&=\min_{M\subseteq\Lambda_m}
            \big(\ln\det M+v(m-\mathrm{rank}\,M)\big),
      & v&=\tfrac12\ln 2 .
 \end{aligned}
~~~

Here $rA$ means a sum of $r$ copies of $A$. In particular $`63A_m`$ uses every digit from zero through 63. Equivalently it is $`\{\sum_{r=0}^5 2^r y_r:y_r\in A_m\}`$, so it can be formed from the ordinary support alone. The lattice $`\Lambda_m`$ consists of integer coefficient vectors in $m$ positions vanishing at $x$ modulo $p$, and $M$ ranges over its sublattices with covolume in their span, including the zero lattice with determinant one.

Choose any minimizing pair for $`C_n`$ and use it at both widths. Put

~~~math
     b_j=C_n/n,\qquad a_j=1-C_{2n}/(2C_n),\qquad
                 L_j=1-S_{2n}/(2S_n).
~~~

**Theorem.** If $`b_j\to0`$, for an absolute $\delta>0$ and all sufficiently large $j$, uniformly in the choices of ties,

~~~math
 \boxed{\displaystyle
           L_j\ge (1-O(b_j^\delta))a_j,\qquad
           \sum_j\frac{(a_j-L_j)_+}{b_j^\eta}<\infty
                                   \quad(0\le\eta<\delta).}          \tag{1}
~~~

Consequently a bounded Abel sum $`\sup_{0\lt z\lt1}\sum_j L_jz^j\lt\infty`$ suffices for a uniform positive exponential rate of ordinary binary subset sums at all sufficiently large primes and all multipliers of order at least the bit length. Indeed failure forces $`b_j\to0`$ and $`\sum_j a_j=\infty`$ by the [single prime criterion (1)](a-summable-comparison-on-a-single-prime-cycle.md#two-integer-minima-and-a-doubled-word). Both losses are nonnegative by concatenation.

The key comparison is one-sided. It bounds the loss for unrestricted supports by first constructing a large fiber for a suitable probability distribution, then translating that fiber across the full sumset. This avoids a factor $\ln(n/D)$ in the error of the lower bound even when $D$ is very small.

## A large fiber at the double length

For the moment take any eligible pair. Let $`k_m`$ be the codimension of a greatest-rank minimizer for $`C_m`$. We prove

~~~math
          2S_n-S_{2n}\ge 2C_n-C_{2n}-O(k_n+k_{2n}).                 \tag{2}
~~~

For either width, use also the optimizer at threshold $\ln8$ in place of $v$, with lattice $M'$ and codimension $`k'_m\le k_m`$. The inequality on codimensions follows by comparing the two objectives at the two minimizers. The [bounded second moment construction (5)](../2026-12-21/a-finite-count-of-distinct-sums-with-a-bound-in-every-direction.md#distinct-representatives-with-a-simultaneous-matrix-bound) gives a law on integer rows $U$ with entries in $[-32,31]$ such that

~~~math
 \mathbb E UU^{\mathsf T}\preceq 2000^2 I_m,\qquad
 \max_y\Pr\left(\sum_{i\lt m} U_i x^i=y\right)
      \le (\det M')^{-1}e^{-0.65k'_m}\le e^{-C_m}.                  \tag{3}
~~~

We regard vectors as columns in the matrix formula. The last step uses $0.65>v$ and the trial $M'$ at $v$. This part of the construction holds for arbitrary integer kernels. In particular $`S_m\ge C_m`$, since translating the digits by 32 translates all readings by one fixed residue.

Take two independent samples of (3) at $m=n$ and write $`Y_1,Y_2`$ for their readings. Their joint Shannon entropy in nats is at least $`2C_n`$. We claim

~~~math
              \mathsf H(Y_1+x^n Y_2)\le C_{2n}+O(k_{2n}).           \tag{4}
~~~

Indeed let $M$ minimize at $2n$ with codimension $`k=k_{2n}`$. It is saturated in $\mathbb Z^{2n}$. Minimality gives saturation within $`\Lambda_{2n}`$, so the remaining index divides $p$. But the index is at most $`\det M\le e^{2nv}<p`$ by the empty trial. Let $P$ denote orthogonal projection off its span. Equal projections of integer vectors imply equal readings, and $P\mathbb Z^{2n}$ has covolume $1/\det M$ by basis completion.

The covariance of the concatenated sample is at most $`2000^2 I_{2n}`$ by independence. Add independent uniform noise on the centered Voronoi cell of the projected lattice to its projection. The noise has second moment at most $k/12$ by [projecting a uniform unit cube](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#the-deterministic-side). The cells have disjoint interiors, so the differential entropy equals the discrete projection entropy minus $\ln\det M$. The Gaussian bound at covariance trace at most $(2000^2+1/12)k$ now gives (4). The case $k=0$ would give just one reading.

Put $`Y=63A_n`$ and $`Z=Y+x^nY=63A_{2n}`$. Let $R$ be the largest number of pairs $(u,w)\in Y^2$ with a common value of $u+x^n w$. Translating both sets of inputs preserves this maximum. Conditional on $`Y_1+x^nY_2`$ the pair of readings has at most $R$ possibilities. Thus (3) and (4) give

~~~math
                  \ln R\ge 2C_n-C_{2n}-O(k_{2n}).                  \tag{5}
~~~

## Translating the fiber

Choose one pair representing each $z\in Z$. Add it coordinatewise to each of the $R$ pairs in a largest fiber, whose common value is $g$. This map is injective. The reading of the resulting pair is $z+g$, determining $z$, and subtraction of its chosen representative recovers the fiber element. Hence

~~~math
                R|Z|\le |Y+Y|^2=|126A_n|^2.
~~~

The [fixed alphabet bound (8)](../2026-12-21/a-finite-count-of-distinct-sums-with-a-bound-in-every-direction.md#growth-on-adding-more-copies-at-the-same-input) gives
$`\ln(|126A_n|/|63A_n|)\le k'_n\ln(127/8)`$.
Its first inequality only uses the optimizer at $\ln8$. The prime and order assumptions at width $n$ hold here as well. This proves (2) by (5).

## The relative error at a minimum

Now suppose $`b_j\to0`$, and set $`t=b_j`$, $\ell=\ln(1/t)$. By the [three-width comparison (5)–(7)](a-summable-comparison-on-a-single-prime-cycle.md#the-same-polynomial-at-three-widths) there is a native minimizing lattice at $n$ whose rows vanish at $x$ and whose codimension is at most an integer $D$ satisfying

~~~math
           D\ell\ll t^\delta nt a_j,\qquad
                      a_j\le 1-b_{j+1}/b_j                         \tag{6}
~~~

for some absolute $`0<\delta<1`$. Its cost is $`C_n`$, so $`k_n\le D`$. It has positive rank for small $t$. By [nesting under both shifts](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), the modular codimensions decrease weakly from $n$ to $2n$, giving $`k_{2n}\le k_n`$.

In particular (2) gives the more precise comparison

~~~math
      \frac{2S_n-S_{2n}}{2nt}\ge a_j-O(t^\delta a_j/\ell).          \tag{7}
~~~

For the normalization in (1) the [projected cube bound (9)](a-power-comparison-of-ordinary-and-collision-counts.md#comparing-the-two-counts-at-the-original-reading) gives

~~~math
      nt\le S_n\le nt+k_n\ln64+\tfrac12\ln\binom{n}{k_n}
                             \le nt+O(t^\delta nt).
~~~

Indeed the minimizing lattice at $n$ is saturated as at $2n$. The enlarged cube in the packing proof has side 64 for this alphabet. For the last bound use $`k_n\ll t^\delta nt/\ell`$ and monotonicity of $u\ln(en/u)$ up to $n$. Dividing (7) by $`S_n/(nt)`$ proves the first part of (1). The summands in the second part are bounded by a constant times $`b_j^{\delta-\eta-1}(b_j-b_{j+1})`$ by (6). Integrate $s^{\delta-\eta-1}$ over the disjoint intervals $`[b_{j+1},b_j]`$ to finish.

This proves summability of the shortfall of $`L_j`$ below $`a_j`$. It leaves the excess in the opposite direction uncontrolled by (1), and does not establish boundedness of the Abel sum.
