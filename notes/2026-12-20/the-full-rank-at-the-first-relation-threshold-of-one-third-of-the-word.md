# The full rank at the first relation threshold of one third of the word

Use an $n$-bit prime $p$ and $x$ of order at least $n$. Write $\Lambda_m$ for the integer relation lattice on $1,x,\ldots,x^{m-1}$ at the prime. Put

~~~math
      b=\lfloor n/3\rfloor,\qquad
      T=\min_{0\ne M\subseteq\Lambda_b}
                          \frac{\ln\det M}{\mathop{\mathrm{rank}}M}.
~~~

The determinants are covolumes in the real span. For each $m$ let $M_m$ have greatest rank among minimizers of

~~~math
               B_m(T)=\min_{M\subseteq\Lambda_m}
                            ((m-\mathop{\mathrm{rank}}M)T+\ln\det M).
~~~

This fixes a single threshold where a nonzero relation lattice first ties the zero lattice at the shorter width. At the original width set $`r=n-\mathop{\mathrm{rank}}M_n`$.

## A bound at the original width

On the $n$ positions let $D_h$ be the fraction of ordered pairs of disjoint $h$-sets with equal sums. On any sequence with $1\le h=o(n)$ and $D_h\ge4^{-h}$, write $k=2h$, $s=k/n$, $L=\ln(n/k)$. Then $r\to\infty$, $r=O(k)$ and

~~~math
              \boxed{\displaystyle
                    1-\frac{D_{h+1}}{D_h}\gg r/k.}                     \tag{1}
~~~

For the **first** such $h$, and independent uniform binary words $A,B$ with sums $Z_A,Z_B$,

~~~math
            \boxed{\displaystyle
                -\ln\Pr(Z_A=Z_B)\ge
                    h\ln4+(\tfrac12-o(1))\,r L .}                     \tag{2}
~~~

The left side is at most the log number of ordinary subset sums by Cauchy–Schwarz.

This rank dominates the rank in the [earlier drop estimate](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#choosing-the-dimension-before-counting). That one uses a threshold at least $4L$ and a width at least $n$. Here $T\ll sL\to0$, and we keep the entire rank at $n$ even if the codimension drops immediately at $n+1$. In particular failure of uniform growth would require a sequence of sparse first crossings with $r=o(k/L)$ even at this earlier threshold, by the [first-crossing asymptotic](the-first-size-at-which-disjoint-equal-sums-beat-four-to-the-minus-size.md#locating-the-first-crossing).

## Short blocks generate the quotient

Let $S$ be the log binary support size at $n$ and $u=\ln\sqrt2$. We have $k\to\infty$ and $S=O(kL)$ by the [crossing bound](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#choosing-the-dimension-before-counting). The [profile comparison and first threshold (1), (10)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) give

~~~math
                  b\min(T,u)\le B_b(u)\le B_n(u)\le48S .
~~~

In particular $T=O(sL)$. Every minimizer at $T$ through width $n$ is saturated in the integer lattice, since the objective is at most $nT<\ln p$.

We recall the [early polynomial argument](../2026-12-19/one-early-relation-and-the-entire-determinant-increase-at-all-later-widths.md#how-early-a-polynomial-suffices). At width $b$ the largest-rank minimizer is nonzero and uses both endpoints by shift invariance and maximality. Its translates into width $2b$ are in $M_{2b}$ and together use every coordinate. At each used site the squared norm of the coordinate vector projected off the span of $M_{2b}$ is at most $1-e^{-2T}$. Indeed the rank-one orthogonal quotient by the kernel of that coordinate has length at most $e^T$ by minimality and carries a nonzero integer coordinate. Thus the projection onto the span has length at least $e^{-T}$. Summing gives codimension at most $4bT=o(b)$.

From here on codimension is nonincreasing and positive. At a consecutive tie before $n$ we get the lattice of all fitting multiples of a primitive integer polynomial $Q$ of degree $D$ by the [equal-codimension argument and block bound (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md). At the width $m$ of the tie,

~~~math
                D\le4bT,\qquad
                \tfrac12 D\ln\lfloor m/D\rfloor\le mT,
                  \qquad D\ll n T/\ln(1/T)\ll k.                       \tag{3}
~~~

The log measure of $Q$ is at most $T$ by Jensen on each orthogonalized shift, so its two nonzero end coefficients are units. All fitting shifts of $Q$ belong to $M_n$ by nesting. In particular in the free quotient $\mathbb Z^n/M_n$ **any $D$ consecutive coordinate images generate the entire group** by propagating the relation forward and backward. Consequently each such block contains a binary basis of size $r\le D$. Also $r\to\infty$ by comparison to the earlier drop rank, using the [monotonicity in threshold and width](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans).

## Counting preimages using one basis per block

Use $q_j=2^{-j}\binom j{j/2}D_{j/2}$ at even $j$, and define $q_j^M$ by using the sum in $\mathbb Z^n/M_n$ with balance still imposed. Every sublattice of the projection of $\Lambda_n$ off $M_n$ has covolume at least one by minimality. By the [conditional covariance and entropy transfer (3)](a-strict-drop-from-every-stable-projection-at-the-original-width.md#transferring-a-probability-by-conditional-entropy), at any $j\to\infty$, $j=o(n)$ with $q_j\ge e^{-2j}$,

~~~math
        q_j^M\le q_j\le
               \exp\big(O(r(j/n)\ln(n/j))\big)(q_j^M+2e^{-9j}).         \tag{4}
~~~

This step uses only the projected entropy, so there is no minimum rank after deletions in (4).

Apply the [two-character argument (4)–(5)](a-strict-drop-from-every-stable-projection-at-the-original-width.md#counting-the-possible-halves). We refine the count when $D$ is much larger than $r$. Partition into disjoint $D$-blocks, ignoring the last incomplete one, and fix a binary basis inside each. As in that argument, the signs of any kernel element contributing to a fiber where both input deficits are at most $\epsilon$ agree with a constant sign outside at most $\epsilon n$ positions, relative to a fixed contributing preimage. Thus at least half the blocks have at most $8\epsilon D$ errors. Each of their bases determines the two-torsion character given the balance bit. Averaging over blocks and allowing both orientations bounds the number of such preimages by

~~~math
                  8\exp\big(r\mathcal H(8\epsilon D/r)\big)
                   \qquad(8\epsilon D/r\le1/2),
~~~

where $\mathcal H$ is binary entropy in nats. The kernel size is $2^{r+1}$. The resulting comparison is

~~~math
 \frac{q_{2j}^M}{q_j^M}
       \le\exp\left(-\frac r2(\ln2-\mathcal H(8\epsilon D/r))
                    +O(1+j\epsilon(\epsilon+j/n))\right)
                     +e^{-j\epsilon/2}+O(e^{-7j})                    \tag{5}
~~~

for $q_j^M\ge e^{-j}$ and $0<\epsilon\le r/(16D)$. The absolute constants follow from the elementary symmetric estimates used in the cited comparison.

At $j=k$ we have $q_k\ge\exp(-k\ln2-o(k))$ and hence $q_k^M\ge e^{-k}$ by (4). Take $\epsilon=c r/k$ with $c>0$ sufficiently small in terms of the absolute constant in $D\ll k$. Then the entropy argument $8\epsilon D/r$ is small and $k\epsilon(\epsilon+k/n)\ll c^2r+o(r)$. Consequently $q_{2k}^M/q_k^M\le e^{-c' r}$ for an absolute $c'>0$. By (4) we have $q_{2k}/q_k\le e^{-c'' r}$ after decreasing the constant, also when $q_{2k}<e^{-4k}$ since $r=O(k)$. The [one-step argument](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#passing-the-saving-to-one-step) gives (1). Indeed if the single-step deficit were $o(r/k)$, its restricted mean phase deficit would be $o(r/k)$ as $1/k=o(r/k)$. Jensen on the region of vanishing phase deficit would give $q_{2k}/q_k\ge\exp(-o(r))$.

Finally suppose $h$ is the first crossing. Use the [same sequence of doublings](the-extra-binary-collision-entropy-after-the-first-disjoint-crossing.md#the-drop-at-all-intervening-distances) from the least even $j_0\ge k L^2$ to $j_J=2^Jj_0\in(n/(2L),n/L]$ with $J=\lfloor\log_2(n/(Lj_0))\rfloor$. Throughout, $q_j\ge\exp(-O(kL))$ by the fixed-distance lower bound there, so $q_j^M\ge e^{-j}$ by (4). Take $\epsilon=4r/j$. Now $\epsilon D/r=4D/j=o(1)$ and $j\epsilon(\epsilon+j/n)=o(r)$ uniformly. Equations (4)–(5) give

~~~math
                      q_{2j}/q_j\le\exp(-(\tfrac12\ln2-o(1))r).
~~~

There are $(1+o(1))L/\ln2$ doublings. The initial upper bound $q_{j_0}\ll k^{-1/2}4^{-h}$ and final lower bound $q_{j_J}\gg n^{-1/2}\Pr(Z_A=Z_B)$ from the same proof yield (2). The normalization cost $L/2$ is $o(rL)$ since $r\to\infty$.
