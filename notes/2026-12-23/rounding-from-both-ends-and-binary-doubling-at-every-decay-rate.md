# Rounding from both ends and binary doubling at every decay rate

## The estimate

Let $\theta$ be a nontorsion algebraic unit with minimal polynomial $P$ of degree $d$, write $H=\ln M(P)$, and let

~~~math
        A_N=\sum_{i=0}^{N-1}\{0,\theta^i\}.
~~~

Use $`jA_N`$ for the sum of $j$ copies. Assume $H\to0$, hence $d\to\infty$. Put

~~~math
 L=\ln d,\quad \ell=\ln L,\quad \sigma=\max(1,\sqrt{HL\ell}),
 \qquad C\max(\ell,\sigma)\le T\le L,\qquad N\ge d e^{2T}
~~~

for a sufficiently large absolute $C$.

**Theorem.** Uniformly for all positive integers $j,t$,

~~~math
 \boxed{\displaystyle
  \ln\frac{|tj A_N|}{|j A_N|}
       =d\ln t+
       O\left(d\left[H^{1/3}+
          \frac{\sigma}{T}\ln\frac{\mathrm e t T}{\sigma}\right]\right).}
                                                                        \tag{1}
~~~

There is no condition on $HT$. For example, at every width $N\ge d\exp(2(\ln d)^{3/4})$, **ordinary binary doubling** has log cost $(\ln 2+o(1))d$ at every rate $H\to0$. More generally $\sigma=o(T)$ gives relative error $o(1)$ simultaneously for $t\ge2$, with no upper bound on $j$ or $t$. The formula transfers to any reduction modulo a prime $p$ whenever $`NH+d\ln(tjN)<\ln p`$, by taking the norm of each nonzero difference.

The [earlier estimate (1)](a-longer-starting-width-for-doubling-at-small-measure.md#the-bound) needed $HT\to0$ to bound an accumulated error on the last block. Here we can choose an interior block with small cost in volume. Rounding the surrounding positions towards this block keeps the total correction inside a small cube. The [oblique cube bound](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#a-covering-estimate) then finishes the block exactly. The [application to weighted sumsets](weighted-sums-of-arbitrarily-many-copies-from-two-ordinary-counts.md#two-counts-at-the-original-prime-width) uses this construction inside the prime cycle.

## An interval that can absorb both rounding errors

Use the [stable multiple (2)–(3)](a-longer-starting-width-for-doubling-at-small-measure.md#a-stable-recurrence-for-arbitrary-rates-tending-to-zero). This part of that proof requires only the assumptions above. There is a monic $Q$ divisible by $P$ with unit constant term, of degree $D=d+a$, such that

~~~math
    a\ll d\sigma/T,\qquad de^T\le m\le 3de^T,\qquad\lambda=2H .
~~~

If $`\Lambda_i`$ is the lattice of integral multiples of $Q$ fitting in $i$ positions, then every rank-$`h`$ sublattice of $`\Lambda_m^\vee`$ has determinant at least $e^{-\lambda h}$ and

~~~math
            \det\Lambda_{i+1}/\det\Lambda_i\le e^\lambda\quad(i\ge m).
~~~

The ratio bound persists by shifting the last orthogonalization trial. Write $`v_i`$ for the column of $X^i$ in the power basis modulo $Q$, starting at zero. For an interval $S$ put $`V_S=(v_i)_{i\in S}`$ and $`G_S=V_S V_S^{\mathsf T}`$. Use $V$ for all $N$ columns and set

~~~math
 B=V\{0,1\}^N,\quad \mu=V\mathbf1/2,\quad Z=V[-1/2,1/2]^N .
~~~

For an interval $S$ of length at least $m$ and an immediate neighbor $i$, the complementary Gram identity and determinant lemma give

~~~math
              v_i^{\mathsf T}G_S^{-1}v_i\le e^{2\lambda}-1=\xi .      \tag{2}
~~~

This is valid at either end since shifting the powers acts unimodularly. In particular $\xi=O(H)$.

Choose an arbitrary interval $I$ of length $b=\lceil\sqrt{mN}\rceil$. Put $\alpha=1-4.5\xi^{1/3}$ and $\tau=1/100$. We claim that every integral point of

~~~math
    \mathcal C_j(I)= j\mu+
       \sum_{i\notin I}[-j\alpha/2,j\alpha/2]v_i+
       \sum_{i\in I}[-j\tau,j\tau]v_i                                  \tag{3}
~~~

belongs to $jB$. All conclusions here and below apply once $H$ is sufficiently small and $d$ sufficiently large.

For the rounding we use the [one-step estimate with a variable offset](../2026-12-20/the-degree-cost-of-an-ordinary-binary-overlap.md#a-larger-part-of-the-convex-hull). Recall that a symmetric open convex body $K$ admits a positive matrix $M$ if there is a unit $L^2$ amplitude in $`H^1_0(K)`$ whose matrix of derivative inner products is at most $M^{-1}$. With

~~~math
 \delta=1.5\xi^{1/3},\qquad B_0=3\delta-2\delta^2/3 ,
~~~

the estimate says that if $`v^{\mathsf T}M^{-1}v\le1.01\xi/B_0`$, there is a nonempty symmetric open convex $K'$ admitting $`M+B_0vv^{\mathsf T}`$ with

~~~math
                    K'+[-\alpha,\alpha]v
                             \subseteq(K-v)\cup(K+v).
~~~

Start with $`K=V_I(-\tau,\tau)^b`$. It admits $`(2\tau/\pi)^2 G_I`$. Indeed project the product of the squared normalized cosines with argument $\pi t/(2\tau)$ on $(-\tau,\tau)$ and take the square root. Its directional derivative in direction $u$ has squared norm bounded by that of the original product amplitude in the lifted direction $`V_I^{\mathsf T}G_I^{-1}u`$. To see this, identify translated fibers by that lift, use the reverse triangle inequality for their $L^2$ norms and pass from differences to derivatives. The bound is $`(\pi/(2\tau))^2 u^{\mathsf T}G_I^{-1}u`$. The zero extension belongs to $H^1$ and inward dilation followed by smoothing gives the required zero boundary condition.

As $`B_0\to0`$, the initial matrix dominates $`(B_0/4)G_I`$. Grow the interval to all positions in any order adjoining neighbors. For each new site $i$, perform $j$ steps using $`v=v_i/2`$. Before the first step the available matrix dominates $`(B_0/4)G_S`$ for the preceding interval $S$, since every processed site contributed at least $`B_0v_i v_i^{\mathsf T}/4`$. Thus (2) bounds the inverse quadratic form by $`\xi/B_0`$. Later repetitions at that site only increase the matrix.

For a real preimage in (3) split the centered coefficient at each exterior site into $j$ equal offsets in $[-\alpha/2,\alpha/2]$. Starting at zero in the last symmetric body and using the inclusions backwards rounds these offsets to $\pm1/2$, leaving a total correction in $`V_I(-\tau,\tau)^b`$. Restoring the centers gives digits from zero to $j$ outside $I$. The remaining target on $I$ is integral, with a real preimage within $(j+1)\tau$ of the constant $j/2$. It has an integral preimage by the power basis. The [covering bound (3)](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#a-covering-estimate) applies to $`\Lambda_b`$ since $m/b\to0$ and $\lambda\to0$. Adjust the integral preimage by a relation so that each coordinate differs from $j/2$ by at most

~~~math
                1.47+(j+1)\tau < 1+j/2\qquad(j\ge1).
~~~

All coordinates are integers in $[0,j]$. This proves (3), including the case $j=1$.

## Choosing the interval by volume

The output lattice $\mathbb Z^D$ has a measurable fundamental cell contained in $V[-\omega,\omega]^N$, where $\omega=\pi\sqrt{2\lambda}$. This is the [projected cell estimate (7)](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits), keeping the parameter in that proof. In particular $\omega=o(\tau)$. A cell can be taken by translating points of the half-open unit cube by the first feasible integral shift.

We give a useful strengthened form. For $0\le u\le\tau/2$ let $`\mathcal C_j(I;u)`$ denote (3) with each half-length diminished by $u$. For $0\le u\le\tau/4$ subtract the cell from each point of $`\mathcal C_j(I;u+\omega)`$ to round it into $`\mathcal C_j(I;u)`$. Therefore the number of integer points in the latter is at least the volume of the former.

In the formula for $`|Z|=\mathop{\mathrm{vol}}(Z)`$ weight each set of $D$ columns by the absolute determinant divided by $`|Z|`$. This is a probability law. For a uniformly chosen consecutive interval of length $b$ the expected number of chosen columns in it is at most $2Db/N$ by counting starts. Fix $I$ for which the expectation over the minors alone is at most that. For a minor using $l$ sites there, its relative contribution to $`|\mathcal C_j(I;u+\omega)|/(j^D|Z|)`$ is multiplied by

~~~math
      \left(\alpha-\frac{2(u+\omega)}j\right)^{D-l}
        \left(2\tau-\frac{2(u+\omega)}j\right)^l .
~~~

The second base is at least $\tau$ eventually. Jensen's inequality for the logarithm gives, with this same $I$ for every $j,u$,

~~~math
 \begin{aligned}
  \ln|\mathcal C_j(I;u)\cap\mathbb Z^D|
     &\ge D\ln j+\ln|Z|-O\big(D(H^{1/3}+u+e^{-T/2})\big),
  \\ \ln|jB|&\le D\ln j+\ln|Z|+O(D\sqrt H).
 \end{aligned}                                                        \tag{4}
~~~

For the second line attach the cell to every reading in $jB$, obtaining a subset of $j\mu+(j+2\omega)Z$. The argument uses no upper cutoff on the width.

## Removing the extra directions

Let $`\pi_P`$ be reduction from power coordinates modulo $Q$ to those modulo $P$, and put $`C_1=2Z\cap\ker\pi_P`$, $`r_j=|j C_1\cap\mathbb Z^D|`$. The [kernel comparison (7)](the-doubling-cost-at-all-later-widths-and-alphabets.md#the-kernel-at-the-current-scale) gives

~~~math
 \begin{aligned}
        r_j\le r_{tj}&\le(1+4t)^a r_j,
        \\ |jB|\le r_j|jA_N|&\le
         j^D |Z|\exp\big(O(D\sqrt H+a\ln(\mathrm eD/a))\big).
 \end{aligned}                                                        \tag{5}
~~~

The term involving $a$ is zero at $a=0$. Indeed each fiber has at most $`r_j`$ points by subtraction. For the upper estimate add the $`r_j`$ kernel points to one lift per projected value, all sums being distinct. For $a>0$ cover $`jC_1`$ by at most $(1+4D/a)^a$ translates of $(a/D)jZ$ by packing in the kernel. Attaching our cell costs at most a further volume factor $(1+a/D+2\omega/j)^D$ relative to $`j^D|Z|`$ per translate. The same packing gives the first line.

Subtract the bounds at $j$ and $tj$ using (3)–(5). The main term $D\ln t$ differs from $d\ln t$ by $a\ln t$. The total error is bounded by an absolute constant times

~~~math
     D(H^{1/3}+e^{-T/2})+a\ln(\mathrm e tD/a).
~~~

Using $a\ll d\sigma/T$ and $D=O(d)$ proves (1).
