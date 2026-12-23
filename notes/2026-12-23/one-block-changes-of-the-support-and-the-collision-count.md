# One-block changes of the support and the collision count

## The gains before saturation

Use the primes, multipliers and parameters of the [Abel estimates](abel-means-and-one-step-gains-of-periodic-subset-sums.md#a-transition-at-the-size-of-the-prime-cycle). These arise under failure of uniform exponential growth. Thus

~~~math
       A_l=\sum_{i=0}^{l-1}\{0,x^i\},\quad S_l=\ln|A_l|,
       \quad \eta=S_N/N,\quad
       \eta^\beta m\le l\le m,\qquad l\le h\le Cm,
       \qquad R=\min(S_l,h\eta),\quad T=\frac{\ln p}{R}.
~~~

For independent copies $`Y_j`$ of the fair binary sum on $l$ positions, or of a uniform element of $`A_l`$, write

~~~math
        Z_k=\sum_{j=0}^{k-1} x^{jh}Y_j,\qquad
        F_k=\ln|\mathrm{supp}\,Z_k|,\qquad
        D_k=-\ln\Pr(Z_k=Z_k')
~~~

with an independent copy $`Z_k'`$. Start both counts at zero and put $`\Delta B_k=B_k-B_{k-1}`$.

**Theorem.** Retain a further fraction $1-o(1)$ of the primes in the Abel estimates. For $B=F,D$, simultaneously in the indicated parameters and both laws,

~~~math
 \boxed{\displaystyle
     \frac{\Delta B_k}{R}=1+o(1)
        \qquad(\eta^{-2\beta}+2\le k\le aT)}
                                                                         \tag{1}
~~~

for every fixed $`0<a<1`$. The upper estimate holds at all $`k\ge\eta^{-2\beta}+2`$. In particular (1) gives the pointwise limit at $\lceil aT\rceil$ for any fixed $`0<a<1`$ by increasing $a$ slightly. Here $`T\gg_C\ln m/\eta`$. The [Shannon result (3)](abel-means-and-one-step-gains-of-periodic-subset-sums.md#the-abel-and-tauberian-directions) also gives a pointwise limit above the transition. The argument here does not give that latter conclusion for support or collision counts.

## A bound on a single letter with any number of later blocks

First work at the selected algebraic unit $\alpha$ in place of $x$, putting tildes on sets and counts in this ring. Use

~~~math
       H=\ln M(\alpha),\quad d=[\mathbb Q(\alpha):\mathbb Q],
       \quad E=mH,\quad b=2\beta,\quad K=\lfloor H^{-b}\rfloor.
~~~

By the [short-block estimates (3)–(4) and interpolation at their internal endpoint](periodic-subset-sums-of-short-blocks-at-every-spacing.md#parameters-and-short-lengths) and the [bound (4) for the rate](abel-means-and-one-step-gains-of-periodic-subset-sums.md#retaining-the-short-block-estimate-indefinitely-before-reduction),

~~~math
 \begin{gathered}
       R\gg H^{b/2}E,\quad d\ll H^{200b}E,\quad
       \widetilde F_K\ge KR-O_C(H^{7b}E),
       \\ \ln|r\widetilde A_l|=S_l+O(H^{130b}E)
                 \qquad(1\le r\le 10K+10),\qquad
       \widetilde D_1=S_l+O(H^{150b}E).
 \end{gathered}                                                       \tag{2}
~~~

Indeed $`\eta/H=1+O(H^{200b})`$, so replacing $H$ by $\eta$ in the interpolation rate costs $`O_C(KH^{200b}E)`$. Single-block laws and counts are preserved in the chosen reductions.

For $j\ge0$ let $`X_j`$ be the support of $`\widetilde Z_j`$. Given any $z$, take

~~~math
           W=\{y\in\widetilde A_l:z-y\in\alpha^h X_j\}.
~~~

We claim the following bound **independently of $j$** for each nonempty $W$,

~~~math
               \ln |W|\le S_l-R+O_C(E/K).                            \tag{3}
~~~

In particular the error is $o(R)$. The key inclusion is $`W-W\subseteq\alpha^h(X_j-X_j)`$.

Write $`U=\widetilde A_l-\widetilde A_l`$. For $`0\le i<K`$ choose $`Q_i\subseteq(i+1)U`$ maximal with the translates $q+W$, $`q\in Q_i`$, pairwise disjoint. Since $U$ is a translate of $`2\widetilde A_l`$,

~~~math
       (i+1)U\subseteq Q_i+W-W,\qquad
       \ln |Q_i|\le S_l-\ln |W|+O(H^{130b}E)                         \tag{4}
~~~

by (2). Express any point of $`X_K`$ one block at a time. At position $i$ the current digit belongs to $(i+1)U$. Replace it by some $`q_i\in Q_i`$ and put its difference into the next $j$ positions, one element of $U$ in each, using the key inclusion. Begin with zero digits beyond the original $K$ positions. The bound on the current digit follows by induction since each earlier replacement contributes at most one member of $U$ to it.

At the end we have a representation as a sum of the $K$ chosen digits with weights $`\alpha^{ih}`$ and a remainder $y$. Put $w=Kh$. We have both inclusions

~~~math
         y\in (K+1)(\widetilde A_w-\widetilde A_w),\qquad
         y\in\alpha^w K(X_j-X_j).
~~~

The first follows by subtracting the chosen digits from the original sum, since their blocks are disjoint. The second uses the remaining positions at indices from $K$ through $K+j-1$.

## Counting the remainders

We show that the remainders above take at most $`\exp(O_C(E))`$ values. On the real factor space of the roots strictly inside the unit circle let $`T_0`$ be multiplication by the variable, $e$ the class of one, and $\pi$ the projection of readings onto this factor. Its dimension $`d_0`$ is at most $d$ and $`|\det T_0|=e^{-H}`$. Put

~~~math
             \mathcal Z=\sum_{i\ge0}[-1,1]T_0^i e.
~~~

This is a compact symmetric convex body with positive volume by cyclicity. The [self-affine inclusion used in the earlier count inequality](the-exact-scale-of-the-excess-for-every-integral-recurrence.md#earlier-distinct-remainders-persist) shows that $\mathcal Z/32$ lies in the infinite sign set. The second inclusion for $y$ above gives $`\pi y\in K T_0^w\mathcal Z`$ because the blocks are disjoint.

In the set of sign readings of length $w$ choose a maximal subset $Q$ whose distinct points have projected differences outside $`2K T_0^w\mathcal Z`$. Decomposing an infinite sign expansion into its first $w$ positions and its tail gives

~~~math
        \mathcal Z/32\subseteq \pi Q+(2K+1)T_0^w\mathcal Z,
        \qquad
        \ln|Q|\ge wH-d_0\ln(32(2K+1))
~~~

by maximality and volume. Translates of the set of possible remainders by the elements of $Q$ are disjoint, and by the first inclusion for $y$ their union lies in a translate of $`(2K+4)\widetilde A_w`$.

Here $`\ln|(2K+4)\widetilde A_w|\le wH+O_C(E)`$. Indeed $w\le CKm$ and the [upper bound at the end of the short-block proof](periodic-subset-sums-of-short-blocks-at-every-spacing.md#interpolation-and-the-original-spacing) applies with alphabet $2K+4$ in the projection estimate. Replacing $K$ by $2K+4$ there costs at most $O(\deg G)$ for the fitted polynomial $G$ at $m$. At widths below $m$ simply use (2) at $m$. Since $d\ln(2K+1)=o(E)$, division by $`|Q|`$ proves the remainder bound.

It follows from (4) that

~~~math
        \widetilde F_K\le K(S_l-\ln|W|)+O_C(E).
~~~

Compare with (2) to prove (3). For a fixed output of the first digit plus the shifted later sum, each possible first digit determines the later reading. Thus (3) bounds the fiber size on $`\widetilde A_l\times X_j`$. Counting and Cauchy–Schwarz on each fiber respectively give

~~~math
          \Delta\widetilde F_{j+1},\ \Delta\widetilde D_{j+1}
                    \ \ge\ R-O_C(E/K) \qquad (j\ge0).                \tag{5}
~~~

For the collision count use independence and the last estimate of (2).

## Upper estimates from a short suffix

Work in the ring or in any of the selected prime fields, omitting tildes. The block estimates (2) and the [short-block upper estimate](periodic-subset-sums-of-short-blocks-at-every-spacing.md#interpolation-and-the-original-spacing) give

~~~math
                      F_K\le KR+O_C(E).
~~~

Indeed $`F_K\le KS_l`$ and the contiguous word of width $Kh$ gives the other bound. For some $`0\le j<K`$ we therefore have $`\Delta F_{j+1}\le R+O_C(E/K)`$.

Two elementary bounds at this $j$ are useful. First,

~~~math
                     D_j\ge F_j-O(K H^{130b}E).                       \tag{6}
~~~

The largest fiber of the reading on $`A_l^j`$ is bounded by $`|2A_l|^j/\exp F_j`$ by adding one representative of each output to that fiber. Cauchy–Schwarz then proves (6) using (2).

Second, let $B$ be the support on $j$ consecutive blocks and $`C_1`$ the support of the next block with its shift. Then

~~~math
               \ln|2B-2B+C_1-C_1|\le F_{j+1}+O(KH^{130b}E).            \tag{7}
~~~

For the reading map $f$ on $j+1$ positions of the block sequence, put $`U_0=A_l^{j+1}`$ and $`V_0=(2A_l-2A_l)^{j+1}`$. The set on the left is contained in $`f(V_0)`$. Use $`|f(V_0)|\,|U_0|\le |f(U_0)|\,|V_0-U_0|`$ and (2), since $`V_0-U_0`$ is a translate of $`(5A_l)^{j+1}`$. To see the inequality, choose one $v$ per value of $`f(V_0)`$ and map $(v,u)$ to $(f(u),v-u)$.

Now split a word of $k+1$ blocks, $k\ge K$, into the first $k-j$, the next $j$ and the last block. Write $`A,B,C_1`$ for their supports including shifts. We have

~~~math
        |A+B+C_1|\,|B|\le |A+B|\,|B+C_1-B|.
~~~

Indeed for one chosen representation $a+b+c$ per total and each $b'\in B$, use the pair $(a+b',b+c-b')$. The set $`B+C_1-B`$ has size at most the one in (7), by inclusion up to translation. This proves $`\Delta F_{k+1}\le\Delta F_{j+1}+O(KH^{130b}E)`$.

For the collision count, let $`U_A,U_B,U_C`$ be the differences of two independent draws on the corresponding three parts. These differences are independent, and each difference distribution peaks at zero by Cauchy–Schwarz. Hence

~~~math
 \begin{aligned}
       e^{-D_k}
          &=\Pr(U_A+U_B=0)
              \le e^{-D_j}\Pr(U_A\in B-B)
       \\ &\le e^{-D_j}\Pr(U_A+U_B+U_C\in 2B-2B+C_1-C_1)
              \le e^{-D_j}|2B-2B+C_1-C_1|e^{-D_{k+1}} .
 \end{aligned}
~~~

Equations (6) and (7) prove the same upper estimate for $`\Delta D_{k+1}`$. Thus both gains are at most $`R+O_C(E/K)`$ whenever $k\ge K$, also for arbitrarily late blocks after reduction. As $`\eta/H=1+O(H^{200b})`$, the lower endpoint in (1) suffices.

## Passing the lower estimates to the prime cycle

Apply the [prime averaging estimate (9)](abel-means-and-one-step-gains-of-periodic-subset-sums.md#one-set-of-primes-through-the-transition) to one additional law at each $l,h,k$ with $1\le k\le m$. Use the uniform law on the **distinct total readings** in $`X_k`$ before reduction. Every difference of two such readings still has the same norm bound. Thus on removing a further fraction $o(1)$, simultaneously for these triples and $B=F,D$,

~~~math
             e^{-\widetilde B_k}\le e^{-B_k}
                  \le e^{-\widetilde B_k}+m^8/|\mathcal P|,
~~~

where $\mathcal P$ is the original family of primes. For $D$ use the collision comparison before taking logarithms in that proof. For $F$ use the fact that the collision probability after reducing the additional law is at least the reciprocal support size.

For every fixed $`0<a<1`$ and $k\le aT$ we have $k\le m$ eventually and $`\widetilde B_k\le\widetilde F_k\le(a+o(1))\ln p`$ by the [upper estimate before reduction](abel-means-and-one-step-gains-of-periodic-subset-sums.md#one-set-of-primes-through-the-transition). Since $`\ln|\mathcal P|=\ln p-o(\ln p)`$, the errors in the individual log counts on this range are $`\exp(-\Omega_a(\ln p))`$. This transfers (5) and proves (1).
