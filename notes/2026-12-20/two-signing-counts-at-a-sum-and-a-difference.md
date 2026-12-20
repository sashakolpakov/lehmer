# Two signing counts at a sum and a difference

The same unsigned list can be signed to reach two different targets. We compare the distributions on lists obtained by squaring the two signing counts. There is a general lower bound for their total variation distance in terms of their affinity. Failure of uniform growth forces equality asymptotically at an interior value of the affinity. The proof identifies where the two distributions must agree.

## The finite comparison

At an odd $n$-bit prime use $x$ of order at least $n$, the first disjoint factorial crossing $q$, $a=2q/n$, and the [equal mean weights (1)](equal-mean-returns-and-two-local-visit-counts.md#a-finite-experiment-with-equal-marginals) with fixed $0<\theta<1$. Write $g_i=(x^i,1)$ in the product of the prime field and the integers. For a list $w$ of positions let $T_w(v)$ count assignments of signs with total $\sum_s\sigma_s g_{w_s}=v$. Repetitions have separate signs.

Fix distinct $i,j$. Use **all ordered lists of length at most $n$**, with

~~~math
       d_w=\frac1{|w|!}\prod_{s=1}^{|w|}\frac{t_{w_s}}2,
       \qquad A_w=T_w(g_i+g_j),\qquad B_w=T_w(g_i-g_j).
~~~

Thus $A_w$ requires a sign total of two and $B_w$ a sign total of zero. Define probability vectors

~~~math
     P_w=\frac{d_w A_w^2}{\sum d_w A_w^2},\quad
     Q_w=\frac{d_w B_w^2}{\sum d_w B_w^2},\quad
     \rho=\sum_w\sqrt{P_w Q_w},\quad
     V=\frac12\sum_w|P_w-Q_w| .
~~~

All sums run over the same lists. The list $(i,j)$ gives positive denominators and overlap. We have the exact nonnegative difference

~~~math
         V+\rho-1=\sum_w\big(\sqrt{P_wQ_w}-\min(P_w,Q_w)\big)\ge0.    \tag{1}
~~~

**Theorem.** If uniform exponential growth fails, there are inputs with $q\to\infty$, $a\to0$ and deterministic sets of positive offsets $D\subseteq[1,\lfloor n^{2/3}\rfloor]$, $a|D|\to\infty$, for which, with $j=i+h$,

~~~math
        \boxed{\displaystyle
        \sup_{h\in D}\frac1{n-h}\sum_{0\le i\lt n-h}
               (|\rho-\theta|+|V-(1-\theta)|)\longrightarrow0 .}      \tag{2}
~~~

There is a direct version just in terms of the counts. Define

~~~math
     J_{ij}=\frac{\displaystyle\sum_{w:A_wB_w>0}
                      d_w A_w B_w\left(\frac{A_w-B_w}{A_w+B_w}\right)^2}
                  {\displaystyle\sum_w d_w A_w B_w}.
~~~

In the same range,

~~~math
        \boxed{\displaystyle
          \sup_{h\in D}\frac1{n-h}\sum_{0\le i\lt n-h} J_{i,i+h}
                              \longrightarrow0 .}                    \tag{3}
~~~

For example at $\theta=1/2$ it suffices to bound the following nonnegative average away from zero for all $1\le h\le n^{2/3}$ and all sufficiently large inputs with $a$ sufficiently small,

~~~math
         \frac1{n-h}\sum_{0\le i\lt n-h}
                     \big(|\rho-1/2|+V+\rho-1\big).
~~~

It also suffices to bound just the average in (3) away from zero. In either test one can allow up to $C/a$ exceptional offsets for any fixed $C$. Neither separation is proved here.

## A product identity on lists

Use the full exponential series at the same weights and put

~~~math
       Z_v=\sum_w d_w T_w(v),\qquad Z=Z_0 .
~~~

If targets $u,v$ have integer coordinates of the same parity, then

~~~math
     \sum_w d_w T_w(u)T_w(v)
                     =Z_{(u+v)/2} Z_{(u-v)/2}.                      \tag{4}
~~~

Indeed two signings agree on one sublist and differ on the other. The first signing has the two indicated totals on those sublists. Conversely any interleaving of the signed sublists gives such a pair. The number of interleavings exactly converts the factorial in $d_w$ into the two sublist factorials. The identity also holds with any visits marked multiplicatively, since their counts add. In particular the three weights $d_w A_w^2,d_w B_w^2,d_w A_w B_w$ give respectively the following pairs of independent target lists when normalized and pooled.

| Weight | First target | Second target |
| --- | --- | --- |
| $d_w A_w^2$ | $g_i+g_j$ | $0$ |
| $d_w B_w^2$ | $g_i-g_j$ | $0$ |
| $d_w A_w B_w$ | $g_i$ | $g_j$ |

Here the signed list for target $v$ has weight $d_w$ per signing. We first work without length restrictions. The omitted weight of lists longer than $n$ in any column product is at most $\sum_{r>n}(2\sum_i t_i)^r/r!\le e^{-2n}$ eventually, by [the weight bound (3)](equal-mean-returns-and-two-local-visit-counts.md#how-much-the-weights-move) and $T_w\le2^{|w|}$. We will only need normalized comparisons when the denominators divided by $Z^2$ are bounded below.

## Forcing the local count with a target

Use the sets $D$ constructed as $B$ in [the offset estimate (7)](equal-mean-returns-and-two-local-visit-counts.md#from-aligned-sites-to-counts). Keep the same notation for the tilted law $\nu$, the phases $c_s$ and the random aligned set, calling that set $A$ without a subscript. Put $b=a|D|$ and for a uniform position $i$ write

~~~math
      T_i^*=\sum_{s\in i+D}t_s,\qquad
      F_i=\sum_{s\in i+D}t_s c_s,\qquad I_i=\mathbf1_{i\in A}
~~~

with translates modulo $n$. On good positions of proportion $1-o(1)$ we have $`T_i^*/b=1+o(1)`$ uniformly and

~~~math
                   \mathbb E_{i,\nu}(F_i/b-I_i)^2=o(1) .            \tag{5}
~~~

In fact the proof of (7)–(8) there gives $\mathbb E_{i,\nu} I_i|1-F_i/b|=o(1)$, $\mathbb E_{i,\nu} I_i\to\theta$ and $\mathbb E_{i,\nu}(F_i/b)^2\to\theta$ on those positions. Since $\mathbb E_\nu F_i/b=\theta+o(1)$ by (1) of that note and the cutoff, $\Pr_\nu(i\in A)=\theta+o(1)$ on all but $o(n)$ positions.

Write $c(v)=\cos(2\pi \xi v_1/p+\phi v_2)$ for the two coordinates of a target. Uniformly for a chosen $h\in D$, for all but $o(n)$ positions $i<n-h$, and each of $v=g_i,g_j,g_i+g_j,g_i-g_j$,

~~~math
       \mathbb E_\nu I_i(1-c(v))=o(1),\qquad
              |\mathbb E_\nu(1-I_i)c(v)|=o(1).                       \tag{6}
~~~

The first assertion follows in average over $i$ by alignment and the discrepancy estimate for $h$, and then by Markov. For the second we explain the absolute value inside the average over positions. Choose deterministic signs $\epsilon_i$ matching the sign of $\mathbb E_\nu(1-I_i)c(v)$ at the target in question, with value zero on the last $h$ sites. If the average of the absolute values stayed positive, with probability bounded below the sum $\sum_{i\notin A}\epsilon_i c(v)$ would exceed $\delta n$ for a fixed $\delta>0$. Each target has phase given by a common nonzero multiplier $1,x^h,1+x^h$ or $1-x^h$ on $\xi x^i$, and angle addition $\phi, \phi,2\phi$ or zero. Use coefficient one on $A$ and $\epsilon_i$ on its complement. The sum on $A$ is $|A|-o(n)$ in probability by the first assertion and $h=o(n)$, extending the phases by the same formula past the end. By the [critical transform estimate (4)](the-phases-at-a-fraction-of-the-factorial-crossing.md#a-bound-for-the-exponential-moment-and-a-matching-count), for each fixed angle and listed set the Haar probability that this combined sum exceeds $|A|+\delta n/2$ is at most $\exp(-H|A|-\delta nH/2+o(nH))$. On the good event of [the variable-level density and alignment bounds (5)–(6)](equal-mean-returns-and-two-local-visit-counts.md#a-common-set-of-nearly-aligned-positions) the density is at most $\exp(H|A|+o(nH))$. Summing over the list contradicts the positive probability. The estimates apply to any sequence of chosen offsets, so the fraction of exceptions vanishes uniformly. This proves (6).

For the signed list of target $v$ let $X$ count visits in $i+D$. Fourier inversion and marking those visits give

~~~math
       \frac{Z_v}Z=\mathbb E_\nu c(v),\qquad
       \frac{Z_v}Z\,\mathbb E_v (X)_r
                       =\mathbb E_\nu c(v) F_i^r\qquad(r=1,2).
~~~

For all four targets (5)–(6) therefore give, outside $o(n)$ positions,

~~~math
        Z_v/Z=\theta+o(1),\qquad
                         \mathbb E_v(X/b-1)^2=o(1).                 \tag{7}
~~~

Indeed for $r=1,2$ the right side after division by $b^r$ differs from $\mathbb E_\nu c(v) I_i$ by $o(1)$ since $`T_i^*/b`$ is bounded. The first falling moment divided by $b^2$ tends to zero. For target zero, by the [two-count theorem (2)](equal-mean-returns-and-two-local-visit-counts.md#a-finite-experiment-with-equal-marginals) the count divided by $b$ tends in law to a Bernoulli variable of parameter $\theta$ outside another $o(n)$ positions. All errors may be taken uniform over the retained positions by removing a vanishing fraction.

## Locating the common part

For the remaining pairs, (4) and (7) give $\sum d_w A_w^2/Z^2,\sum d_w B_w^2/Z^2\to\theta$ and $\sum d_w A_w B_w/Z^2\to\theta^2$. The cutoff is now harmless. Thus $\rho\to\theta$. Let $F$ be the event that the **pooled** unsigned list has more than $3b/2$ visits to $i+D$. The table and (7) show that

~~~math
             P(F),Q(F)\longrightarrow\theta,\qquad
                \sum_{w\in F}\sqrt{P_w Q_w}\longrightarrow\theta .
~~~

Indeed for the third row both component lists give count $b+o_{\Pr}(b)$, and for the first two rows exactly one does so with certainty in the limit while the other selects the upper count with probability tending to $\theta$.

It follows that $\sum_F(\sqrt{P_w}-\sqrt{Q_w})^2=o(1)$, so $\sum_F |P_w-Q_w|=o(1)$ by Cauchy–Schwarz. Outside $F$ the total of the minima is bounded by the remaining affinity, which tends to zero. This proves $V\to1-\theta$. Also $\sum_F d_w(A_w-B_w)^2/Z^2=o(1)$ by the same computation with the unnormalized weights. On $F$ the numerator of $J_{ij}$ is bounded by one quarter of this squared difference sum before dividing by $Z^2$. Outside $F$ it is bounded by the remaining product weight $o(Z^2)$. This proves $J_{ij}\to0$. All three statistics are bounded, so restoring the exceptional positions gives (2)–(3).

When one contracting conjugate has a fixed positive share of the log measure, the [consecutive choice of offsets](equal-mean-returns-and-two-local-visit-counts.md#when-the-offsets-can-be-consecutive) after a bounded power permits $h=1$ in (2) and (3). In that case the two field targets are simply $x^i(1+x)$ and $x^i(1-x)$, and it suffices to test the separation at this one offset to exclude such a sequence.
