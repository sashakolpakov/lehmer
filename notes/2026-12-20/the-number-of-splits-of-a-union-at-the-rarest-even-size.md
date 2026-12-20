# The number of splits of a union at the rarest even size

Take $n=\lceil\log_2 p\rceil$ at a prime $p\ge11$ and assume the order of $x$ modulo $p$ is at least $n$. A subset $A$ of $[0,n)$ is successful if some signing of all its sites has equally many positive and negative signs and satisfies $\sum_{i\in A}\sigma_i x^i=0\bmod p$. Let $T(A)$ count these signings and take $T(\varnothing)=1$. Write $g_j$ for the number of successful $j$-sets.

Use the [rarest even size](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#a-test-using-only-existence-of-signings), namely the least even $l$ minimizing $(1+g_j)/(1+\binom nj)$ over $2\le j\le n$, $j$ even. When $K=2l\le n$, put

~~~math
     D(V)=\#\{A\subseteq V: |A|=l,\quad
                          T(A)T(V\setminus A)>0\}
                              \qquad(|V|=K).
~~~

Thus $D(V)$ counts ordered splits into successful halves. Each split counts once, regardless of how many signings work. The union $V$ is successful whenever $D(V)>0$.

## A whole interval of multiplicities

Suppose uniform exponential growth of the ordinary binary sums fails. On the sequence of long prime reductions used in the rarest-size theorem we have $l\to\infty$, $l=o(n)$, and

~~~math
               \sum_{|V|=K}D(V)=g_l^2 e^{o(K)}=g_K e^{o(K)}.          \tag{1}
~~~

Set $b=2\ln2-1=0.38629\ldots$. For **each** $0\le u\le b$ there are families of unions $\mathcal V_u$ satisfying

~~~math
   \boxed{\displaystyle
       |\mathcal V_u|=g_l^2 e^{-uK+o(K)},\qquad
       \ln D(V)=uK+o(K)\quad (V\in\mathcal V_u).}                    \tag{2}
~~~

The error inside a family is uniform. Consequently the fraction of all ordered disjoint successful pairs whose union has log multiplicity within $\epsilon K$ of $uK$ is $e^{-o(K)}$ for every fixed $\epsilon>0$. The same conclusion holds when sampling two successful sets independently and requiring disjointness as part of the event.

There is also an upper bound. Put

~~~math
       z=\frac{\sqrt e-1}{2},\qquad
       u_0=-2\ln\left(\frac{1+\sqrt z}{2}\right)=0.48474\ldots,
       \qquad J(u)=\sup_{r\ge0}
         \frac{\ln(1+r/2)-r(1/2+u_0-u)}{1+r}.
~~~

For every fixed $0\le u\le\ln2$,

~~~math
 \boxed{\displaystyle
    \#\{V:|V|=K,\ D(V)\ge e^{uK}\}
       \le g_l^2\exp\left(-K[u+J(u)]+o(K)\right).}                   \tag{3}
~~~

In fact the number of **pairs** on such unions is at most $g_l^2\exp(-KJ(u)+o(K))$. The rate $J$ vanishes for $u\le u_0$ and is positive for $u>u_0$ by differentiation at zero. For example $J(u_0+t)\ge 2t^2/(1+4t)$ for $t>0$, by taking $r=4t$ and using $\ln(1+2t)\ge 2t-2t^2$.

Formula (2) gives the exact upper-tail exponent $-u$ relative to $g_l^2$ for the union count at $0\le u<b$, by approaching $u$ from above in (2). At $b$ we give the shrinking-window statement (2). A [sharper argument using three signings](the-exact-cost-of-many-pairs-with-the-same-union.md#the-threshold-and-the-rate) proves that the threshold for exponential loss for the pairs is exactly $b$ and gives the full rate above it.

## A finite identity and the upper bounds

Write $V=A\sqcup B$. Any signing on each of $A,B$ gives two signings on $V$, agreeing on $A$ and opposite on $B$. Conversely the half-sum and half-difference of two signings on $V$ recover the two signed parts. Both equations are preserved since doubling is injective on the prime cycle and on the integers. Hence

~~~math
      T(V)^2=\sum_{A\subseteq V} T(A)T(V\setminus A),
               \qquad 4D(V)\le T(V)^2 .                             \tag{4}
~~~

Every nonempty successful set has at least two signings. The elementary inequalities

~~~math
        \sum D(V)\le g_l^2,\qquad
        \sum D(V)^{3/2}\le\frac18\sum T(V)^3
~~~

hold on every input. All three sums here run over $K$-sets.

Under failure use the units and lengths from [the long reductions](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#the-value-at-one-half), with degree $d$, log measure $H\to0$, $M=nH$, and $d\ln(6n)=o(M)$. All ordinary binary equalities lift, so we can count at the unit. In particular translation of a block preserves every count. We have $K\sim M$ by the rarest-size theorem. Put $L=\ln(2/H)$. The [count of successful sets (7)](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#a-test-using-only-existence-of-signings) gives

~~~math
                 \ln g_l=lL+o(K),\qquad \ln g_K=KL+o(K).
~~~

The [moment formula (1)](fractional-moments-of-balanced-signings-on-a-random-set.md#the-signing-law) at order three gives, by Stirling,

~~~math
             \ln\sum_{|V|=K}T(V)^3=KL+K\ln(4/3)+o(K).
~~~

Thus the elementary inequalities give exponential loss for pairs at $u>2\ln(4/3)=0.57536\ldots$ by multiplying $D^{3/2}$ by $e^{-uK/2}$ on the tail. We will reach $u_0$ by measuring binary collisions on $V$ instead.

## Two kinds of blocks

For an interval of length $m$ let $F_r(m,j)$ be the sum of $T(A)^r$ over its $j$-sets, and $g(m,j)$ its count of successful $j$-sets. Consider $m/n$ tending to a fixed positive constant. For even $j$ with $j/(mH)\to v\in(0,1]$ we have

~~~math
                        \ln g(m,j)=jL+o(K).                           \tag{5}
~~~

This is the same calculation as for $g_l$, since the width hypothesis still holds. More explicitly, the orders one and two of the moment formula give $\ln F_1(m,j)=\ln F_2(m,j)+o(K)=jL+o(K)$. Apply $F_1^2/F_2\le g(m,j)\le F_1$.

First, two disjoint consecutive intervals of lengths asymptotic to $n/2$ can each supply one successful $l$-set. The union determines both parts. By (5) this gives $e^{KL+o(K)}$ distinct unions, proving (1). This also gives (2) for $u=0$, since $\sum D\le g_l^2$ rules out a loss of any fixed positive exponential factor on all but a negligible fraction of these unions.

The second construction puts **both** parts in the same interval of length asymptotic to $n/2$. A general version will allow the constructions to be joined. Let $s$ be a multiple of four with $s/K$ tending to a positive constant at most one. Write $D_s$ for the split count on $s$-sets with both parts of size $s/2$. In a block of length $m$ with $mH\sim s/2$ we claim there are at least

~~~math
             \exp\big(sL-bs-o(K)\big)\quad\text{different }V
             \quad\text{with}\quad
                    \ln D_s(V)\ge bs-o(K).                           \tag{6}
~~~

In fact this is a subexponential fraction of all $s$-sets in this block.

## Many splits with the sizes initially free

First drop the equal-size requirement in (6). Take $s$-sets in the block of length $m$ as there. The order-one and order-two formulas, now at $s/(mH)\to2$, give

~~~math
 \begin{aligned}
    \ln\binom ms &=sL-bs+o(K),
    \\ \ln F_1(m,s)&=sL-bs/2+o(K),
    \\ \ln F_2(m,s)&=sL+o(K).
 \end{aligned}                                                        \tag{7}
~~~

By the second moment inequality at half the mean, at least $\exp(sL-bs-o(K))$ sets $V$ have $T(V)^2\ge\exp(bs-o(K))$.

Two issues remain in (4). The signed count might be concentrated on very unequal splits, or on very few splits whose parts have many signings. We discard both possibilities at once using the first two moments **on the parts**.

Uniformly in even $0\le j\le s$, put $v=j/(mH)$. Then

~~~math
 \begin{aligned}
      F_1(m,j)&\le \exp\big(jL-mH I(v)+o(K)\big),
      \\ F_2(m,j)&\le \exp\big(jL+o(K)\big),
      \\ I(v)&=\begin{cases}
              0 & 0\le v\le1,
              \\ 1-v+v\ln v & v>1.
            \end{cases}
 \end{aligned}                                                        \tag{8}
~~~

Indeed for any subsequence with $v$ tending to a positive limit these follow by the same moment formulas and Stirling, since that limit is at most two. If $j=o(K)$ use $F_r(m,j)\le 2^{rj}\binom mj$ and $j\ln(eK/j)=o(K)$, with the empty set handled separately. This proves uniformity by taking convergent subsequences.

Fix $\eta>0$. The total contribution in (4) from splits with $||A|-s/2|>\eta s$, summed over all $V$, is at most

~~~math
    \sum_{|j-s/2|>\eta s} F_1(m,j) F_1(m,s-j)
                       \le \exp(sL-c_\eta s+o(K)).
~~~

Here one part has $v$ bounded above one. For splits of any size with $T(A)T(B)>e^{\eta s}$ the total contribution is at most

~~~math
    e^{-\eta s}\sum_{j=0}^s F_2(m,j) F_2(m,s-j)
                       \le\exp(sL-\eta s+o(K)).
~~~

In both bounds we dropped disjointness for the upper estimate and used $\ln(s+1)=o(K)$. These discarded contributions sum to an exponentially small fraction of the total supplied by the sets in (7). In particular, deleting at most an exponentially small fraction of those sets suffices to retain a contribution at least $\exp(bs-o(K))$ on each remaining set. Indeed remove sets where the discarded amount reaches half the lower bound for $T(V)^2$ in (7).

Let $\eta$ decrease to zero sufficiently slowly. Each remaining split contributes at most $e^{o(K)}$. By pigeonholing the size of its first part, each remaining $V$ has $\exp(bs-o(K))$ ordered successful splits with one common first size $j=s/2+o(K)$. Pigeonholing once more, we may even use the same $j$ on all these sets. Both parts are even.

## Correcting the size and joining the blocks

To prove (6) at the prescribed sizes, first fix $0<\rho<1/4$. Replace $s$ in the preceding construction by $s'$ nearest to $(1-\rho)s$ among multiples of four, and use an initial subinterval of length $\lfloor(1-\rho)m\rfloor$. This gives $j=s'/2+o(K)$ and leaves the two positive even sizes

~~~math
                       a=s/2-j,\qquad a'=s/2-(s'-j)
~~~

both asymptotic to $\rho s/2$. Give each of them one of the two halves of the reserved interval. Each size is asymptotically twice the log measure times its new width $w$. There are at least $\exp(aL-O(a)-o(K))$ successful sets of size $a$ there, and likewise for $a'$. To check the constant, (7) and Cauchy–Schwarz give a log count at least $aL-ba+o(K)$, and the hypotheses of (7) only require the size to be even.

The three pieces are recovered from their union since the intervals are disjoint. Each split on the first piece extends by assigning the two additional pieces to the respective parts. The resulting number of unions is at least $\exp(sL-bs-o(K))$ and the log split count on each is at least $(1-\rho)bs-o(K)$. Taking $\rho$ to zero sufficiently slowly proves (6). This use of a reserve avoids assuming that the most common size is exactly the desired one.

Finally fix $0<u\le b$. Take $s$ a multiple of four nearest to $Ku/b$, using $s=K$ at $u=b$. Place the construction (6) in a block of width $\lfloor sn/(2K)\rfloor$. For $s<K$ use two further disjoint blocks each of width $\lfloor(K-s)n/(2K)\rfloor$, supplying one successful set of size $(K-s)/2$ in each by (5). These blocks fit. Each union determines all its pieces, and every split counted on the first piece gives a different ordered split of the full union. We have at least $e^{KL-uK-o(K)}$ unions with $\ln D(V)\ge uK-o(K)$. The total bound $\sum D(V)\le g_l^2$ permits removal of those with $\ln D(V)>uK+\epsilon K$ at negligible relative cost for every fixed $\epsilon>0$. Taking $\epsilon$ to zero slowly proves (2).

## An upper bound using the union as a binary mask

Choose a bit bias $t$ with $t^2+(1-t)^2=e^{-1/2}$. Let $C(V)$ be the probability that two independent binary words on $V$ at this bias have the same reading at the unit. They need not have equal weights. The difference has probabilities $e^{-1/2}$ at zero and $ze^{-1/2}$ at each sign. Hence

~~~math
         \sum_{A\subseteq V} z^{|A|}T(A)\le e^{K/2}C(V).              \tag{9}
~~~

We claim that for every fixed real $r>0$,

~~~math
          \boxed{\displaystyle
          \sum_{|V|=K}T(V)^2 C(V)^r
                   \le g_l^2\exp(-K\ln(1+r/2)+o(K)).}                \tag{10}
~~~

Treating $V$ as a uniform $K$-set would neglect the bias by its number of pairs of signings. Instead we bound the cost of this bias directly.

Take the probability $\mu$ proportional to the summands on the left of (10), with normalizer $Z$. Its relative entropy against the uniform $K$-set law is $O(K)$. Indeed $C(V)\ge e^{-K/2}$ by taking identical words, so (1) and (4) give $\ln Z\ge KL-O_r(K)$. Every summand is at most $4^K$, and $\ln\binom nK=KL+O(K)$. Changing the reference to independent retention of odds $H$ still gives relative entropy $O(K)$, since the cost of conditioning on size $K$ is $O(K)$ by Stirling.

By the [short description estimate (3)](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#what-needs-to-be-proved), there is a vector $f\in[0,1]^n$ selected from a deterministic list of size $\exp(o(K))$ such that

~~~math
      -\mathbb E_\mu\ln C(V)\ge
      \mathbb E_\mu\left[\tfrac12\sum_{i\in V}(1-f_i)+H\sum_i f_i\right]
                    -o(K).                                          \tag{11}
~~~

For clarity, (11) uses the [deletion argument (4)](fractional-moments-of-balanced-signings-on-a-random-set.md#a-deletion-estimate-for-laws-on-sets). With fixed large $B$ it couples $V$ to a subset with insertion odds at most $BH$ and expected deletions $O_r(K/\ln B)$. Deletion only increases binary collision probability, and restoring a site on the right of (11) costs at most $\ln2$. Apply the short description estimate on the subset. The list initially has expected size $\exp(o(K))$ and depends only on an independent seed. For each $V$ minimize the right side over that list. Discard seeds whose list length exceeds $K$ times its expectation, at cost $o(K)$ since the expression is bounded by $K\ln2+nH$. Averaging fixes a remaining seed. As in the [fixed-list proof of (6)](locating-both-lists-of-an-equal-sum-from-a-short-sample.md#separating-the-noise-from-the-positions-of-the-lists), it suffices to take $B$ large for each fixed tolerance and diagonalize on a further subsequence of each subsequence.

Put $a=1+r/2$ and $w_i(f)=a e^{-r(1-f_i)/2}$. The entropy identity $\ln Z=\mathsf H(\mu)+\mathbb E_\mu(2\ln T(V)+r\ln C(V))$ and (11) give

~~~math
 \begin{aligned}
     \ln Z+K\ln(aH/2)
         &\le \mathsf H(\mu)+\mathbb E_\mu
          \left[2\ln T(V)+\sum_{i\in V}\ln(Hw_i(f)/2)-rH\sum_i f_i\right]+o(K)
         \\ &\le \ln\sum_{f\ \mathrm{listed}}
          e^{-rH\sum_i f_i}\sum_{|V|=K}T(V)^2
                              \prod_{i\in V}(Hw_i(f)/2)+o(K).
 \end{aligned}
~~~

The last inequality is the entropy bound for a weighted sum, enlarging the weight at each $V$ to the sum over all listed profiles. For fixed $f$ expand by (4), then drop disjointness and the restriction on total size. The [one-copy estimate (7)](fractional-moments-of-balanced-signings-on-a-random-set.md#three-copies-at-variable-site-weights) gives

~~~math
      \sum_{|V|=K}T(V)^2\prod_{i\in V}(Hw_i(f)/2)
          \le \left(\sum_A 2^{-|A|}T(A)\prod_{i\in A}Hw_i(f)\right)^2
          \le \exp\left(2H\sum_i(w_i(f)-1)_++o(K)\right)
~~~

uniformly over the list. For $0\le y\le1$,

~~~math
                  2\left(a e^{-r(1-y)/2}-1\right)_+\le ry .
~~~

The left side is convex and satisfies the bound at the endpoints since $1+r/2\le e^{r/2}$. Thus the profile penalty pays the entire exponent. We get $\ln Z\le KL-K\ln a+o(K)$, proving (10).

## The distance between signings

The role of the bias in (9) emerges from a second comparison. Put

~~~math
       R(V)=\sum_{A\subseteq V} T(A)T(V\setminus A)^2.
~~~

By (8) at width $n$, dropping disjointness,

~~~math
       \sum_{|V|=K}R(V)\le
       \sum_{j=0}^K F_1(n,j)F_2(n,K-j)\le \exp(KL+o(K)).
~~~

Here (8) applies since it only needs the limiting upper bound two on $j/(mH)$.

For $0<y<1$ we have

~~~math
          \sum_{A\subseteq V} y^{|A|}T(A)T(V\setminus A)
                    \ge\left(\frac{1+y}{2}\right)^K T(V)^2.
~~~

Indeed the left side sums $y$ to the power of the Hamming distance over all ordered pairs of signings, using the disagreement set in (4). The matrix on the full sign cube is a tensor power of the two by two matrix with diagonal entries one and off-diagonal entries $y$. It is positive semidefinite with constant row sum $(1+y)^K$. Keep the projection of the indicator of valid signings on the constant eigenvector. This is also the [distance comparison used for lists](moments-of-the-number-of-colourings-of-an-equal-sum.md#exact-distance-distribution-on-the-exponential-scale).

Now take $y=\sqrt z$. By Cauchy–Schwarz and (9),

~~~math
 \begin{aligned}
      e^{-u_0 K}T(V)^4
          &\le\left(\sum_{A\subseteq V}z^{|A|}T(A)\right)R(V)
          \le e^{K/2} C(V)R(V).
 \end{aligned}                                                        \tag{12}
~~~

The choice of bias puts (11) at cost exactly $1/2$ per selected site. This is the smallest constant $c$ for which $1+r/2\le e^{cr}$ for every $r>0$, by differentiation at zero.

Raise (12) to the power $r$, multiply by $T(V)^2$, take the $`(1+r)`$th root and sum. By Hölder, (10), and the bound for the sum of $R(V)$,

~~~math
  \boxed{\displaystyle
       \sum_{|V|=K} T(V)^{2+2r/(1+r)}
             \le g_l^2\exp\left(
                    K\frac{r(1/2+u_0)-\ln(1+r/2)}{1+r}+o(K)
                              \right).}                              \tag{13}
~~~

In particular this improves interpolation between the second and third signing moments just above order two. The right derivative of the upper exponent in the moment order at two is $u_0/2$, less than the interpolation slope $\ln(4/3)$.

Use $4D(V)\le T(V)^2$ in (13). On $D(V)\ge e^{uK}$ one can bound $D(V)$ by $D(V)^{1+r/(1+r)}e^{-uKr/(1+r)}$. Optimizing over fixed $r>0$ gives the asserted bound for the number of pairs, with $r=0$ covered by (1). Dividing by $e^{uK}$ proves (3).

## A test on pairs alone

Fix any $0<u<b$. A sufficient condition for uniform growth is that for some $\epsilon>0$ and every sufficiently large eligible input with $2l\le n$,

~~~math
  \#\{(A,B): A,B\text{ successful }l\text{-sets},
                   \ A\cap B=\varnothing,
                   \ D(A\cup B)\ge e^{2lu}\}\le e^{-\epsilon l}g_l^2 .
~~~

Indeed (2) at any interior point above $u$ contradicts this bound along the selected sequence. One can also test for exponential concentration of the log multiplicity around any input-dependent value, with tolerance strictly less than $b/2$ after division by $2l$. The two endpoints of (2) rule that out on the same sequence. For equivalence one may restrict either test to $l<cn$ for some fixed $0<c<1/4$, since uniform growth forces $l\gg n$ by the rarest-size theorem.

This leaves a question about how often the same union can arise from different pairs. Formula (3) gives an exponential loss for pairs above a higher threshold. A uniform loss at a threshold below $b$ remains open.
