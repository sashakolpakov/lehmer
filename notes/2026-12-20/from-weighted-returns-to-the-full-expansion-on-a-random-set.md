# From weighted returns to the full expansion on a random set

Let $J$ be any set of $m$ integer positions. We sample $A\subseteq J$ either by choosing exactly $k$ positions uniformly, with $z=k/m$, or independently with probability $z$ per site. Give the positions labels $\beta^i$ for a nontorsion algebraic unit with $0<H=\ln M(\beta)\le1/10$. Alternatively use the labels $x^i$ at an odd prime with $J\subseteq[0,n)$ and the [projection hypothesis](a-tail-bound-for-primitive-returns-using-all-contracting-conjugates.md#the-prime-projection-hypothesis) at height $t$. In the algebraic case set $t=+\infty$.

A return is a signed sum on distinct sites with value zero. Its size is the number of sites. It is primitive if nonempty with no nonempty proper vanishing part, keeping the given signs. For a set of positions $S$ use either of the statistics

* $D(S)$, the least number of deletions making all binary sums distinct,
* $L_\alpha(S)=|S|\ln2-\mathcal H_\alpha(S)$, the loss of Rényi entropy of order $0\le\alpha\le\infty$ of the binary sum with independent fair bits.

For output probabilities $p_y$, the entropy is $\ln(\sum_y p_y^\alpha)/(1-\alpha)$ with the continuous conventions at zero, one and infinity. In particular $L_0$ is the difference between $|S|\ln2$ and the log of the number of distinct readings. Also $L_\infty$ is the log of the largest fiber size.

## A uniform expansion at every fixed order

Write $F$ for either statistic and set

~~~math
  c_F(S)=\sum_{U\subseteq S}(-1)^{|S|-|U|}F(U),\qquad
  \pi_b=
   \begin{cases}
    (k)_b/(m)_b&\text{for fixed size},
    \\ z^b&\text{for independent sampling},
   \end{cases}
~~~

using falling factorials for $b\le m$ and setting $\pi_b=0$ for $b>m$. Put $R=\ln(e/H)$. For every fixed integer $l\ge2$, assume $t\ge t_l$ and

~~~math
        0\lt z\le c_l\frac{H}{R^5}\exp(-C_l R e^{-2t}).              \tag{1}
~~~

Here and below constants depend only on the fixed order. Then

~~~math
 \boxed{\displaystyle
  \mathbb E F(A)=
      \sum_{\substack{S\subseteq J\\1\le |S|\le l}}\pi_{|S|}\,c_F(S)
                     +O_l(m z^{l+1}).}                              \tag{2}
~~~

Each coefficient sum at a fixed size is $O_l(m)$ even in absolute values. The error is uniform in the field, the positions, their number, and the entropy order. In fact the expected absolute error in replacing $F(A)$ by the sum of $c_F(S)$ over $S\subseteq A$ of sizes through $l$ satisfies the same bound. For the entropy losses one may take the supremum over $\alpha$ **inside** this expectation.

For $e^{2t}\ge R$ one can take $z=c'_l H/R^5$. More generally any fixed power $H^{1+\delta}$ with $\delta>0$ is allowed eventually as $H\to0$ and $t\to\infty$. No comparison between $m$ and $1/z$ is needed.

## Counting the intermediate sizes by stopping the merges

Write $Y_{J,q}(u)$ for the weighted sum of returns with no nonempty returning part of size below $q$, including the empty word, with weight $u$ per occupied site. For each fixed $q\ge3$ we prove

~~~math
           \ln Y_{J,q}(2z)\ll_q m z^q                                 \tag{3}
~~~

under (1) with $l=q-1$. We need control of sizes between a fixed cutoff and a growing one.

Let $K\ge 2q$ with $8\pi e K\le e^{2t}$. A modular return of size below $K$ lifts exactly to $\beta$ since the shortest nonzero projected vector has length at least $e^t$. Primitivity is preserved since equality at the unit implies equality after reduction.

For $q\le s<K$ the number of primitive signed returns of size $s$ is at most

~~~math
              m C_q (C_q K^3/H)^{s-q}.                               \tag{4}
~~~

In fact start with the singletons of such a return and apply the [strong pair rule](short-primitive-relations-on-random-sets-of-almost-linear-size.md#counting-the-pairs), stopping as soon as exactly $q$ pieces remain. A strong pair always exists before stopping. The functional at the earliest piece has reading one there, and in the absence of such a pair the sum of all other absolute readings is less than $K e^{2H}/(100K)<1$. All merges before stopping have nonzero value because they are proper parts. Thus all pieces have good shapes. For pieces of size $b$ there are at most $(C K^3/H)^{b-1}$ such shapes by the Catalan estimate and the weight required of a good shape, including the one singleton shape.

Fix the ordered sizes, shapes and signs of these $q$ pieces. Their values are $a_j\beta^{i_j}$ with prescribed $a_j\ne0$. Dividing by the negative of the first gives

~~~math
                \sum_{j=2}^q(-a_j/a_1)\beta^{i_j-i_1}=1 .
~~~

There is no vanishing subsum. The [unit-equation theorem of Evertse, Schlickewei and Schmidt](https://annals.math.princeton.edu/2002/155-3/p04) gives at most a constant depending only on $q$ possible tuples of powers, since the product group has rank $q-1$. Each power determines its exponent. The anchor $i_1$ has at most $m$ choices in $J$. The $2^q$ signs and $\binom{s-1}{q-1}=\binom{s-1}{s-q}\le q^{s-q}$ ordered compositions can be absorbed into (4), where the latter bound follows by allocating $s-q$ extra sites. In particular each site belongs to at most $C_s$ primitive returns of any fixed size $s<K$, by using $s$ singleton pieces with that site first.

From any return counted in $Y_{J,q}$ remove primitive parts of sizes below $K$ until none remain. Their sizes are at least $q$ since every part uses the inherited signs. The remainder is counted by $Y_{J,K}$. Counting subsets of possible removed parts and using the [tail estimate (9)](a-tail-bound-for-primitive-returns-using-all-contracting-conjugates.md#an-activity-proportional-to-the-log-measure) yields

~~~math
 \ln Y_{J,q}(2z)
     \le m C_q (2z)^q\sum_{j=0}^{K-q-1}(2 C_q K^3 z/H)^j
                           +m(C K^5 z/H)^K .                         \tag{5}
~~~

Take $K=\min(\lceil 2qR\rceil,\lfloor e^{2t}/(8\pi e)\rfloor)$, omitting the second entry at the unit. Taking $t_l$ large ensures $K\ge2q$. We have $K\ll_q R$ and $R/K\ll_q 1+R e^{-2t}$. Choose the constants in (1) so that the geometric ratio in (5) is at most one half and

~~~math
        z\le (C K^5/H)^{-K/(K-q)} .
~~~

Indeed the right side is $H/(C K^5)$ times $\exp(-q\ln(CK^5/H)/(K-q))$, bounded below by a constant times the scale in (1) for $C_l$ large enough. This verifies the activity hypothesis as well and proves (3). The essential saving in (4) is the removal of **one factor of $1/H$ per piece retained**, through the simultaneous equation for all relative shifts.

## From a positive series to actual deletions and entropy

Fix $q=l+1$. Keep only primitive returns of size below $q$. Let $D_{<q}$ be the minimum number of sites meeting the support of every kept return. In the entropy loss replace the output by the connected component of the binary word under allowed moves. A move flips bits on one kept support so that the difference is the signed return or its negative. Denote this new loss by $L_{\alpha,<q}$. Both truncated statistics are evaluated entirely inside the supplied set $A$.

Write $M_A$ for the maximum size of a word counted by $Y_{A,q}$. We claim

~~~math
 \begin{aligned}
       0&\le D(A)-D_{\lt q}(A)\le M_A,
       \\ 0&\le L_\alpha(A)-L_{\alpha,\lt q}(A)\le\ln Y_{A,q}(1).
 \end{aligned}                                                       \tag{6}
~~~

After deleting a minimum cover of the kept supports, take a maximal collection of disjoint primitive returns on the remaining sites. Their signed union has no short returning part, since no short return is available on these sites. It has size at most $M_A$. Deleting its sites leaves no return, since any nonempty return contains a primitive one.

For the entropy claim choose one reference word in each fiber. From the signed difference to any other word of the fiber remove disjoint kept returns until none remain. The remainder is counted by $Y_{A,q}$. Applying that remaining difference to the reference word gives a binary word connected by the removed flips to the target. Thus the fiber is a union of at most $Y_{A,q}(1)$ components. Merging groups of at most $r$ atoms decreases every Rényi entropy by at most $\ln r$, by the power mean inequalities and continuity. This proves (6).

The entire transfer uses the positive estimate

~~~math
            \mathbb E\,2^{M_A}\le\mathbb E\,Y_{A,q}(2)
                  \le Y_{J,q}(2z),\qquad
             Y_{A,q}(1)\le Y_{A,q}(2) .
~~~

Indeed the probability of containing any particular $b$ sites is $\pi_b\le z^b$. By (3) and Jensen, the expected errors in (6) are $O_q(m z^q)$. The same conclusion holds for the supremum over all entropy orders. This argument works even when $m z^q$ tends to infinity.

## Why only connected coefficients occur

Make a graph on $J$ by joining every two sites lying in a common kept support. Its maximum degree is bounded by a constant depending only on $q$ by the fixed-site estimate following (4). The truncated statistics are additive across the connected components of the graph induced on any $S$. Indeed every allowed support inside $S$ belongs to one component. The covering problems split, and for independent fair bits the distributions of the word components form a product.

By inclusion and exclusion the coefficient of a truncated statistic vanishes if $S$ is disconnected, by summing over subsets in another component. For $|S|=b$ it is bounded in modulus by $2^b b$, since each statistic is between zero and the number of sites. At most $m C_q^b$ connected sets have size $b$, by choosing a root and walking along a spanning tree and back in $2b-2$ steps. Thus the expected sum of absolute contributions at sizes $b\ge q$ is at most

~~~math
                    m\sum_{b\ge q} b (2C_q z)^b\ll_q m z^q
~~~

after decreasing $c_l$. This bound also dominates the supremum over entropy orders. For $|S|\le l$ the truncated statistic agrees exactly with the full one. For entropy, decompose each binary difference into disjoint primitive parts and flip them separately. Möbius inversion for the truncated statistic followed by (6) proves (2).

## The first coefficient and the first collision

Suppose there are no returns of sizes $1,\ldots,g-1$ with $g\ge3$ fixed. Let $W_g$ be the number of returning $g$-sets contained in $A$ and $B_g$ their number in $J$. Each such set carries just one pair of opposite signings. Otherwise taking half the difference gives a nonempty shorter return. This works also at an odd prime. Precisely two binary words on that set have the same reading, with every other fiber a singleton. Consequently (2) gives, under (1) with $l=g$,

~~~math
     \mathbb E\left[
       |D(A)-W_g|+
       \sup_{0\le\alpha\le\infty}|L_\alpha(A)-\ell_{g,\alpha} W_g|
               \right]\ll_g m z^{g+1},\qquad
                    \mathbb E W_g=B_g\pi_g,                           \tag{7}
~~~

where

~~~math
       \ell_{g,\alpha}
         =\frac{\ln(1+(2^\alpha-2)2^{-g})}{\alpha-1},\qquad
       \ell_{g,1}=2^{1-g}\ln2,\qquad \ell_{g,\infty}=\ln2 .
~~~

In particular $\ell_{g,0}=\ln(2^g/(2^g-1))$.

Still under (1) with $l=g$, if $m\to\infty$, $z=O(m^{-1/g})$ and $B_g\pi_g\to\lambda$, then $W_g$ converges to a Poisson variable of mean $\lambda$. When $\lambda=0$ this follows by the first moment. Otherwise $k\to\infty$ for fixed-size sampling. In the factorial moment of order $j$, ordered disjoint tuples contribute $(B_g^j+O_{g,j}(m^{j-1}))\pi_{gj}\to\lambda^j$. Tuples of distinct supports with $a<j$ components under intersection have $O_{g,j}(m^a)$ choices by bounded incidence and use at least $ag+1$ sites, so their contribution tends to zero. This proves the law by factorial moments. Equation (7) gives $\Pr(D(A)=0)\to e^{-\lambda}$.

## Consequence at the original prime

Let $n=\lceil\log_2 p\rceil$ with $x$ of order at least $n$. Suppose the log number of distinct binary sums per position tends to zero on some nonempty choice $I\subseteq[0,n)$ along a sequence. The [common lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) gives $t\to\infty$, $H\to0$ and [the degree estimate](../2026-12-18/power-bounds-for-the-rank-at-the-first-change-of-slope.md#how-many-parameters-a-small-slope-allows) gives $H^{-1}\ll\ln^3 n$. The [five-term factor bound](../../research/lehmer-mahler-measure/a-uniform-gap-for-factors-of-signed-five-term-polynomials.md) excludes all returns on at most five sites, by lifting each such return. Use $g=6$ in (7).

Inside **any** prescribed $J\subseteq[0,n)$ of size $m\ge n^a$ for fixed $a>0$, all binary sums on a uniform sample of $k=o(m^{5/6})$ positions are distinct with probability tending to one. Indeed (1) holds and $\mathbb E D(A)\ll m(k/m)^6=o(1)$. For larger $k$ satisfying (1), the expected fraction of deletions needed is $O((k/m)^5)$, with the leading term in (7). This extends the [earlier shortest-support law](../2026-12-11/when-the-shortest-relations-account-for-all-collisions-in-a-sparse-prime-mask.md) to the common projection at the original prime without a hypothesis on one large conjugate.

The expansion controls every fixed order as the sampling density shrinks. To obtain uniform exponential growth by sampling one needs separation after deleting a bounded fraction at some **absolute positive** density. The scale in (1) still decreases with $H$.
