# Sorting a returning list of windows at its middle start

For the [one-pair experiment](one-pair-per-window-and-the-distribution-of-covered-positions.md#a-variance-involving-three-counts) we improve the lower bound on the variance deficit from $Q/\ln(e/Q)$ to $Q$ in two settings.

* At **every prime**, every run of $O(\ln\ln(e^2/Q))$ consecutive dyadic scales contains a scale with the improved bound. The prime and the multiplier are fixed throughout the run.
* At **each scale** the improved bound holds when there is a lift of sufficiently small degree. This includes the lifts used to realize failure in the covering criterion, by taking the prime sufficiently large.

The first result uses only the relation between a window and its two halves. For the second we cut one returning list into two equally long lists. A short description of the reading at this cut suffices even when some of the windows wrap around the cycle.

## The two bounds

Take an $m$-bit prime $p$, an element $x$ of order at least $m$ modulo $p$, and $4\le b\le m$. Use positions in $\mathbb Z/m\mathbb Z$, evaluating powers at representatives in $[0,m)$. Write $M_i$ for the probability that two independent lists of $i$ uniform positions, with replacement, give equal sums of powers. Set

~~~math
      q=\min\{i\ge1:(2i)^{2i}M_i\ge(2i)!\},\qquad
              Q=q/m,\qquad T=\ln(e/Q),\qquad j=j_b=\lceil m/b\rceil .
~~~

For a uniform frequency $\xi$ modulo $p$ let

~~~math
  z_i=e^{2\pi\mathrm i\xi x^i/p},\qquad
  C_y=\frac1b\sum_{u=0}^{b-1}z_{y+u},\qquad
  W_b=W=\frac1m\sum_y|C_y|^2,\qquad
  G_y=\frac1b\sum_{u=0}^{b-1}|C_{y-u}|^2 .
~~~

Write $D_h=\mathbb E_\xi W^h$, $w_h=D_h/D_{h-1}$ and let $\nu_j$ have density $W^j/D_j$ relative to the uniform law. Use an overline for the average over positions. We study

~~~math
        \delta_b=1-U_b
            =\mathbb E_{\nu_j}\left[ W+\frac{\overline{G(1-G)}}{W}\right].
~~~

The value at $W=0$ is immaterial. By [Fourier inversion](one-pair-per-window-and-the-distribution-of-covered-positions.md#an-exact-sampling-law-and-two-lower-bounds), $D_h$ is the return probability of a list of $h$ independent steps. For a step draw a uniform start $y$ and two independent uniform offsets $u,v\in[0,b)$ and return the difference $x^{y+u}-x^{y+v}$ with position indices reduced modulo $m$. Denote by $\Psi_b$ the mean covered fraction of the $j$ windows conditional on return.

**Theorem.** For every sufficiently large eligible input, simultaneously at every size,

~~~math
  \boxed{\displaystyle
       \delta_b\gg \max\left\{ b^{-1/2},\frac{Q}{T},
                   \sqrt{\frac bm},\min\left(1,\frac{b^2 Q}{mT}\right)\right\}.}
                                                                        \tag{1}
~~~

For any run $b_i=2^{i-1}b_1$ of $k\ge1$ consecutive dyadic sizes in $[4,m]$,

~~~math
       \boxed{\displaystyle
            \max_{1\le i\le k}\delta_{b_i}
                          \gg Q^{\,1+1/(2^k-1)}.}                    \tag{2}
~~~

In particular $k\ge\lceil\log_2(1+T)\rceil$ gives a lower bound $\gg Q$.

Suppose also that $x$ is a root modulo $p$ of the minimal polynomial of a nontorsion algebraic unit of degree $d$ and log Mahler measure $H\le1/4$. At every size with $d\ln(4m)\le A j_b$, for any fixed $A>0$,

~~~math
             \boxed{\displaystyle \delta_b\gg_A Q.}                   \tag{3}
~~~

At sizes with $b^2\le mT$, both (2) and (3) hold also for $\Psi_b$, using only runs in that range for (2). No restriction on the angles of the conjugates is needed.

## The cost of a transition

We use the [one-pair bounds (5) and (13)](one-pair-per-window-and-the-distribution-of-covered-positions.md#an-exact-sampling-law-and-two-lower-bounds),

~~~math
       \delta_b\ge\frac{m}{jb}\Psi_b,\qquad
       \Psi_b\gg\max\{w_j,1/(b w_j)\},\qquad
       w_j\ll T/(bQ).
~~~

As $1\le jb/m\le2$, this gives the first two terms of (1). We will need $w_{j+1}\ll T/(bQ)$ as well. Indeed the same Gaussian estimate gives, for all positive integers $l$,

~~~math
       \ln\mathbb E_\xi e^{cqW}\le m/b,\qquad
                   D_l\le e^{m/b} l!/(cq)^l                           \tag{4}
~~~

with absolute $c>0$, also when $b=2$. In particular $D_{2j}^{1/(2j)}\ll j/q$. For $i=j+1$ use $D_i\ge b^{-i}$ by Jensen since $D_1=1/b$. Taking $l=i+\lceil iT\rceil$ and using log convexity gives

~~~math
     w_i\le(D_l/D_i)^{1/(l-i)}
        \le\frac l{cq}\left(\frac{e b l}{cq}\right)^{i/(l-i)}
        \ll \frac{T}{bQ}.
~~~

Here $l\ll(m/b)T$, $i/(l-i)\le1/T$ and $q\le m/2$ eventually.

For each frequency with $W>0$ we have

~~~math
               W+\frac{\overline{G(1-G)}}{W}
                    \gg \min\left(1,W+\frac b{m W}\right).           \tag{5}
~~~

Indeed if $W\ge1/4$ or $\max_y G_y\le3/4$, the left side is at least $1/4$ since $\overline G=W$. Otherwise $G$ passes from below $1/4$ to above $3/4$. Adjacent entries differ by at most $1/b$ by the moving average formula, so $\gg b$ entries lie between these levels. This proves (5) and gives $\delta_b\gg\sqrt{b/m}$. Also $\mathbb E_{\nu_j}W=w_{j+1}$, so $W\ll T/(bQ)$ on a set of tilted probability at least $1/2$. Using (5) on this set gives the last term of (1).

In particular (3) holds without any lift whenever $b^2\ge mT$. The same observation proves (2) for a run containing even one such size. We work below with $b^2\le mT$.

## A run of dyadic sizes

Define, also at size two,

~~~math
          X_b=\frac{Qb}{C_0}\|W_b\|_{j_b},\qquad
                      Q/C_0\le X_b\le1 ,
~~~

where the norms use the uniform frequency law. The lower bound follows from the mean $1/b$. For the upper bound use (4) with $l=j_b$ and choose an absolute $C_0\ge1$ sufficiently large.

For even $b$, a window mean is the average of the means on its halves. Thus $W_b\le W_{b/2}$ pointwise by convexity. Write $i=j_{b/2}$, either $2j$ or $2j-1$. Log convexity gives

~~~math
 \begin{aligned}
     b w_j
       &\le b\|W_b\|_i
           \left(\frac{\|W_b\|_i}{\|W_b\|_j}\right)^{j/(i-j)}
        \ll b\frac{\|W_{b/2}\|_i^2}{\|W_b\|_j}
        \ll \frac{X_{b/2}^2}{Q X_b}.
 \end{aligned}
~~~

The middle inequality uses $j/(i-j)\le1+1/(j-1)$ and the norm ratio at most $b$. Indeed $j\ge\sqrt{m/T}$ and $T\le\ln(em)$, so $b^{1/(j-1)}$ is bounded.

Consequently for an absolute $C_1$,

~~~math
          X_b\le C_1(\Psi_b/Q) X_{b/2}^2 .                           \tag{6}
~~~

With $P=\max_i\Psi_{b_i}$ and $X_{b_1/2}\le1$, iteration gives

~~~math
                  Q/C_0\le X_{b_k}\le (C_1 P/Q)^{2^k-1}.
~~~

This proves (2) in the remaining range for both quantities. The exponent in (6) implies doubly exponential decay of $X_b$ along any run on which $\Psi_b\le Q/(2C_1)$.

## Cutting at the middle start

For a list of $2j$ paired steps, sort by the starting positions in $[0,m)$, breaking ties by the original slot numbers. Let $K$ count the possible readings modulo $p$ of the first $j$ steps of this sorted list over all returning lists. Then

~~~math
                   D_{2j}\le \binom{2j}j K D_j^2 .                     \tag{7}
~~~

In fact for any prescribed set of $j$ slots and any prescribed reading $s$, the probability that these slots have reading $s$ and the rest have reading $-s$ is at most $D_j^2$. The two groups are independent before conditioning, and the Fourier transform $W^j$ of either sum is nonnegative, so zero is a most probable reading. Take a union bound over the possible choices of slots and readings. This version of the [prefix comparison](halving-a-cayley-return-by-exchanging-two-prefixes.md#exchanging-the-prefixes) needs no estimate on the number of labels at a single start.

By log convexity, (7), and then (4),

~~~math
          w_j\le(D_{2j}/D_j)^{1/j}
              \le 2 K^{1/(2j)}D_{2j}^{1/(2j)}
              \ll K^{1/(2j)}j/q .
~~~

Thus at every prime and for every cut count $K$ defined above,

~~~math
                    \Psi_b\gg Q K^{-1/(2j)}.                          \tag{8}
~~~

We finish by bounding $K$ under the hypotheses of (3).

## The readings at the cut for a unit

Let $\beta$ be the unit and take $b^2\le mT$ with $d\ln(4m)\le Aj$. Bounded $b$ in terms of $A$ is covered by $\Psi_b\gg b^{-1/2}$. For $b$ sufficiently large in terms of $A$, all returns in (7) lift to $\beta$. Indeed the log absolute norm of a nonzero native difference is at most

~~~math
                  d\ln(4j)+mH\le Aj+m/4<\ln p .
~~~

The last inequality uses $j\le2m/b$ and $\ln p\ge(m-1)\ln2$. The same argument lifts all ordinary binary equalities since their coefficients have total absolute value at most $m$.

Let $c$ be the start of the $`j`$th sorted step. Write $S$ for the native reading of the first $j$ steps and $R$ for the remaining reading, so $S+R=0$. Split off from $R$ the sum $Z$ of the terms whose exponent wrapped past $m-1$ when forming a position. These terms now have exponents in $[0,b)$ and all other terms of $R$ have exponents at least $c$. All terms of $S$ have exponents at most $c+b$. Thus for each conjugate $z$ the readings obey

~~~math
 \begin{aligned}
         |Z(z)|&\le 2j\max(1,|z|^b),
         \\ |z^{-c}(S(z)+Z(z))|&\le 4j\max(1,|z|^b).
 \end{aligned}
~~~

For the second line, at $|z|\ge1$ use the displayed sum $S+Z$. At $|z|<1$ use $-(R-Z)$ after removing the wrapped terms. Both $Z$ and $\beta^{-c}(S+Z)$ are algebraic integers since $\beta$ is a unit.

If an algebraic integer in the field has modulus at most $L_z\ge1$ at each embedding, with equal bounds on conjugate pairs, the number of possibilities is at most $C^d\prod_z L_z$. Indeed subdivide each real coordinate and each component of one embedding per complex pair into intervals of length $1/4$. Distinct integers in the same box would have difference of absolute norm below one. Since $c$ has at most $m$ choices and the two readings determine $S$ given $c$, we get

~~~math
                   \ln K\le\ln m+O(d\ln(4j)+bH).                      \tag{9}
~~~

It remains to check that the cost $bH$ is $O(j)$ in the full range $b^2\le mT$. We claim $H\ll QT$. Indeed the [one-column charge for ordinary powers (4)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber) gives a lower bound $\gg mH$ on the log binary count at the unit, since $\Phi_{\pi^2/2}(H)\gg H$ for $0<H\le1/4$. The log count agrees at the prime by the lift. On the other hand the [dissociated dimension estimate (7)](recovering-a-frequency-from-translates-of-a-large-exponential-sum.md#weighted-estimates-and-the-size-of-a-dissociated-subset) gives maximum dissociated size $O(q)$. The family of lexicographically first representatives of the binary sums can shatter only dissociated sets of positions. Otherwise a larger subword on such a set could be replaced by a smaller one with the same reading, contradicting minimality. The [shattering bound](the-first-crossing-of-a-positive-cayley-walk-and-disjoint-equal-sums.md#a-lower-bound-on-the-increase-of-the-normalized-moments) therefore gives log count $O(qT)$.

Consequently

~~~math
                    bH/j\le b^2 H/m\le TH\ll QT^2\ll1 .
~~~

Now (9) gives $\ln K\ll_A j$ and (8) gives (3) for the covered fraction and hence for the variance deficit. The bound still depends on $Q$. Excluding saturation across all scales requires further input when $Q$ tends to zero.
