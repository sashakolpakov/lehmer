# A single-prime error for band persistence and the return index

## Bounds before the prime limit

Let $0<s<\beta<1$ be fixed. Suppose a nontorsion algebraic unit $\theta$ of degree $d$ and log Mahler measure $H$ reduces to $x$ at an $n$-bit prime $p$. Put

~~~math
  V(u)=\sum_{i=0}^{n-1}e^{2\pi\mathrm i ux^i/p},\quad
  A=\{u\bmod p:sn\le |V(u)|\le\beta n\},\quad l=\lfloor(1-s)n\rfloor,
  \quad L=d\ln(2n).
~~~

Use either $`D=\{u\in A:x^l u\in A\}`$ or $`D=\{u:x^j u\in A\ (0\le j\le l)\}`$. Write $I(s)$ and $D(s)$ for the [band and persistence exponents](how-long-a-frequency-stays-in-the-band.md#a-test-with-one-orbit-and-one-starting-point) of this unit. Uniformly for sufficiently small positive $H$ and $L\le c_{s,\beta} nH$ with $c_{s,\beta}>0$ sufficiently small,

~~~math
 \boxed{\begin{aligned}
     \left|\ln(p/|A|)-nI(s)\right|&\ll_{s,\beta} L,
     \\ \left|\ln(|A|/|D|)-nD(s)\right|&\ll_{s,\beta} L .
 \end{aligned}}                                                       \tag{1}
~~~

For two independent ordered lists of $j$ uniform draws with replacement from the same powers write $R_j$ for the probability of equal sums. Let $k$ be the first positive integer with $R_{4k}\ge e^{-4k}$. For the [limiting index and gain](one-return-probability-determines-the-scale-of-every-band-energy.md#recovering-a-coefficient-and-locating-the-first-crossing) $`q_*,W`$ one has

~~~math
 \boxed{\begin{aligned}
                |4k-n q_*|&\ll L,
                \\ \left|\ln((2e)^{2k}R_k)-nW\right|&\ll L .
 \end{aligned}}                                                       \tag{2}
~~~

These statements require no restriction on the order of the image and no degree bound other than the displayed hypothesis. In particular, if $L\le c'_{s,\beta} nH^2$ for a sufficiently small positive constant, then at this very prime

~~~math
 \boxed{\displaystyle
       \ln\frac{|A|}{|D|}
                \asymp_{s,\beta} \ln((2e)^{2k}R_k)
                \gg_{s,\beta} \frac{k^2}{n}.}                        \tag{3}
~~~

Indeed $`q_*\sim H`$ and $D(s)\asymp_s W\gg_s H^2$ by the cited results. The estimate $\gg k^2/n$ still leaves open the required gain proportional to $k$.

## Coupling with a bounded total error

Let $O=\mathbb Z[\theta]$ and use real embedding space with one complex plane for each conjugate pair. The trace pairing is represented by a block matrix $J$ with real blocks one and complex blocks $`\mathop{\mathrm{diag}}(2,-2)`$. The character torus of $O$ is this space modulo the trace dual $O^\vee$. Write $F$ for multiplication by $\theta$ and $X_i(Y)$ for the unit complex number given by the character $Y$ at $\theta^i$. Use Haar probability on the torus.

We recall a short covering estimate. If a full rank lattice $\Lambda$ in dimension $d$ has Euclidean dual minimum $R$, its covering radius is at most $C d/R$. Indeed put $a=C_1\sqrt d/R$. Poisson summation for $\exp(-\pi|v|^2/a^2)$ on any translate of $\Lambda$ gives a sum between $1/2$ and $2$ times $a^d/\det\Lambda$. The nonconstant relative error is at most $\sum_{j\ge1}(2j+3)^d e^{-\pi a^2j^2 R^2}$ by packing the dual in annuli $[jR,(j+1)R)$. The same holds at $\sqrt2 a$. If all distances exceed $C_2 a\sqrt d$, comparison with the wider Gaussian contradicts the two estimates for large $C_2$.

Let $B_w$ scale each embedding by $\max(1,|\sigma\theta|^w)$. On $B_w^{-1}O^\vee$ the Euclidean dual is $B_w J O$. Its minimum is at least $e^{wH/d}$ by the integer norm of each nonzero element of $O$. Take

~~~math
                    G=G_n=\left\lceil 20d\ln(2n)/H\right\rceil .
~~~

Every torus point has a measurable lift $u+v$ with $u$ in the expanding space, $v$ in the remaining space, and
$|F^{-G}u|+|v|\le n^{-5}$, by nearest-point rounding in the scaled metric. Here and below take $n$ sufficiently large, as ensured by the parameter assumptions. The orthogonal block decomposition implies that all further negative iterates of $F^{-G}u$ and all forward iterates of $v$ satisfy the same bound.

Consequently, given any fixed number of consecutive pieces of a word of length at most $2n$, one can couple the following laws.

* The word of phases of a single Haar point.
* The concatenation of the corresponding words of independent Haar points.

Almost surely the sum of the absolute phase errors is $O(G)$, with constant depending only on the number of pieces. For two pieces with cut $a$ and independent points $Y_1,Y_2$ at their starts, lift $Y_2-F^aY_1=u+v$ as above and take the single point $Y=Y_1+F^{-a}u$. It is Haar since the difference lifted is independent of $Y_1$. At times before $a-G$ and from $a$ onwards the error is at most $2\pi d n^{-5}$ by the trace bound. At the other times use the trivial bound two. Join successively by this rule, using the next independent point at each step. This proves the estimate even for pieces shorter than $G$.

Two consequences will be used. One Haar word can be coupled to another Haar word approximating any fixed cyclic rotation of the first with $O(G)$ total error. Split into the two independent pieces and rejoin in the opposite order. Likewise two independent Haar words can be coupled to two independent Haar words approximating the exchange of suffixes at a fixed common cut. Split each into independent pieces before rejoining across the words. In each construction the couplings can be composed by conditioning on their shared marginal. These are comparisons for a **fixed** cut. When a useful cut depends on the words we first select a single cut at a cost in probability of a factor at most $2n+1$.

The prime frequencies are a further coupling costing $O(1)$ total error. For the reduction ideal $\mathfrak p$ the grid is $\mathfrak p^\vee/O^\vee$. The lattice $B_{2n}\mathfrak p^\vee$ has dual minimum at least $(p e^{-2nH})^{1/d}$, since the dual is $B_{2n}^{-1}J\mathfrak p$ and each nonzero ideal element has absolute norm at least $p$. Under $L\le c_{s,\beta} nH$ and small $H$, the covering radius is at most $n^{-5}$. Rounding in this metric gives a uniform point of the grid by translation invariance and changes each phase through time $2n-1$ by at most $2\pi d n^{-5}$.

## Log integrals and a central interval under the tilt

Put $U_j=\sum_{i<j}\Re X_i$, starting at zero, and $L_j(t)=\ln\mathbb E e^{t U_j}$ on the torus. Write $P(t)=\lim_j L_j(t)/j$ and $L_0(t)=0$. For $0\le j\le n$, $t\ge0$,

~~~math
                     |L_j(t)-jP(t)|\le C t G.                        \tag{4}
~~~

Indeed $|L_{2j}(t)-2L_j(t)|\le CtG_n$ by the two-piece coupling. Double repeatedly, using $G_{2^i n}$ at step $i$ and summing the errors with weights $2^{-i-1}$. Their weighted sum is $O(tG_n)$.

Let $\mathbb P_{j,t}$ be the tilt by $e^{tU_j-L_j(t)}$ and $m_j=L_j'(t)$ its mean. There are absolute constants with

~~~math
       \mathbb P_{j,t}(|U_j-m_j|\le C G)
                    \ge (2n+1)^{-3} e^{-C tG}.                       \tag{5}
~~~

Take two independent tilted words. With probability at least $(2n+1)^{-2}$ the first has sum at least $m_j-1$ and the second at most $m_j+1$. This follows by the mean and the range $[-j,j]$ in each case. As the cut moves from zero to $j$, the sum of the prefix of the first and the suffix of the second changes by at most two at a step. Some cut therefore has sum within two of $m_j$. Fix a cut attaining this with probability at least $(2n+1)^{-3}$.

Under the **untilted** two-word coupling that exchanges the suffixes, the two densities for the product tilt, evaluated before and after, differ by a factor at most $e^{CtG}$ since the total of both real sums changes by $O(G)$. The output first word has sum within $CG$ of $m_j$ on the indicated event. Integrate with the output density to get (5).

For an ordinary Haar word this gives probability at least

~~~math
      \exp\big(L_j(t)-tm_j-O(tG+\ln(2n))\big)                        \tag{6}
~~~

for the same central interval. At the same cost, with adjusted constants, one can also require every prefix of length $i$ to have real sum at least $i m_j/j-CG$. Indeed cyclically rotate after a minimum of the partial sums of the real entries minus their empirical mean. All rotated partial sums are at least their length times that mean. Fix a rotation by pigeonholing over at most $j$ choices and use the Haar rotation coupling. The analogous one-sided lower bound for every suffix follows by rotating after a maximum of the same centered partial sums. These assertions concern $j>0$.

## Probability of staying in the band

For a single reading the cost is $I(s)=\sup_{t\ge0}(st-P(t))$. For two endpoint readings and for all intervening ones the predicted cost is

~~~math
         C(s)=I(s)+D(s)=\sup_{z\ge0}
                        \{2sz-sP(2z)-2(1-s)P(z)\}.                   \tag{7}
~~~

For upper probability bounds rotate each required endpoint by a phase from a mesh of spacing $1/n$. The loss in projection is $O(1)$ and there are $O(n^2)$ choices. Phase removal in exponential moments is valid on the grid by positivity of the Fourier expansion. Use (4) and the coupling to estimate the unrotated moments. For two endpoints use the three independent pieces of lengths $l,n-l,l$ with respective tilts $z,2z,z$. Replacing $l/n$ by $1-s$ costs $O(z)$ in the log integral. Thus the upper bounds are $\exp(-nI(s)+O_{s,\beta}(L))$ and $\exp(-nC(s)+O_{s,\beta}(L))$. Indeed all optimizing tilts in these upper bounds are $O_s(H)$ by $P(t)\ge t-H$, and $HG=O(L)$.

For the lower probability bound on one real-part tail, choose a fixed large constant $K$ and a tilt with
$L_n'(t)=sn+KG$. This is possible at $0<t\le C_s H$. The derivative starts at zero, is continuous, and at the upper endpoint is at least $L_n(t)/t\ge n(1-H/t)-CG$ by (4). Choose the constants $C_s$ large and $c_{s,\beta}$ small after $K$. Apply (6) and round to the grid. The resulting probability is at least $\exp(-nI(s)-O_s(L))$.

For persistence instead choose $0<z\le C_s H$ so that

~~~math
               L_{n-l}'(2z)+L_l'(z)=sn+K G .
~~~

The same argument proves existence. On the first piece of length $l$ require the suffix version of (6) at tilt $z$, on the middle piece require (6) at tilt $2z$, and on the last require the prefix version at tilt $z$. Every sliding window of length $n$ includes the middle piece and a suffix and prefix of combined length $l$. Its real sum is at least $sn+(K-O(1))G$, even after joining and rounding. Take $K$ larger than all these absolute error constants. By independence before joining the probability is at least

~~~math
 \begin{aligned}
  &\exp\left(L_{n-l}(2z)+2L_l(z)-2z(sn+KG)-O_s(L)\right)
  \\ &\hspace{35mm}\ge \exp(-n C(s)-O_s(L)).
 \end{aligned}
~~~

The cost for one modulus to reach the upper cutoff is at least $n I(\beta)-O_\beta(L)$ by the single-reading upper probability bound. Even after a union bound over all $l+1$ shifts this is negligible. Indeed $I(\beta)=(\beta+o(1))H$ while $I(s)\le C(s)=(s+o(1))H$, by the fixed-unit estimates as $H$ decreases. Take $c_{s,\beta}$ sufficiently small. This proves (1).

## Locating the integer return index

With $a=2j/n$ in $[H/4,3H]$, define

~~~math
          b(a)=\min_{0\lt v\le1}\{I(v)-a\ln v\}
               =\sup_{z>0}\{a-a\ln(a/z)-P(z)\}.
~~~

The identity follows by the tangent inequality for $\ln v$ and equality at a maximizing $z$. In detail such a $z$ exists, and $v=a/z$ belongs to the subgradient of $P$ at $z$, so $0<v\le1$ and $I(v)=zv-P(z)$. We use the left limit for $I(1)$. Also $z\le a+H$ since $a/z\ge P(z)/z\ge1-H/z$.

We claim uniformly on the indicated interval

~~~math
                    -\ln R_j=n b(a)+O(L).                            \tag{8}
~~~

By orthogonality $R_j=\mathbb E|V/n|^{2j}$ on the prime. For the upper bound on $R_j$, take the maximizing $z$, use $a\ln v\le zv-a+a\ln(a/z)$ at $v=|V|/n$, and apply the rotation mesh bound with (4). For the other direction choose $z>0$ by $zL_n'(z)=na$. Such a $z$ exists with $a\le z\le 10H$ by continuity and $L_n'(z)\ge L_n(z)/z\ge n(1-H/z)-CG$. On the event in (6) we have $|V|/n\ge a/z-O(G/n)$ after rounding. Since $a/z\ge1/40$, the error in the log power is $O(n aG/n)=O(L)$ for sufficiently small $c_{s,\beta}$. Multiplying by the probability in (6) gives

~~~math
      \ln R_j\ge n(P(z)-a+a\ln(a/z))-O(L)
                              \ge -n b(a)-O(L).
~~~

This proves (8).

The [limiting crossing](one-return-probability-determines-the-scale-of-every-band-energy.md#recovering-a-coefficient-and-locating-the-first-crossing) $`q_*\sim H`$ solves $`b(2q_*)=q_*`$. For $q\ge H/2$,

~~~math
             H-P(H)\le b(2q)\le H,
~~~

by $I(v)\ge Hv-P(H)$ and $-\ln v\ge1-v$ for the lower bound and $v=1$ for the upper bound. Since $b$ is concave and nondecreasing, the slopes of $q\mapsto b(2q)$ on $q\ge3H/4$ are at most $4P(H)/H=o(1)$. Thus $b(2q)-q$ decreases there with slope at most $-1/2$ at small $H$. Test $R_{4j}$ with $4j/n$ within $4/n$ of $`q_*\pm C' L/n`$ with large $C'$. Both tests are inside $[3H/4,3H/2]$ for small enough $c_{s,\beta}$. Equation (8) gives opposite strict signs for the crossing, and monotonicity of $R_{4j}^{1/(4j)}$ puts $4k$ within $O(L)$ of $`n q_*`$. The slopes of $b(a)$ for $a\ge H/4$ are at most four by concavity and $0\le b\le H$. Use (8) again at $j=k$ and $`W=(q_*/2)(1+\ln2)-b(q_*/2)`$ to get the other assertion in (2).

In particular, if a real conjugate has modulus $e^H$, at a **single prime** the estimates give

~~~math
 \begin{aligned}
       \ln(|A|/|D|)&=(1-s)nH^2/8+O_{s,\beta,\epsilon}(nH^{3-\epsilon}+L),
       \\ \ln((2e)^{2k}R_k)&=nH^2/8+O_\epsilon(nH^{3-\epsilon}+L).
 \end{aligned}
~~~

The second line uses the [critical return calculation](the-critical-pressure-from-the-return-at-one-quarter-of-the-crossing.md#a-real-conjugate-carrying-all-the-expansion). No hypothetical small unit is needed for the coupling or the finite error bounds. The estimates do not rule out units of arbitrarily small positive log measure.
