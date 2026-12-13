# Which zeros of the random-map polynomial count ordinary subset sums?

Let $p$ be a prime, $y$ a nonzero residue, and $n\ge1$ with $y^n\ne1$. Let $S_n$ be the set of ordinary binary sums of the first $n$ powers of $y$, with fair-bit law $\mu$. In layer $j$, independently for each vertex $v$ and layer, choose the arrow $v\mapsto yv+B_{j,v}$ by a fair bit. Write $X$ for the number of fixed points of the composite map and put $P(t)=\mathbb E(1-t)^X$. Count the complex zeros of this polynomial with multiplicity.

If $R$ is the smallest modulus of a zero and $M=\max_x\mu(x)$, then $R$ is itself a positive real zero and

$$
 \frac1{enM}\le R\le\frac1M,\qquad
 \#\{\zeta:P(\zeta)=0,\ \Re\zeta>0,\ R\le|\zeta|\le2|S_n|\}\ge\frac{1}{2enM}.
$$

Here $P$ is the fixed-point generating polynomial of the random composition. The affine transition matrix has a different spectrum. Its first reciprocal moment is exactly one even when every individual summand tends to zero. A convergent fractional-moment integral further selects the fixed sector $|\arg t|<\pi/3$ in (4).

## Reciprocal moments from collisions at specified stages

Write $C_r=\sum_x\mu(x)^r$, and $a_r=\sum_{P(\zeta)=0}\zeta^{-r}$. For every integer $r\ge2$,

$$
 C_r\le a_r\le \frac{r^{r-2}}{(r-1)!}\,n^{r-1}C_r\le (en)^{r-1}C_r.                 \tag{1}
$$

Thus the statistic $-\ln a_r/(r-1)$ recovers the Rényi entropy $-\ln C_r/(r-1)$ to within $\ln(en)$, uniformly in the order $r$.

Each tape of $n$ chronologically ordered bits has a unique closed starting vertex. Indeed its displacement from $y^n v$ is its binary polynomial in reverse chronological order. Its start has the endpoint law scaled by $(1-y^n)^{-1}$. Denote this scaled law by $\nu$. Cyclic rotation of a uniform tape shows that its occupied vertex has law $\nu$ at each specified stage. Join two distinct tapes by an edge when their closed trajectories meet at the same stage. A family can occur together exactly when it is independent in this graph. Distinct trajectories meeting in one layer of a realized composition would agree at every subsequent layer and, by closure, around the entire cycle. For an independent set $I$, the required bits lie at disjoint layer-vertex pairs and the occurrence probability is $2^{-n|I|}$. Consequently,

$$
 P(t)=\sum_{I\ {\rm independent}}(-2^{-n}t)^{|I|},\qquad P'(0)=-1,\qquad \deg P\le |S_n|.
$$

For $r$ independent uniform tape labels, form their meeting graph $G$ on $r$ indices, including edges between indices carrying equal labels. For a simple graph on $r$ vertices set

$$
 B(G)=(-1)^{r-1}\sum_{F\subseteq E(G)\, :\, ([r],F)\ {\rm connected}}(-1)^{|F|}.
$$

The exponential formula gives $(r-1)!a_r=\mathbb E B(G)$. In detail, $[t^k]P(t)$ is $(-1)^k/k!$ times the probability of no pairwise meetings. Expand the product of the pairwise nonmeeting indicators by inclusion-exclusion. Each resulting labeled graph factors in expectation over its connected components. Taking the formal logarithm therefore keeps precisely the connected spanning edge sets. Finally $a_r=-r[t^r]\ln P(t)$. This is the connected-graph expansion for the independence polynomial. [Scott and Sokal](https://arxiv.org/abs/cond-mat/0309352)

The quantity $B(G)$ is the sign-adjusted linear coefficient of its chromatic polynomial. It vanishes for disconnected graphs, is nonnegative, and is bounded by the number of spanning trees. The last two assertions follow by deletion and contraction, simplifying parallel edges for the chromatic polynomial while retaining their multiplicities for the tree upper bound. On a complete graph $B(K_r)=(r-1)!$. When all $r$ starts agree, which has probability $C_r$, the graph is complete. This proves the lower bound.

For the upper bound take a labeled tree and prescribe one meeting stage on each of its edges. The probability of all these meetings is at most $C_r$, even if stages repeat. To see this, first draw a root tape uniformly. Moving outwards, draw each child's tape conditional on it having its parent's vertex at the stage prescribed for that edge. Under this joint law each tape still has the uniform marginal, by induction and the common stage law $\nu$. On the tuples satisfying the constraints the original independent law is the new law times $\prod_e\nu(v_e)$, where $v_e$ is the prescribed shared vertex. Hölder's inequality with $r-1$ factors bounds its expectation by $\sum_v\nu(v)^r=C_r$. Summing over $r^{r-2}$ trees and $n^{r-1}$ stage assignments proves (1).

## A count in one half-annulus

The logarithmic derivative $-P'/P=\sum_{r\ge1}a_r t^{r-1}$ has radius $R$. Since $C_r^{1/r}\to M$, (1) and Cauchy–Hadamard give the bounds on $R$. Positivity of the coefficients makes $R$ a singularity on the positive real axis by Pringsheim's theorem. In fact it is the unique smallest-modulus location for a signed independence polynomial, though its multiplicity can exceed one. [Csikvári, Lemma 2.1 and Theorem 1.1](https://csikvarip.web.elte.hu/independence_polynomial_uniqueV2.pdf)

Since $a_1=1$, the real parts of the reciprocals sum to one. Zeros beyond radius $2|S_n|$ contribute at most $1/2$ in absolute value since $\deg P\le |S_n|$. The positive real contributions inside that radius must supply at least $1/2$, and each is at most $1/R$. This gives at least $R/2$ zeros in the indicated right half-annulus. At the original width $n=\lfloor\log_2p\rfloor$, at least one dyadic subannulus carries their count divided by $O(1+\ln p)$, since $R\ge1/(en)$ and $|S_n|\le p$.

At the original width, Lehmer's conjecture is therefore equivalent to the existence of an absolute $\delta>0$ and a density-one set of primes such that every $y$ of order greater than $p^{1/3}$ gives at least $p^\delta$ zeros in the right half-plane between radii $p^\delta$ and $2p$. For one direction, every zero counted contributes one to the degree, and $|S_n|\ge\deg P$. For the other, exponentially large support forces a dissociated set of $b\gg n$ physical positions by Sauer–Shelah applied to the lexicographically first representatives. A shattered set is dissociated since an equivalent, lexicographically smaller assignment could replace a later assignment on those sites. Conditioning on the remaining bits gives $M\le2^{-b}$, and a slight decrease in $\delta$ pays the factor $2en$. Without assuming Lehmer, the established bound $b\gg n(\ln\ln n/\ln n)^3$ gives a stretched-exponential count uniformly over those multipliers at every sufficiently large prime. The fixed-exponent count remains open. [Prime-field equivalence](https://arxiv.org/pdf/1810.13363#page=3) · [Original-width dissociation estimate](how-the-shortest-relation-controls-binary-collisions-and-closed-walk-meetings.md)

## Higher moments in angular sectors

Let $b$ be the number of sites in any dissociated subset. A direct estimate on the largest endpoint fiber gives

$$
 C_r/M^r\ge (1+2^{-r})^b.                                                  \tag{2}
$$

Take an endpoint $x$ of mass $M$. On the $b$ sites choose independent fair signs, specifying a permissible flip from zero to one or from one to zero. For fixed signs the offsets obtained by using each possible subset $A$ of flips are distinct, by dissociation. Among words in the fiber of $x$, let $h_A$ be the fraction on which all specified flips in $A$ are permissible. Flipping injects these words into the corresponding translated fiber. Thus $C_r/M^r\ge\sum_A h_A^r$. Over the independent signs, $\mathbb E h_A=2^{-|A|}$. Jensen and the binomial theorem give (2).

Writing $N(T)$ for the number of zeros in the closed disk of radius $T$, we have $N(T)\le eT$. Indeed, the absolute coefficient of $t^k$ is at most $1/k!$, so $|P(t)|\le e^{|t|}$ and Jensen's formula on radius $eT$ gives the bound. Integrating $N(t)$ against $rt^{-r-1}$ bounds the absolute reciprocal tail above $T$ by $erT^{1-r}/(r-1)$. Put $T_r=(4e/C_r)^{1/(r-1)}$. For $r\ge2$ at least $C_r/2$ must then come from the positive real contributions to $a_r$ inside $T_r$. Those contributions lie in the sectors $\cos(r\arg\zeta)>0$. The number of zeros in these sectors between $R$ and $T_r$ is at least

$$
 \frac{C_r R^r}{2}\ge \frac{(1+2^{-r})^b}{2(en)^r}.
$$

For each fixed order the bound grows exponentially in $b$ once $\ln n=o(b)$. Already for the injective multiplier $y=2$ at the original width, distinct tapes have different vertices at every common stage. Then $P(t)=(1-2^{-n}t)^{2^n}$, so counting multiplicities is essential.

## A convergent integral selects a single angular sector

There is a centered sector of opening $120$ degrees with an outer radius determined by the ordinary collision law. Its proof uses a real integral of the logarithm of a polynomial. For real $1<s<2$, set $C_s=\sum_x\mu(x)^s$, and write $\lambda=1/\zeta$ for the reciprocals of the zeros. Use principal powers. Then

$$
 \sum_\lambda \Re(\lambda^s)
  =\frac{s\sin(\pi(s-1))}{\pi}
     \int_0^\infty\frac{t-\ln P(-t)}{t^{s+1}}\,dt
  \ \ge\ C_s.                                                         \tag{3}
$$

Every independent family contains at most one tape with a given start. Summing its positive weights gives $0<P(-t)\le\prod_v(1+t\nu(v))$ on the positive real axis. Thus no $\lambda$ is on the negative real ray. Since $P(0)=1$ and $\sum\lambda=1$, the numerator of (3) is $O(t^2)$ at zero and $O(t)$ at infinity. For a positive real $\lambda$, a substitution followed by integration by parts gives

$$
 \int_0^\infty [t\lambda-\log(1+t\lambda)]t^{-s-1}\,dt
 =\frac{\pi\lambda^s}{s\sin(\pi(s-1))}.
$$

The identity extends analytically to $\lambda\in\mathbb C\setminus(-\infty,0]$ by locally uniform domination at both ends of integration. The principal logarithms of conjugate factors pair to give the ordinary real logarithm of $P(-t)$. Summing the identity and applying the product bound proves (3), using $\sum\nu(v)=1$ and the same integral at each positive $\nu(v)$.

At $s=3/2$ the real part of $\lambda^s$ is positive precisely for $|\arg\zeta|<\pi/3$. The Jensen tail estimate for the actual zeros gives $\sum_{|\zeta|>T}|\zeta|^{-3/2}\le3e/\sqrt T$. Taking $T=(6e/C_{3/2})^2$ therefore gives

$$
 \#\{\zeta:R\le|\zeta|\le (6e/C_{3/2})^2,\ |\arg\zeta|<\pi/3\}
 \ge \tfrac12 C_{3/2} R^{3/2}
 \ge \frac{(1+2^{-3/2})^b}{2(en)^{3/2}}.                               \tag{4}
$$

Indeed the flip-and-Jensen proof of (2) works for every real $s\ge1$. Also $C_{3/2}\ge |S_n|^{-1/2}$, so this outer radius is at most $36e^2 |S_n|$. Formula (4) gives a fixed-sector version of the Lehmer criterion above, replacing the outer radius $2p$ by $36e^2p$. Exponentially large support gives linearly many dissociated sites and hence, after decreasing the exponent, at least $p^\delta$ zeros of radius at least $p^\delta$ in this sector. The converse again follows from the degree. Without a uniform linear lower bound for those sites the integral gives the same stretched-exponential guarantee unconditionally.

## At order one the integral recovers Shannon entropy

Put $I(t)=P(-t)$, and let $h=-\sum_v\nu(v)\ln\nu(v)$. A single nonnegative real integral of the unmarked fixed-point polynomial satisfies

$$
 \begin{aligned}
 \mathcal H(P)
   &=\int_0^\infty \frac{\ln I(t)-\ln(1+t)}{t^2}\,dt
     =-\sum_\lambda \Re(\lambda\operatorname{Log}\lambda),\\
 h-O\!\left(\sqrt{h\ln(2n)}+\ln(2n)\right)
   &\le \mathcal H(P)\le h.                                             \tag{5}
 \end{aligned}
$$

The subtraction uses only $P'(0)=-1$. Singletons in the independent-set expansion give $I(t)\ge1+t$, and its constant and linear coefficients give convergence at zero. Polynomial growth gives convergence at infinity. Integrating $[\operatorname{Log}(1+t\lambda)-\lambda\ln(1+t)]/t^2$ by parts gives $-\lambda\operatorname{Log}\lambda$ on the same slit plane, proving the identity. The upper bound follows by comparing $I(t)$ with the product of the start cliques and applying the same identity to the positive masses $\nu(v)$.

For the lower bound, let $d_i$ be the probability of meeting a fixed tape $i$ at any stage, including identical tapes, and $w_i=2^{-n}$. On independent families $J$, give each family probability proportional to $\prod_{j\in J}tw_j$. Differentiating the partition polynomial gives $I'/I=\sum_i w_i\Pr(J\cap N[i]=\varnothing)$, where $N[i]$ includes $i$. A label $j$ is occupied with probability at most $tw_j$. A union bound yields $1-I'/I\le\sum_i w_i\min(1,td_i)$. Integrate by parts in (3) to obtain, for $1<s<2$,

$$
 C_s\le \sum_\lambda\Re(\lambda^s)
   \le k(s)\sum_iw_i d_i^{s-1}
   \le k(s)nC_s,\qquad
 k(s)=\frac{\sin(\pi(s-1))}{\pi(s-1)(2-s)}.                            \tag{6}
$$

The last inequality follows from $d_i\le\sum_{j=0}^{n-1}\nu(v_{i,j})$, subadditivity of the power $s-1$, and identical stage marginals. At $s=1$ the middle upper bound is an equality in the limit and $k(1+u)=1+u+O(u^2)$. Taking right derivatives yields $\mathcal H(P)\ge-1-\sum_iw_i\ln d_i$. In particular $\mathcal H(P)\ge-\ln C_2-\ln n-1$, by Jensen and the stage union bound.

To recover $h$ itself, a uniform tape satisfies $\ln d_i\le\ln n+\max_j\ln\nu(v_{i,j})$. Each $F_j=-\ln\nu(v_{i,j})$ has the endpoint information law. The fair-bit information bound gives $\ln\mathbb E e^{\theta(h-F_j)}\le h\theta^2/(1+\theta)$ for $0<\theta\le1$. The expectation of $\max_j(h-F_j)$ is thus at most $(\ln n)/\theta+h\theta/(1+\theta)$ by bounding the exponential of a maximum by the sum. Taking $\theta=\min(1,\sqrt{\ln(2n)/h})$ proves (5). Since $h\gg n(\ln\ln n/\ln n)^3$ at every eligible multiplier, the integral equals $(1+o(1))h$ there. A fixed positive lower bound on $\mathcal H(P)/n$ with the original density-one and all-multiplier quantifiers would settle Lehmer. [Fair-bit information inequality, equation (1)](concentration-and-decoding-for-two-geometrically-shifted-binary-words.md)

## Positive real zeros at reductions of a fixed algebraic unit

Fix a nontorsion algebraic unit $\alpha$ of degree $d$ with $0<H=\ln M(\alpha)<\ln2$, where $M(\alpha)$ denotes Mahler measure. At all sufficiently large primes admitting a reduction $\alpha\mapsto y\in\mathbb F_p$ with $y^n\ne1$ and $n=\lfloor\log_2p\rfloor$,

$$
 \frac{|S_n|}{n^{O_\alpha(1)}}\le
 \#\{\zeta:P(\zeta)=0,\ 1/(enM)\le\zeta\le 2^n,\ \zeta\in\mathbb R\}
 \le |S_n|.
$$

Color each tape by its binary polynomial evaluated in $\mathbb Z[\alpha]/(\alpha^n-1)$. Two trajectories meeting at the same stage have equal cyclically rotated word values at $y$. These rotated values are equal at $\alpha$ as well. Otherwise their signed difference has nonzero integral norm at most $n^d e^{(n-1)H}<p$, although reduction at $y$ would make its norm divisible by $p$. Cyclic rotation acts modulo $\alpha^n-1$ by a power of the unit $\alpha$. Hence a meeting forces equal colors. The independence polynomial factors over the nonempty colors. In the variable $u=2^{-n}t$ every nonempty color graph has a positive zero at most one by the smallest-root theorem for independence polynomials, giving one positive zero at most $2^n$ per factor. [Csikvári, introduction and Theorem 1.1](https://csikvarip.web.elte.hu/independence_polynomial_uniqueV2.pdf)

Let $D_n=|N_{\mathbb Q(\alpha)/\mathbb Q}(\alpha^n-1)|$. At the conjugates off the unit circle the sum of logarithms is $nH+O_\alpha(1)$. Each conjugate $z$ on the unit circle satisfies $|z^n-1|\gg_\alpha n^{-C_\alpha}$ by the linear-forms-in-logarithms bound. Consequently $\ln D_n\ge nH-O_\alpha(\ln(2n))$. Choose $m=n-\lceil K_\alpha\ln(2n)\rceil$ so that $m^d e^{(m-1)H}<D_n$. Two distinct native $m$-word values cannot have the same color, since the norm of their difference would be a positive multiple of $D_n$ in absolute value. The original-width norm transfer identifies native and modular endpoint counts at both widths. Pad $m$-words by leading zero coefficients, and use $|S_n|\le2^{n-m}|S_m|$. This proves the stated lower bound. Its polynomial loss and the threshold prime depend on the unit. [Baker and Wüstholz, *Logarithmic forms and group varieties*](https://doi.org/10.1515/crll.1993.442.19) · [Fixed-unit periodic norm estimate](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md)

For a fixed real Salem number $1<\alpha<2$ this gives $\ln \#\{\text{positive real zeros in the interval}\}=n\ln\alpha+O_\alpha(\ln n)$. In the real embedding the native set has maximum gap at most one: the recurrence adjoining a translate by $\alpha^j$ preserves this property because $\alpha^j\le1+\sum_{i<j}\alpha^i$. Its diameter is of order $\alpha^n$. For the upper bound, all differences have reciprocal conjugate of bounded absolute value and neutral conjugates of absolute value at most $n$. The integral norm therefore separates distinct real sums by at least $c_\alpha n^{-(d-2)}$. These two bounds give the support exponent and the claimed count.

There is also a bound recording the neutral conjugate angles explicitly. Write $u$ for their number, counting conjugates separately, and $Q_n=\prod_{|z|=1}|1-z^n|$. At most $O_\alpha(n^u/Q_n)$ distinct endpoints have one color. Indeed, fix one word value $W_0$ in a color and divide each difference $W-W_0$ by $\alpha^n-1$. The quotients belong to $\mathbb Z[\alpha]$. Geometric summation bounds each off-circle coordinate by $O_\alpha(1)$ and the neutral coordinate at $z$ by $n/|1-z^n|$. Partition the real coordinates and the real and imaginary parts of conjugate pairs into boxes of side $1/3$. Each box contains at most one quotient by integral norm separation, and each neutral radius is at least $n/2$. Therefore one obtains at least $c_\alpha |S_n|Q_n/n^u$ positive real zeros. For a unit with no neutral conjugates this is a constant fraction of support.

For $1<\alpha<\sqrt2$ Salem, the earlier fixed-unit binary covering theorem has a further consequence. Every color of $\mathbb Z[\alpha]/(\alpha^n-1)$ occurs for all sufficiently large $n$. Indeed its completion bound asks for $\alpha^{2h}h^{d-2}\ge C_\alpha D_n$ to cover the quotient in width $2h+1$. With $h=\lfloor(n-1)/2\rfloor$ this follows from $D_n\ll_\alpha\alpha^n$ and $d>2$. Thus the polynomial has at least $D_n$ positive real zeros in the stated interval. [Fixed-unit covering theorem and its completion bound](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#completing-an-arbitrary-residue-class)

The same covering bound places a zero from *every* color closer to the origin when a power of the fixed Salem number is still below $\sqrt2$. Fix an integer $q\ge1$ with $\gamma=\alpha^q<\sqrt2$. The powers of distinct conjugates of $\alpha$ remain distinct: a coincidence would, after an embedding carrying one of the conjugates to $\alpha$, imply another conjugate of absolute value $\alpha$. Thus $\gamma$ is Salem of the same degree and $O'=\mathbb Z[\gamma]$ has finite index in $O=\mathbb Z[\alpha]$. With $J=(\alpha^n-1)O$, the ideal $J\cap O'$ has index at most $D_n$. The $\lceil n/q\rceil$ sites on the progression $0,q,2q,\ldots$ cover $O'/(J\cap O')$ by the same completion bound at $\gamma$, since $\gamma^{\lceil n/q\rceil-O(1)}n^{d-2}\gg_{\alpha,q}D_n$ for large $n$.

A fixed finite set of positions outside that progression represents every coset of $O/O'$. Indeed the powers $1,\alpha,\ldots,\alpha^{d-1}$ generate $O$ additively, and multiplication by the unit $\gamma$ acts periodically on the finite additive quotient. Every nonzero generator coset therefore recurs on arbitrarily many distinct positions outside the progression, allowing positive representatives of all coefficients modulo the additive exponent. Set all bits outside these reserved positions and the progression arbitrarily. Choosing the reserved bits and then the progression bits reaches any prescribed color. Thus each color has at least $2^{(1-1/q)n-O_{\alpha,q}(1)}$ tapes. Its endpoints number at most $O_\alpha(n^u/Q_n)$ by the box bound. Some endpoint in that color therefore has mass at least $c_{\alpha,q}2^{-n/q}Q_n/n^u$. Its tapes form a clique. The first positive zero of a signed independence polynomial can only decrease on enlarging an induced graph, by the deletion recurrence, so each color contributes a positive zero at most $C_{\alpha,q}2^{n/q}n^u/Q_n$. In particular, if $\alpha^2<\sqrt2$, all $D_n$ colors contribute at radius $2^{n/2}n^{O_\alpha(1)}$.

## Finite checks

Exact independent-set recurrences checked (1) for $2\le r\le16$ on all 218 choices with $p\in\{3,5,7,11,13,17,19\}$, $2\le y<p$, $1\le n\le4$ and $y^n\ne1$. The 3,270 comparisons used integer coefficients and Newton sums. For $p=17$, $y=3$ and $n=4$ the polynomial is, with $u=t/16$,

$$
 P(t)=(1-u)^6(1-10u+33u^2-44u^3+24u^4-2u^5).
$$

The quintic has three real zeros by Sturm's theorem (the variations at the two infinities are four and one), so conjugate nonreal zeros genuinely occur at the original width. At order $3/2$, quadrature in (3) and the reciprocal roots both give $0.3710409355352994$ to the digits displayed. The endpoint moment is $0.2888325214724777$. The nonnegative entropy integral (5) and its zero expression both give $2.118236563383373$.
