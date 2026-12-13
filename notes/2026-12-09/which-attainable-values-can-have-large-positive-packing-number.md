# Which attainable values can have large positive packing number?

For a power window with any prescribed signing, let $S_n$ be its binary support. At $y\in S_n$ let $R^*_n(y)$ be the maximum weight of a fractional matching among all nonempty representations of $y$. A nonnegative weight on each representation is allowed if the total through every site is at most one. Let $R_n(y)$ count the maximum number of pairwise disjoint representations. Row sizes here may vary; all upper bounds therefore cover a fixed cardinality too. If the family is empty, assign both quantities zero.

## Uniformly chosen attainable values

Let $\beta$ be a fixed Salem number of degree $d$, $H=\ln\beta$, and suppose $k\ge2$ is an integer with $\beta^k<\sqrt2$. For every real $r\ge1$,
$$
 \limsup_{n\to\infty}\Pr_{y\,\mathrm{uniform\ on}\ S_n}[R_n^*(y)\ge r]
       \le\min\{1,C_k r^{-d}\},\qquad C_k=(1-1/k)^{-(d-2)}.               \tag{1}
$$
The bound is uniform over the site signing, even if selected anew at each width.

Indeed let $B_n$ denote the convex hull of the full binary support in the Minkowski embedding of $O=\mathbb Z[\beta]$. If a fractional packing has weight at least $r$, scale the weights to sum to $r$ and add its weighted representation vectors. Each resulting coefficient belongs to $[0,1]$ and the value is $ry$. Hence all such $y$ belong to $O\cap r^{-1}B_n$. Centering the exponent interval multiplies everything by a unit. After dividing the two real coordinates by their corresponding extreme powers and the $d-2$ neutral coordinates by $n$, the unsigned hull converges in Hausdorff distance to a full-dimensional convex body. Its lattice fundamental cell diameter tends to zero in these coordinates. Any signing translates the hull by an order element and preserves $|S_n|$. For fixed $r$ the rescaled shrunken hull has $[r^{-d}+o(1)]|O\cap B_n|$ lattice points, uniformly in its translation, by inner and outer parallel-body counting. The native occupancy lower bound is $(1/C_k-o(1))|O\cap B_n|$ for the unsigned support. These estimates prove (1). [Native occupancy and convex-body limit, (1)–(2)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-order-points-inside-the-salem-binary-zonotope-are-represented.md)

For **ordinary positive** rows the packing weight is bounded above independently of $n$ by $\beta/(\beta-1)$ at every nonzero endpoint. Thus integrating (1) and, separately, summing it over integer $r\ge2$ gives
$$
 \limsup_n\mathbb E_{S_n}R^*_n(y)\le\frac d{d-1}C_k^{1/d},\qquad
 \limsup_n\mathbb E_{S_n}(R_n(y)-1)_+\le C_k(\zeta(d)-1).                \tag{2}
$$
The first estimate follows by integrating $\min(1,C_kr^{-d})$ from zero to infinity. The width limit is taken first at each fixed source. As $H\to0$ take $k=\lceil\ln(2)/(2H)\rceil-1$. The first bound in (2) is $1+2H/\ln2+O(H^2+1/d)$ and the second is at most $\exp[-(\ln2-O(H))d+O(1)]$. [Positive-real packing bound](how-many-disjoint-positive-representations-can-share-one-value.md#from-a-fiber-to-a-fractional-matching)

## Multiples of a fair binary endpoint

For the ordinary unsigned Salem window assume $1<\beta<\sqrt2$. Write $q=\beta^{-1}$, take independent fair bits $B_j$, and put
$$
 U_q=(1-q)\sum_{j\ge0} B_jq^j .
$$
For fixed $r\ge1$ integral and a fair full-word endpoint $Y_n$, there is an exact limit
$$
 \lim_{n\to\infty}\Pr[\,jY_n\in S_n\text{ for }1\le j\le r\,]
                      =\Pr[U_q\le1/r]^2 .                                \tag{3}
$$
The probability with the additional requirement of $r$ disjoint representations is bounded above by this limit: uniting any $j$ of the representations shows all these multiples belong to the same support. For $r=2$ the right side of (3) is exactly $1/4$. For $r>2$ it is at most $\exp[-4(1/2-1/r)^2(1+q)/(1-q)]$ by Hoeffding on the independent geometric digits at both ends.

Here are details of the native interior used for the converse. On the centered sites $[-l,u]$ with $l=\lfloor n/2\rfloor$, $u=n-1-l$, normalize the two real coordinates by $\beta^u,\beta^l$ respectively. Their maximal binary sums tend to $D=(1-q)^{-1}$. For every compact subinterval of $(0,D)$ in each normalized real coordinate, all order points with those two coordinates in the prescribed intervals and with neutral norm $o(n)$ are eventually represented. To see this, the original symmetric-window theorem supplies constants $C,b,c>0$ such that on $[-m,m]$ every order point with real coordinates within $b\beta^m$ of $C\beta^m$ and neutral norm at most $cm$ is represented. Trim $J$ sites or $J+1$ at either end of the centered interval, leaving $[-m,m]$, with $J$ fixed and large. At the expanding end there are $J'=u-m$ free digits and their native weights are $\beta^{m+1}$ times $1,\ldots,\beta^{J'-1}$ (successive powers). For a normalized target in the compact interval, after subtracting $C\beta^m$ and dividing by $\beta^{m+1}$ it lies in
$$
 [\eta\beta^{J'},\ \textstyle\sum_{i<J'}\beta^i-\eta\beta^{J'}]
$$
for some $\eta>0$ independent of $J'$ when $J$ is large. On this interval the bounded-width binary mesh approximates the target within $b/(4\beta)$ for all sufficiently large $J'$. This is the elementary upper-tail reduction of Feng's mesh theorem in the archived proof. Use it at the other end as well. The opposite-end real contributions vanish as $m\to\infty$ and the neutral cost is $O_{\beta,J}(1)$. The remaining order point belongs to the middle box. This proves the asserted occupancy. [Native middle box (5) and bounded-width real mesh](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#a-real-mesh-inside-the-native-covering) · [Feng, Theorem 1.4](https://arxiv.org/pdf/1109.1407#page=3)

Normalize the two real coordinates of $Y_n$ further by $1-q$. They converge jointly in distribution to two independent copies of $U_q$: first truncate the sums at any fixed distance from their respective ends, then let the truncation grow. The law has no atoms. Indeed every fixed-value fiber on the first $m$ positive weights is an antichain, of fair mass at most $2^{-m}\binom m{\lfloor m/2\rfloor}$, also after conditioning on the later digits. It is symmetric about $1/2$. In each neutral coordinate the mean of the complex sum is bounded by a geometric series and its variance is $n/4$. Thus the neutral norm is $o(n)$ in probability at fixed degree. Membership of $rY_n$ forces the two normalized real coordinates below $1/r+o(1)$. Conversely whenever they stay in any compact subinterval of $(0,1/r)$ and the neutral norm is at most $n^{2/3}$, the occupancy just proved represents every one of the fixed multiples simultaneously. Exhausting that open interval proves (3).

## An exponentially small fair mass on one signed window

For any nontorsion algebraic unit $\alpha$ of degree $d$ and log Mahler measure $H$, some signing of each full $n$-site window has
$$
 \Pr_{\mathrm{fair}}[R_n^*(Y_n)\ge r]
 \le \exp\left[-c(1/2-1/r)^2\min(n,d/H)\right]\qquad(r>2) .             \tag{4}
$$
If a conjugate has modulus one, replace $\min(n,d/H)$ by $n$. In that case a version with ordinary **positive** coefficients holds on a mask of at least $n/3$ original sites, with an absolute $c>0$. This statement bounds the total fair mass carried by the rich targets and hence the mass of each individual rich target.

For a conjugate $z$, choose an angle $\theta$ for which $\sum_i|\Re(e^{i\theta}z^i)|\ge\tfrac12\sum_i|z|^i$ by averaging the angle, and sign the corresponding sites according to their projections. Write $w_i=|\Re(e^{i\theta}z^i)|$ and $W=\sum_iw_i$. A fractional packing of weight $r$ implies $r\sum_i B_iw_i\le W$ since every used coefficient across its rows is at most one. Hoeffding gives the exponent $2(1/2-1/r)^2W^2/\sum_i w_i^2$. For $a=|\ln|z||>0$ the ratio is at least $\tfrac14\coth(a/2)\tanh(na/2)\gg\min(n,1/a)$. At $a=0$ it is at least $n/4$. Since the sum of the absolute log moduli of all the unit's conjugates is $2H$, choose $a\le2H/d$. For the positive-mask variant, average over angles with the selection rule $\Re(e^{i\theta}z^i)\ge1/2$. Some angle retains at least $n/3$ sites, with every weight in $[1/2,1]$. The same proof applies on that mask.

For fixed algebraic sources with $H<\ln2$, all the statements concerning fibers and fractional or integral packings transfer at $n=\lceil\log_2p\rceil$ to every sufficiently large prime with a marked reduction. In fact a nonzero signed difference at the unit has integral norm bounded by $n^d e^{(n-1)H}<p$, so the complete binary partition is preserved, also after signing. In (3) the comparison with a prescribed $j$ uses coefficients of magnitude at most $r$ instead, at norm cost $(rn)^d e^{(n-1)H}<p$ for fixed $r$. The same explicit inequalities suffice for moving sources at finite widths. The limiting distribution in (3) takes the width to infinity at a fixed Salem source. None of these mass or proportion bounds imposes an absolute cap on the number of rich endpoints. [An exponential count at minus Lehmer's number](disjoint-nonzero-binary-representations-at-minus-lehmers-number.md)

## Uniform control of the tails at finite widths

Both expectations in (2) apply to *every* signing. Indeed $R_n^*(y)\le n$ since each nonempty representation uses at least one site. For $1\le r\le n$, the box enclosing $r^{-1}B_n$ has radii $O_\beta(\beta^u/r),O_\beta(\beta^l/r),O(n/r)$ in each of the two real and the remaining neutral real dimensions, respectively. Let $V\asymp_\beta\beta^n n^{d-2}r^{-d}$ be their product. After dividing by the radii, two different order points are separated by $\gg_\beta V^{-1/d}$ because their difference has nonzero integer norm. Euclidean packing gives at most $O_\beta(1+V)$ points uniformly in every translation. The support lower bound is $\gg_\beta\beta^n n^{d-2}$, and $r^d\le n^d\le\beta^n n^{d-2}$ for large $n$ at this fixed source. Consequently $O_\beta(r^{-d})$ dominates the tails at all $r$, independently of the signing. It is integrable and summable. Applying dominated convergence to the limsup upper bound (1) gives exactly (2) without the positive-real packing cap.

There are also constants $c_\beta,C_\beta>0$ such that the probability in (3) at the actual width $n$ satisfies
$$
 C_\beta^{-1} r^{-2\ln 2/H}\ \le \Pr[\,jY_n\in S_n\text{ for }1\le j\le r\,] \le C_\beta r^{-2\ln 2/H}\qquad(2\le r\le c_\beta\sqrt n)              \tag{5}
$$
for all large $n$ and ordinary positive digits. This is a bound on attainability of the multiples. Its upper bound also applies to disjoint representations.

For the upper bound, an occupied site at distance $i$ from either end contributes at least $q^i$ in the corresponding normalized real coordinate. As $rY_n$ belongs to the support, every position with $q^i>1/[r(1-q)]$ is zero. The two sets of forced zeros are disjoint in the indicated range and each has at least $\ln r/H-O_\beta(1)$ sites. For the lower bound require all the first $m=\lceil\ln r/H\rceil$ bits at both ends to vanish. This event has probability $2^{-2m}$. The remaining word is fair on the centered interval shortened by $m$ at each end. There are fixed $0<A<B<D$ such that, with conditional probability bounded below by a positive constant, both normalized real coordinates in this shortened window lie in $[A,B]$ and the *unscaled* neutral norm is at most $K_\beta\sqrt n$. Indeed the two real coordinates have the independent limits used in (3), uniformly as the shortened length tends to infinity; choose $[A,B]$ to capture positive mass. The unconditioned (on the real coordinates) second moment of the neutral norm there is $O_\beta(n)$, so a sufficiently large $K_\beta$ suffices.

For each $1\le j\le r$ enlarge that shortened interval by $h_j=\lceil\ln j/H\rceil\le m$ at both ends. The normalized real coordinates of $jY_n$ in the enlarged window belong to $[A/\beta,B]\subset(0,D)$. The interior construction in (3) in fact permits neutral norm $c'_{\beta,A,B}$ times the width for a sufficiently small positive constant: its end corrections have bounded norm and its middle box has neutral radius $cm'$ with $m'$ its half-width. All the enlarged windows have length $n-O_\beta(\ln n)$ or greater. Choosing $c_\beta$ small makes $j K_\beta\sqrt n$ fit inside this common neutral bound. Thus all multiples are represented simultaneously on subwindows of the original word. This proves (5). At natural prime width the bound $(rn)^d e^{(n-1)H}<p$ still holds throughout this growing range for each fixed source, so (5) also counts the genuine finite-field attainability event there.

## The contribution of the neutral conjugates above the square-root range

For each fixed Salem $1<\beta<\sqrt2$, at all sufficiently large widths, uniformly for every integer $2\le r\le n$,
$$
 \Pr[\,jY_n\in S_n\text{ for }1\le j\le r\,]
 \asymp_\beta r^{-2\ln2/H}\min\{1,(\sqrt n/r)^{d-2}\}.                    \tag{6}
$$
This gives the finite-width progression law throughout the range of possible numbers of nonempty disjoint rows of an $n$-site list. In particular the progression test can succeed at multiplicities exceeding the fixed source's real packing cap. The same asymptotic comparison holds at every sufficiently large reducing prime at natural width, since $r\le n$ in the norm estimate above.

Put $v=d-2$ and let $V_i\in\mathbb R^v$ be the neutral projection of the $i$th power. The sum $Z=\sum_{i=a}^{a+m-1}B_iV_i$ on an arbitrary consecutive interval satisfies, for each fixed $R_0>0$, each fixed $K<\infty$ and all large $m$,
$$
 \Pr(\|Z-z\|\le R)\asymp_{\beta,R_0,K}
                 \min\{1,(R/\sqrt m)^v\}
                    \quad (R\ge R_0,\ \|z\|\le K).                        \tag{7}
$$
Here the starting exponent is arbitrary. To see this, the complex phases in $V_i$ are jointly equidistributed on their full torus because the chosen Salem conjugates are multiplicatively independent modulo roots of unity. Shifting the starting exponent rotates the separate complex coordinates, preserving Euclidean norm. The mean of $Z$ is bounded uniformly by geometric summation. The centered characteristic function $\varphi_m(t)=\prod_i\cos(\langle t,V_i\rangle/2)$ obeys $|\varphi_m(t)|\le e^{-c_\beta m\|t\|^2}$ on a fixed ball about zero, and $\varphi_m(t/\sqrt m)\to e^{-\|t\|^2/16}$ uniformly on compact sets. Indeed $m^{-1}\sum_i V_i V_i^{\mathrm t}\to I/2$, and Taylor expansion of the log cosine applies there. On any fixed compact annulus away from zero, $|\varphi_m|\le e^{-c m}$ for some $c>0$ depending on the annulus and source. Use $|\cos u|\le\exp[-\sin^2(u)/2]$. The torus mean of $\sin^2(\langle t,V\rangle/2)$ is strictly positive for every nonzero $t$, because the continuous scalar projection is nonconstant. Equicontinuity in $t$ gives the uniform bound. [Salem phase independence and equidistribution](../../solved-conjectures/research/lehmer-mahler-measure/how-much-of-the-salem-binary-zonotope-remains-unoccupied.md#the-limiting-convex-hull)

For the small-ball comparison, choose real Schwartz functions $g_-\le\mathbf1_{\{\|x\|\le1\}}\le g_+$ with compactly supported Fourier transforms and strictly positive integrals. For example let $f$ be the square of the inverse Fourier transform of a nonnegative real even smooth bump supported on a ball, normalized with $f(0)=1$ and $0\le f\le1$. For $A$ sufficiently large use $(1-\|x\|^2)f(Ax)$ for $g_-$ and $2f(x/A)$ for $g_+$. For $R=o(\sqrt m)$ with $R\ge R_0$, Fourier inversion for $g_\pm((Z-z)/R)$ uses only frequencies in a fixed compact ball. The annular part is exponentially small after factoring out $R^v$. Scale the central frequency by $m^{-1/2}$ and use the Gaussian domination. Each expectation divided by $(R/\sqrt m)^v$ tends to a positive constant times $\int g_\pm$, uniformly for bounded $z$. For $R/\sqrt m$ tending to a positive number, the Gaussian limit gives both bounds; at ratios tending to infinity Chebyshev's inequality suffices. These alternatives on arbitrary subsequences prove (7).

For the upper bound of (6), in addition to the forced zero digits at both ends from (5), the necessary condition $rY_n\in S_n$ gives $\|(Y_n)_0\|\le C_\beta n/r$. After forcing the zeros the remaining middle interval has length $n-O_\beta(\ln n)$ and is fair. Apply (7) with $R=C_\beta n/r$.

For the lower bound, again require $m'=\lceil\ln r/H\rceil$ zero bits on each end. In the shortened window set the first two digits at each end to $1,0$ reading inward. These four extra bits cost $1/16$ and force its two normalized real coordinates into the fixed compact interval $[1,D-q]\subset(0,D)$ independently of the middle digits. The pinned ones translate the neutral target by a uniformly bounded vector. Apply (7) to the residual middle interval at radius $c_0 n/r$, where $c_0>0$ is sufficiently small for the enlarged interiors in (5). This radius is at least $c_0$ throughout $r\le n$. On success all $jY_n$ lie within those interiors. Multiplication by the probability of the pinned end digits proves (6).
