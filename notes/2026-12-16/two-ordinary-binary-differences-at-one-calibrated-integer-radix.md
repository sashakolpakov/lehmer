# Two ordinary binary differences at one calibrated integer radix

Let $p$ be a prime, $n=\lceil\log_2 p\rceil$, $Q=\log p$, and $x\in\mathbb F_p^\times$. Write $S_m(x)$ for the subset sums of $1,x,\ldots,x^{m-1}$ and $D_m=S_m-S_m$. Fix any real scale $B=B(p)\to\infty$ with $B\le Q^{1/3}$, and put $b=\lfloor B^{1/3}\rfloor$. At the first $b$ sites count sums with a larger digit alphabet:
~~~math
 T_q=\left|\left\{\sum_{i=0}^{b-1}a_ix^i:0\le a_i<q,\ a_i\in\mathbb Z\right\}\right|,
 \qquad q_* = \min\{2^j:j\ge1,\ T_{2^j}\ge e^B\}.
~~~
For large $p$ the radix exists since the first digit alone suffices when $e^B\le q<p$. It satisfies $e^{B/b}\le q_*<2e^B$. Only the calibration uses the larger alphabet. The test at width $w=\lceil CB\rceil$ uses two ordinary binary differences:
~~~math
                         K_w(q_*)=|D_w\cap q_*D_w|>1.                   \tag{1}
~~~
Equivalently some nonzero signed sum is $q_*$ times another nonzero signed sum. Zero in the intersection counts once.

**Unconditional implication.** For $C=8$, (1) implies $|S_n(x)|>p^{0.18}$ simultaneously for every $x$ outside at most $X^{0.18+o(1)}$ primes on $X<p\le2X$. There is no order or short-collision condition here. At every sufficiently large prime the same implication holds for $x$ of order at least $n$ with $|S_b(x)|\le e^{b/5}$.

**Uniform gap criterion.** There is a positive uniform lower bound on the log Mahler measure of nontorsion algebraic units if and only if, for some fixed $C\ge 8$, every $x$ with this order and short-support condition passes (1) at all sufficiently large primes. Requiring it at a relative-density-one set of primes gives the same criterion. If there is a positive gap, $C$ can be chosen so that every integer $2\le q\le q_*$ has $K_w(q)\ge e^{B-o(B)}$ simultaneously. The earlier radix comparison used a growing number of positions and scheduled a radix separately for each possible degree. [Earlier many-position criterion](ordinary-binary-radix-collisions-at-arbitrarily-slowly-growing-widths.md)

## Growth from a single nonzero common difference

For a monic irreducible unit polynomial $P$ let $\alpha$ be a root, $d=\deg P$ and $H=\log M(P)$. Two elementary bounds will be used. A signed word $U$ of width $m$, with coefficients bounded by $L$, has
~~~math
 |N(U(\alpha))|\le (Lm)^d e^{(m-1)H}.
~~~
The number of native sums of width $m$ with digits $0,\ldots,L$ is at most $(1+2Lm)^d e^{(m-1)H}$. In fact scale each conjugate coordinate by $\max(1,|\sigma\alpha|)^{-(m-1)}$. All endpoints lie in the maximum-norm ball of radius $Lm$, and two different ones have distance at least $e^{-(m-1)H/d}$ by their nonzero integral norm. Volume comparison of disjoint balls in real dimension $d$ gives the count. Native equalities survive reduction at any root of $P$.

A nontorsion source has $\log |S_m(\alpha)|\ge m A_t(H)$ for every integer $t\ge1$, where $A_t$ is increasing and
~~~math
 A_t(H)= H+\frac{\log\vartheta(\pi^2t)-\log\vartheta(\pi^2t e^{-2tH})}{t},
 \qquad \vartheta(s)=\sum_{j\in\mathbb Z}e^{-sj^2}.
~~~
This is the native binary collision bound followed by Cauchy–Schwarz. The monotonicity follows also from its equivalent expression $t^{-1}\log(\vartheta(1/t)/\vartheta(e^{2tH}/t))$. [Native collision bound, equation (3)](../../research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#finding-one-label-before-preserving-every-endpoint)

Suppose (1) holds. There are signed words $U,V$ of width $w$ with $U(x)=q_*V(x)\ne0$. The nonzero integer polynomial $U-q_*V$ has a primitive irreducible factor $P$ vanishing at $x$ modulo $p$. Its content is prime to $p$ since every coefficient has magnitude at most $q_*+1<p$. Neither $U$ nor $V$ vanishes at a root $\alpha$ of $P$, by Gauss's lemma and reduction of the asserted nonzero residue. If $P$ is not a monic unit polynomial up to sign, its native binary words are all distinct. Otherwise a nonzero difference between two words, trimmed at both ends, would be a monic unit polynomial up to sign divisible by $P$.

In the monic unit case the exact equality $U(\alpha)=q_*V(\alpha)$ implies
~~~math
              d(\log q_*-\log w)\le(w-1)H .                            \tag{2}
~~~
Thus $H>0$. To bound $H$ from below it suffices to consider $H\le1$ for $C\ge 8$. Since $\log q_*\ge B/b$ we get $d=O_C(b)$. Now use the short calibration itself:
~~~math
    B\le \log T_{q_*}\le d\log(1+2bq_*)+(b-1)H
        \le (w+b-2)H+O_C(b\log(2w)).
~~~
The first upper bound is the native packing bound, valid for every reduction. In the second one (2) pays for $d\log q_*$. Hence $H\ge 1/C-o(1)$ uniformly in all witnesses. In particular every candidate has at least $\exp(n[A_t(1/C)-o(1)])$ native binary endpoints, counting the non-unit case as well since $A_t(H)\le\log2$ by the binary bound and its theta formula at infinity.

Here is the cost of losing these endpoints under reduction. Fix $t$ and $0<\delta<A_t(1/C)/\log2$. On a dyad the number of possible irreducible factors across all witnesses is $X^{o(1)}$. Indeed the signed pairs number at most $9^{O_C((\log X)^{1/3})}$, the dyadic radices have logarithm $O((\log X)^{1/3})$, and each polynomial has degree $O_C((\log X)^{1/3})$. For every candidate $P$ realized on this dyad choose one representative of each distinct native endpoint of width $n$ and let $Y$ be their number. Deal separately with the at most two values of $n$. Then $Y>2(2X)^\delta$ for all large $X$. For distinct representatives their difference $W$ satisfies
~~~math
 0<|\operatorname{Res}(P,W)|\le n^{\deg P}M(P)^{n-1},\qquad
 M(P)\le (1+q_*)w .
~~~
These bounds follow by evaluating the resultant at the complex roots, including the leading coefficient when $P$ is nonmonic, and by multiplicativity of Mahler measure for integral polynomials. Thus each pair merges at a root of $P$ at only $X^{o(1)}$ primes on the dyad. A prime having one such root with $|S_n(x)|\le p^\delta$ merges at least $Y^2/(4(2X)^\delta)$ unordered pairs there, by Cauchy–Schwarz and the lower bound on $Y$. Counting incidences gives at most $X^{\delta+o(1)}$ exceptional primes altogether. This proves the asserted implication for any such $\delta$. At $C=8$, $t=4$ the second theta argument at $H=1/8$ exceeds $14$, and $\log\vartheta(s)<3e^{-s}$ for $s\ge1$. In particular $A_4(1/8)>0.18\log2$.

## At every prime with small initial binary support

If $|S_b(x)|\le e^{b/5}$ then two ordinary words of width $b$ coincide. Trim their signed difference to unit ends and take a monic irreducible factor $P$ vanishing at $x$. Here $d<b$ and Jensen and Parseval give $H\le\frac12\log b$. A cyclotomic factor has conductor at most $2d^2<n$ for large $p$, by $m\le2\varphi(m)^2$, and therefore cannot mark an $x$ of order at least $n$.

All binary equalities of width $b$ lift because the signed difference norm is less than $p$. Thus $A_1(H)\le1/5$. The formula above gives $A_1(1/4)>1/5$ since $\pi^2 e^{-1/2}>5$. We have $H<1/4$. This transfers **every** binary equality also at width $n$, because $d\log n+(n-1)H<Q$. At width $w$ the norm bound for $U-q_*V$ is less than $p$ as well, since $d\log((1+q_*)w)+(w-1)H=O_C(bB+B+b\log w)=o(Q)$. Thus (2) and its consequences apply to this very factor and its full native binary count, giving the all-prime assertion.

At these inputs $d\log q_*=B+O_C(b\log(2b)+bH)$. For the upper bound use $q=2^{\lceil B/(d\log2)\rceil}$. The $q^d$ choices of the first $d$ digits are distinct in the power basis and stay distinct at $x$, by the same norm bound at width $b$. Thus $q_*\le q$. The lower bound follows from the short packing bound for $T_{q_*}$.

For $2\le q\le q_*$, some fiber of $(v,z)\mapsto v+qz$ on $S_w^2$ has size at least $|S_w|^2/|S_w+qS_w|$, where here $qS_w$ in this map denotes scalar multiplication. Subtracting a fixed pair in that fiber gives distinct elements of $D_w\cap qD_w$. Native packing for the image and the binary count therefore give
~~~math
 \log K_w(q)\ge w[2A_t(H)-H]-B-O_C(b\log(2w)).                         \tag{3}
~~~
For $0\le H\le1/4$ one has $2A_1(H)-H\ge H/3$. In fact for $s=\pi^2 e^{-2H}$ the loss from one in $A_1'(H)$ is bounded by $4\pi^2\sum_{j\ge1}j^2e^{-5j}<1/3$, and $A_1(0)=0$. A uniform gap $h>0$ now gives the claimed $e^{B-o(B)}$ intersections by taking $C\ge\max(8,6/h)$.

Conversely if the gap is zero, fix $C\ge8$ and a nontorsion unit with $H<1/C$. At all sufficiently large scalar reductions its short support is at most $e^{b/5}$ by packing at fixed degree. Its order is at least $n$ since the nonzero norms of $\alpha^j-1$ for $1\le j<n$ have logarithm at most $d\log2+jH<Q$. If (1) held along any sequence of these primes then the norm argument at this fixed source would give $H\ge1/C-o(1)$, a contradiction. Primes splitting completely in its normal closure have positive relative density by Chebotarev. This proves both versions of the criterion. What remains is to produce a nonzero common difference uniformly on the stated short-support family. [Split-prime argument for the finite-field reformulation](https://arxiv.org/pdf/1810.13363#page=3)

## The first missing integer radix measures slow binary growth

Keep the short-support and order hypotheses above. Define two quantities using only the finite group:
~~~math
 R=\min\{q\ge2:D_w\cap qD_w=\{0\}\},\qquad
 L=\frac{\log T_R}{w},\qquad s_n=\frac{\log|S_n(x)|}{n}.
~~~
Along any sequence of these inputs on which $s_n\to0$, one has $L/s_n\to1$. Thus the first missing radix on the short word estimates the exponential growth rate on the entire word with relative error tending to zero, even when the underlying algebraic degree varies.

To prove this let $d,H$ be the lifted degree and log measure, and put $q_0=1+\lfloor w e^{(w-1)H/d}\rfloor$. All two-row equalities through $q_0$ lift at width $w$ by the norm bound, since $d\log((1+q_0)w)+(w-1)H=O(d\log(2w)+wH)=o(Q)$. Equation (2) excludes a nonzero common difference at $q_0$, so $R\le q_0<p$. The choices of digits in the first $d$ positions up to $R-1$ stay distinct by the same norm bound. Together with packing this gives
~~~math
 d\log R\le\log T_R\le d\log R+d\log(3b)+bH.
~~~
At $R$ the map $(a,c)\mapsto a+Rc$ from $S_w^2$ is injective. Bounding its image above by native packing and below by $\exp(2wA_t(H))$ gives
~~~math
 2A_t(H)-H-O(\xi)\le L\le H+O(\xi),\qquad
 A_t(H)\le s_n\le H+O(\xi),\qquad \xi=\frac{b\log(2w)}{w}.
~~~
The upper bound for $L$ uses $R\le q_0$, and the bound for $s_n$ uses $d<b$ and $n\ge w$. The constants are uniform for fixed $C$. Take $t$ to be a nearest integer to $1/(2H)$. In the reflected theta formula both arguments exceed a positive absolute multiple of $1/H$, giving $0\le H-A_t(H)\ll H e^{-c/H}$ for an absolute $c>0$. As $s_n\to0$ we have $H\to0$ because $A_1(H)\ge2H/3$ here. Finally $H\gg(\log(2b))^{-3}$ by the degree-height bound, so $\xi=o(H)$. Both finite quantities are asymptotic to $H$, as claimed. [Voutier's degree-height bound](https://arxiv.org/pdf/1211.3110#page=2)

## A fixed short-word entropy deficit at every prime

Fix $0<\eta<\log 2$, assume $\operatorname{ord}_p(x)\ge n$, and suppose the calibrated carry (1) occurs at $w=\lceil8B\rceil$. The weaker condition $|S_b(x)|\le 2^b e^{-\eta b}$ already gives $|S_n(x)|\ge p^{c_\eta-o(1)}$ at every sufficiently large prime, with an explicit $c_\eta>0$. It even suffices that the Shannon entropy of the fair width-$b$ sum is at most $b(\log2-\eta)$. As $\eta\downarrow0$ one can take

~~~math
 c_\eta\ \ge\ \frac{2\log 2-o(1)}{\log\log(1/\eta)} .
~~~

For $H\ge0$ put

~~~math
 J(H)=\log2-\log(1+\exp[-(e^{2H}-1)/2]),\qquad
 F(H)=\max\{A_4(H),J(H)\}.
~~~

For a nontorsion unit $\alpha$ of log Mahler measure $H$ the fair native entropy at width $m$ is at least $mJ(H)$ by the binary suffix prediction bound. Together with the native collision estimate this gives $\log|S_m(\alpha)|\ge m F(H)$ at every width. [Binary suffix prediction, inequality (2)](../2026-12-13/decoding-a-binary-power-cube-from-its-real-relation-space.md#reading-one-sign-from-a-suffix)

Under either deficit there is a width-$b$ signed collision, since injective fair binary words would have entropy $b\log2$. Take a marked irreducible factor $P$ as above. Initially $d<b$ and $H\le\tfrac12\log b$, which already makes the norm bound less than $p$ for every binary equality at $b$ and for the given two-row equality at $w$. Thus all short-word fibers and their fair probabilities agree with the native ones, and (2) and calibration give $H\ge1/8-o(1)$. The entropy deficit implies $J(H)\le\log2-\eta$, hence

~~~math
 H\le L_\eta=\tfrac12\log\big(1-2\log(e^\eta-1)\big).
~~~

All ordinary equalities lift through width $m=\min\{n,\lfloor(Q-2b\log n)/H\rfloor\}$ by the signed norm bound. Since $b\log n=o(Q)$, this gives a choice

~~~math
 c_\eta=\min_{1/8\le u\le L_\eta}\frac{F(u)}{\max\{\log2,u\}}>0 .
~~~

If $L_\eta<1/8$ the two hypotheses are incompatible for large $p$, and one may take $c_\eta=1$. Otherwise continuity absorbs the $o(1)$ in the lower endpoint. Finally $L_\eta=\tfrac12\log\log(1/\eta)+O(1)$ and $F(u)\to\log2$ as $u\to\infty$. Splitting the minimum at a large fixed $u$ proves the stated asymptotic lower bound.

## A quantitative consequence with no short-support hypothesis

At every sufficiently large prime and every $x$ with $\operatorname{ord}_p(x)\ge n$, a calibrated carry at $w=\lceil CB\rceil$ for fixed $C\ge8$ implies

~~~math
 \frac{\log |S_n(x)|}{n}\ \ge\
 (\log2-o(1))\frac{\log\log q_*}{\log q_*}
 \ \ge\ (\log2-o(1))\frac{\log B}{B}.
~~~

It suffices to treat sequences with $g=n^{-1}\log |S_n(x)|\to0$. The full-width inverse theorem supplies a monic irreducible unit polynomial marking $x$ with $H=o(1)$ and $d/n\le(1+o(1))g/\log(1/g)$. If the witnessed $U-q_*V$ vanished at its root, then $U$ and $V$ would both have nonzero native values since their reductions are nonzero. Norm divisibility (2) would give $d=O_C(b)$, and the calibration estimate above would imply $H\ge1/C-o(1)$. Hence the native value of $U-q_*V$ is nonzero and its norm is a multiple of $p$. This gives

~~~math
 Q\le d\log((q_*+1)w)+(w-1)H.
~~~

Here $wH=o(Q)$ and $\log w=o(\log q_*)$ since $\log q_*\ge B/b$. Consequently $g/\log(1/g)\ge(\log2-o(1))/\log q_*$. The inverse of $y\mapsto y/\log(1/y)$ is asymptotic to $z\mapsto z\log(1/z)$ at zero. The last displayed conclusion then follows from $q_*<2e^B$. [Full-width inverse theorem, inequality (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

## The first width carrying at the calibrated radix

Return to $|S_b(x)|\le e^{b/5}$ and $\operatorname{ord}_p(x)\ge n$. Let $W$ be the first width with $K_W(q_*)>1$. At every sufficiently large prime,

~~~math
 W\ll B\left(\frac{\log(3b)}{\log\log(3b)}\right)^3 .
~~~

Along every such sequence with $s_n\to0$, one has $W=(1+o(1))B/s_n$. Moreover, for each fixed $\delta>0$ and $u=\lceil(1+\delta)B/s_n\rceil$, **every** integer $2\le q\le q_*$ satisfies $\log K_u(q)\ge(\delta-o(1))B$.

Indeed the earlier estimates give $d<b$, $H<1/4$ and $d\log q_*=B+O(b\log(3b))$. Voutier's bound gives $H\gg(\log\log(3b)/\log(3b))^3$, including bounded degrees by finiteness. For widths $u=O(B/H)$, the ordinary and two-row norm bounds remain below $p$ because $d\log((q_*+1)u)+uH=O(B+b\log(2B))=o(Q)$. A carry at $q_*$ requires $uH\ge B-O(b\log(2B))$ by (2). Conversely the same fiber count as (3) gives, simultaneously for $q\le q_*$,

~~~math
 \log K_u(q)\ge u(2A_t(H)-H)-B-O(b\log(2B)).
~~~

Taking $t=1$ and $u=\lceil4B/H\rceil$ makes this positive, proving the unconditional bound for $W$. Along a slow sequence $H\sim s_n$ and the earlier choice of $t$ gives $2A_t(H)-H=(1-o(1))H$. Applying the two inequalities at widths on either side of $B/s_n$ proves the first-width asymptotic and the exponential intersection bound. A uniform upper bound $W=O(B)$ remains open. [Voutier, effective degree-height estimate](https://arxiv.org/pdf/1211.3110#page=2)
