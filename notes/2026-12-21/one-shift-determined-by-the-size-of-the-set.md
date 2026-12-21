# One shift determined by the size of the set

## A single sum of two sets

At each sufficiently large width $n$ use the [finite rank test in the prime cycle](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#a-finite-count-in-one-prime-cycle). Keep its original set

~~~math
       W=\bigcap_{i=0}^n x^{-i}T_n .
~~~

There is no compatibility condition on the words for its different visits to $T_n$. For a set $Z$ of size at least two put

~~~math
    r(Z)=\lceil\log_2|Z|\rceil,\qquad
    \gamma(Z)=\frac{\ln |Z+x^{r(Z)}Z|}{\ln|Z|}-1.
~~~

The integer $r(Z)$ is the least $j$ with $2^j\ge|Z|$. All additions and multiplications in the test are in the one selected prime cycle.

**Theorem.** Uniform positive exponential growth of ordinary binary subset sums is equivalent to the following statement. There exists $\delta>0$ such that for every sufficiently large $n$ and every tie choice,

~~~math
              \boxed{\displaystyle |W+x^{r(W)}W|\ge |W|^{1+\delta}.} \tag{1}
~~~

It is also equivalent to the same statement for the subset $A$ with [compatible representatives](a-convex-body-for-every-shift-at-every-width.md#a-subset-in-the-same-prime-cycle), using its own $r(A)$. For that subset it suffices to have a fixed positive $\delta$ at **arbitrarily large** widths, even for one choice at each such width.

Here are quantitative versions. Write $`H_*`$ for the infimum of the log Mahler measures of nontorsion algebraic units. With absolute constants and arbitrary choices at ties,

~~~math
 \begin{aligned}
     &\liminf_{n\to\infty}\gamma(W)\gg H_*,
            \qquad \liminf_{n\to\infty}\gamma(A)\gg H_* ,
 \\ H_*=0\quad &\Longrightarrow\quad
       \liminf_{n\to\infty}\gamma(W)=0,\qquad
                \lim_{n\to\infty}\gamma(A)=0 .
 \end{aligned}                                                       \tag{2}
~~~

The [ordinary binary comparison](an-abel-series-for-the-last-coordinate-of-a-minimum-volume-word.md#passing-to-ordinary-subset-counts) identifies $`H_*>0`$ with the desired exponential growth. For either set $Z$, we obtain the following [unconditional lower bound](#a-lower-bound-in-terms-of-the-size-alone) with $S=\ln|Z|$.

~~~math
       \boxed{\displaystyle
        \gamma(Z)\gg\left(\frac{\ln\ln(16+S)}{\ln(16+S)}\right)^3 .}
~~~

The exponent tends to zero with increasing size. The uniform exponent in (1) remains to be proved.

## A lower bound from addition alone

Use the minimizing polynomial $G$ of degree $D$ and the parameters

~~~math
     t=t_n,\qquad h=\ln M(G),\qquad Y=n(t-h),\qquad
                           \Lambda=\ln(n/D).
~~~

We have $h\le t<0.17$ eventually, $`t\to H_*`$ and $D=o(n)$. Let $P$ be the irreducible factor vanishing at $x$ modulo the selected prime, of degree $d$. It is noncyclotomic. For $Z=W$ or $A$ put $S=\ln|Z|$.

The [complete residue systems](covering-the-orbit-body-by-rounding-one-relation.md#complete-residue-systems-inside-the-actual-set) give $|Z|\ge 8^d$ and $|3Z|\ge 2^d |Z|$. The first assertion uses $m=8$ in (3) there, and the second uses $m=2$ in (4). In particular $S>0$. Since $Z\subseteq T_n$, we have $S\le nt+O(D)$ and $r(Z)\le n$ eventually. For **any** shift $r$ we get

~~~math
           \ln |Z+x^r Z|-S\ge \tfrac13 d\ln 2.                         \tag{3}
~~~

For completeness put $K=|Z+x^rZ|/|Z|$. Choose a nonempty subset $U\subseteq x^r Z$ minimizing $k=|U+Z|/|U|$, so $k\le K$. For every finite $C$, $|U+Z+C|\le k|U+C|$. Indeed add translates by $c\in C$ in order. If the part of $U+c$ already covered by the old translates is $U'+c$, the old translates of $U+Z$ contain $U'+Z+c$. The new contribution to the larger union is at most $k|U|-k|U'|$ by minimality, with the empty overlap allowed. Summing gives the assertion. It follows that $|3Z|\le |U+3Z|\le K^3|U|\le K^3|Z|$, proving (3).

## A bound for the original visits

For $H_P=\ln M(P)$ and $0\le l\le n$ we have

~~~math
 \ln\#\{y:y,x^l y\in bT_n\}\le nt-lH_P+O(D\ln(2b))                   \tag{4}
~~~

for every integer $b\ge1$. The estimate is for two prescribed visits only.

In width $n+l$ use the lattice of multiples of $P$ and the cost $C_u(P,n+l)$ with $u=\ln\sqrt2$. By the [full fitting bound (1) and monotonicity after subtracting the height](the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension),

~~~math
              C_u(P,n+l)\ge C_u(P,n)+lH_P\ge nt+lH_P .
~~~

Here $u\ge 2t$ eventually. Split each word $f$ of width $n+l$ as $f=a+X^l c$ by assigning the first $l$ sites to $a$ and the last $n$ to $c$, padding with zeros to width $n$. Apply the [one quadratic constraint lemma](a-finite-count-of-distinct-sums-with-a-bound-in-every-direction.md#one-quadratic-constraint-at-a-time) to the form $`\|P_n a\|^2+\|P_n c\|^2`$, with $P_n$ the projection off multiples of $G$. The trace is between $D$ and $2D$. Normalize to trace one. There are at least $\exp(nt+lH_P)$ distinct classes modulo $P$ represented by bounded digits with the form $O(D)$. Indeed the lemma uses the minimizing lattice at $\ln 8$ and a lower count with codimension coefficient $0.65>u$, so its log count dominates $C_u$. These classes still have distinct readings by the [small norm test (2)](expansion-of-consecutive-trajectories-by-a-dilation-and-a-shift.md#lifting-exactly-the-sums-being-tested).

For each such representative and each $y$ in (4) take the pair of readings

~~~math
                      ([a]+x^l y,\ [c]-y).
~~~

The sum of the first and $x^l$ times the second recovers $[f]$, hence its chosen representative, then $y$. Each entry has a representative with projection norm $O(b\sqrt D)$. The [projected ball count](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#two-counting-estimates) bounds the log number of pairs by $2nt+O(D\ln(2b))$. This proves (4). In particular

~~~math
       \ln |W|\le n(t-H_P)+O(D),\qquad
       \ln|W+x^r W|\le n(t-H_P)+rH_P+O(D)\quad(0\le r\le n).         \tag{5}
~~~

For the second estimate use $l=n-r$ and $b=2$.

## The cost of discarded dimensions

For a monic integral polynomial $F$ of degree $e$ let $f_F(w)$ be the log volume of all its shifts fitting in width $w\ge e$. We record an inequality for **any** monic divisor $F$ of $G$.

~~~math
       (n-D)(t-h)\ge f_F(n)-f_F(D)-(n-D)\ln M(F).                    \tag{6}
~~~

Indeed the increment $f_G(w+1)-f_G(w)$ is the log minimum coefficient norm of a monic real polynomial of degree $w$ divisible by $G$. In such a candidate replace each factor $X-z$ from $G/F$ with $|z|>1$ by $X-1/\bar z$. The result is still monic and divisible by $F$, with real coefficients by conjugation. On the unit circle the absolute value decreases by the constant factor $M(G/F)$. Parseval gives the same factor in coefficient norm. Thus each increment for $G$ exceeds or equals the corresponding increment for $F$ plus $h-\ln M(F)$. Sum from $w=D$ through $n-1$.

Suppose now $G=PC$ with $C$ a product of cyclotomic polynomials, repetitions allowed. Then $h=H_P$. Apply (6) to $C$ of degree $c=D-d$. We obtain

~~~math
                   Y\ge \frac c2\ln\lfloor n/D\rfloor .              \tag{7}
~~~

For $c>0$ let $V_w$ have as columns the first $w$ powers in the monomial basis modulo $C$. Basis completion for its integer kernel gives $\det(V_wV_w^{\mathsf T})=\exp(2f_C(w))$, since $V_w$ maps onto $\mathbb Z^c$. In $V_n$ use $\lfloor n/D\rfloor$ blocks of width $D$. Their Gram matrices on rows have equal determinant, because each block is $V_D$ multiplied on the left by a power of a unimodular matrix. Concavity of log determinant on their average gives (7), since unused columns only increase the row Gram matrix. The case $c=0$ is immediate.

## When there is a single noncyclotomic factor

Continue with $G=PC$. Write $S_A=\ln|A|$. The [two-block lower bound (1)](a-convex-body-for-every-shift-at-every-width.md#a-subset-in-the-same-prime-cycle) and (5) give

~~~math
         Y-O(D+Y/\Lambda)\le S_A\le S\le Y+O(D).
~~~

We have $d\le S/\ln 8$ and $D-d\ll Y/\Lambda$ by (7). Substituting in the first inequality and absorbing $O(Y/\Lambda)$ gives $Y\ll S$, and consequently

~~~math
                 D=d+O(S/\Lambda),\qquad
                 S_A,\ S=Y+O(d+S/\Lambda).                            \tag{8}
~~~

The last estimate applies separately to both log sizes.

For $r=r(Z)$ we have

~~~math
       \ln|Z+x^rZ|\ge 2S_A-(Y-rh)_+-O(D).
~~~

Indeed use the [two-time pair estimate (7)](a-lower-bound-for-sums-of-shifted-full-orbits.md#sums-of-prescribed-shifts-in-the-quotient) on the integral set reducing to $A$. Its sums at these shifts lose $O(D)$ in log size on reduction by the [fiber bound (4)–(5)](a-convex-body-for-every-shift-at-every-width.md#the-cost-of-reduction). Finally $A\subseteq Z$.

Combine with (5) and (8). For the lower bound use $\min(S,rh)\ge hS/\ln 2$ since $h<\ln 2$. For the upper bound $rh\le hS/\ln 2+h$ and $d\ge1$. Thus

~~~math
           \left|\gamma(Z)-h/\ln2\right|
                         \ll d/S+1/\Lambda .
~~~

By (3) the term $d/S$ is at most a constant times $\gamma(Z)$. We have proved the following bounds at **each** such width for either set.

~~~math
       \boxed{\displaystyle
         h+d/S\ll\gamma(Z)+1/\Lambda,\qquad
         \gamma(Z)\ll h+d/S+1/\Lambda .}                             \tag{9}
~~~

If $`H_*>0`$ then eventually $`t<2H_*`$. Two noncyclotomic factors even counted with repetitions would give $`h\ge 2H_*`$. Therefore (9) applies at every sufficiently large width and $`h\ge H_*`$. This proves the lower bounds in (2).

## When the minimum tends to zero

Assume $`H_*=0`$, so $t\to0$. The [cube root estimate](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#a-bound-with-the-actual-error-in-the-minimum) and the lower bound on $S_A$ give $S_A\sim Y$ and $D\ln(1/t)\ll t^{1/3} S_A$ at every width. The [chord bound (2)](a-convex-body-for-every-shift-at-every-width.md#a-subset-in-the-same-prime-cycle) with two summands and $r=r(A)$ gives

~~~math
        0\le\gamma(A)\ll t+D/S_A\ll t^{1/3}/\ln(1/t).
~~~

For $W$, use [the simultaneous estimate (1) at every small rate](expansion-by-powers-at-every-small-rate.md#a-necessary-condition-in-a-finite-cyclic-group) with $\alpha=1/6$. On every sufficiently small interval $y<\ln|T_n|/n\le2y$ it provides a width where $r(W)\ll\ln|W|$ gives

~~~math
                         0\le \gamma(W)\ll y^{1/12} .
~~~

The selected widths go to infinity because the rates are positive. This proves (2).

We also get vanishing of $\gamma(W)$ outside a set of widths with finite sum of $1/(n\ln n)$. Indeed, outside such a set, every minimizer has $G=PC$ by the [bound for multiple factors](the-squared-multiplicities-at-a-minimum-shift-volume.md#a-bound-for-every-factor-at-once). Apply (9), since $d/S\le D/S_A=o(1)$, $h\le t$ and $\Lambda\to\infty$. Hence proving (1) for $W$ on any set of widths with divergent sum of $1/(n\ln n)$, for one choice per width, would also suffice.

## A lower bound in terms of the size alone

The following estimates hold regardless of whether the gap is positive. Fix $Z=W$ or $A$, and again write $S=\ln|Z|$. First

~~~math
               \gamma(Z)\gg d/S\gg 1/\ln n .                          \tag{10}
~~~

Indeed the [packing estimate following (6)](expansion-of-consecutive-trajectories-by-a-dilation-and-a-shift.md#when-the-lower-bound-has-the-order-of-the-upper-bound) gives $\ln|W|\ll d\ln n$. That step uses only the norm bound (4) there. To see it directly, each point of $W$ lifts to an algebraic integer with conjugate vector of norm at most $40000\sqrt{nD}$, using its difference from zero. Two lifted points have distance at least $\sqrt d$ by the integer norm of their difference. Disjoint balls of half that radius in the real embedding space of dimension $d$ give the bound. Now use (3).

If $n\le S^2$, (10) already gives $\gamma(Z)\gg 1/\ln S$. Suppose $n>S^2$. The [degree-dependent bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) and positivity in bounded degrees give

~~~math
 H_P\gg\left(\frac{\ln\ln(16+d)}{\ln(16+d)}\right)^3 ,
~~~

and every noncyclotomic factor has log measure $\gg (\ln n)^{-3}$. The constant for any bounded range of degrees exists since log measure at most one bounds all coefficients there. On the other hand, testing $P$ at the minimum and using the [embedding estimate](entropy-above-the-limiting-rate-and-a-stationary-carry.md#a-comparison-at-two-finite-lengths) gives

~~~math
           (n-d)t\le f_P(n)\le nH_P+\tfrac12d\ln n .
~~~

As $d\le S/\ln 8<\sqrt n$, this implies $0\le h-H_P\le t-H_P\ll n^{-1/2}\ln n$. This is too small to allow another noncyclotomic factor, including another copy of $P$. Thus $G=PC$. By (8), $D=O(S)=O(\sqrt n)$, so $\Lambda\gg\ln n$. Equations (9) and (10) now give $\gamma(Z)\gg h=H_P$.

Combining the cases, for all sufficiently large widths and both choices of set,

~~~math
 \boxed{\displaystyle
       \gamma(Z)\gg
        \begin{cases}
          1/\ln S, & n\le S^2,
          \\ H_P+d/S, & n>S^2 .
        \end{cases}}                                                 \tag{11}
~~~

In the first case $(\ln\ln S)^3\ll(\ln S)^2$. In the second use $d\le S$ in the decreasing degree bound. This proves the estimate stated at the start. In particular, a sequence violating every fixed positive exponent in (1) must have $S\to\infty$ and $d=o(S)$.

## What the Abel estimate saves

Use $v_n=\ln|T_n|/n$ and put $a_n(Z)=\ln|Z|/\ln|T_n|$. The normalized gain from the single prescribed shift has the series

~~~math
    D_Z(s)=\sum_{n\ge n_0} \frac{v_n^s}{n}\,a_n(Z)\gamma(Z)
      =\sum_{n\ge n_0}\frac{v_n^s}{n\ln|T_n|}
                       \ln\frac{|Z+x^{r(Z)}Z|}{|Z|}.
~~~

At every choice of inputs it is absolutely convergent and holomorphic on the indicated half-planes.

~~~math
          \boxed{\displaystyle
            D_W:\ \mathop{\mathrm{Re}}s>-1/6,\qquad
            D_A:\ \mathop{\mathrm{Re}}s>-1/3.}                           \tag{12}
~~~

The corresponding series with the gain factor $\gamma(Z)$ removed has the same possible simple pole at zero for **both** sets. Its residue is one if $`H_*=0`$, and it is entire if $`H_*>0`$.

To see this, the [Abel theorem for the original visits](the-abel-transform-and-short-intervals-for-consecutive-residues.md#a-pole-with-prescribed-residue-or-an-entire-function) already gives the assertion without the gain for $W$. If the gap is positive, use $0\le\gamma(Z)\le1$, $a_n(A)\le a_n(W)$ and the absolute convergence there.

Suppose then $t_n\to0$. Write $\lambda_n=\ln(t_n/t_{n+1})$. The [two difference estimates (5), (7) and their error (10)](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#summing-the-error-in-both-directions) give nonnegative errors $\epsilon_n$ with

~~~math
 \begin{aligned}
       \sum_{n\ge N}\epsilon_n/n &\ll t_N^{1/6},
  \\ a_n(W)&=n\lambda_n+O(\epsilon_n),
  \\ \ln |W+x^{r(W)}W|/\ln |T_n|
            &\le n\lambda_n+r(W)/n+O(\epsilon_n).
 \end{aligned}
~~~

Indeed the upper estimate uses visits to $2T_n$ through time $n-r(W)$, as in the [inverse difference argument for enlarged sets](expansion-by-powers-at-every-small-rate.md#controlling-all-the-window-sizes-at-once). Use $K=\lceil t_n^{-1/6}\rceil$ eventually. The error (10) for two copies has the same tail bound, and the discarded term $-r(W)\lambda_n$ is nonpositive.

The lower difference estimate for $W$ also gives $a_n(A)\ge n\lambda_n-O(\epsilon_n+D/(nt_n))$. In the [chain of differences](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#a-chain-of-differences-gives-the-lower-bound) record the $K-1$ outputs in $\mathcal O=\mathbb Z[X]/(G)$ before reduction. The identical upper count applies to these outputs, since the projected ball estimate counts all integral classes. The words from the original lists remain distinct in $\mathcal O$, so the first entries in a fixed fiber are still distinct. On subtracting one tuple, all the required shifts agree in $\mathcal O$. The resulting representatives have sup norm at most 63 and projection norm at most $12000\sqrt D$. They therefore belong to $2K_n\cap\mathcal O$ in the [notation of the convex bodies](a-convex-body-for-every-shift-at-every-width.md#the-sets-before-reduction). Passing to $K_n\cap\mathcal O$ and then to $A$ costs only $O(D)$ in log size by (5)–(6) there. This proves the asserted lower estimate.

Since $r(W)/n\ll v_n a_n(W)$, $v_n\sim t_n$, and $D/(n^2t_n)\ll t_n^{1/3}\lambda_n$ by [the degree saving (9)](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#summing-the-error-in-both-directions), we get

~~~math
 \sum_{n\ge N}
    \frac{a_n(W)-a_n(A)+a_n(W)\gamma(W)}{n}\ll t_N^{1/6}.
~~~

Here $\sum_{n\ge N} t_n^b\lambda_n\ll_b t_N^b$ for $b>0$ by telescoping. Grouping by dyadic ranges of $t_n$ gives absolute convergence of the two error series with weights $v_n^s$ for $`\mathop{\mathrm{Re}}s>-1/6`$. This proves the same pole statement for $A$ and the first half of (12). The second follows immediately from $\gamma(A)\ll t_n^{1/3}/\ln(1/t_n)$ and absolute convergence of the series without the gain in $`\mathop{\mathrm{Re}}s>0`$.

In particular the positive gap would follow from **any** of the following lower bounds, with a fixed positive implied constant.

* $\gamma(W)\gg v_n^b$ for all sufficiently large widths and some fixed $0\le b<1/6$.
* $\gamma(A)\gg v_n^b$ for all sufficiently large widths and some fixed $0\le b<1/3$.
* $\gamma(A)\gg v_n^{1/3}$ at arbitrarily large widths.

For the first two evaluate the convergent series at $-b$. In the vanishing case the proposed lower bound would dominate the divergent series without the gain at zero. The last assertion follows from the pointwise logarithmic saving. The size bound (11) does not supply any of these three lower bounds.
