# A lower bound for sums of shifted full orbits

## The terminal window and a growing number of summands

Use the [prime, multiplier, lattice, and digit set](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#a-finite-count-in-one-prime-cycle) at width $n$. In this prime cycle put

~~~math
 \begin{aligned}
    A&=\{z:x^i z\in T_n\quad(0\le i\le n)\},\qquad
                     S=\ln|A|,\qquad v=\ln|T_n|/n,
    \\ X_r A&=\bigcup_{i=0}^r x^i A,\qquad
                       \theta=v-S/n .
 \end{aligned}
~~~

Write $bC$ for the sum of $b$ copies of $C$. Each summand in $b(X_r A)$ can have its own shift.

The main tool below is an **unconditional estimate** on the number of small integral values at two separated times, [equation (4)](#the-lattice-of-pairs-at-two-times). One application gives the following refinement of [expansion by powers at every small rate](expansion-by-powers-at-every-small-rate.md#a-necessary-condition-in-a-finite-cyclic-group). It concerns the terminal window $A=W(n)$, where the intermediate-window lower bound there does not apply.

**Theorem.** Suppose uniform positive exponential growth fails for ordinary binary subset sums. Fix $0<\alpha<1/3$, and put

~~~math
   \beta=(1/3-\alpha)/2,\qquad L=\ln(1/y),\qquad
                     \gamma=y^\beta/\sqrt L .
~~~

For every sufficiently small $y>0$ there is a width with $y<v\le2y$ and $S>0$ at which, simultaneously for $0\le r\le n$ and $1\le b\le\lceil\exp(y^{-\alpha})\rceil$, writing $`M=\min\{(b-1)S,r\theta\}`$, we have

~~~math
  \boxed{\displaystyle
     -O_\alpha\left(\gamma S+\frac{M+rS/n}{L}\right)
       \le \ln|b(X_r A)|-S-M\le O_\alpha(\gamma S).}                  \tag{1}
~~~

For $b=2$ the same estimates hold with just the two prescribed shifts $A+x^r A$. For general $b$ the lower bound uses a prescribed list of at most $b$ shifts.

In particular put $\alpha=1/6$ and

~~~math
      R=\left\lfloor y^{-11/12}S/2\right\rfloor,\qquad
                      B=\lceil\exp(y^{-1/6})\rceil.
~~~

Then

~~~math
  \boxed{\begin{aligned}
       \ln |A+x^R A|&=S+R(v-S/n)+O\big(y^{1/12} S/\sqrt L\big),
       \\ \ln |B(X_R A)|&=S+R(v-S/n)+O\big(y^{1/12} S/\sqrt L\big).
         \end{aligned}}                                               \tag{2}
~~~

Both log counts have the indicated estimate. Indeed $R\le n$, $R v\le y^{1/12}S$ and $RS/n\le Rv$. Thus any saving in the upper estimate by a fixed proportion of $y^{1/12} S$ relative to the displayed main term, at all such small-rate inputs, would also prove the gap. We do not obtain that saving here.

## The lattice of pairs at two times

Let $G$ be the [selected minimizing polynomial](the-full-fitting-lattice-at-twice-the-minimum.md#exact-recovery-by-one-rank-condition) of degree $D$ and let $t=t_n$ be the minimum log volume per fitting shift, $h=\ln M(G)$ and $Y=n(t-h)$. Thus $G$ is monic integral with unit constant term and has a nontorsion root. We need no irreducibility or squarefreeness hypothesis. We work at sufficiently large widths where $D=o(n)$ as in [the orbit count](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#a-chain-of-differences-gives-the-lower-bound).

Put $\mathcal O=\mathbb Z[X]/(G)$ and write $X$ also for its shift operator, an automorphism. For $m\ge n$, give $\mathcal O\otimes\mathbb R$ the Euclidean quotient norm $`\|\cdot\|_m`$ from polynomials of degree below $m$ in the coefficient metric. Thus the norm of a residue is the length of its representative projected off the fitting shifts of $G$. For any monic divisor $F$ of $G$ write $\ell_F(m)$ for the log covolume of its fitting shifts, using $\ell_1=0$. In particular

~~~math
                 \ell_G(n)=(n-D)t,\qquad
              \det(\mathcal O,\|\cdot\|_m)=e^{-\ell_G(m)} .           \tag{3}
~~~

The determinant formula follows by extending a basis of the saturated kernel to a basis of the ambient integer lattice.

**Pair count.** For every integer $r\ge -n$, with no upper bound on $r$, and $C\ge1$,

~~~math
 \boxed{\displaystyle
     \ln\#\{z\in\mathcal O:\ \|z\|_n,\ \|X^{n+r}z\|_n\le C\sqrt D\}
                 \le (Y-rh)_++O(D\ln(2C)).}                         \tag{4}
~~~

The meaning of the two inequalities inside the braces is that both norms satisfy the bound.

### A minimizing sublattice becomes an ideal

Fix $l=n+r$. On $\mathcal O$ use the norm

~~~math
                 |z|_m^2=\|z\|_m^2+\|X^l z\|_m^2 .
~~~

Write $J_m$ for a sublattice of greatest rank among those of minimum determinant in this norm, with the zero lattice assigned determinant one. The minimum exists by discreteness of exterior powers, and $J_m$ is saturated. Both maps $1,X$ from width $m$ to $m+1$ contract the norm, by padding and shifting the two representatives. Thus

~~~math
                      J_m+XJ_m\subseteq J_{m+1}.
~~~

Indeed every orthogonal quotient of $J_m$ by a primitive sublattice has determinant at most one, by testing the primitive sublattice in the minimum. Every positive-rank sublattice in the projection of $\mathcal O$ off $J_{m+1}$ has determinant strictly greater than one, by lifting and using the greatest-rank rule. The projection of either image of $J_m$ would be a contraction of such a quotient, so has rank zero. Saturation gives the inclusions.

The ranks are between zero and $D$. Some $w$ with $n\le w\le n+D$ satisfies equality of the ranks at $w$ and $w+1$. The common rational span is $X$-invariant. Its preimage in $\mathbb Q[X]$ is an ideal containing $G$. Thus $J_w=F\mathcal O$ for a monic integral divisor $F$ of $G$ by saturation and monic division. This includes $F=G$ in rank zero. The log minimum determinant at $n$ is at least the one at $w$, since padding contracts.

In the single norm $`\|\cdot\|_w`$ the determinant of $F\mathcal O$ is $\exp(\ell_F(w)-\ell_G(w))$, by (3) and the corresponding quotient modulo $F$. In passing to the pair norm, the determinant multiplies by $\prod_i\sqrt{1+s_i^2}$ for the singular values of $X^l$ restricted to the ideal in the single norm. This is at least $\exp(l(h-H_F))$, where $H_F=\ln M(F)$. Indeed the characteristic polynomial of $X$ on the ideal is $G/F$, by identifying it with the quotient modulo $G/F$. The product of the largest $k$ singular values dominates the product of the largest $k$ eigenvalue moduli by the operator norm on the $`k`$th exterior power. Take $k$ equal to the number of expanding eigenvalues with multiplicity.

Since $\ell_G$ is concave and nondecreasing, $\ell_G(w)\le (w-D)t\le nt$. If $F$ has a nontorsion root then $\ell_F(w)\ge\ell_F(n)\ge(n-\deg F)t$. Otherwise $F=1$ or $F$ is a product of cyclotomic factors, with possible multiplicity. In either instance $H_F=0$ and $\ell_F(w)\ge0$. In the first case $h-H_F\ge0$, and in the second $\ell_G(w)-l h\le Y-rh$. Consequently

~~~math
    -\ln\det_{|\cdot|_n} J_n
        \le \ell_G(w)-\ell_F(w)-l(h-H_F)
        \le (Y-rh)_++O(D).                                         \tag{5}
~~~

### From minimum determinant to the number of pairs

Here are details using the [one quadratic constraint lemma](a-finite-count-of-distinct-sums-with-a-bound-in-every-direction.md#one-quadratic-constraint-at-a-time). Let $\Lambda\subset\mathbb Z^{2n}$ be the lattice of pairs of words $(u,v)$ satisfying $v=X^l u$ in $\mathcal O$. Let $N$ be the direct sum of the two fitting lattices for $G$, of log covolume $2\ell_G(n)$. The projection of $\Lambda$ off $N$ is isometric to $\mathcal O$ with the pair norm, using $u$ to parametrize its graph.

Put $\lambda=\ln\sqrt2$. The greatest-rank minimizer of log covolume plus $\lambda$ times codimension in $\Lambda$ contains $N$. Indeed [the full fitting theorem (2)](the-full-fitting-lattice-at-twice-the-minimum.md#comparing-the-cost-of-all-relations-with-the-shift-minimum) applies to $G$ since $\lambda\ge2t-h$ eventually. Each of its two isometric copies is therefore contained in the greatest-rank minimizing lattice by the [quotient comparison](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Its minimum cost is consequently at least

~~~math
                   2\ell_G(n)+\ln\det_{|\cdot|_n} J_n .
~~~

The cited quadratic lemma gives at least the exponential of this many classes modulo $\Lambda$ having projection off $N$ of length $O(\sqrt D)$. Indeed use the orthogonal projector off $N$ divided by $2D$ as the trace-one matrix. The lemma's log lower bound at threshold $\ln8$ is the log covolume plus $0.65$ times codimension there, at least the minimum cost at $\lambda$.

Add to these fixed representatives all pairs in (4), viewed as elements of $\mathcal O^2$. The resulting sums are distinct in $\mathcal O^2$, since reduction modulo the graph first recovers the chosen class and then its fixed representative. Each component has norm at most $(C+O(1))\sqrt D$. By [the projected cell bound (2)](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#two-counting-estimates) and (3) there are at most $\exp(2\ell_G(n)+O(D\ln(2C)))$ such sums, since that proof counts the projected lattice points themselves. Dividing by the number of classes and using (5) proves (4).

The same counting argument gives a useful bound on reduction modulo $p$. Write $\rho:\mathcal O\to\mathbb F_p$ for evaluation at $x$, which is well-defined by the selection of $G$. Then

~~~math
     \ln\#\{z\in\mathcal O:\rho(z)=c,\ \|z\|_n\le C\sqrt D\}
                      \le O(D\ln(2C))                              \tag{6}
~~~

for any $c$ for which this count is positive. Indeed add to this fiber fixed lifts of the distinct $T_n$ readings of norms at most $20000\sqrt D$. All sums are distinct, and $\ln|T_n|\ge nt-O(1)$ by [the count at the chosen input (3)–(4)](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#two-counting-estimates). Apply the ball estimate now in just one copy of $\mathcal O$.

## Sums of prescribed shifts in the quotient

Take any finite symmetric $\mathcal A\subseteq\mathcal O$ containing zero with

~~~math
          \|X^i z\|_n\le C\sqrt D
            \qquad(z\in\mathcal A,\quad 0\le i\le n),\qquad
                       S_*=\ln|\mathcal A| .
~~~

Here $C\ge1$. We give lower bounds in $\mathcal O$ first. Put

~~~math
           f(r)=\ln|\mathcal A+X^r\mathcal A|-S_* .
~~~

For **every** $r\ge0$,

~~~math
                  f(r)\ge S_*-(Y-rh)_+-O(D\ln(2C)).                 \tag{7}
~~~

Indeed fix a representation in a fiber of the addition map, and subtract it from each representation. Writing $z$ for the difference of the second entries before shifting gives $`\|z\|_n\le2C\sqrt D`$. Also $X^r z$ is the negative difference of the first entries, so $`\|X^{n+r}z\|_n\le2C\sqrt D`$. These $z$ are distinct. Apply (4). In particular $`S_*\le Y+O(D\ln(2C))`$ by applying (4) directly to $\mathcal A$.

Ruzsa's triangle inequality gives $f(kr)\le k f(r)$ for integers $k\ge1$. Indeed for three finite nonempty sets,

~~~math
                     |U-V|\,|W|\le |U-W|\,|W-V|
~~~

by choosing one representation per difference and subtracting and adding the common element of $W$. Take successive shifts of $\mathcal A$, using symmetry and invertibility. Thus for $0<rh\le Y$, choosing $k=\lfloor Y/(rh)\rfloor$ in (7) gives

~~~math
          f(r)\ge rh\left(1-
                  \frac{2((Y-S_*)_++O(D\ln(2C)))}{Y}\right).         \tag{8}
~~~

The freedom to take $kr>n$ in the quotient removes a fixed additive error from this slope estimate.

For several summands take integer offsets $0=r_0<r_1<\cdots<r_k\le n$ and gaps $g_i=r_i-r_{i-1}$. Then

~~~math
 \ln\left|\sum_{i=0}^k X^{r_i}\mathcal A\right|
      \ge (k+1)S_*-\sum_{i=1}^k (Y-g_i h)_+-O(kD\ln(2kC)).           \tag{9}
~~~

To see this, at fixed sum consider possible last entries in $\mathcal A$. Subtract one representation from any other, with differences $z_i$. Then

~~~math
             X^{n+g_k} z_k
                     =-\sum_{i\lt k}X^{n-r_{k-1}+r_i} z_i .
~~~

All powers on the right are in $[0,n]$. Thus $`\|X^{n+g_k} z_k\|_n\le2kC\sqrt D`$ and $`\|z_k\|_n\le2C\sqrt D`$. Apply (4) to count the possible last entries. Once the last entry is fixed, repeat for the preceding sum. The product of the bounds controls every fiber, proving (9).

For any sum of $k+1$ shifts in $[0,n]$, the loss in log cardinality under $\rho$ is $O(D\ln(2(k+1)C))$ by (6), since the norm of each sum is at most $(k+1)C\sqrt D$. These estimates hold without any hypothesis on the binary growth problem.

## Choosing a width and coherent representatives

Return to the no-gap hypothesis of the theorem and fix $\alpha,\beta$. We record a slight refinement of the [selection by averaging (4)–(6)](expansion-by-powers-at-every-small-rate.md#controlling-all-the-window-sizes-at-once). We can choose a width with $y<v\le2y$, $S>0$ and

~~~math
 \begin{aligned}
  D L&\ll y^{1/3}S,\qquad S\ge nv/(\ln n)^2,
  \\ \ln |W^{(b)}(l)|&= S+(n-l)\theta+O_\alpha(\gamma S)
                            \quad (0\le l\le n,\ 1\le b\le B_y),
 \end{aligned}                                                       \tag{10}
~~~

where $B_y=\lceil\exp(y^{-\alpha})\rceil$ and $W^{(b)}(l)$ imposes membership in $bT_n$ throughout times $0,\ldots,l$. Also there is a symmetric set $\mathcal A$ as above with $C=20000$,

~~~math
                \rho(\mathcal A)\subseteq A,\qquad
                        S_*=S+O_\alpha(\gamma S).                   \tag{11}
~~~

We give the details, since individual representatives for separate times in the prime cycle need not agree modulo $G$.

Use [the error estimate (10)](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#summing-the-error-in-both-directions) at each width $n$ with

~~~math
       K_n=\left\lceil t_n^{-\beta}\sqrt{\ln(1/t_n)}\right\rceil .
~~~

Eventually $4\le K_n\le n^{1/3}$ by the [degree lower bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights), since $t_n\gg(\ln n)^{-3}$ by testing any nontorsion irreducible factor in the minimizing polynomial. Use $R_n=1-t_{n+1}/t_n$ as in the orbit estimate. Write $\lambda_n=\ln(t_n/t_{n+1})$. The estimate of the absolute normalized error from $1-l/n+l\lambda_n$, divided once more by $n$, is

~~~math
   \ll_\alpha V_n+\frac{R_n}{K_n}+
               \frac{K_n D_n(t_n^{-\alpha}+\ln K_n)}{n^2t_n},
~~~

where $V_n$ is the sum of $|R_{i+1}-R_i|$ for $|i-n|\le 2n/K_n+2$ with integer endpoints rounded outward. This holds for the upper count through the digit range of [the earlier simultaneous estimate](expansion-by-powers-at-every-small-rate.md#controlling-all-the-window-sizes-at-once), as well as the lower count at $b=1$.

By the [degree estimate (9)](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#summing-the-error-in-both-directions) the last two terms are $O_\alpha(t_n^\beta R_n/\sqrt{\ln(1/t_n)})$. Each difference in $V_n$ is counted for $O_\alpha(i t_i^\beta/\sqrt{\ln(1/t_i)})$ widths since $t_i\asymp t_n$ on the relevant range. Thus the tail of the whole displayed bound from $N$ is

~~~math
                   O_\alpha(t_N^\beta/\sqrt{\ln(1/t_N)})
~~~

by taking out the log factor at $\lfloor N/2\rfloor$ and applying the [variation bound (11)](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#summing-the-error-in-both-directions). The bounded ratio of the rates on doubling ensures $t_{\lfloor N/2\rfloor}\ll t_N$.

In the interval $y<v\le 2y$ we have $t_n\asymp y$ and the weight sum $\sum S/(n^2v)=\ln2+o(1)$ by [the short interval formula (2)](the-abel-transform-and-short-intervals-for-consecutive-residues.md#a-pole-with-prescribed-residue-or-an-entire-function). Widths with $S<nv/(\ln n)^2$ contribute $o(1)$ to that sum by comparison with the tail of $\sum 1/(n\ln^2 n)$. The same averaging as in [selection (5)](expansion-by-powers-at-every-small-rate.md#selecting-one-input-and-comparing-the-sums) now picks a width with the first two estimates of (10) and with the whole displayed error bound at most $O_\alpha(\gamma S/(n^2v))$. In particular

~~~math
   |nv\cdot n\lambda_n-S|\ll_\alpha\gamma S .
~~~

Substitution gives (10). Here $t_n\le3y$ eventually, so $B_y$ fits within the simultaneous bound $\lceil\exp(4t_n^{-\alpha})\rceil$. The degree lower bound $y\gg(\ln n)^{-3}$ implies

~~~math
            B_y=n^{o(1)},\qquad B_y\ln(n+1)=o_\alpha(\gamma S).
                                                                         \tag{12}
~~~

For (11) repeat the [lower-bound chain (5)](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#a-chain-of-differences-gives-the-lower-bound) at $l=n$, grouping the tuples by **differences in $\mathcal O$** instead of differences in the prime cycle. More explicitly put $K=K_n$, $s=\lceil n/K\rceil$, $w=n-s$. Take the list of words there with distinct modular readings, digits in $[-32,31]$, and projection off the fitting shifts of $G$ at width $w$ of norm at most $6000\sqrt D$. Its log size is at least $wt_w-\ln2$. Map a tuple of $K$ such words to

~~~math
             (z_i-X^s z_{i-1}\bmod G)_{1\le i\lt K}.
~~~

Every component has norm at most $12000\sqrt D$ at width $n$, since padding at any offset through $s$ contracts the quotient norm. The same projected lattice ball count as in (6) gives log size at most $nt+O(D)$ per component.

In a largest fiber subtract one tuple from all tuples. The initial differences in $\mathcal O$ are distinct, because the initial class and the outputs determine the entire tuple. Each difference $z$ has a word representative for $X^j z$ at every $0\le j\le n$ with digits of absolute value at most $63$ and projection norm at most $12000\sqrt D$. Indeed at multiples $is$ the corresponding tuple difference is a representative, and padding covers the $s$ ensuing steps. Include negatives as well. This gives a symmetric set $\mathcal A$ as required, of log size at least

~~~math
                   Kwt_w-(K-1)nt-O(KD)\ge S-O_\alpha(\gamma S)
~~~

by the very same error estimate that gave (10). On the other hand $\rho(\mathcal A)\subseteq A$, so (6) gives $`S_*\le S+O(D)`$. This proves (11).

## Comparing the rates

At the selected width we claim

~~~math
       S-O_\alpha(\gamma S)\le Y\le (1+O_\alpha(1/L))S,
                  \qquad |\theta-h|\ll_\alpha S/(nL).                \tag{13}
~~~

The lower bound for $Y$ uses (11) and (4) at $r=0$. For the upper bound let $p_n$ be the next increment of log volume for $G$ beyond the $n-D$ fitting shifts. The [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) and concavity of the excess give

~~~math
       0\le p_n-h\ll \frac{D+Y/L}{n}.
~~~

Indeed compare shift counts $n-D$ and $\lfloor(n-D)/2\rfloor$, with log width over degree $\gg L$ by (10). The excess at the larger shift count is $(n-D)(t-h)\le Y$. Testing the same polynomial at width $n+1$ gives $t-p_n\le(n-D+1)t R_n$. Combining the bounds gives

~~~math
       Y\le n^2t R_n+O(D+Y/L)
            \le S+O_\alpha(\gamma S+Y/L),
~~~

using $R_n\le\lambda_n=O(1/n)$, $|nv\cdot n\lambda_n-S|\ll_\alpha\gamma S$, and $nv=nt+O(D)$. Absorb the last term. The second assertion in (13) follows from $\theta=v-S/n$.

## The lower and upper counts

The cases $r=0$ or $b=1$ need just inclusion for the lower bound. Suppose $r>0$ and $b\ge2$. First replace $\theta$ in the target gain $M$ by $h$ to get $M_h$. Then $|M_h-M|\ll_\alpha rS/(nL)$.

If $rh\le Y$, (8), (11) and (13) give

~~~math
       \ln|\mathcal A+X^r\mathcal A|
          \ge S+rh-O_\alpha(\gamma S+rh/L).
~~~

Since $r\le n$ we can pass to the prime cycle at cost $O(D)$ by (6). Here $M_h\le rh\ll M_h$ because $Y\le2S$ eventually. This proves the required lower bound even if $rh$ tends to zero. In that regime (8) controls the relative slope before reduction, and the final estimate retains its additive error.

If $rh>Y$, take

~~~math
       k=\min(b-1,\lceil rh/S\rceil),\qquad
                         r_i=\lfloor ir/k\rfloor\quad(0\le i\le k).
~~~

The offsets are distinct since $h<S$ eventually. Their gaps $g_i$ differ from $r/k$ by at most one, giving

~~~math
       \sum_{i=1}^k\min(S,g_i h)\ge M_h-kh .
~~~

In this case $kS\ll M_h$ since $rh>Y\ge S/2$. By (10), $D\ln(2B_y)\ll y^{1/3-\alpha}S/L$. Apply (9) and replace $`S_*`$ by $S$ and $Y$ by $S$ using (11) and (13). Including the reduction cost from (6), this gives

~~~math
       \ln|b(X_r A)|\ge S+M_h-O_\alpha(kS/L).
~~~

Here $kh$ fits in the same error by (10) and (12). This proves the lower side of (1). When $b=2$ the argument uses only shifts zero and $r$.

For the upper side, use $b(X_r A)\subseteq W^{(b)}(n-r)$ in (10). Also $\ln|b(X_r A)|\le bS+b\ln(n+1)$ and (12) absorbs the second term. This proves (1) and (2).

### An upper estimate at every width for coherent orbits

For any large width and symmetric set $\mathcal A$ satisfying the norm condition before (7), put $\mathcal X_r\mathcal A=\bigcup_{0\le i\le r}X^i\mathcal A$. For $0\le r\le n$,

~~~math
     \boxed{\displaystyle
       \ln |b(\mathcal X_r\mathcal A)|
               \le Y+rh+O(D\ln(2bC)).}                              \tag{14}
~~~

In fact every such sum has norm at most $bC\sqrt D$ both at time zero and at time $n-r$. Use (4) with parameter $-r$. The same upper estimate holds after reduction. Even the full set of integral classes meeting these two endpoint bounds has this upper estimate. It does not require bounded digits. When only the modular orbit is specified, separate word representatives need not be coherent in $\mathcal O$, which is why the proof of the upper side of (1) uses (10).

### Two prescribed shifts of the convex-body subset at every width

Take the [coherent subset in the same prime cycle](a-convex-body-for-every-shift-at-every-width.md#a-subset-in-the-same-prime-cycle) and denote it here by $A'$, its log size by $S'$, its integral lift by $\mathcal A$, and $\ln(n/D)$ by $\Lambda$. For every sufficiently large width at which $t$ is sufficiently small, simultaneously for $0\le r\le n$, put $m_r=\min(S',rh)$. Then

~~~math
 \boxed{\displaystyle
   -O(D+m_r/\Lambda)
    \le \ln|A'+x^r A'|-S'-m_r
    \le O\big(D+r S'/(n\Lambda)\big).}                              \tag{15}
~~~

The upper error can be taken to be zero when $rh\ge S'$. Indeed by (1) of the cited theorem, $S'=Y+O(D+Y/\Lambda)$, and $D\ln(1/t)\ll t^{1/3}Y$ by the degree bound there. Thus $S'\asymp Y$ and $`|S_*-S'|\ll D`$ by (6). For $0<rh\le Y$ apply (8) followed by (6), and use $rh\ll m_r$. For $rh>Y$ use (7) followed by (6), and for $r=0$ use inclusion. The upper bound follows by taking the smaller of $2S'$ and the bound (2) there, using $\ln|T_n|=nt+O(D)$.

In particular, at $R=\lfloor v^{-5/6}S'\rfloor$, $B=\lceil\exp(v^{-1/6})\rceil$ of that construction we get

~~~math
 \begin{aligned}
    \ln |A'+x^R A'|&= S'+Rh+O(v^{1/6} S'/\ln(1/v)),
    \\ \ln |B(X_R A')|&= S'+Rh+O(v^{1/6} S'/\ln(1/v)).
 \end{aligned}
~~~

Indeed $v\sim t$ as $t\to0$, $Rh\ll v^{1/6}S'$, $R/n\le v^{1/6}$ since $S'\le nv$, $\Lambda\gg\ln(1/v)$ and $D\ln(2B)\ll v^{1/6} S'/\ln(1/v)$. Apply the same upper bound from the cited theorem at $B$, and use (15) for both lower bounds. These last estimates need no selection of widths by averaging.

Thus at the chosen inputs the lower count from two prescribed shifts already achieves the leading gain in (2). The gain remains at the scale allowed by the previous upper bound. This does not yield uniform positive exponential growth.
