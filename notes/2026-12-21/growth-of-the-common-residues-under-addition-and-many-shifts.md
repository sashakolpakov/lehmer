# Growth of the common residues under addition and many shifts

## Two growth estimates

Use the [experiment with two consecutive halves](the-common-residues-of-two-consecutive-halves.md#two-counts-in-the-same-cyclic-group). At $n=2^j$ take any minimizing prime $p$ and multiplier $x$ in that experiment, the projection $P$ of rank $s$, and the sets

~~~math
 \begin{aligned}
   T&=\{[a]:a\in[-63,63]^n\cap\mathbb Z^n,
                      \ \|Pa\|_2\le40000\sqrt s\},
   \\ U&=T+x^nT,\qquad W=T\cap x^n T,\qquad I=|W|.
 \end{aligned}
~~~

Here $[a]=\sum_i a_ix^i\bmod p$ starting at zero. Write $bA$ for the sum of $b$ copies of $A$ and $X_r A=\bigcup_{i=0}^r x^i A$. In $b(X_r A)$ the shifts of different summands can be chosen independently.

Let $t_m$ be the [fitting shift minimum](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#a-bound-with-the-actual-error-in-the-minimum), $t=t_{2n}$, $D$ the degree of any fitting minimizer at $2n$, and $L=\ln(1/t)$.

The strongest restriction is [equation (15)](#direct-expansion-of-the-original-intersection-at-the-relevant-widths). If the gap fails, then on indices carrying a divergent part of the series, one can take at least $n/(2(\ln n)^2)$ shifts and sum $\lceil\exp(t^{-1/3+1/128})\rceil$ elements of their union. Even this larger set has size at most $I^{1+O(t^{1/128})}$. These indices can be taken where the change of rate on doubling the length tends to zero.

**Theorem.** If $t\to0$, then at all sufficiently large widths, uniformly for every integer $b\ge1$,

~~~math
       \boxed{\displaystyle
            \ln I\gg L,\qquad
            \ln\frac{|bW|}{I}\ll\frac{\ln(2b)}L\,\ln I .}             \tag{1}
~~~

This concerns the common values themselves. In particular $|bW|=I^{1+o(1)}$ whenever $\ln b=o(L)$.

Unconditionally, for $0\le r\le n$ and $b\ge1$,

~~~math
       \boxed{\displaystyle
          \ln|b(X_r W)|\le 4n(t_{2n}-t_{4n})
                              +O\big(D\ln(2b)+rt\big).}             \tag{2}
~~~

Thus long intervals of possible shifts and large numbers of summands can be used together, with only an additive charge for the shift range. All constants in (1)–(2) are absolute.

Here is a consequence for the positive-growth problem. Put

~~~math
  b=\left\lceil\exp(t^{-1/6})\right\rceil,\qquad
  r=\min\left(n,\left\lfloor
        \frac{n}{(\ln n)^2}+t^{-5/6}\ln I
                 \right\rfloor\right).
~~~

Then

~~~math
      \boxed{\displaystyle
           \sup_N \sum_{j_0\le j\le N}
          \frac{\ln|b(X_r W)|-2\ln I}{\ln|U|}<\infty .}              \tag{3}
~~~

In particular, expansion $|b(X_r W)|\ge I^{2+\epsilon}$ at all sufficiently large widths for some fixed $\epsilon>0$ would prove a positive exponential rate for ordinary binary subset sums. Only the regime $t\to0$ needs to be tested. We also obtain sets $A$ containing $W$ for which

~~~math
       \sum_j \frac{\ln(|b(X_r A)|/|A|)}{\ln |U|}<\infty             \tag{4}
~~~

unconditionally, with a controlled construction by iterating the same operation on $W$. This places an additional restriction on a possible failure of the gap.

## Comparing the codimension at half width with the common values

At the selected input let $C_m$ denote the minimum of $`\ln\det M+u(m-\mathop{\mathrm{rank}}M)`$ over sublattices of the modular kernel of width $m$, with $u=\ln\sqrt2$. Take the greatest-rank minimizer $M_m$ of codimension $k_m$. We use covolumes in the respective spans.

By the [cost estimates at the selected input](the-common-residues-of-two-consecutive-halves.md#cost-and-dimension-at-the-chosen-input),

~~~math
        k_{2n}\le D,\qquad C_{2n}=2nt+O(D),\qquad
               \ln |U|\ge 2nt-\ln2.
~~~

We also need the upper bound with the **actual** codimension,

~~~math
                        \ln |U|\le C_{2n}+O(k_{2n}).                 \tag{5}
~~~

Indeed $P$ projects off the span of the vectors $a$ with both $(a,0)$ and $(0,a)$ in $M_{2n}$. These vectors form a saturated lattice by saturation of $M_{2n}$, and $s\le 2k_{2n}$. Hence the projections of representatives of $U$ off $M_{2n}$ have norm $O(\sqrt{k_{2n}})$. Use the [projected ball estimate](the-common-residues-of-two-consecutive-halves.md#what-is-lost-on-joining-the-two-halves).

Define $T_0$ as for $T$ with digits $[-32,31]$ and bound $20000\sqrt s$. We have

~~~math
        T_0\subseteq T,\qquad T_0-T_0\subseteq T,\qquad
        \ln|T_0|\ge C_n-O(1),\qquad |T_0|^2\le I |U|.                \tag{6}
~~~

For the third assertion apply [the single quadratic constraint and (6)](a-finite-count-of-distinct-sums-with-a-bound-in-every-direction.md#one-quadratic-constraint-at-a-time) at the same input with quadratic form $P/s$ when $s>0$, using any positive form of trace one otherwise. The last assertion counts the largest fiber of $T_0\times T_0\to U$ by differences from one representation.

Suppose now $t\to0$. We claim

~~~math
                      k_n L\ll 2C_n-C_{2n}.                          \tag{7}
~~~

Throughout $n/2\le m\le 2n$ the costs are at most $C_{2n}=O(nt)$ by [monotonicity and the degree bound](the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension). All these minimizing lattices are nonzero, with $1\le k_m\ll nt$, and their codimensions are nonincreasing. They are saturated in the ambient integer lattice, since their determinants are less than $p$. Choose the last $w\le n$ in this range with $k_{w-1}=k_w=k$. Such a pair exists since $nt=o(n)$. All subsequent steps through $n$ drop codimension, so $n-w\le k$.

The [equal codimension argument](the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension) identifies $M_w$ with all fitting multiples of a primitive polynomial $F$ of degree $k$ with nonzero constant coefficient and $F(x)=0$ modulo $p$. Its log measure $h$ is at most $C_w/(w-k)\ll t$ by Jensen, so it is monic up to sign and has unit constant term. Take the monic sign. Let $E_F(v)$ be the log volume of its first $v$ shifts less $vh$. Since $k\ll nt$,

~~~math
                   E_F(w-k)\gg k L .
~~~

Indeed $\lfloor t^{-1/2}\rfloor$ disjoint blocks of $k$ powers fit at width $w$. The [block bound (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) at their combined width gives this lower bound on log volume, and the linear term at that width is $O(k\sqrt t)$. Use monotonicity of the excess. By [comparison of widths (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error),

~~~math
                E_F(2n-k)\le(1+O(1/L))E_F(w-k).
~~~

Testing all fitting multiples at $2n$ and using $C_n\ge C_w$ gives

~~~math
  2C_n-C_{2n}\ge
     2E_F(w-k)-E_F(2n-k)+uk-(2(n-w)+k)h\gg kL,
~~~

proving (7). Combining (5)–(7) gives

~~~math
              k_n L\ll\ln I+O(k_n+1),\qquad k_n L\ll\ln I            \tag{8}
~~~

after absorption, since $k_{2n}\le k_n$ and $k_n\ge1$. This proves the first bound in (1).

## Doubling inside the two projected halves

We show for all $b\ge1$ that

~~~math
                         |bT|\ll (C b)^{k_n}|T_0|                    \tag{9}
~~~

with an absolute $C$. Retaining the constraint involving $P$ avoids an extra logarithm of the width.

Write $\Lambda$ for the modular relation lattice in width $n$, $E$ for the span of $M_n$ and $\pi$ for orthogonal projection onto $E^\perp$. Put $\Gamma=\pi\Lambda$. By the [isometric embedding property](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), both padded copies of $M_n$ lie in $M_{2n}$. Consequently $P$ vanishes on $E$.

For $R>0$ define

~~~math
       Z_R=\{y\in\mathbb R^n:\|y\|_\infty\le R,
                             \ \|Py\|_2\le 1000R\sqrt s\}.
~~~

Write $V(R)$ for the volume of $\pi Z_R$ modulo $\Gamma$ using unnormalized Lebesgue volume in the quotient. For $R\ge 1$,

~~~math
                       V(R)\le R^{k_n}V(1)
~~~

by [the star-shaped domain argument](a-finite-count-of-distinct-sums-with-a-bound-in-every-direction.md#growth-on-adding-more-copies-at-the-same-input) for the norm with unit ball $\pi Z_1$.

Every point of $\pi Z_1\bmod\Gamma$ has a representative in $Z_1$ before projection. Each fiber above it in $\mathbb R^n/\Lambda$ has volume $\det M_n$, and the entire fiber can be represented by points of sup norm at most $6$ with $P$-projection norm at most $1000\sqrt s$. Indeed the [central section estimate](the-full-fitting-lattice-at-twice-the-minimum.md#an-integer-experiment-with-a-summable-relative-error) gives covering radius at most $\pi_{\rm circ} e^u<5$ for $M_n$ in $E$ in ambient sup norm, where $\pi_{\rm circ}$ denotes the circle constant. Corrections in $E$ have zero $P$-projection.

Round by $y\mapsto\lfloor y+Z\rfloor$ with one common random vector of independent uniform $[0,1)$ coordinates. For a fixed $y$, the centered rounding errors have independent coordinates of variance at most $1/4$, hence expected squared $P$-projection at most $s/4$. With probability at least $1/2$ this gives a representative allowed for $T_0$. For fixed $Z$ the preimage of each residue class modulo $\Lambda$ has volume one. Integrating as in [the matrix estimate](a-finite-count-of-distinct-sums-with-a-bound-in-every-direction.md#volume-of-the-admissible-classes) gives

~~~math
                       |T_0|\ge\tfrac12 V(1)\det M_n.
~~~

Conversely, for each value in $bT$, take an integral representative of sup norm at most $63b$ and $P$-projection norm at most $40000b\sqrt s$. Add a centered unit cube. At least half its volume has added projection norm at most $\sqrt s$ by the same second moment argument. The corresponding pieces lie in $Z_{64b}$, are disjoint modulo $\Lambda$ up to boundaries, and project into $\pi Z_{64b}\bmod\Gamma$. Thus

~~~math
                 |bT|\le 2V(64b)\det M_n ,
~~~

proving (9). All projection constraints are vacuous when $s=0$.

Use a fixed representation of each value of $U$. Adding an element of $bW$ to its first summand and subtracting it from the second gives the injection

~~~math
             U\times bW\longrightarrow (b+1)T\times x^n (b+1)T .
~~~

Indeed the sum determines the original representation and hence the added element. Now (6), (8), (9) give

~~~math
     \frac{|bW|}{I}
                    \le\frac{|(b+1)T|^2}{|T_0|^2}
                    \ll (C'(b+1))^{2k_n}.
~~~

This proves the second bound of (1).

## A joint upper bound for every choice of shifts

For the rest of the proof there is no assumption that $t\to0$. We first need $C_{2n+r}\le C_{2n}+O(rt)$ for $0\le r\le n$. In fact $C_m$ is concave in the integer width. Place two copies of $M_m$ one step apart and apply the [intersection and sum determinant inequality](the-common-residues-of-two-consecutive-halves.md#cost-and-dimension-at-the-chosen-input). The intersection is supported on the $m-1$ common sites and the sum on the $m+1$ sites of the union. Both are modular relations at the stated widths after shifting. Codimensions add, so

~~~math
                       C_{m-1}+C_{m+1}\le 2 C_m .
~~~

Since $C_0=0$ and $C_{2n}=O(nt)$, this proves the required bound.

Let $N_r$ consist of the integral vectors $a$ on $n+r$ sites whose two placements at offsets $0,n$ in $2n+r$ sites both belong to $M_{2n+r}$. This is saturated because $M_{2n+r}$ is saturated by the determinant bound $\exp((2n+r)u)<p$. Its codimension is at most $2k_{2n+r}\le2D$. The codimension inequality uses $M_{2n}\ne0$ eventually, as $k_{2n}\le D=o(n)$ by the [summable estimate (9)](a-finite-count-of-distinct-sums-with-a-bound-in-every-direction.md#transfer-of-the-series-on-dyadic-scales).

Place two copies of $M_{2n+r}$ at offsets $0,n$ in $3n+r$ sites. Their intersection is exactly $N_r$ on the middle $n+r$ sites. The same determinant argument, now dropping a nonnegative codimension cost on the intersection, gives

~~~math
 \begin{aligned}
        \ln\det N_r
              &\le 2 C_{2n+r}-C_{3n+r}
              \\ &\le 3nt-2nt_{4n}+O(D+rt).
 \end{aligned}                                                       \tag{10}
~~~

Indeed monotonicity and concavity give $C_{3n+r}\ge C_{3n}\ge(C_{2n}+C_{4n})/2$. Use $C_{4n}\ge4nt_{4n}$ by the [universal lower bound (5)](the-full-fitting-lattice-at-twice-the-minimum.md#an-integer-experiment-with-a-summable-relative-error), which applies at this same prime and order.

Let $P_r$ project off the span of $N_r$. For every $0\le i\le r$, placement at offset $i$ sends $N_0$ into $N_r$, since both placements of the original vectors in $M_{2n}$ are sent into $M_{2n+r}$. Hence

~~~math
                    \|P_r X^i a\|_2\le\|P a\|_2,
~~~

where $X^i$ acts on words by padding and shifting. It follows that any sum of $b+1$ independently shifted elements of $T$ has a representative in $n+r$ sites with $P_r$-projection norm at most $40000(b+1)\sqrt{2D}$.

The projected lattice count therefore gives

~~~math
         \ln|(b+1)(X_r T)|
                    \le\ln\det N_r+O\big(D\ln(2b)\big).              \tag{11}
~~~

Indeed if $`a=\mathop{\mathrm{rank}}P_r`$ is positive the ball estimate costs $O(a\ln(C b\sqrt{D/a}))$ since $a\le2D$, using a cell of radius at most $\sqrt a/2$. This is $O(D\ln(2b))$ by $a\ln(2D/a)=O(D)$. At rank zero all the readings agree.

Every element of $b(X_r W)$ is simultaneously in $b(X_r T)$ and $x^n b(X_r T)$. The same injection with the fixed representations of $U$ yields

~~~math
        |U|\,|b(X_r W)|\le |(b+1)(X_r T)|^2 .
~~~

Combining (10)–(11) with $\ln|U|\ge2nt-\ln2$ proves (2).

## Summing over dyadic widths

Use the values of $b,r$ after (2). For each $j$ set

~~~math
    q_j=t_{2^{j+1}}=t,\quad d_j=\ln(q_j/q_{j+1}),\quad
    e_j=D/(nt),\quad a_j=\ln I/\ln|U| .
~~~

Taking $b=1,r=0$ in (2) and using [the lower and volume bounds (5)–(8)](the-common-residues-of-two-consecutive-halves.md#the-two-series) gives

~~~math
  d_{j-1}-O(e_j)\le a_j\le2d_j+O(e_j),\qquad
     \ln|U|=2nt+O(D),\qquad d_j=O(1).
~~~

For $0\le c<1/3$ and every $\eta>0$,

~~~math
        \sum_j e_j q_j^{-c}<\infty,\qquad
                  \sum_j q_j^\eta d_j<\infty.                       \tag{12}
~~~

Indeed the second sum is bounded by telescoping $q_j^\eta-q_{j+1}^\eta$ using bounded drops. For the first, the [degree estimate (9) and its strengthening](a-finite-count-of-distinct-sums-with-a-bound-in-every-direction.md#transfer-of-the-series-on-dyadic-scales) give $e_j\ll q_j^{1/3}d_j$ if $q_j\to0$, and $e_j\ll d_j$ otherwise.

In particular

~~~math
     \sum_j\left(e_j\ln(2b)+\frac rn\right)<\infty,                  \tag{13}
~~~

since $r/n\ll(\ln n)^{-2}+q_j^{1/6}a_j$. Thus (2) gives

~~~math
  \frac{\ln |b(X_r W)|-2\ln I}{\ln|U|}
           \le 2(d_j-d_{j-1})+O(e_j\ln(2b)+r/n).
~~~

This proves (3) by telescoping. If the indicated expansion holds, then $\sum_j a_j<\infty$, proving the positive conclusion by [the common-residue criterion (2)](the-common-residues-of-two-consecutive-halves.md#two-counts-in-the-same-cyclic-group).

## Sets containing the original common values

To obtain (4) let

~~~math
           K=\min\{\lceil t^{-1/12}\rceil,\lfloor n/r\rfloor\},
          \qquad A_0=W,\qquad A_{l+1}=b(X_r A_l).
~~~

Here $r>0$ eventually. These sets increase since $0\in W$. By induction $A_K\subseteq b^K(X_{Kr}W)$, so (2) gives

~~~math
         \ln|A_K|\ll nt d_j+D K\ln(2b)+Krt .
~~~

Choose $0\le l<K$ minimizing $\ln(|A_{l+1}|/|A_l|)$ and put $A=A_l$. Dividing the last estimate by $K\ln |U|$ shows

~~~math
     \frac{\ln(|b(X_r A)|/|A|)}{\ln|U|}
                 \ll \frac{d_j}{K}+e_j\ln(2b)+r/n .
~~~

Since $1/K\le t^{1/12}+2r/n$, (12)–(13) prove (4).

Moreover,

~~~math
          a_j\le\frac{\ln|A|}{\ln|U|}\le2d_j+z_j,\qquad
             z_j\ge0,\quad\sum_j z_j<\infty .                       \tag{14}
~~~

Indeed the extra charges $e_j K\ln(2b)$ and $Kr/n$ are summable. The first follows from (12) with $c=1/4$. For the second, $Kq_j^{1/6}a_j\ll q_j^{1/12}a_j$ is summable by (12). Also $K\ll(\ln n)^{1/4}$ by the [degree lower bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) applied to any nontorsion root of a fitting minimizer at $2n$. Thus $K/(\ln n)^2$ is summable on dyadic widths. Apply (2) to $A_K$ again, retaining its leading coefficient, to obtain (14).

In particular, if the gap fails, the sum of $\ln|A|/\ln|U|$ diverges while the sum in (4) converges. For any fixed $\epsilon>0$, the indices with $|b(X_r A)|\ge |A|^{1+\epsilon}$ then contribute only a finite amount to the divergent sum. These sets are built inside the original prime fields using just addition and multiplication by the original powers. We have no lower bound forcing such expansion on a divergent part of the series.

## Direct expansion of the original intersection at the relevant widths

We can avoid the enlargement in (4) on a set of widths that must carry a divergent contribution if the gap fails. Use $\eta=1/128$ and put

~~~math
       B=\left\lceil\exp(t^{-1/3+\eta})\right\rceil,\qquad
       R=\min\left(n,\left\lfloor
                  n/(\ln n)^2+t^{-1+\eta}\ln I\right\rfloor\right).
~~~

The following consequence strengthens the sufficient test after (3).

**If $t\to0$**, there is a set of dyadic indices $\mathcal J$ such that

~~~math
 \boxed{\begin{gathered}
       \sum_{j\in\mathcal J}\frac{\ln I}{\ln|U|}=\infty,\qquad
                |B(X_R W)|\le I^{\,1+C t^\eta}\quad(j\in\mathcal J),
       \\ R\ge \frac{n}{2(\ln n)^2},\qquad
       R\ge \tfrac12 t^{-1+\eta}\ln I\quad(j\in\mathcal J).
 \end{gathered}}                                                       \tag{15}
~~~

Here $C$ is absolute. In particular, to force the positive gap it would suffice to show $`|B(X_R W)|\ge I^{\,1+t^{1/256}}`$ at all sufficiently small rates. It is enough to prove the expansion at the small changes of rate specified below. The elements used in one sum may come from any $B$ shifts in the interval, with repetitions.

### The pointwise estimate when the rate changes little

Write $Z=n(t_{2n}-t_{4n})$. We use [the determinant comparison at a small change of rate, (3) and (6)](the-determinant-of-the-common-residues-at-a-small-change-of-rate.md#the-only-change-of-factors-we-exclude). At $Z\le\delta nt$ for a sufficiently small absolute $\delta>0$ and sufficiently small $t$, it provides a monic polynomial $G$ of degree $d\le D$ vanishing at $x$, with

~~~math
       M_{2n}\subseteq\Lambda_{2n}^G,\qquad
       \ell_G(2n)\le 2nt+O(D),\qquad
       \ell_G(n)\le C_n+O(t^\eta Z).
~~~

Here $\Lambda_l^G$ consists of the integral multiples of $G$ on $l$ positions and $\ell_G(l)$ is its log covolume. The cited result uses the same choices at ties as here. The first inclusion implies $N_0\subseteq\Lambda_n^G$, so every shift by $0,\ldots,r$ sends $N_0$ into $\Lambda_{n+r}^G$. We can thus use the projection off the latter lattice instead of $P_r$ in (11), with $\ell_G(n+r)$ instead of $\ln\det N_r$. The injection with $U$ is unchanged. By concavity of $\ell_G$ in the width, its vanishing at $d$, and $d=o(n)$, we have

~~~math
           \ell_G(n+r)-\ell_G(n)
             \le \frac{r\ell_G(n)}{n-d}\ll rt.
~~~

Use the lower bound $\ln I\ge2C_n-\ln|U|-O(1)$ of (6). The result for $0\le r\le n$ and any $b\ge1$ is

~~~math
       \boxed{\displaystyle
       \ln\frac{|b(X_r W)|}{I}
               \ll t^\eta Z+D\ln(2b)+rt .}                          \tag{16}
~~~

In particular (4) holds with $W$ itself throughout the widths with $Z\le\delta nt$. Indeed $t^\eta Z/(nt)\le t^\eta d_j$ and we have (12)–(13).

### Why large changes cannot account for the whole series

Assume $t\to0$. Choose any fixed $0<\rho\le\delta$, so that $d_j\le\rho$ implies $Z\le\delta nt$. We claim

~~~math
         \sum_{\substack{j:\ d_j\le\rho\\d_j\le2d_{j-1}}} d_{j-1}
                            =\infty.                                 \tag{17}
~~~

If $d_j\le\rho$ eventually, use $\sum d_j=\infty$ and the fact that omitting the indices with $d_j>2d_{j-1}$ costs at most half the sum of $d_j$ on each initial segment. Otherwise there are infinitely many crossings from $d_{j-1}>\rho$ to $d_j\le\rho$. Indeed $d_j>\rho$ eventually would imply exponential decay of $q_j$ in $j$, contrary to $q_j\gg j^{-3}$ by the degree lower bound used after (14). Each such crossing contributes more than $\rho$. This proves (17).

Since $D/(nt)\ll t^{1/3} d_j$ when $t\to0$, the lower bound for $a_j$ after (11) implies that on these indices $a_j\ge d_{j-1}/2$ eventually. Thus $Z\le nt d_j\ll\ln I$ and the sum of $a_j$ diverges there. We may further restrict to

~~~math
                 a_j\ge t^{-\eta}/(\ln n)^2                          \tag{18}
~~~

since the complementary terms have finite sum by $q_j\gg j^{-3}$. Take these indices after discarding finitely many initial ones as $\mathcal J$.

Now $D\ln(2B)\ll t^\eta Z$ by the same degree estimate and $1-t_{4n}/t\asymp d_j$. The contribution $Rt$ is $O(t^\eta\ln I)$ by (18). Since $a_j$ is bounded, $t^{-1+\eta}\ln I=O(nt^\eta)=o(n)$ and the cap at $n$ is inactive eventually. This proves (15) from (16).

Even if one requires $d_j\to0$ on $\mathcal J$, the conclusion holds. Apply the construction to successively smaller $\rho$ tending to zero, selecting a finite block of terms of total weight at least one beyond all previous selections each time. The constants in (15) are uniform for $\rho\le\delta$. The remaining step is a lower bound for expansion. Neither the bounded additive growth in (1) nor the persistence under many powers in (15) rules out such intersections.
