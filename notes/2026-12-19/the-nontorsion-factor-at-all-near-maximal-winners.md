# The nontorsion factor at all near-maximal winners

The minimizing lattice at the near-maximal threshold has only one nontorsion factor in the gcd of its rows. This includes multiplicities, holds for all four choices of the finite statistic, and persists through an interval of lower thresholds. For the digit-support minimum we also show that every power of a sufficiently high degree lift has at least half its degree.

## Setup and conclusions

Use any of the [four finite experiments](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#four-finite-experiments), with either allowed prime range. Take $n=2^j$, $q=\lceil\sqrt n\rceil$, $v=\frac12\ln n$. At a minimizing pair let $Y=ng_j$ be the chosen statistic. In particular for the support statistic,

~~~math
       Y=\ln |B|,\qquad
       B=\left\{\sum_{i=0}^{n-1} b_i x^i:
                               b_i\in\{0,\ldots,q-1\}\right\}
                              \subseteq\mathbb F_p .
~~~

Write $B_t(n)$ for the minimum of log covolume plus $t$ times codimension over sublattices of the integer relation lattice on these powers. Use $M_t$ for the greatest-rank minimizing lattice, $k_t$ for its codimension, and $F_t$ for the primitive gcd of its rows with positive leading coefficient when the lattice is nonzero. Use the [lift](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#transporting-a-low-cost-to-the-next-prime-range) at $v$, with nontorsion algebraic unit $\alpha$ of minimal polynomial $P$, degree $d$ and log measure $H=\ln M(P)$. Put

~~~math
                    R=n/d,\qquad U=R^{1/4}(\ln R)^{3/4}.
~~~

**Theorem 1.** There are absolute constants $`c,c'>0`$ such that, at every sufficiently large index and every tie,

~~~math
       \boxed{\displaystyle
             v-\min\{v/2,cU\}\le t\le v
             \quad\Longrightarrow\quad F_t=P C_t}                    \tag{1}
~~~

where $C_t$ is a monic product of cyclotomic polynomials, possibly $1$. In particular the lift at $v$ is unique up to conjugacy. Moreover for any nontorsion algebraic unit $\beta$ of degree $e\le d/2$,

~~~math
 \boxed{\displaystyle
          \ln M(\beta)\ge
             \tfrac12 H+c'\left(\frac{\ln R}{R}\right)^{3/4}
                        +\frac{v(d-2e)}n .}                           \tag{2}
~~~

The displayed comparison uses the *actual* lifted degree and log measure. A cheaper unit of half the degree and at most half the log measure is therefore impossible, without a degree cutoff hypothesis on $H$.

**Theorem 2.** At a digit-support winner,

~~~math
                     \boxed{\ln |B|\ge B_v(n)-O(d).}                  \tag{3}
~~~

For sufficiently large $d$ this gives

~~~math
       \deg\beta\le d/3\quad\Longrightarrow\quad \ln M(\beta)>H       \tag{4}
~~~

for every nontorsion algebraic unit $\beta$. For every integer $m\ge1$,

~~~math
           \boxed{\displaystyle
              [\mathbb Q(\alpha):\mathbb Q(\alpha^m)]\le 2,}          \tag{5}
~~~

and the degree is preserved at every odd power and at the prime two. The sufficient lower bound on $d$ in (4)–(5) is absolute. In particular these conclusions apply eventually on any sequence of digit-support winners of vanishing rate, by finiteness in bounded degree and bounded measure.

## The cost at one threshold and the trial at a smaller degree

The [dimension comparison](one-sumset-doubling-at-the-near-maximal-minimum.md#the-dimension-at-the-selected-pair) and the [pointwise estimates](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#keeping-the-intermediate-dimension-in-four-estimates) give

~~~math
        B_v(n)<0.21n,\quad d\le k_v\le k_{v/2}\le5d,\qquad
        R\gg\ln n,\qquad H\gg(\ln j/j)^3.
~~~

The last inequality is the [degree lower bound (8)](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#transporting-a-low-cost-to-the-next-prime-range) applied to the lift. The minimizing lattices through threshold $v$ agree with those at $\alpha$. In particular they are saturated in $\mathbb Z^n$, by the torsion-free native image. At $v/2\le t\le v$ the gcd $F_t$ is defined since $k_t\le 5d=o(n)$. It is divisible by $P$. Put $D_t=\deg F_t$ and $h_t=\ln M(F_t)$. Jensen and Parseval on successive pivots give

~~~math
           (n-k_t)h_t\le \ln\det M_t=B_t(n)-t k_t .                   \tag{6}
~~~

Indeed order an integer basis by increasing last pivot. Each orthogonal residual is still a real multiple of $F_t$, with quotient of nonzero integral leading coefficient by Gauss's lemma. Hence $`h_t\le0.21n/(n-k_t)<0.3`$ eventually. This forces unit end coefficients, so $F_t$ is monic. Its constant coefficient is nonzero since both endpoints are used. An unused endpoint would allow translating the nonzero minimizing lattice one site, with both copies in the greatest-rank minimizer by the lattice comparison, which is impossible by the extreme occupied coordinate.

We record an error term that is small on both relevant scales. Uniformly at a winner we have

~~~math
           Y\ge B_v(n)-O(d\ln R)-o(nH).                              \tag{7}
~~~

Also for every nontorsion algebraic unit of degree $e\le5d$ and log measure $`h<0.4`$,

~~~math
           Y\le n h+2v e+O(d\ln R)+o(nH).                            \tag{8}
~~~

For (7) take $l=10\ln j$ in the [pointwise estimate (10)](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#keeping-the-intermediate-dimension-in-four-estimates). Indeed $\ln j\ll\ln R$, and the remaining error is $O(n j^{-9})=o(nH)$. For (8) use that unit as a trial in the same experiment, reducing it at an available prime by the [uniform transfer](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#transporting-a-low-cost-to-the-next-prime-range). The native trial cost at $v$ is at most $nh+2ve$ by the fitting shifts and the Vandermonde bound $nh+(e/2)\ln n$ on their log volume. Its native codimension at $v/2$ is at most $5e$ by the pivot argument (6) with the minimal polynomial, and the modular codimension is no larger by inclusion. Apply the upper half of the same pointwise estimate with this dimension. This proves (8).

### Extending by the excess codimension

The following estimate retains the full codimension cost of a prescribed degree. It matters here that the rows can be extended within $`k_t-D_t`$ shifts. Write $k=k_t$, $D=D_t$, $F=F_t$, and let $T_F(l)$ denote the volume of the first $l$ coefficient shifts of $F$. We claim

~~~math
          \boxed{\displaystyle
               B_t(n)\ge tD+\tfrac12 \ln T_F(n-D).}                  \tag{9}
~~~

To see this start with the rational span of $M_t$ and at each step adjoin its translates through one further site. In detail the span $V_i$ of translates by $0,\ldots,i$ at width $n+i$ has gcd $F$, uses both endpoints and satisfies $`V_{i+1}=V_i+T V_i`$ with indeterminate $T$. A dimension gain of one implies that $V_i$ consists of all fitting multiples of $F$ by the [consecutive shift argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Each gain is at least one by the rightmost pivot, and until the full span is reached each gain is at least two. Since the codimension can never go below $D$, the full span is reached at some $i\le k-D$.

At each step the new integer translate of $M_t$ increases log covolume by at most $t$ times the rank gain, by the orthogonal quotient bound from optimality. Indeed the intersection with the previous lattice is a trial inside the translate, and projection off the previous span contracts the quotient volume. The total rank added is $i+k-D\le 2(k-D)$. Saturation gives the lattice of fitting multiples of $F$ by Gauss's lemma. Reducing the shift count can only decrease volume, since each new orthogonal residual has leading coordinate one. Consequently

~~~math
       \ln T_F(n-D)
            \le\ln\det M_t+2t(k-D)\le2(B_t(n)-tD),
~~~

which proves (9).

By the [uniform fourth-root bound (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md), we have $D+\ln T_F(n-D)\gg d U$ since $F(\alpha)=0$ and $D\le5d=o(n)$. As $U\to\infty$, (9) and (6) give, with some absolute $`c_0>0`$,

~~~math
         B_t(n)\ge tD+\max\{(n-k)h_t,\ c_0 d U\}.                     \tag{10}
~~~

In (6) we used $k\ge D$. This lower bound holds throughout $[v/2,v]$.

### Excluding extra factors and cheaper units

For $v-t\le cU$ with $c$ sufficiently small, we can take three quarters of the first entry and one quarter of the second in (10). Since $D\le5d$, $k=o(n)$, $h_t\ge H$ and $\ln R=o(U)$, (7) then implies

~~~math
                   Y\ge vD+\tfrac23 n h_t+c_1 dU                      \tag{11}
~~~

with $`c_1>0`$ absolute. If $F$ had two nontorsion irreducible factors counting multiplicity, apply (8) to a root of each. Their degree sum is at most $D$ and their log measures sum to at most $h_t$, so

~~~math
                 2Y\le n h_t+2vD+O(d\ln R)+o(nH).
~~~

This contradicts (11). Since $P\mid F$, this proves (1).

For $e\le d/2$ use (8) once at $\beta$, together with (11) at $t=v$, $D\ge d$, $h_t\ge H$. Absorbing the errors proves (2) when $`\ln M(\beta)<0.4`$. Otherwise the conclusion is immediate from $`H<0.3`$, $vd/n\le0.21$ and $U/R=o(1)$.

For instance, if a prime $p_0$ does not divide the gcd of the positive exponents of $P$, the power $\alpha^{p_0}$ preserves its degree. Indeed the [divisor-list construction (3)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#exact-factorization-of-a-stride) at this prime has $u=1$ because $u$ divides $p_0$ and the relative degree is less than $p_0$. A relative degree of at least two would supply a nontorsion unit of degree at most $d/2$ with log measure at most $H/2$, contrary to (2). Thus for every one of the four statistics, all prime degree losses are full substitutions.

## The lower bound for digit support

We prove (3). For this calculation work in the native reading at $\alpha$, which has the same digit partition by the [norm estimate](one-sumset-doubling-at-the-near-maximal-minimum.md#the-dimension-at-the-selected-pair). Denote its relation lattice by $\Lambda$. Let $M=M_{v/2}$, $k=k_{v/2}$, and $\pi$ the orthogonal projection onto the $k$-dimensional orthogonal complement of $M$. Put

~~~math
          Z_0=\pi[-1/2,1/2]^n,\qquad
          \Gamma=\pi\mathbb Z^n,\qquad J=\pi\Lambda .
~~~

By saturation of $M$, $\Gamma$ is a lattice of determinant $1/\det M$. Two projected integer points give the same reading exactly when their difference is in $J$.

Every point of $\Gamma$ in $(q/4)Z_0$ gives a reading in a fixed translate of $B$. Indeed write the point as $\pi a=\pi w$ for integral $a$ and $`\|w\|_\infty\le q/8`$. The [rounding estimate (5)](one-sumset-doubling-at-the-near-maximal-minimum.md#rounding-inside-the-relation-space) gives $m\in M$ at coordinatewise distance $o(q)$ from $a-w$. Thus $a-m$ lies in the centered integral box of radius $\lfloor(q-1)/2\rfloor$ eventually. That box fits in one translate of the digit cube.

Let $`K=Z_0\cap\sqrt k\,\mathbb B_k`$ with $\mathbb B_k$ the Euclidean unit ball. Its volume is at least $e^{-O(k)}$ by the [projected cube estimate following (14)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#passing-to-the-later-polynomial). This uses only orthogonal projection, since the projected uniform cube has density at most $e^{k/2}$ and expected squared norm $k/12$. Averaging the lattice count in a translate of $(q/8)K$ over a fundamental domain and subtracting one lattice point of a maximizing translate gives

~~~math
                 |\Gamma\cap(q/4)K|\ge e^{-O(k)} q^k \det M .          \tag{12}
~~~

Here the difference body fits exactly since $K$ is symmetric and convex.

Every coset of $J$ contains at most

~~~math
               e^{O(k)}\max_{A\subseteq J}
                                  \frac{q^{\mathrm{rank}\,A}}{\det A}
~~~

points of $(q/4)K$, with the maximum over sublattices. Indeed these points have norm at most $q\sqrt k/4$. Bound their number by the translated Gaussian sum at scale $q$ times $e^{O(k)}$, then apply Poisson centering and the [general Gaussian bound (10)](../2026-12-18/a-pointwise-spectral-count-from-one-shift-determinant-at-the-original-multiplier.md#a-gaussian-estimate-using-the-intermediate-codimension) in the span of $J$. This also holds if $J$ has rank zero.

Dividing (12) by this bound and using the rounding observation gives

~~~math
      \ln |B|\ge
         \min_{A\subseteq J}\big((k-\mathrm{rank}\,A)\ln q+
                                    \ln\det M+\ln\det A\big)-O(k)
                    \ge B_v(n)-O(k).
~~~

For the last step lift a basis of $A$ to $\Lambda$ and adjoin $M$. The rank gain is $`\mathrm{rank}\,A`$ and the determinant multiplies by $\det A$ by orthogonal projection. Also $\ln q\ge v$. Since $k\le5d$, this proves (3).

## Every power at the support winner

For the support statistic, suppose a nontorsion algebraic unit of degree $e\le d/3$ has log measure $h\le H$. Take it as an available trial. Using the full remainder space of its minimal polynomial, the [projected cube upper bound](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#keeping-the-intermediate-dimension-in-four-estimates) and the Vandermonde estimate give

~~~math
 \begin{aligned}
          \ln |B|&\le nh+2v e+\tfrac12 e\ln(n/e)+O(e)
                  \\ &\le nH+vd-\tfrac16 d\ln d+O(d).
 \end{aligned}
~~~

Indeed each projected digit remainder can be thickened by the projected fundamental cell from the first $e$ coordinates. All the cells fit up to translation inside $q$ times the projected cube, whose unscaled volume is at most $\binom ne^{1/2}$ by the maximal minors formula and Cauchy–Binet. Also $\ln q=v+O(1)$, and $z\ln(n/z)$ is increasing through $d/3$. On the other hand (3) and the pivot estimate give $\ln |B|\ge nH+vd-O(d)$. This proves (4) for sufficiently large $d$.

There is no full substitution in $P$. Indeed if $P(X)=P_0(X^r)$ with $`r>1`$, the powers $1,\alpha,\ldots,\alpha^{r-1}$ are independent over the field of $\beta=\alpha^r$ by degrees. The digit count at $\alpha$ is therefore the product of the counts at $\beta$ on the $r$ residue classes, with lengths differing by at most one. Concatenating blocks of these lengths at $\beta$ gives at most that product of values. The log measure of $\beta$ is $H$, so this trial is available too.

In fact concatenation strictly decreases the count. Since $`Y=\ln |B|<n\ln q`$ eventually, one residue block admits a nonzero digit difference relation. Take a shortest such relation at $\beta$, of length at most the longest block. Its two end coefficients are nonzero and it has at least two sites. Put a longest block first in the concatenation, placing the first coefficient of this relation at the last site of that block. There is room in the remaining blocks for the rest since even a shortest block has length at least the longest length minus one. The corresponding two digit words give distinct tuples of block readings by their first blocks, and the same concatenated value. This contradicts minimality. The strict inequality $`Y<n\ln q`$ follows, for example, from the bounded normalized support at a winner in the [four experiments](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#the-tail-and-the-sign).

For any $m\ge1$ set $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^m)]$. Since the exponent gcd is one, the [divisor-list construction (3)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#exact-factorization-of-a-stride) gives integers $f,u\ge1$ with $u\mid e$, $u\mid m$ and a nontorsion unit of degree $d/(ef)$ and log measure $uH/(ef)$. For $e\ge3$ this contradicts (4), proving (5). At $e=2$, (2) forces $u=2$ and $f=1$. Thus odd powers preserve degree. At the prime two the absence of a full substitution already gives preservation. The [comparison of radial widths](radial-widths-and-all-powers-of-a-minimizing-digit-set.md#the-norm-to-every-proper-subfield) excludes the remaining possibility of degree loss by two at an even composite exponent.

These estimates restrict the source of the [sumset doubling](one-sumset-doubling-at-the-near-maximal-minimum.md#log-doubling-and-the-degree) and its smaller-degree competitors. They leave open the required summability over widths.
