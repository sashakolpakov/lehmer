# The polynomial for a large probability of missing the windows

We give a necessary arithmetic condition at the **original prime and multiplier** for a large miss probability in the [majority test](poisson-deviations-for-the-covered-fraction-of-a-return.md#a-tauberian-converse-and-one-majority-test). This gives the majority inequality for an order range and a restriction by degree and measure at every order. There is no logarithmic loss in the bounds on the degree and measure.

## A polynomial at the same prime

Let $p$ have bit length $m$ and let $x$ have multiplicative order $R\ge m$ modulo $p$. Use $4\le b\le m$ with $b\to\infty$. Write

~~~math
               r=b^{-1/2},\qquad j=\lceil m/b\rceil,\qquad
               l=\lfloor v/r\rfloor
~~~

for fixed $v>0$. Draw $j$ independent uniform windows of length $b$ on the cycle of $m$ positions. In each draw an independent uniform pair $L_i,R_i$. Condition on $\sum_i x^{L_i}=\sum_i x^{R_i}\pmod p$, with exponents represented in $[0,m)$. Write $P$ for the fraction of the cycle covered and $c_l=\mathbb E(1-P)^l$ for the probability of missing all the windows at $l$ independent uniform points.

**Theorem.** If $c_l\ge a>0$ there is a monic irreducible integer polynomial $F$ with unit constant term, no root of unity, and $F(x)=0\bmod p$. With $d=\deg F$ and $H=\ln M(F)$ it satisfies

~~~math
          \boxed{\displaystyle
            H+d/m\ll_{a,v} r,\qquad R\gg_{a,v}m/r .}                 \tag{1}
~~~

If $c_l\to e^{-2v}$, the [unconditional upper limit](poisson-deviations-for-the-covered-fraction-of-a-return.md#a-tauberian-converse-and-one-majority-test), then one can take

~~~math
       \boxed{\displaystyle
         H\le(1+o(1))r,\qquad d=o(mr),\qquad
                      R\ge(\ln 2-o(1))m/r .}                          \tag{2}
~~~

In particular for $b=9n^2$ and $v=1/3$, the majority inequality holds at every $m\ge9n^2$ whenever either

~~~math
                 R\le c mn
             \qquad\text{or}\qquad
                 \ln m\le c n^{1/3}\ln n
~~~

for an absolute $c>0$ and all sufficiently large $n$. The second range follows from (1) and the [degree lower bound](../2026-12-18/power-bounds-for-the-rank-at-the-first-change-of-slope.md#how-many-parameters-a-small-slope-allows) $\ln(2d)\gg H^{-1/3}\ln(1/H)$ at small $H$. At any order it holds in the absence of a polynomial with $H+d/m\le C/n$ for a sufficiently large absolute $C$. Failure of uniform exponential growth would require the sharper (2) at arbitrarily large bit lengths for each growing sequence of $n$.

The order estimates follow from the others. The nonzero norm of $\beta^R-1$ for a root $\beta$ of $F$ is divisible by $p$ and has log absolute value at most $d\ln 2+R H$. Also $\ln p\ge(m-1)\ln2$. We prove the polynomial assertions below.

## Removing any width restriction

At a uniform frequency $\xi$ put

~~~math
       z_i=e^{2\pi\mathrm i \xi x^i/p},\quad
       C_y=\frac1b\sum_{i\in y+[0,b)} z_i,\quad
       W=\frac1m\sum_y |C_y|^2,\quad D_j=\mathbb E W^j,
              \qquad d\nu=\frac{W^j}{D_j}\,d\Pr .
~~~

Under the return condition the starts alone can be sampled by taking $\xi$ from $\nu$ and then drawing them independently with probabilities $|C_y|^2/(mW)$. Write $M_\alpha=m^{-1}\sum_{|C_y|\ge\alpha}|C_y|^2$. Suppose $c_l\ge a$ where we may take $0<a<1$. Since $P\ge b/m\ge1/j$, necessarily $j\gg_{a,v}1/r$. We first show that in fact $m$ exceeds every fixed power of $b$ eventually.

Take $l_0=\lfloor v_0/r\rfloor$ with $0<v_0<v$ a sufficiently small constant depending on $a,v$ so that $l_0 b/m\le1/4$. Let $\Gamma$ be the fraction of starts whose windows miss the $l_0$ test points. We have $1-\Gamma\le l_0 b/m$ and $1-\Gamma\ge l_0 b/(2m)$ with probability $1-o(1)$. Indeed the mean of $1-\Gamma$ is $1-(1-b/m)^{l_0}\ge(7/8)l_0 b/m$ and its standard deviation is at most $`\sqrt{l_0}\,b/m`$ by bounded differences.

Require only the windows with $L_i=R_i$ to miss the tests. By [deletion of forbidden cancellations](poisson-deviations-for-the-covered-fraction-of-a-return.md#an-upper-bound-for-repeated-misses), conditional on the test points this event has probability

~~~math
                   D_j^{-1}\mathbb E_\xi(W-(1-\Gamma)/b)^j.
~~~

The part with a negative base is at most $4^{-j}$ in absolute value since $D_j\ge b^{-j}$. Thus

~~~math
      a\le c_l\le c_{l_0}\le o(1)+\mathbb E_\nu
                    \exp\left(-\frac{j l_0}{2mW}\right).
~~~

Since $j l_0/m\sim v_0 r$, we have $\nu(W\ge\gamma r)\ge\gamma$ for some $\gamma>0$.

Let $q$ be the [first factorial crossing](one-pair-per-window-and-the-distribution-of-covered-positions.md#an-exact-sampling-law-and-two-lower-bounds) at full width $m$. The Gaussian estimate there gives

~~~math
           \gamma b^{-j}\le\gamma D_j\le\Pr(W\ge\gamma r)
                                  \le\exp(j-c q\gamma r).
~~~

Consequently $q/m\ll_{a,v} r\ln b$. But $q/m\gg(\ln\ln m/\ln m)^3$ by the [dissociated dimension estimate (7)](recovering-a-frequency-from-translates-of-a-large-exponential-sum.md#weighted-estimates-and-the-size-of-a-dissociated-subset) and the [all-prime dissociation bound (2)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle). This proves the asserted growth of $m$.

## How much of the squared mean must come from large windows

We claim the following consequences.

* If $c_l\ge a$, then for some fixed $\alpha,\gamma>0$ and $B<\infty$ depending only on $a,v$,
  $\nu(M_\alpha\ge\gamma r,\ W\le B r)\ge\gamma$.
* If $c_l\to e^{-2v}$, then $W/r\to1$ and $M_{1-\eta}/W\to1$ in $\nu$-probability for each fixed $0<\eta<1$.

Take $k=\lceil j\sqrt r\rceil$ and let $P_k$ be the fraction covered by the first $k$ starts. Fixing the $l$ test points, denote by $\Gamma$ the fraction of starts avoiding them and put $W_A=m^{-1}\sum_{y\in A}|C_y|^2$ for their set $A$ of avoiding starts. By the union bound and the expected overlap of pairs,

~~~math
       0\le lb/m-(1-\Gamma),\qquad
       \mathbb E\big(lb/m-(1-\Gamma)\big)\le\binom l2(b/m)^2=o(lb/m).
~~~

Thus $1-\Gamma\ge(1-o(1))lb/m$ with probability $1-o(1)$, and always $1-\Gamma\le lb/m=o(1)$. Requiring avoidance only for the first $k$ windows and the later pairs with $L_i=R_i$ gives the [prefix identity (5)](poisson-deviations-for-the-covered-fraction-of-a-return.md#an-upper-bound-for-repeated-misses),

~~~math
       \frac{\mathbb E_\xi W_A^k (W-(1-\Gamma)/b)^{j-k}}{D_j}.
~~~

This bounds the conditional miss probability above. The part with $W<(1-\Gamma)/b$ is at most $(1-\Gamma)^j$ in absolute value since $W_A\le W$ and $D_j\ge b^{-j}$. On the rest use $1-u\le e^{-u}$ and average over the tests, extending the nonnegative upper bound to all tests. Since $(j-k)l/m\sim v r$, we obtain

~~~math
    c_l\le o(1)+\mathbb E_\nu
       \left[e^{-(v-o(1))r/W}\mathbb E\big((1-P_k)^l\mid\xi\big)\right].
~~~

Write $f=\mathbb E(P_k\mid\xi)$. Replacing one start changes $P_k$ by at most $b/m$. Its conditional standard deviation is at most $`\sqrt k\,b/m=o(r)`$ by independence. Since $(1-u)^l$ is $l$-Lipschitz on the unit interval,

~~~math
      c_l\le o(1)+\mathbb E_\nu
                  \exp\left(-(v-o(1))(r/W+f/r)\right).                \tag{3}
~~~

For a point $y$ the chance one window hits it is $(b/m)G_y/W$ with $G_y$ the average of the $|C_i|^2$ on the preceding $b$ starts including $y$. By concavity, writing $D=kb/(mW)$,

~~~math
      f\ge \frac1m\sum_y(1-e^{-D G_y})
        \ge\frac1m\sum_y(1-e^{-D|C_y|^2})\ge W(1-e^{-D}).
~~~

When $W/r\to\infty$, this last expression divided by $r$ tends to infinity since $kb/m\sim\sqrt r$. For $W\asymp r$ we have $D\to\infty$. Thus $r/W+f/r\ge2-o(1)$, and approaching two requires $W/r\to1$, $f/r\to1$.

If $c_l\ge a$, on a set of $\nu$-probability bounded below we therefore have $W\asymp r$ and $f=O(r)$ with constants depending only on $a,v$. For any fixed $0<\alpha<1$ the same concavity argument on the two ranges gives

~~~math
        f\ge(1-o(1))\left(M_\alpha+(W-M_\alpha)/\alpha^2\right)
                                   \qquad(W\asymp r).
~~~

Taking $\alpha$ sufficiently small forces $M_\alpha\ge W/2$ there. If $c_l\to e^{-2v}$, (3) forces $W/r,f/r\to1$ in probability, so the last inequality gives $M_\alpha/W\to1$ for every fixed $\alpha\in(0,1)$. This proves both claims.

## A common polynomial and the mixed integral

Assume $c_l\ge a$, so $q/m\ll_{a,v}r\ln b$ as above. By the [dissociated dimension bound (7)](recovering-a-frequency-from-translates-of-a-large-exponential-sum.md#weighted-estimates-and-the-size-of-a-dissociated-subset) and the [shattering bound](the-first-crossing-of-a-positive-cayley-walk-and-disjoint-equal-sums.md#a-lower-bound-on-the-increase-of-the-normalized-moments), the log binary count divided by $m$ is $\rho\ll_{a,v}r\ln^2 b$.

Use the [common lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) for this whole interval. We recall the properties we need. For the lattice $\Lambda$ of integer coefficient vectors of length $m$ evaluating to zero at $x$ modulo $p$ there is a sublattice $U$ minimizing

~~~math
              (m-\mathop{\mathrm{rank}} U)t+\ln\det U,\qquad
              t\gg\ln(1/\rho)/\rho,\qquad t/\ln b\to\infty.
~~~

Every row of $U$ vanishes at the same nontorsion unit $\beta$ whose minimal polynomial $F$ vanishes at $x$ modulo $p$. Its log measure $H=o(1)$ by (2) of the common lift. Its degree $d=o(m)$ since $U$ has codimension $o(m)$ by nesting and the profile bound at $\ln\sqrt2$ there, and the space of multiples of $F$ has codimension $d$. Let $\Pi$ project orthogonally off the span of $U$. Every sublattice of $e^{-t}\Pi\Lambda$ has covolume at least one, by lifting its basis and applying minimality.

Fix a cut $c$, a set $I\subseteq[0,c)$ and windows with starts in $J\subseteq[c,m-b]$. Use $W_J=m^{-1}\sum_{y\in J}|C_y|^2$. At sites in $I$ use bounded nonnegative weights $s_i$ and unit complex numbers $\omega_i$. Writing $\mathbb E_p$ for the uniform prime average and $\mathbb E_\beta$ for the Haar average with $z_i=\chi(\beta^i)$, we have uniformly

~~~math
 \begin{aligned}
  \mathbb E_p W_J^j
        \exp\left(-\sum_{i\in I}s_i(1-\Re(\bar\omega_i z_i))\right)
    &\le e^{o(j)}\mathbb E_\beta W_J^j
        \exp\left(-\sum_{i\in I}s_i(1-\Re z_i)\right),
  \\ \mathbb E_\beta W^j&\le D_j .
 \end{aligned}                                                        \tag{4}
~~~

For the first line expand and remove the rotations by the triangle inequality. The resulting integral counts an independent sum of $j$ paired differences restricted to $J$ and independent signed Poisson steps of mean count $s_i$ at each $i$. The restriction on starts leaves the mass unnormalized. Let $N$ be its signed integer multiplicity vector. Conditional on return modulo $p$,

~~~math
                       \mathbb E\|N\|^2\le 2j+\sum_i s_i .
~~~

Indeed introduce an extra angle at each site and apply minus the Laplacian at zero as in the [calculation for ordinary lists](a-dimension-bound-for-the-drop-between-consecutive-ordinary-returns.md#repetitions-in-the-lists). The negative Laplacian of $W_J$ is $2(W_J-|J|/(mb))$, that of the Poisson factor is at most $\sum_i s_i$ times itself, and the two use disjoint sites. In differentiating the power of $W_J$ the squared-gradient term has favorable sign. Empty $J$ is immediate.

At least half the mass of returning words thus has $`\|N\|\le C\sqrt m`$. The log number of possible projections $\Pi N$ there is $O(me^{-t})=o(j)$ by the [stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice), applied to $e^{-t}\Pi\Lambda$ with squared width $e^{-t}$. Each projection determines one reading at $\beta$ and the zero reading has the greatest mass by the nonnegative Fourier transform. This proves the first line of (4). The second follows by reducing every exact return.

## Charging the degree as well as the measure

We extend the [translation estimate at a cut](translating-a-character-on-one-side-of-an-interval.md#a-translation-estimate-at-one-cut). Fix **any** constant $A>0$ and put

~~~math
      \sigma=A/m,\qquad
      h=\sum_{F(z)=0}(\sigma-\ln|z|)_+,\qquad
        \max(H,Ad/m)\le h\le H+Ad/m=o(1).
~~~

Indeed the total negative log modulus is $H$ and the sum of all log moduli is zero. The shift of radius by $e^\sigma$ will allow the estimate to detect even the roots on the unit circle.

For a fixed $K>0$ let $`s_i=Kh\,e^{-2\sigma(i-c)}`$ on $I$. We claim

~~~math
 \boxed{\displaystyle
   \mathbb E_p W_J^j
        \exp\left(-\sum_{i\in I}s_i(1-\Re(\bar\omega_i z_i))\right)
        \le D_j\exp\big((B_K+o(1))j-\lambda_K h |I|\big).}             \tag{5}
~~~

Here the constants may depend also on $A$.

* For fixed $K$ one may take $B_K=2e^{2A}/K$ and $\lambda_K=(1-3K e^{2A})K$ when $3K e^{2A}<1$.
* For every $\epsilon>0$, by taking $K$ sufficiently large depending on $A,\epsilon$ one may take $B_K\le\epsilon$ and $\lambda_K=1-\epsilon$.

By (4) it suffices to prove this on the character torus at $\beta$. Let $V$ consist of the real linear combinations of the real and imaginary parts of $(z^i)_{i\in\mathbb Z}$ for $|z|<e^\sigma$, $F(z)=0$. Its elements $u$ define real additive functionals on $\mathbb Z[\beta]$. Take the Gaussian on this space with density proportional to

~~~math
             \exp\left(-2\pi^2 K h\sum_{k\ge c}
                                   e^{-2\sigma(k-c)}u_k^2\right).
~~~

After multiplying coordinates by $e^{-\sigma(k-c)}$ we have the usual decaying modes with roots $e^{-\sigma}z$. Their product in modulus is $e^{-h}$. The [Blaschke projection calculation](translating-a-character-on-one-side-of-an-interval.md#the-gaussian-on-the-contracting-directions) therefore gives

~~~math
   \min_{w\in V:\ w_i=1}
          \sum_{k>i} e^{-2\sigma(k-c)}w_k^2
                 =\frac{e^{-2\sigma(i-c)}}{e^{2h}-1}.
~~~

This uses the suffix starting at $i$ and holds equally for $i<c$.

Insert the left tests at a fixed character translated by $-u$, in descending order of $i$. While the current coupling ranges from zero to $s_i$, the negative log density has second derivative in the minimizing direction at most

~~~math
      4\pi^2 B_i,\qquad B_i=K_i(h+h/(e^{2h}-1)),
                 \qquad K_i=K e^{-2\sigma(i-c)}\in[K,Ke^{2A}] .
~~~

Indeed later tests and the Gaussian suffix use disjoint sites, with the same exponential weight. By [integration by parts in this direction](translating-a-character-on-one-side-of-an-interval.md#the-cost-of-each-earlier-site), the current cosine mean $q_i$ satisfies

~~~math
                  |q_i|\le2B_i,\qquad q_i^2\le2B_i(1-q_i).
~~~

In the small $K$ case, $|q_i|\le3Ke^{2A}$. For large $K$ and small $h$, the second bound gives $1-q_i\ge(1-\epsilon)/K_i$. Integrating the log derivative $q_i-1$ out to $s_i=K_i h$ gives the factor $e^{-\lambda_K h}$ per site.

It remains to control the simultaneous cost on the right. Write $p_a$ for the diagonal of the projection onto the rescaled modes on the nonnegative half-line. It decreases weakly from $1-e^{-2h}$ to zero. For $c\le i<m$,

~~~math
     a_i=\mathbb E_u e^{2\pi\mathrm i u_i}
           =\exp\left(-e^{2\sigma(i-c)}p_{i-c}/(2Kh)\right)
           \ge e^{-e^{2A}/K} .
~~~

These numbers have total variation $O_{A,K}(1)$ since the exponent is a product of two bounded monotone sequences. Jensen on each complex window mean gives

~~~math
     \mathbb E_u W_J(\chi+u)
              \ge e^{-2e^{2A}/K} W_J(\chi)-O_{A,K}(b/m).
~~~

Indeed replacing all $a_i$ on a window by its initial value costs at most twice its variation in the squared modulus, and each difference occurs in at most $b$ windows.

Raise this comparison, with the additive error moved to the right, to the power $j$ by Jensen. Multiply by the left test factor and integrate. After replacing $\chi+u$ by a fresh Haar character the left tests have translation $-u$, and their Gaussian integral has the bound just proved. For the remaining integral, Minkowski gives

~~~math
      \big\|W_J+O_{A,K}(b/m)\big\|_j
           \le (\mathbb E_\beta W^j)^{1/j}+O_{A,K}(b/m)
           \le (1+o(1))D_j^{1/j}
~~~

by $D_j^{1/j}\ge1/b$ and $b^2=o(m)$. This proves (5).

## Extracting disjoint windows before the cut

A list of $N$ distinct starts with windows entirely before a cut gives at least $N/b$ disjoint windows by taking the earliest start and deleting all starts less than $b$ positions after it, then repeating. For any fixed $u>0$ a specification of $\lfloor umr/b\rfloor$ of these windows and a choice from a fixed finite net of directions for each, together with the cut, costs only $o(j)$ in the logarithm of the number of possibilities. Indeed $mr/b\sim jr\to\infty$ and the bound with $k_0=\lfloor umr/b\rfloor$ and net size $N_0$ is

~~~math
                  \ln(m+1)+k_0\ln(e m N_0/k_0)=o(j).
~~~

Take the union of those windows for $I$ in (5), with one direction per window. Let $J$ consist of all starts with windows entirely after the cut. If $W_J\ge\zeta W$ and the sum of the weighted left losses in (5) is at most $L$, the $\nu$-mass of the specified event is at most

~~~math
             \exp\left((B_K-\ln\zeta+o(1))j+L-\lambda_K h|I|\right).
                                                                         \tag{6}
~~~

For (1), use $A=1$ and the constants $\alpha,\gamma$ obtained from (3), decreasing $\gamma$ if necessary. Cut when the sum of $|C_y|^2$ on starts with $|C_y|\ge\alpha$ entirely on the left first reaches $\gamma mr/2$. The overshoot is at most one. Wraparound and starts straddling the cut cost at most $2b=o(mr)$. Thus $W_J\ge\gamma r/3$ and $W_J/W\ge\gamma/(3B)$. Choose $u=\gamma/3$. Round the direction in each selected window to make the average real projection at least $3\alpha/4$. The weights $s_i$ differ by a factor $1+o(1)$ on each such window, so $L\le(1-\alpha/2)\sum_{i\in I}s_i$.

Here retain the individual small-$`K`$ bounds from the proof of (5). They give $-(1-3Ke^{2A})\sum_{i\in I}s_i$ in place of $-\lambda_K h|I|$ in (6). Take $3Ke^{2A}<\alpha/4$. The net exponent from the tests is at most $-(\alpha/4)K h|I|$. Since $|I|\sim u m r$ and the event has probability at least $\gamma$, summation of (6) gives $hmr=O_{a,v}(j)$. This proves (1).

For (2) fix any $A>0$, $0<t_0<1/4$ and $0<\epsilon<t_0/4$. Take $K$ in the large-$`K`$ case and then $\delta>0$ so small that $2\delta K e^{2A}<\epsilon$. With probability tending to one under $\nu$, we have $W/r=1+o(1)$ and $M_{1-\delta}/W=1-o(1)$. Cut when the total squared weight of **all** starts entirely on the left first reaches $t_0 mW$. The same endpoint estimate gives $W_J\ge(1-t_0-\epsilon)W$ and at least $(t_0-\epsilon)mr$ starts on the left with modulus at least $1-\delta$. Use $u=t_0-\epsilon$. Round so every chosen window has real projection at least $1-2\delta$ on average. Thus $L\le 2\delta K e^{2A}h|I|\le\epsilon h|I|$.

Equation (6) and the count of specifications now give

~~~math
       \limsup\frac h r
           \le \frac{\epsilon-\ln(1-t_0-\epsilon)}
                          {(1-2\epsilon)(t_0-\epsilon)} .
~~~

First let $\epsilon\downarrow0$ and then $t_0\downarrow0$. The upper limit is at most one. The polynomial in (4) was chosen before $A$, so $H\le h$ and $Ad/m\le h$ for every fixed $A$ give (2).

These are necessary conditions. The construction in the [sharp covering theorem](the-sharp-covering-threshold-for-one-pair-per-window.md#tuning-the-measure-and-passing-to-primes) would satisfy them under failure of uniform growth. The argument leaves open the majority inequality when the order is large and the multiplier has such a low-degree polynomial of small measure.
