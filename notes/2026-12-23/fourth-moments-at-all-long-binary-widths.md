# Fourth moments at all long binary widths

Let $\theta$ be a nontorsion algebraic unit of degree $d$ and $H=\ln M(\theta)$. Assume

~~~math
             d\to\infty,\qquad H\ln d\to0,\qquad
                         n\ge d(\ln d)^6 .
~~~

Take the columns $1,\theta,\ldots,\theta^{n-1}$ in the full real space in power coordinates. Write them in Lewis position as $`c_i u_i`$ with $`\|u_i\|=1`$ and $`\sum_i c_i u_i u_i^{\mathsf T}=I_d`$.

**Theorem.** Uniformly, with no upper bound on the width and allowing torsion quotients of conjugates,

~~~math
             W(n)=\sum_{i,j\lt n} c_i c_j
                    \langle u_i,u_j\rangle^4=o(d).                  \tag{1}
~~~

The [finite window argument](fourth-moments-in-finite-windows-of-powers.md) gives a stronger measure range for widths up to $d(\ln d)^{15}$. For unrestricted widths we separate the volume increase forced by the expanding eigenvalues from the excess increase. The excess controls the cost of approximating the forward dynamics on one subspace and the backward dynamics on its orthogonal complement by contractions. We compare the resulting traces with autocorrelations of short pieces of the word and combine the pieces using positivity.

Throughout let $J=\ln d$ and $L=\ln J$. For the conjugates $`\alpha_j`$ put

~~~math
              s_h=\sum_{j=1}^d
                   \left(\frac{\alpha_j}{\max(1,|\alpha_j|)^2}\right)^h .
~~~

We use the [arithmetic estimate (5)](controlling-endpoint-directions-by-fourth-powers-of-the-folded-trace.md#arithmetic-control-of-the-trace)

~~~math
              \sum_{1\le h\le d^B} |s_h|^4/h=o(d^3/J)                \tag{2}
~~~

for every fixed $B$. These traces are real and unchanged by inverting the unit.

## Selecting a width and comparable neighbors

Suppose $W(n)\ge\epsilon d$ on a subsequence. Constants may depend on $\epsilon$. Use the [width selection argument through (3)](fourth-moments-in-finite-windows-of-powers.md#selecting-a-width), including its two-window tensor comparison. For every integer $3n/5\le k\le 4n/5$ we have $W(k)\gg d$. Recall the matrices, where $`v_i`$ are the power columns, indexed from zero,

~~~math
 G_k=\sum_{i\lt k} v_i v_i^{\mathsf T}/c_i(k),\qquad
 G_k^{-1/2}v_i=c_i(k)u_i(k),\qquad D_k=\tfrac12\ln\det G_k.
~~~

The same argument gives $`D_d=0`$, $`D_k\le kH+O(d\ln(2k))`$. For any $0\le s\le b$ the shift by $s$ in going from width $k$ to $k+b$ acts by a contraction between the normalized spaces. Hence

~~~math
                         c_{i+s}(k+b)\le c_i(k).                    \tag{3}
~~~

All these statements hold also in reverse orientation, using the inverse unit and numbering from the other end at each width. Reversal preserves $`D_k`$ since the change of basis is unimodular.

For a matrix $X$ let $`j(X)=\sum_l\ln^+\sigma_l(X)`$, the logarithm of the largest norm of its exterior powers, including power zero. For multiplication by $\theta$ in the coordinates at $k$, denoted by $T$, we have

~~~math
                 H\le j(T)\le D_{k+1}-D_k .
~~~

The lower bound follows by taking the exterior power on all expanding eigenvalues. For the upper bound first shift into width $k+1$ by a contraction and then change coordinates back. This last change has singular values at least one by $`G_{k+1}\succeq G_k`$, and determinant $`e^{D_{k+1}-D_k}`$. Consequently the excesses $`\Delta_k=D_{k+1}-D_k-H`$ are nonnegative, and their sum through width $n$ is $O(d\ln n)$.

Fix small constants $\tau,\beta,\xi>0$ in the order indicated below, and put $b=\lfloor\xi n\rfloor$. By averaging over the range of $k$ we can arrange, in both orientations,

~~~math
 \begin{aligned}
   \Delta_k+\Delta_{k-1}&\ll \delta,\qquad \delta=d\ln n/n,
   \\ \sum_{i\lt n/2}\big(c_i(k)-c_i(k+b)\big)&\ll \xi d,
   \\ \sum_{i\lt n/2}\big(c_i(k)-c_i(k+r)\big)&\ll r\delta
               \quad (1\le r\le n/2,\ r\text{ dyadic}).
 \end{aligned}                                                       \tag{4}
~~~

Indeed the average of a difference sum at increment $r$ is $O(rd/n)$ by telescoping, using $`\sum_i c_i(k)=d`$. For the last line sum the normalized quantities over the $O(\ln n)$ dyadic choices before applying Markov's inequality.

We impose one more condition in the same averaging. Write $`k_0=\lceil 3n/5\rceil`$. For each dyadic $0\lt a\le1$ define in each orientation

~~~math
       h_a=\#\{i\lt n/2:c_i(k_0)\ge\tau a/4\},\qquad
       R_a(k)=\sum_{j\lt k}\min(c_j(k),\beta a).
~~~

Then $`\sum_a a h_a\le8d/\tau`$. When $`h_a\lt n/20`$ the quantity
$`R_a(k)-R_a(k+h_a)+h_a\beta a`$ is nonnegative by (3) with shift $`h_a`$. Its average is $`O(h_a\beta a)`$ by telescoping and $`R_a(k)\le k\beta a`$. Thus, at the selected width, we may require the sum of these quantities over those $a$ in both orientations to be $O(\beta d/\tau)$, simultaneously with (4).

Abbreviate $`c_i=c_i(k)`$, $`u_i=u_i(k)`$ and $`p_{ij}=\langle u_i,u_j\rangle`$. Consider $i\lt k/2$ with $`a\le c_i\lt 2a`$. If $`h_a\lt n/20`$, the contraction $C$ shifting by $`h_a`$ into width $`k+h_a`$ satisfies

~~~math
       c_i\|Cu_i\|=c_{i+h_a}(k+h_a)
          \le \min_{0\le s\le h_a}c_{i+s}(k)\lt\tau a/4 .
~~~

The last inequality uses $`i+h_a\lt n/2`$ and (3) at $`k_0`$. Thus for every $j$ with $`|p_{ij}|\ge\tau`$ we have
$`\tau\le\tau/4+\sqrt{1-\|Cu_j\|^2}`$ by splitting the inner product using $C^{\mathsf T}C$ and its positive complement. The total weight of all such $j$ with $`c_j\lt\beta a`$, over the union for these $i$, is at most

~~~math
        O(\tau^{-2})\big(R_a(k)-R_a(k+h_a)+h_a\beta a\big).
~~~

Indeed each such site loses a fixed multiple of $`\tau^2 c_j`$ in the shifted capped sum. For $`h_a\ge n/20`$ simply bound the weight by $`n\beta a\le20h_a\beta a`$.

Since $`\sum_i c_i p_{ij}^4\le1`$, summing and using both orientations and symmetry costs $O(\beta d/\tau^3)$ in $W(k)$ for all pairs with $`|p_{ij}|\ge\tau`$ and weight ratio outside $[\beta/2,2/\beta]$. Pairs below the correlation threshold cost at most $\tau^2 d$. Choose $\tau$ and then $\beta$ sufficiently small. For sufficiently small fixed $\gamma>0$ the good sites defined by

~~~math
              \sum_{j:\ |p_{ij}|\ge\tau,\quad
                      \beta/2\le c_j/c_i\le2/\beta}c_j\ge\gamma
~~~

have weight $\gg d$. Choose the orientation with weight $\gg d$ of good sites in $i\lt k/2$. All implicit constants in the selection bounds were absolute, so $\xi$ may still be chosen as small as needed.

## Keeping only logarithmically many weight levels

We show that at cost at most any prescribed $\epsilon' d$ of site weight we can restrict to

~~~math
        c_i\ge d^{-A-7}\qquad\text{or}\qquad
                 d/(Kn)\le c_i\le Kd/n,                              \tag{5}
~~~

for large fixed $A,K$ depending on $\epsilon'$. For $n\le d^{A+5}$ this follows just by counting sites.

For larger widths project onto three separate groups of conjugates. The contracting group has $`|\alpha|\le\exp(-d^{-A})`$, the expanding group $`|\alpha|\ge\exp(d^{-A})`$, and the third consists of a conjugation-invariant $k^{-1/2}$-separated set of neutral roots. For the third group delete the endpoints of a maximal disjoint family of neutral pairs at distance below $k^{-1/2}$ and their conjugates. The [distance bounds (3)–(5)](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-cost-of-close-pairs) give total omitted dimension $O(d/A)$. Empty groups may be ignored.

For each projection its separate Lewis weights are at most $`c_i`$ by the [projection comparison (5)](finite-width-moments-and-the-ranked-representation-count.md#adding-the-missing-coordinates). In fact if $C$ maps the full normalized columns to the projected ones $`b_i w_i`$, then

~~~math
            CC^{\mathsf T}=\sum_i(b_i/c_i)b_i w_i w_i^{\mathsf T}
                   \preceq\|C\|I ,
~~~

so $`\|C\|\le1`$.

In the first group the projected weight beyond the first $m=\lceil d^{A+3}\rceil$ sites is $o(1)$. Indeed for its normalized columns $`x_i`$, viewed as an infinite orbit in the selected coordinates, the generating function has denominator $`\prod_{\alpha}(1-\alpha z)`$ of degree $r\le d$ and numerator of degree below $r$. The numerator coefficients have norm at most $2^r$ since $`\|x_i\|\le1`$ for $i\lt r$. For $i\ge m$ this gives

~~~math
        \|x_i\|\le r 2^r {i+r\choose r}\exp(-(i-r)d^{-A}).
~~~

The sum is $o(1)$ since $O(d\ln(2i))\le i d^{-A}/2$ there eventually. Reversal gives the same estimate off the last $m$ sites in the expanding group.

In the neutral group the ordinary diagonal leverage scores are $O(d/k)$. In complex evaluation coordinates the row Gram matrix has diagonal $k$ and off-diagonal entries at most $2\sqrt{k}$ by geometric summation, so it dominates $(k/2)I$. The complex coordinates are an invertible change of the complexified real coordinates. If $`b_*`$ is the largest Lewis weight of this group, its Lewis matrix dominates the ordinary row Gram matrix divided by $`b_*`$. Thus $`b_*^2\ll b_*d/k`$ and $`b_*\ll d/n`$.

Use the contracting projected weights on the first $m$ sites, the expanding ones on the last $m$, and the neutral ones in between. Their sum is at least $d-O(d/A)-o(d)$ since the separate totals equal the ranks and the neutral loss at the ends is $O(md/n)$. Each weight is bounded by the full weight. On the middle sites where $`c_i>Kd/n`$ the neutral contribution is $O(d/K)$ since there are at most $n/K$ such sites. The ends with $`c_i\lt d^{-A-7}`$ cost $o(1)$, and $`c_i\lt d/(Kn)`$ costs at most $d/K$ anywhere. Taking $A,K$ large proves (5).

## Intervals with many returns

Take a sufficiently small fixed $\eta>0$ depending on $\tau$. In $i\lt k/2$ call a site regular when $`c_i(k+b)\ge(1-\eta)c_i`$. Irregular sites have weight $O(\xi d/\eta)$ by (4). Split this half into $O(1/\xi)$ pieces of length at most $b$. Within a piece use the nonincreasing sequence

~~~math
             w_i=\max\{c_j:j\ge i,\ j\text{ regular in the piece}\}
~~~

with empty maximum zero. By (3), $`c_i\ge(1-\eta)w_i`$ everywhere and $`c_i\le w_i`$ at regular sites. Split the positive part into intervals $I$ where $`t\le w_i\lt (1+\eta)t`$, with $t=(1+\eta)^{-j}$ for integers $j\ge0$. Denote their lengths by $l$ and masses by $`M=\sum_{i\in I}c_i`$.

Retain only intervals meeting (5) at a regular site, using sufficiently small $\epsilon'$. This leaves $O(J)$ intervals since there are only $O(J)$ possible levels. Intervals meeting the second alternative of (5) at a regular site number $O(1)$. Every other retained interval has $t\gg d^{-A-7}$ and $l\le d^{A+9}$ eventually. We may retain intervals of total mass $\gg d$ satisfying all of the following.

1. At most a small fixed fraction $\zeta$ of the mass is irregular. The discarded mass is $O(\xi d/(\eta\zeta))$. Choose $\zeta$ sufficiently small depending on $\tau$, then $\xi$ sufficiently small.
2. A fixed positive fraction of the mass is on good regular sites, by discarding intervals with too small a fraction.
3. The mass in the whole width $k$ with $`c_j`$ between $\beta(1-\eta)t/2$ and $2(1+\eta)t/\beta$ is $O(M)$. These enlarged masses sum to $O(d)$ by bounded overlap across the levels and the fixed number of pieces, so a sufficiently large implied constant suffices.
4. We have $M\ge d/J^2$. The loss is $O(d/J)$.

In particular $M\asymp tl$, the number of irregular sites is $O(\zeta l)$ and there are $\gg l$ good regular sites. For any integer

~~~math
                         C M\le N\le l/4                             \tag{6}
~~~

with $C$ sufficiently large there are $\gg N/M$ distinct positive lags $h\lt N$ such that **all pairs of regular sites** in $I$ at distance $h$ have correlations of the same sign and modulus at least $\tau^2/4$.

To check this, any set of good regular sites with pairwise correlations of modulus below $\tau^2/2$ has size $O(M)$. Each has neighbors of weight at least $\gamma$ in the enlarged weight range of item 3. Each neighbor can serve at most $2/\tau^2$ such sites, since for $s$ sites the sum of squared correlations with any unit vector is at most $1+(s-1)\tau^2/2$ by the row sums of their Gram matrix. Partition the interval into $\lceil l/N\rceil$ subintervals of at most $N$ sites. One contains $\gg N$ good regular sites. The graph on them joining pairs at absolute correlation at least $\tau^2/2$ has independence number $O(M)$, hence $\gg N^2/M$ edges by the independent set bound $v^2/(v+2e)$ for $v$ vertices and $e$ edges. At most $N$ edges give one lag.

For two regular pairs with the same lag and starts $i\le j$, shift the earlier pair by $j-i$ into width $k+b$ and send the later pair there without shifting. The contractions preserve both norms up to factors between $(1-\eta)^2/(1+\eta)$ and one. The normalized images coincide pairwise, so the correlations differ by $O(\eta)$ by Cauchy–Schwarz on the positive defect of each contraction. Small $\eta$ proves the assertion.

## Removing the extreme lengths

The [finite window estimates (5)–(7)](fourth-moments-in-finite-windows-of-powers.md#comparing-a-compression-of-the-shift-with-the-folded-trace) apply at the selected width with

~~~math
             a=D_{k+1}-D_{k-1}+H\ll H+\delta=o(1/J),\qquad
                         N_0=\lceil d L^2\rceil .
~~~

Indeed their proofs use the contractions (3), the determinant increments, and $`N_0a=o(d)`$ with $`2N_0\lt k`$. In particular $`\max c_i\ll a`$. For $`0\le h\le 2N_0`$ the compressed shift

~~~math
          Z_h=\sum_{i\lt k-h}\sqrt{c_i c_{i+h}}\,u_{i+h}u_i^{\mathsf T}
~~~

has trace differing from $`s_h`$ by $`O(\sqrt{dN_0a}+N_0a)=o(d/L)`$, and $`Z_0=I_d`$. By (2) the maximum of $`|s_h|`$ over $`1\le h\le2N_0`$ is $o(d/L)$.

Hence no retained interval has $M\gg d/L$ along a subsequence. Otherwise $`l\gg M/a\gg N_0`$ with $`l/N_0\to\infty`$. Apply (6) at $`N_0`$ and let $B$ sum $`c_i u_i u_i^{\mathsf T}`$ over the first half of the interval. The [comparison after (9) and the Gram argument](fourth-moments-in-finite-windows-of-powers.md#from-returns-to-a-trace) give $`|\mathop{\mathrm{tr}}(B Z_h)|\gg M`$ at $`r\gg N_0/d`$ distinct positive lags below $`N_0`$. Indeed irregular endpoints cost $O(\zeta M)$ in the correlation sum and the polar comparison costs $`O(\sqrt{dN_0a})`$. Positivity of the compressed autocorrelations then gives

~~~math
     d+(r-1)\max_{1\le h\lt N_0}|\mathop{\mathrm{tr}}Z_h|
                           \gg rM ,
~~~

impossible since $rM/d\to\infty$.

Remove the $O(1)$ exceptional intervals from (5), and those with $l\le d J^{1000}$ or $l\ge n/J^{1000}$. The short ones have $t\gg J^{-1002}$ by item 4, and the long ones have $d/(nJ^2)\ll t\ll dJ^{1000}/n$. Thus we remove only $O(L)$ intervals of total mass $o(d)$. There remains mass $\gg d$ in intervals with

~~~math
               dJ^{1000}\lt l\lt n/J^{1000},\qquad
                            l\le d^{A+9}.                            \tag{7}
~~~

## Two contractions from the excess determinant

In the selected orientation use an orthogonal splitting in which

~~~math
                    T=\begin{pmatrix} T_s & B\\0&T_u\end{pmatrix}
~~~

has its eigenvalues in the closed unit disk on the invariant first block, and all expanding eigenvalues on the second diagonal block. In particular $`|\det T_u|=e^H`$. By taking minors in left and right singular bases separately on the two diagonal blocks,

~~~math
         j(T)\ge j(T_s)+j(T_u)=j(T_s)+H+j(T_u^{-1}) .
~~~

Indeed the submatrix on the two lists of expanding singular directions is still block triangular. We have $j(T)\le H+O(\delta)$ by (4). Thus for each $`R=T_s,T_u^{-1}`$ we have $j(R)\ll\delta$ and spectral radius at most one.

Clip the singular values of $R$ at one to get a contraction $`S_R`$. Put $`S=\mathop{\mathrm{diag}}(S_{T_s},S_{T_u^{-1}}^{\mathsf T})`$. We need two consequences of clipping. Write $`\|\cdot\|_1`$ for the sum of the singular values, $`\|\cdot\|_2`$ for their Euclidean norm and $`\|\cdot\|`$ for the operator norm.

**Traces.** For every $h\ge1$,

~~~math
                     |\mathop{\mathrm{tr}} S^h-s_h|
                            \ll h\delta\ln(2h).                       \tag{8}
~~~

In fact $`R=S_R(I+D)`$ with $D\succeq0$ and $`\mathop{\mathrm{tr}}D\ll\delta`$ by the singular value decomposition and $\delta=o(1)$. On $`|z|=\rho=e^{-1/h}`$ consider the logarithm of the modulus of

~~~math
        \frac{\det(I-zR)}{\det(I-zS_R)}
             =\det\big(I-D^{1/2}((I-zS_R)^{-1}-I)D^{1/2}\big).
~~~

This logarithm has mean zero since both spectra lie in the closed disk. Its positive part is bounded by the trace norm of the subtracted matrix, by $`|\det(I+X)|\le\prod_j(1+\sigma_j(X))`$. The angular mean of that norm is $`O(\mathop{\mathrm{tr}}D\ln(2h))`$.

For the last bound use the positive matrix trigonometric polynomials

~~~math
   F_m(t)=\sum_{|j|\lt m}(1-|j|/m)e^{-ijt}V_j,\qquad
    V_j=S_R^j\ (j\ge0),\qquad V_{-j}=V_j^{\mathsf T}\ (j\ge0).
~~~

Their normalized integral is the identity. Positivity follows by compressing the powers of the [isometric dilation of a contraction](controlling-endpoint-directions-by-fourth-powers-of-the-folded-trace.md#combining-all-bins-without-cancellation) and taking a Gram sum. Integrating $`F_m(t)`$ against $ze^{it}/(1-ze^{it})$ with normalized measure gives $`(I-zS_R)^{-1}-I`$ in the limit. The scalar kernel has angular mean absolute value $O(\ln(2h))$ by integrating $`O((1-\rho+|t|)^{-1})`$ on $[-\pi,\pi]$ after rotation. Now use $`\|D^{1/2}F_m(t)D^{1/2}\|_1=\mathop{\mathrm{tr}}(D F_m(t))`$ and the triangle inequality.

Thus the mean absolute log ratio is $O(\delta\ln(2h))$. Its Fourier coefficient of order $h$ equals $`-\rho^h\mathop{\mathrm{tr}}(R^h-S_R^h)/(2h)`$, proving the individual estimate. The traces of $`T_s^h`$ and $`T_u^{-h}`$ sum to $`s_h`$ since the expanding list is closed under conjugation. This proves (8).

**Powers.** For every $h\ge1$, $`R^h-S_R^h`$ is a sum of a matrix of rank $O(h\delta)$ and one of trace norm $O(h\delta)$. To prove this put

~~~math
      D'=(R^{\mathsf T}R-I)_+,\qquad
      G_j'=I+\sum_{0\le i\lt j}(R^i)^{\mathsf T}D' R^i .
~~~

Then $`\mathop{\mathrm{tr}}D'\ll\delta`$ and $`G_j'\succeq (R^j)^{\mathsf T}R^j`$ by telescoping. At each update the increase of the log determinant is at most

~~~math
          \mathop{\mathrm{tr}}\big(D' R^j(G_j')^{-1}(R^j)^{\mathsf T}\big)
                     \le\mathop{\mathrm{tr}}D'.
~~~

It follows that $`\ln\det G_h'\ll h\delta`$. Let $P$ project onto the eigenspaces of $`G_h'`$ with eigenvalue at most two. The complementary rank is $O(h\delta)$ and

~~~math
         \sum_{i\lt h}\|(D')^{1/2}R^i P\|_2^2
                 =\mathop{\mathrm{tr}}(P(G_h'-I))\ll h\delta
~~~

using $x-1\le2\ln x$ on $[1,2]$. Write $`R-S_R=E(D')^{1/2}`$ where $`\|E\|_2^2\ll\delta`$ by singular values. Expanding the difference of powers yields

~~~math
 \|(R^h-S_R^h)P\|_1
    \le \sum_{i\lt h}\|S_R^{h-1-i}E\|_2\|(D')^{1/2}R^iP\|_2
    \ll h\delta
~~~

by Cauchy–Schwarz. This proves the assertion.

Write $`B_h`$ for the upper right block of $T^h$ and $`L_h=B_h T_u^{-h}`$. The volume expansion of $T^h$ on the orthogonal complement of the first block is exactly

~~~math
        e^{hH}\det(I+L_h^{\mathsf T}L_h)^{1/2}
                      \le \exp(hj(T)) .
~~~

Thus $`\sum_j\ln(1+\sigma_j(L_h)^2)\ll h\delta`$. Splitting the singular values at one expresses $`L_h`$ as a matrix of rank $O(h\delta)$ plus one of trace norm $O(\sqrt{dh\delta})$.

## Comparing a local autocorrelation with a partial trace

For a remaining interval $I$ with parameters $t,l,M$, set $`d_i=\min(c_i,2t)`$ for $i\in I$ and introduce

~~~math
       B_I=\sum_{i\in I}d_i u_i u_i^{\mathsf T},\qquad
       b_I(h)=\sum_{i,i+h\in I}\sqrt{d_i d_{i+h}}\,p_{i,i+h}.
~~~

The sequence $`b_I`$ is real even positive definite by autocorrelation. We have $`\sum_I B_I\preceq I_d`$ and

~~~math
             \sum_{h\in\mathbb Z}|b_I(h)|^2\le l M.                 \tag{9}
~~~

Indeed Cauchy–Schwarz on each diagonal bounds this by $`l\sum_{i,j\in I}d_i d_j p_{ij}^2\le l M`$ by the frame identity. At the $\gg N/M$ lags of (6) we have $`|b_I(h)|\gg M`$, since at most $O(\zeta l)$ pairs have an irregular end, each weight is at most $2t$ and at least $(1-\eta)t$, and $h\lt l/4$.

We claim that for $1\le h\le l/2$,

~~~math
       |b_I(h)-\mathop{\mathrm{tr}}(B_I S^h)|
           \ll ht\ln(2/t)+h\delta+\sqrt{dh\delta}.                    \tag{10}
~~~

First, for $i,i+h\in I$ the positive increase $`(c_{i+h}-c_i)_+`$ is at most $`c_{i+h}(k)-c_{i+h}(k+r)`$ by (3) for the first dyadic $r\ge h$. This $r$ is at most $n/2$. The sum of these increases is $O(h\delta)$ by (4). Since $`c_i\ge(1-\eta)t`$ throughout $I$, the corresponding sum of positive log increases is $O(h\delta/t)$. The signed sum of log differences telescopes up to $h$ endpoints on each side with absolute log values $O(\ln(2/t))$. Consequently

~~~math
             t\sum_{i,i+h\in I}|\ln(c_{i+h}/c_i)|
                          \ll h\delta+ht\ln(2/t).                    \tag{11}
~~~

In (10) we may discard pairs with ratio outside $[1/2,2]$ on both sides and replace $`\sqrt{d_i d_{i+h}}`$ by $`d_i`$ on the others, at the cost in (11). Indeed each discarded summand is $O(t)$ and capping decreases absolute log differences. The missing $h$ sites in the partial trace cost $O(ht)$.

Write $`u_i=(u_i^s,u_i^u)`$ in the two blocks, and $`q_i=c_{i+h}/c_i`$. The exact shift of the full columns gives

~~~math
 \begin{aligned}
      u_{i+h}^s&=q_i^{-1}T_s^h u_i^s+L_h u_{i+h}^u,
      \\ u_i^u&=q_i T_u^{-h}u_{i+h}^u .
 \end{aligned}                                                       \tag{12}
~~~

Project the first equality off the ranges of the two low rank errors in $`T_s^h-S_{T_s}^h`$ and $`L_h`$, and the second off the corresponding range in $`T_u^{-h}-S_{T_u^{-1}}^h`$. Pair the first projected equality with $`u_i^s`$ and the second with $`u_{i+h}^u`$, then sum with weights $`d_i`$ over the retained pairs. These weights give frame operators bounded by $2I$ both for the starts and for the ends, since $`d_i\le c_i`$ and $`d_i\le2c_{i+h}`$. Thus a fixed matrix error $X$ in such pairings costs $`O(\|X\|_1)`$ even with the bounded factors $`q_i^{\pm1}`$. This follows by expanding in singular vectors and applying Cauchy–Schwarz.

In particular the projections can be removed on the left and on the contraction terms at cost $O(h\delta)$, since the omitted projections have rank $O(h\delta)$ and the contractions have norm at most one. The remaining matrix errors cost $O(h\delta+\sqrt{dh\delta})$ by the power estimates. Replacing $`q_i^{\pm1}`$ by one on the contraction terms costs the bound in (11). This leaves the stable quadratic form of $`S_{T_s}^h`$ at the start of each pair and the unstable one of $`S_{T_u^{-1}}^h`$ at its end. The unstable form can be transposed since it is real. Restore the discarded pairs, replace $`d_i`$ by $`d_{i+h}`$ in the unstable sum and restore both endpoint strips, again at the cost in (11) and $O(ht)$. The resulting sum is precisely $`\mathop{\mathrm{tr}}(B_I S^h)`$, proving (10).

## Combining comparable lengths

Group the intervals by

~~~math
                   d e^V\le l\lt d e^{3V/2},\qquad
                       V=1000L(3/2)^j,\quad j\ge0 .
~~~

Only $V=O(J)$ occur by (7). In one nonempty group write $`l_*`$ for the largest length, $`U=\sum_I B_I`$ and $`b(h)=\sum_I b_I(h)`$ over its intervals. For each dyadic $N$ in

~~~math
                  d e^{V/8}\le N\le d e^{V/4}
~~~

put $`q_h=(1-|h|/(2N))_+`$. Condition (6) holds throughout the group. Products of positive definite sequences are positive definite by tensoring Gram vectors, and their sums against $`q_h`$ are nonnegative by testing on $2N$ ones. Expanding the fourth power and keeping each individual fourth power now gives

~~~math
         F=\sum_h q_h b(h)^4\gg N\sum_I M_I^3
                        \gg N d^3/J^6 .                             \tag{13}
~~~

Here $`M_I`$ denotes the mass of $I$, and we used the returns following (9). Also $`\sum_h |b(h)|^2\ll J l_* d`$ by (9) and the $O(J)$ bound on the number of intervals.

Extend the traces to even sequences. Since $`0\preceq U\preceq I_d`$ and $S$ is a contraction, the sequence $`\mathop{\mathrm{tr}}((I_d-U)S^h)`$ for nonnegative $h$ extended evenly is positive definite by the same dilation used in (8). Multiplying it by $b(h)^3$ and summing against $`q_h`$ gives

~~~math
        \sum_h q_h s_{|h|} b(h)^3
             \ge F-O\big(E\sqrt{F J l_*d}\big),\qquad
        E=J\big(N e^{-V}J+\sqrt{dN\delta}+N\delta J\big).             \tag{14}
~~~

Indeed (8) and (10) bound the error in replacing $`s_{|h|}`$ by $`\mathop{\mathrm{tr}}((I_d-U)S^{|h|})+b(h)`$ by $O(E)$ on the support of $q$. Here $t\ll d/l\le e^{-V}$ up to a constant, and $\ln(2/t),\ln(2N)\ll J$ by the polynomial bounds on the remaining levels and lengths. Cauchy–Schwarz bounds the weighted sum of $`|b|^3`$.

The error in (14) is $o(F)$ uniformly. In fact $`N\le l_*`$ and (7) imply

~~~math
            \frac{l_*\delta}{d}=\frac{l_*\ln n}{n}
                \le\frac{\ln(l_*J^{1000})}{J^{1000}}\ll J^{-999}
~~~

by monotonicity of $(\ln x)/x$ and $`l_*\le d^{A+9}`$. Thus $N\delta J\ll\sqrt{dN\delta}$. By (13),

~~~math
       \frac{E^2 J l_* d}{F}
          \ll J^{11}\frac{N l_*}{d^2}e^{-2V}
                   +J^9\frac{l_*\delta}{d}
          \ll J^{11} e^{-V/4}+J^{-990}=o(1).
~~~

The zero term in (14) costs at most $d^4=o(F)$ since $N/d\ge e^{V/8}$. Hölder on nonzero lags therefore yields

~~~math
                \frac1N\sum_{h=1}^{2N}|s_h|^4
                                \gg\sum_I M_I^3 .                   \tag{15}
~~~

Each group has $\gg V$ admissible dyadic scales and the groups use each scale only a bounded number of times. At any fixed lag $h\ge1$ the sum of $1/N$ over dyadic $N\ge h/2$ is $O(1/h)$. Summation of (15) gives

~~~math
            \sum_{h\le d^{A+10}}\frac{|s_h|^4}{h}
                          \gg\sum_I V_I M_I^3 ,
~~~

where $`V_I`$ is the parameter of the group containing $I$. Each group contains $O(V)$ intervals because $e^{-3V/2}/J^2\ll t\ll e^{-V}$ and there are only a fixed number of pieces per level. The geometric spacing of $V$ gives $`\sum_I V_I^{-1/2}\ll\sqrt J`$. Consequently

~~~math
             \sum_I V_I M_I^3
                  \ge\frac{(\sum_I M_I)^3}{(\sum_I V_I^{-1/2})^2}
                  \gg d^3/J .
~~~

This contradicts (2) and proves (1).
