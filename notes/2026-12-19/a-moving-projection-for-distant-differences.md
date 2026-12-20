# A moving projection for distant differences

We remove the length restriction on the differences in the [combined mask estimate](adding-grid-and-spread-contributions-at-the-ordinary-mask-threshold.md). At each site the prediction uses the covariance of the unexposed labels. A determinant identity counts the information and a random approximation transfers it to the sampled sites. In particular we need no common inverse for several different polynomials.

## Statement

Use the [combined estimate](adding-grid-and-spread-contributions-at-the-ordinary-mask-threshold.md#statement), **dropping** the upper bound on $m$ and any initial square sum condition. Thus $M\sim nH$, $H\to0$, $d\ln n=o(M)$, and there are disjoint conjugation-invariant groups of contracting roots of log masses $h,g\asymp H$, $h+g\sim H$. The first has grid parameter $\beta_m\le H^\gamma$ for fixed $\gamma>0$. For the second group use the [projection](triangular-scores-on-bounded-differences.md#statement) $\Pi$, $u_j=\Pi e_j$, $b=u_0$ and $a=b_0=1-e^{-2g}$. We require only

~~~math
           \sum_{j\ge0} b_j^4=o(H^3),\qquad
           b_{lm}=o(H)\quad\text{for each fixed }l\ge1.               \tag{1}
~~~

For bits of common fixed bias $s\in(0,1)$ put $A=s^2+(1-s)^2$ and $L=-\ln A$. Write $C(J)$ for the probability of equal sums for two independent such words on $J$. Then for the initial sets $J_k$ of a uniform permutation, in probability

~~~math
       \max_{0\le k\le n}|-\ln C(J_k)-\min(kL,M)|=o(M).
~~~

Shannon entropy and log support obey the same formula for fair bits. We also prove the [short description inequality (3)](fractional-collision-moments-from-a-short-description-of-site-weights.md#an-inequality-under-biased-sampling) under these hypotheses, giving the moment consequences there.

Throughout, constants may depend on fixed parameters and the finite list of shapes. All little-oh estimates first take the input limit. Use any mask law $\mathbb W$ with $`\mathbb W(J\cup\{i\})\le b_* H\mathbb W(J)`$ for $i\notin J$ and fixed $`b_*`$. The [grid mass bound](covering-the-occupied-sites-by-observed-grid-cells.md#the-character-and-the-observations) gives $m=o(n)$.

## Labels and observations

Fix $0<\eta,\epsilon<1/4$ and an integer $k$ with $\gamma(k-1)>5$. Use all distinct columns $v$ from $X^{i_v}\prod_{l=1}^k(1-X^{m d_l})$ with $`1\le d_l\le C_*`$, all corners distinct in $[0,n)$, and $`C_*`$ fixed sufficiently large below. Order by start $i_v$ and break ties deterministically. The matrix of these columns has bounded row and column absolute sums. We index the observations by the original sites and these labels together.

Use [the observation experiment and digit law (4)–(6)](adding-grid-and-spread-contributions-at-the-ordinary-mask-threshold.md#observed-counts-and-the-remaining-digit-experiment) with ordinary factors $A+(1-A)c_i$. In the grid exponential and corresponding counts $K_E$ replace $\delta$ by an independent fixed parameter $\xi>0$. Keep rate parameter $\delta$ for the site and label observations. Write $\mu$ for the posterior, $m_j$ for its cosine means, $\Sigma$ for their covariance, $D$ for the negative log posterior normalizer in the digit convention, and $m_i^-$ for the mean with the ordinary factor at $i$ omitted. The same likelihood and martingale calculations give

~~~math
   \mathbb E D\le\mathbb E[-\ln C(J)]+O((\delta+\xi)M),\qquad
   \mathbb E\|\Sigma\|_F^2=O_\delta(n/H).                              \tag{2}
~~~

The constants can be taken independent of $\xi\le1$. On inserting site $i$ the observation likelihood ratio is at most two and the means at fixed observations change by at most $|\Sigma_{\cdot i}|$ componentwise, computed before insertion.

Let $\eta'=\eta^{2^k}/2$ and set $`t_v=\min(1,(2m_v/\eta'-1)_+)`$. Thus $t_v=1$ on all the differences provided by the [box lemma](difference-boxes-with-positive-means.md) on $`\{i:m_i\ge\eta\}`$. For the split Poisson probes use $p=\delta\eta'H/4$, $p_v=pt_v/m_v$ when $t_v>0$ and zero otherwise. These rates are at most $\delta H/2$. Write $X_v=N_v^+-N_v^-$, $N_v=N_v^++N_v^-$ for the probes and $\mathbb E_0$ for the digit law conditioned on returning at fixed observations. Then

~~~math
     \mathbb E_0 N_v=pt_v,\qquad
     \mathbb E_0XX^{\mathsf T}=p\,\mathop{\mathrm{diag}}(t)-Q,
     \qquad Q=\mathbb E_\mu zz^{\mathsf T},\quad z_v=p_v\sin y_v .    \tag{3}
~~~

Here $y_v$ is the phase at the label and $N_v$ counts only the split probes. Use the [interleaved order](covering-the-occupied-sites-by-observed-grid-cells.md#the-grid-cost-in-an-interleaved-entropy-calculation) and write $D_1,D_2,D_3$ for the sums of conditional relative entropies of the initial exposures, selected grid positions and probes respectively. With $`B^-_J=\{i\in J:m_i^-\ge 2\eta\}`$ and active grid region $U$, the [biased ordinary digit estimate](fractional-collision-moments-from-a-short-description-of-site-weights.md#entropy-on-the-observed-mask) and interleaved grid inequalities give

~~~math
   D_1\ge (L-\mathcal H(2\eta))(|J|-|B^-_J|),\qquad
   \mathbb E D_2\ge h\mathbb E|U|-o(M),\quad
   \mathbb E|B^-_J\setminus U|=o(M).                                 \tag{4}
~~~

Here $\mathcal H$ is binary entropy in nats. These bounds apply for every fixed $\xi>0$.

## The moving matrices

Work on the range of $\Pi$. Write $S$ for the adjoint of the restricted left shift. It is a contraction with $u_j=S^j u_0$, $`I-SS^*=u_0u_0^*`$ by the frame identity $`\sum_{j\ge0}u_j u_j^*=I`$, and $|\det S|=e^{-g}$ by the eigenvectors of the left shift. For $i\le i_v$ write $U_{vi}=\Pi v^{[i]}$, where $v^{[i]}$ shifts down by $i$. These vectors have squared norms $O(H)$ and for every $i$ the sum of their outer products is bounded in operator norm by a fixed constant, by the column matrix bound.

Fix a floor $0<\tau<1$. Define

~~~math
 \begin{aligned}
 A_i&=\sum_{v:i_v\ge i}t_v U_{vi}U_{vi}^*,&
 K_i&=\tau I+A_i,&
 f_i&=1-\frac{\tau}{a}\langle u_0,K_i^{-1}u_0\rangle,
 \\ K_v^\circ&=\tau I+\sum_{w\ge v}t_w U_{wi_v}U_{wi_v}^*,&
 T_{vw}&=\mathbf1_{w\ge v}\langle U_{vi_v},(K_v^\circ)^{-1}U_{wi_v}\rangle .
 \end{aligned}                                                       \tag{5}
~~~

Thus $0\le f_i\le1$. For fixed $\tau$, all entries of $T$ are $O(H)$ and its rows have square sums $O(H)$. We claim

~~~math
                 \sum_v t_v T_{vv}=a\sum_i f_i+o(M).                 \tag{6}
~~~

In fact $K_n=\tau I$ and $`K_i=SK_{i+1}S^*+\tau u_0u_0^*+\sum_{i_v=i}t_v U_{vi}U_{vi}^*`$. The added positive matrix has trace $O(H)$. Subtract it from $K_i$ in the log determinant, expanding to first order with error $O_\tau(H^2)$ because $K_i\succeq\tau I$. The log determinant of $`SK_{i+1}S^*`$ is $\ln\det K_{i+1}-2g$. For $i_v=i$ the replacement of $K_i^{-1}$ by $(K_v^\circ)^{-1}$ costs $O_\tau(H^2)$ in each quadratic form since only a bounded number of terms of norm $O(H)$ change. Telescoping costs $O_\tau(d)=o(M)$ at the endpoints. This proves (6) using $2g=a+O(H^2)$.

Two more bounds will be useful. Write $`D_t=\mathop{\mathrm{diag}}(t)`$. Then

~~~math
     \|D_t^{1/2} T D_t^{1/2}\|\le2,\qquad
     \sum_{v\le w}t_v |T_{vw}|^2=O_\tau(H).                           \tag{7}
~~~

The column bound also holds for an additional single site of weight zero. To see the first inequality take real inputs $r_w$ and at the turn of $v$ use $z=\sum_{w\ge v} r_w\sqrt{t_w}U_{wi_v}$, $K=K_v^\circ$, $b_v=\sqrt{t_v}U_{vi_v}$ and $`y_v=b_v^*K^{-1}z`$. Track the potential $`z^*K^{-1}z`$. Removing $r_v b_v$ from $z$ and $`b_v b_v^*`$ from $K$ increases it by at least $y_v^2-2r_v y_v$, by testing the new quadratic supremum at $K^{-1}z$. Passing to the next site also cannot decrease it since the old vector is $S$ times the new one and the old matrix dominates $`S K_{\rm new} S^*`$. The final potential is zero. Hence $\sum y_v^2\le2\sum r_v y_v$. For the column bound track instead the single vector $U_{wi}$ until the turn of $w$. Earlier removals leave it unchanged and increase the potential by at least $t_v|T_{vw}|^2$ each. Its potential at $w$ is $O_\tau(H)$ and the diagonal term costs $O_\tau(H^2)$.

## Almost full leverage on the high means

Uniformly in the observations, with the list and then $\tau$ chosen suitably,

~~~math
      \sum_{i:m_i\ge\eta}(1-f_i)\le O(\epsilon n)+o(n).              \tag{8}
~~~

Take disjoint boxes covering all but $\epsilon n$ of these sites, with side length $B$ and all shifts equal to $m$. In each coordinate order the values increasingly. Discard sites with fewer than $R$ larger values in some coordinate, losing at most $kRn/B$ sites. At any remaining $i$ average the $R^k$ available differences starting there, using the next $R$ larger choices in each coordinate. Their shifted projections average to a vector $u_0+e$ with

~~~math
                  \|e\|^2\le a((1+1/R)^k-1)+o(H).
~~~

Indeed for every offset $l$, $u_l=\Pi(z^l b)$ in Hardy coordinates. Before this last projection the shifted $b$ vectors have inner products $b_{|l-l'|}$ by the [spectral identity](avoiding-resonances-on-the-remaining-conjugates.md#the-spectral-measure-of-the-discrete-projection). Distinct corners give distinct offsets, so all cross terms between them are $o(H)$ by (1). For each nonempty set of $s$ changed coordinates there are $R^s$ offsets of coefficient magnitude $R^{-s}$. This proves the estimate.

All the labels in the average have $t_v=1$. By convexity of the squared norm and $K_i^{-1}\preceq\tau^{-1}I$,

~~~math
       1-f_i\le 2\|e\|^2/a+
            (2\tau/a)\sum_{v:i_v=i} t_v T_{vv}.
~~~

We used $K_i\succeq K_v^\circ$. Sum and apply (6). Choose $R$ large enough, then $B$ large compared with $kR/\epsilon$, then $`C_*`$ from the box lemma and finally $\tau\le\epsilon$. This proves (8).

Everything in (5)–(8) also works for a fixed list of shifts $q_1,\ldots,q_k=o(n)$, replacing the polynomial factors by $1-X^{q_l d_l}$ and assuming $b_{j q_l}=o(H)$ for each fixed $j\ge1$ and each $l$. For (8), before projecting use the product of the $k$ averages $1-P_l(z)$, where $P_l$ is the mean of the $R$ monomials corresponding to the forward offsets in coordinate $l$. Then $`\|P_l b\|_2^2=a/R+o(H)`$ by the single-spacing assumption. Telescoping the product and using $`\|1-P_l\|_\infty\le2`$ gives $`\|e\|\le(2^k-1)\sqrt{a/R+o(H)}`$. Thus no estimate at combinations of different spacings is needed.

## Fourth sums for products of moving matrices

The following estimate is uniform over deterministic weights $0\le t_v\le1$. For any fixed $r$ let $A_i^{(j)}$ for $1\le j\le r$ be copies of $A_i$. At any step one may replace the weights by

~~~math
      \widehat t_v^{(j)}=\frac{\mathbf1_{\{U_v^{(j)}\le\lambda H t_v\}}}{\lambda H},
                                                                         \tag{9}
~~~

with independent uniform seeds in $[0,1]$ and any fixed $\lambda>0$. Use fresh independent seeds for each factor, including repeated factors of the same monomial. Within a factor use the same weights at all sites. Let $b_i'$ be either $u_0$ at each site or the shifted projection of a fixed shape starting at each site, zero at starts where it does not fit. Then

~~~math
 \boxed{\displaystyle
    \mathbb E\sum_{i,v:i_v\ge i}
      |(b_i')^* A_i^{(1)}\cdots A_i^{(r)} U_{vi}|^4=o(nH^3).}        \tag{10}
~~~

This expectation is over the seeds. Write $`\|Y\|_4^4=\mathop{\mathrm{tr}}((YY^*)^2)`$ for the fourth power of the Schatten norm. Keeping nested sets of columns in successive rows of $Y$ increases this fourth power by at most a factor four. Indeed for the truncated matrix $Z$, each entry of $`ZZ^*`$ equals the corresponding entry of either $`ZY^*`$ or $`YZ^*`$, using the row with the smaller set. Hence $`\|Z\|_4^4\le2\|Z\|_4^2\|Y\|_4^2`$ by trace Cauchy–Schwarz.

With $P$ denoting the isometry sending each coordinate vector to its tensor square, entrywise squaring of $YJ$ gives $`P^*(Y\otimes Y)(J\otimes J)P`$ with the appropriate coordinate spaces. Frobenius Cauchy–Schwarz gives

~~~math
      \sum_{i,v}|(YJ)_{iv}|^4
       \le\left(\sum_{i,j}|(YY^*)_{ij}|^4
                  \sum_{v,w}|(J^*J)_{vw}|^4\right)^{1/2}.            \tag{11}
~~~

Use the [Blaschke product](triangular-scores-on-bounded-differences.md#approximation-of-the-triangular-matrix) $\Theta(z)=\sum_{r\ge0}\theta_r z^r$ with constant $\theta_0=e^{-g}$. The projection formula gives
$\langle u_s,u_t\rangle=\sum_{h<0}\theta_{s-h}\theta_{t-h}$
for $s,t\ge0$, by subtracting the part $h\ge0$ from the full autocorrelation of the inner function. Put

~~~math
       J_{hv}=\sum_{l>h}v_l\theta_{l-h},\qquad h\in\mathbb Z .
~~~

In this section only $J$ denotes this matrix. It has bounded operator norm by convolution with the strict positive-index coefficients of $\Theta$, whose symbol is bounded by two. Each column has squared norm $O(H)$, and $`\|J\|_4^4=O(nH)`$. Also

~~~math
                \sum_{v,w}|(J^*J)_{vw}|^4=o(nH^3).
~~~

Indeed the autocorrelation of these coefficients at lag $s\ge0$ equals $b_s$, including at zero. Expand in the bounded list of offsets and use (1), with at most $O(n)$ occurrences of each lag per pair of offsets. Infinite row sets may be handled by truncation and passage in square norm.

Initially $Y$ has one row per site, the transpose of the corresponding column of $J$ for the starting shape, restricted to $h<i$ in row $i$. For $u_0$ use the single-site shape. Form $Z=YJ$ restricted to $i_v\ge i$. This gives the matrix in (10) before any products have been applied. To append a factor with weights $s_v$ set

~~~math
         Y_{\rm new}=(Z\mathop{\mathrm{diag}}(s_v)J^*)_{h\lt i},
               \qquad Z_{\rm new}=(Y_{\rm new}J)_{i_v\ge i}.
~~~

This follows from the projection formula above, translating the cutoff $h<0$ to $h<i$.

At every fixed stage
$`\mathbb E\|Y\|_4^4=O(nH)`$ and
$`\sup_i\mathbb E\|Y_{i,\cdot}\|_2^6=O(H^3)`$.
These hold initially by the nested truncation bound and the column norms. For induction write $z_v$ for column $v$ of $Z$, $j_v$ for column $v$ of $J$. Then

~~~math
       \|Z\|_4^4\ll\|Y\|_4^4,\qquad
       \sum_v\|z_v\|_2^4\ll H\|Y\|_4^4 .                              \tag{12}
~~~

For the second inequality the column norm before truncation is an upper bound, and $`\|Yj_v\|^4\le\|j_v\|^2\|Y^*Yj_v\|^2`$. Sum using the operator norm of $J$.

Deterministic steps preserve both bounds by bounded multiplication and truncation. In a sampled step subtract the deterministic mean and condition on $Y$. The centered sum is $`\sum_v e_v z_v j_v^*`$ with independent centered $e_v$ satisfying $\mathbb E|e_v|^l\ll_\lambda H^{1-l}$ for $2\le l\le6$. In the fourth trace moment the terms with one index contribute at most $`O(H^{-3})\sum_v\|z_v\|^4\|j_v\|^4=O(\|Y\|_4^4)`$. The paired terms are bounded up to a constant by

~~~math
   H^{-2}\sum_{v,w}\left(
       |\langle z_v,z_w\rangle|^2\|j_v\|^2\|j_w\|^2
              +\|z_v\|^2\|z_w\|^2|\langle j_v,j_w\rangle|^2\right).
~~~

The crossing pairing is bounded by the same expression by Cauchy–Schwarz. This is $`O(\|Y\|_4^4)`$ by (12) and $\sum_w|\langle j_v,j_w\rangle|^2=O(H)$. The nested truncation bound applies afterwards.

For the sixth moment of a row write $`y=\|Y_{i,\cdot}\|_2`$. We have $\max_v |Z_{iv}|\ll\sqrt H y$ and $\sum_v |Z_{iv}|^2\ll y^2$. For $2\le l\le6$ this gives
$`\sum_v\mathbb E\|e_v Z_{iv}j_v\|^l\ll_\lambda y^l`$.
Expand the cube of the squared norm of the centered row. Singleton indices vanish and each remaining partition of six factors is bounded by the product of these estimates for its block sizes, by independence and Cauchy–Schwarz on inner products. This proves the row induction.

To conclude (10), first keep only rows of $Y$ of squared norm at most $RH$ for fixed $R$. For these rows the first fourth sum in (11) is bounded by $`R^2 H^2\|Y\|_4^4`$, of mean $O_R(nH^3)$. Thus (11) gives $o_R(nH^3)$ for the output. Each discarded row contributes at most $O(H)y^4$ using the entry and square bounds above. In expectation their total is $O(nH^3/R)$ by the sixth moment. Let $R\to\infty$.

By uniform polynomial approximation on the fixed spectral interval of $A_i$, (10) implies

~~~math
                         \sum_{v,w}|T_{vw}|^4=o(nH^3).              \tag{13}
~~~

Indeed replacement of $K_v^\circ$ by $K_{i_v}$ in the inverse costs $O(H)$ in operator norm. For a polynomial with operator error $\zeta$, the resulting row error has maximum $O((\zeta+H)H)$ and square sum $O((\zeta+H)^2 H)$ by the frame bound. Apply (10) to each starting shape, discard unwanted entries at ties, and let $\zeta\to0$.

## Future grid positions

For each probe use $Z_v=p^{-1}\sum_w T_{vw}X_w$. As in the [interleaved prediction](covering-the-occupied-sites-by-observed-grid-cells.md#retaining-the-scores-for-the-other-digits), $Z_v+D_v'$ is known before exposing the probe. Here
$D_v'=\sum_E \sigma_E w_{vEj_E}$
over selected cells, where $\sigma_E$ and $j_E$ are the sign and position of the retained member of the pair. For a position $j$ in a later block put
$w_{vEj}=p^{-1}\langle U_{vi_v},(K_v^\circ)^{-1} u_{j-i_v}\rangle$,
and set it to zero otherwise. This uses only that the linear functional is in the projected space. By (7) with an extra zero-weight column,

~~~math
                  \sum_v p_v |w_{vEj}|^2=O(1).                      \tag{14}
~~~

We use a second moment argument so no uniform fourth sum in a grid column is needed. It suffices that the selected observations are pairs of independent fair signed uniform choices from their cells, the other Fourier factors have nonnegative product, future contributions are predictable up to the displayed $D_v'$, and (14) holds. In particular (14) still holds for future labels which are polynomials in nonnegative powers shifted by $j$, with bounded coefficient absolute sum, when the unexposed rows form a prefix preceding site $j$. Apply the column estimate separately at each shifted site, extending the list by zeros if necessary, and use the triangle inequality. One may use any fixed number of such grid families, with the covering and grid cost supplied separately.

Write $F_E$ for the cell average of the member cosines, so $Y_E=F_E^2$. At fixed observations put $c_{Ej},s_{Ej}$ for the cosine and sine in that cell. Inserting $(D_v')^2$ in Fourier inversion gives the multiplier

~~~math
    R_v=\sum_E\left(
       \frac{\mathop{\mathrm{avg}}_{j\in E}w_{vEj}^2 c_{Ej}}{F_E}
                            +r_{vE}^2\right)-\left(\sum_E r_{vE}\right)^2,
       \qquad
     r_{vE}=\frac{\mathop{\mathrm{avg}}_{j\in E}w_{vEj}s_{Ej}}{F_E}.
~~~

Indeed the first moment insertion for a single member gives $\mathrm i r_{vE}$. The density contains $F_E^2$ for each selected cell, so these divisions are understood after cancellation. In the present application $F_E$ is a nonzero trigonometric polynomial, zero only on a Haar null set. Since $\mathbb E_\mu R_v=\mathbb E_0(D_v')^2\ge0$, the integral of the last square is at most the integral of the absolute values of the other terms. Thus

~~~math
       \mathbb E_\mu |R_v|\le
          4\sum_{E\ {\rm selected}}\mathbb E_\mu(F_E^{-2})
                             \mathop{\mathrm{avg}}_{j\in E} w_{vEj}^2 .
~~~

The same bound times $p_v$ controls $\mathbb E_0[N_v(D_v')^2]$ since inserting $N_v$ multiplies by $p_v\cos y_v$.

Each selected cell has $K_E\ge1$. By conditioning on the character first and using the Poisson means,

~~~math
      \mathbb E\sum_{E\ {\rm selected}}\mathbb E_\mu F_E^{-2}
         \le \mathbb E\sum_E K_E F_E^{-2}
         \le \xi nH .
~~~

Here the last expectation uses the originally drawn character. For several families the right side is summed over families. Hence by (14),

~~~math
       \mathbb E\sum_v\mathbb E_0[(p_v+N_v)(D_v')^2]=O(\xi M).        \tag{15}
~~~

All constants here are independent of $\xi$. The order of limits will make this error small.

## The probe contribution

Set $d_v=(2p)^{-1}\sum_w t_w T_{vw}^2$ and use the predictable score $Z_v+D_v'$ clipped to $[-R,R]$ for a fixed large $R$. Test conditional relative entropy with the clipped score times $X_v$ minus $d_v N_v$, as in the [Poisson test](a-sparse-return-test-for-the-ordinary-mask-threshold.md#predicting-the-probe-digits). Replacing the clipped score by $Z_v$ yields

~~~math
   \mathbb E D_3\ge
      \mathbb E\sum_v\mathbb E_0
        [X_v Z_v-d_v N_v-p_v(e^{-d_v}\cosh Z_v-1)]
            -O((R^{-1}+e^R\sqrt{\xi})M).                            \tag{16}
~~~

Indeed the score error is at most $`|D_v'|+(|Z_v|-R)_+`$ and the clipped hyperbolic cosine is at most $\cosh Z_v+e^R|D_v'|$. Use (15), Cauchy–Schwarz and $\mathbb E_0 N_v\le p_v$. For the tail, $\mathbb E_0 N_v e^{\pm Z_v}=O(p_v)$ uniformly. In Fourier inversion the exponential changes the modulus by at most
$\exp(\sum_w p_w(\cosh(T_{vw}/p)-1))=O(1)$
by the entry and row square bounds. Inserting $N_v$ as well costs at most $p_v\cosh(T_{vv}/p)=O(p_v)$. These constants can depend on $\delta,\eta,\tau$ and the list but not $R$ or $\xi$.

By (3) and (7) the mean linear term at fixed observations is at least
$\sum_v t_v T_{vv}-2p^{-1}\sum_{t_v>0} p_v^2/t_v$.
Indeed bound the trace against $D_t^{-1/2} Q D_t^{-1/2}$ on positive weights. The subtracted term is $O(\delta M)$ with the list and thresholds fixed. The expected count charge is at most half the diagonal sum, since

~~~math
   \sum_v p t_v d_v
        =\tfrac12\sum_{v,w}t_v t_w T_{vw}^2
        \le\tfrac12\sum_v t_v T_{vv}
~~~

by (5), replacing the future covariance by $K_v^\circ$.

For the exponential cost let $W_{vw}=p_w(\cosh(T_{vw}/p)-1)$. Then $W_{vw}\ll t_w T_{vw}^2/H$. Its row sums are bounded, as are its $t$-weighted column sums by (7). Thus $`\|D_t^{1/2}W\|=O(1)`$ by Cauchy–Schwarz in each row. Also $`\|W\|_F^2=o(nH)`$ by (13). The fourth order remainder gives $`\sum_v |(Wm)_v-d_v|=o(n)`$ by (13). Fourier insertion gives $\mathbb E_0\cosh Z_v\le\mathbb E_\mu\exp(\sum_w W_{vw}c_w)$. Taylor expansion around the mean on this bounded interval bounds the sum of positive exponential costs by

~~~math
       o(M)+O(H)\mathop{\mathrm{tr}}(D_t^{1/2}W\Sigma_{\rm labels}W^*D_t^{1/2}).
~~~

The mean of the second term is $o(M)$ by (2) and the operator and Frobenius bounds. Combining (6) and (16) proves

~~~math
     \mathbb E D_3\ge g\mathbb E\sum_i f_i
          -O(\delta M)-O_\delta((R^{-1}+e^R\sqrt{\xi})M)-o(M).       \tag{17}
~~~

The first error constant may depend on the list and thresholds. After the input limit we can send $\xi\downarrow0$, then $R\to\infty$, then $\delta\downarrow0$.

## Describing the site weights

We show that $f$ admits a short description in mean on all sites and on the sampled ones. Approximate $(\tau+x)^{-1}$ uniformly to error $\zeta$ on the common spectral interval of the $A_i$ by a fixed polynomial. Substitute it in (5) and estimate each monomial using independent sampled factors (9), with a common seed across the sites in each factor. Clip the resulting estimate $\widehat f$ to $[0,1]$. The parameters $\zeta,\lambda>0$ are fixed for now.

At every fixed weight profile the mean squared error summed over all sites is $O(\zeta^2 n)+o(n)$. Indeed in each monomial telescope a product against its unsampled version, changing one factor at a time. Condition on the factors on both sides. Their application to the endpoint vectors $u_0$ gives vectors $y_i,z_i$ independent of the factor being changed. By independence over the labels the mean squared effect on the scalar product divided by $a$ is at most

~~~math
       \frac1{\lambda H a^2}
          \sum_{v:i_v\ge i} |\langle y_i,U_{vi}\rangle|^2
                                     |\langle z_i,U_{vi}\rangle|^2 .
~~~

Its expected sum is $o(n)$ by Cauchy–Schwarz and (10) applied in the two orders. Clipping can only decrease the distance to $f_i$.

We must check the effect on this description of inserting the site being tested. Fix the mask and observations, and for each absent $i$ let $t^+$ be the profile after insertion at $i$ with the same observations. It depends on $i$. We have $|t_v^+-t_v|\ll|\Sigma_{vi}|$. Use the same seeds for the two estimates. We claim

~~~math
              \sum_i \mathbb E[\mathbf1_{i\notin J}
                              |\widehat f_i^+-\widehat f_i|]=o(n).   \tag{18}
~~~

For a fixed polynomial product telescope the vector obtained by applying its factors successively to $u_0$. At a changed factor the incoming vector $y_i$ uses only the original profile and earlier seeds. The expected squared norm of the change at that step, given the earlier seeds, is at most

~~~math
              C_\lambda\sum_{v:i_v\ge i}
                        |t_v^+-t_v|\,|\langle y_i,U_{vi}\rangle|^2 .
~~~

Indeed its mean vector uses the deterministic weight differences, so the frame bound and $|t_v^+-t_v|\le1$ give this estimate for the squared norm of the mean. For the variance each coupled weight difference has second moment $|t_v^+-t_v|/(\lambda H)$ and $`\|U_{vi}\|^2=O(H)`$. The remaining factors at the changed profile amplify squared norms in expectation by at most a fixed constant. This follows from the same estimate against the zero profile, applied with fresh seeds at each step.

Taking expectations and summing over absent sites bounds the total squared vector error by a constant times

~~~math
         (\mathbb E\|\Sigma\|_F^2)^{1/2}
         \left(\mathbb E\sum_{i,v:i_v\ge i}
                                |\langle y_i,U_{vi}\rangle|^4\right)^{1/2}
                   =o(nH)
~~~

per step by (2) and (10). The fourth sum uses one common background because the incoming vector uses the original weights. Taking the final inner product with $u_0/a$, summing by Cauchy–Schwarz and using the Lipschitz clipping proves (18).

The joint law on inserting $i$ has density at most $`2b_*H`$ relative to the corresponding absent backgrounds, with the original mask probabilities used in both sums. The event $i\in B_J^-$ becomes $m_i\ge2\eta$ there. By (18), the approximation over all sites and (8),

~~~math
 \begin{aligned}
   \mathbb E\sum_{i\in B_J^-}(1-\widehat f_i)
      &\le 2b_*H\,\mathbb E\sum_{i:m_i\ge2\eta}(1-\widehat f_i)+o(M)
      \\ &\le O_{b_*}((\epsilon+\zeta)M)+o(M),
   \\ \mathbb E\sum_i\widehat f_i
      &\le\mathbb E\sum_i f_i+O(\zeta n)+o(n).
 \end{aligned}                                                       \tag{19}
~~~

Given the independent seeds, each sampled factor has a list of candidate labels satisfying $U_v^{(j)}\le\lambda H$. Any subset may be used in (9), giving all possible descriptions independent of the mask. If $N$ is the total number of candidates over the fixed number of factors, $\mathbb E 2^N\le\exp(O(\lambda nH))$ by independence. Choose $\lambda\to0$ sufficiently slowly by diagonalization, retaining the little-oh estimates at the fixed polynomial. The expected list length is then $\exp(o(M))$.

## Conclusion

The moving projection argument applies unchanged alongside several sets of grid observations if the label shifts obey the version following (8), the observation comparison and bounds (2) hold, and the interleaved order gives the prediction and pair conditions in [the future position estimate](#future-grid-positions). In that case use the sum of the grid charges in (4) and replace $h\mathbf1_{i\in U}$ below by $\sum_P h_P\mathbf1_{i\in U_P}$. It suffices that the regions have a joint list of expected size $\exp(o(M))$ independent of the mask, each misses at most $\epsilon M+o(M)$ sampled high sites in mean, and the grid entropy is at least $\sum_P h_P\mathbb E|U_P|-\epsilon M-o(M)$. The number of parts is fixed before making $\epsilon$ small.

Put $F_i=(h\mathbf1_{i\in U}+g\widehat f_i)/H$. The grid sets $U$ have a list of expected size $\exp(o(M))$ from the [independent Poisson proposals](covering-the-occupied-sites-by-observed-grid-cells.md#counting-the-sampled-sites). This count of candidates does not require the mask to be independent between sites. The proposals are independent of the mask, and the seeds in (9) can be taken independent of the proposals, so the expected size of the product list is also $\exp(o(M))$.

By (4) and (19), $`\mathbb E\sum_{i\in B_J^-}(1-F_i)\le O_{b_*}((\epsilon+\zeta)M)+o(M)`$ using $h+g\sim H$. Combining (2), (4), (17) and (19) gives for any fixed tolerance $\omega>0$ and sufficiently large inputs

~~~math
    \mathbb E[-\ln C(J)]
      \ge\mathbb E\left[L\sum_{i\in J}(1-F_i)+H\sum_i F_i\right]
                     -\omega M .
~~~

Indeed $`\mathbb E|J|\le b_*nH`$. Choose $\epsilon,\eta,\zeta$ small, fix the list, floor and polynomial accordingly, then choose $\delta$ small, $R$ in (17) large and $\xi$ small. Finally take the input sufficiently large. The argument also allows a deficit of an arbitrarily small fixed fraction in $(h+g)/H$ by increasing the tolerance accordingly.

For independent retention $H/L$, conditional on the independent seeds and proposals the deviation of $L\sum_{i\in J}F_i$ from $H\sum_i F_i$ by any fixed positive fraction of $M$ has probability exponentially small in $M$ for each fixed candidate by Bernstein's inequality. The union bound over the list and the second moment bound on $L|J|+Hn$ give mean absolute error $o(M)$ for the chosen candidate. Since the tolerance is arbitrary, this proves the expected lower bound $M-o(M)$. The upper bound is $M$ by full support. Couple the binomial size to a uniform ordering and use the one-site cost between zero and $L$ to obtain the simultaneous statement. The same short description inequality gives the [fractional moment conclusions](fractional-collision-moments-from-a-short-description-of-site-weights.md#statement) by the mask entropy argument there.
