# Adding grid and spread contributions at the ordinary mask threshold

One group of contracting conjugates may be close to an angular grid while another carries a large part of the mass away from it. We combine two entropy lower bounds on the **same** return. Auxiliary digits for the second part read integer differences of powers, making their unknown contribution to the first part very small. Using all pair differences in disjoint boxes recovers the information lost by differencing.

## Statement

Use the [selected inputs](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform growth, with $M$ the log number of sums on all $n$ sites. Use the [lifting unit](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) $\alpha$ of degree $d$ with log measure $H\sim M/n\to0$ and $d\ln n=o(M)$. All ordinary binary collisions lift. For a set $J$ write $C(J)$ for the probability of equality of two independent fair binary sums on it and put $L=\ln2$.

Take two disjoint conjugation-invariant sets of contracting conjugates, of log masses $h,g$ each bounded below by a fixed positive fraction of $H$. Assume $h+g\sim H$ and the following conditions.

* On the first set there is an [angular grid](ordinary-random-masks-on-an-angular-grid-of-unbounded-size.md#the-estimate) with denominator $m=O(1/H)$ and parameter $\beta\le H^\gamma$ for some fixed $\gamma>0$.
* On the second set let $\Pi$ project onto the real and imaginary parts of its sequences of powers as in the [spread projection theorem](the-ordinary-random-mask-threshold-from-a-spread-projection.md#statement). Put $b=\Pi e_0$ and $a=b_0=1-e^{-2g}$. Assume

~~~math
            \rho=a^{-3}\sum_{j\ge0}b_j^4\to0,\qquad
                 b_{lm}=o(H)\quad\text{for every fixed integer }l\ge1.
                                                                         \tag{1}
~~~

The step can sometimes be [chosen to enforce the second condition](choosing-a-grid-step-for-the-remaining-projection.md). All hypotheses may instead be applied to the inverse unit by reversing the sites.

**Theorem.** For the initial sets $J_k$ of a uniform permutation of the sites, simultaneously over $0\le k\le n$ in probability,

~~~math
        \boxed{\displaystyle
              -\ln C(J_k)=\min(kL,M)+o(M).}                          \tag{2}
~~~

The same result follows for Shannon entropy and log support. The individual bounds from the two groups would only reach the larger of $nh$ and $ng$. We will obtain their sum.

## The auxiliary labels

Fix $0<\eta,\epsilon<1/4$. We keep these fixed while letting the input width grow. Choose a fixed integer $l$ with $\gamma(l-1)>5$. Our list $\mathcal V$ contains all distinct coefficient columns of polynomials

~~~math
      X^j\prod_{\nu=1}^l(1-X^{m d_\nu}),\qquad
                        1\le d_\nu\le C_* ,
~~~

fitting the width and having all $2^l$ corners distinct. The constant $`C_*`$ is fixed sufficiently large below. There are at most $`C_*^l`$ labels at each starting site. Denote by $V$ the matrix with these columns. For a character at the native unit write $c_i=\cos y_i$ at $\alpha^i$ and $c_v=\cos(\sum_i v_i y_i)$ for a column $v$.

We use the following consequence of the [box packing lemma](difference-boxes-with-positive-means.md#statement). Under any probability on characters put $m_i=\mathbb E c_i$ and $m_v=\mathbb E c_v$. Suppose $0\le x_i\le2$ with $x_i=0$ unless $m_i>\eta$. There are numbers $0\le t_v\le2$, zero unless $m_v\ge\eta'=\eta^{2^l}/2$, with

~~~math
      0\preceq Q=V\mathop{\mathrm{diag}}(t_v)V^{\mathsf T}
                    \preceq\mathop{\mathrm{diag}}(x),\qquad
      \mathrm{tr}\,Q\ge\sum_i x_i-\epsilon n .                       \tag{3}
~~~

Indeed round the $x_i$ down to multiples of a small fixed mesh. In each positive level take the disjoint boxes of the lemma with all $l$ shifts equal to $m$. Use the [projection from the pair differences](difference-boxes-with-positive-means.md#the-projection-from-all-pair-differences) on each box times the rounded value. Each column has weight that value divided by the side length to power $l$. The trace loss is at most the rounding error plus twice the number of uncovered sites in positive levels plus $2nl$ divided by the side length. Choose the mesh, side length and uncovered fraction so their total cost is at most $\epsilon n$. These choices determine $`C_*`$. We have $m=o(n)$, so the packing applies. Choose among possible packings deterministically.


## Observed counts and the remaining digit experiment

Choose $J$ by independent retention with $q=H/L$ and fix another small number $\delta>0$. Use the complete cells $E$ of the [grid comparison](ordinary-random-masks-on-an-angular-grid-of-unbounded-size.md#an-observation-within-one-cell), of length $\Delta$ in their own channels. Choose $\Delta\to\infty$ sufficiently slowly, with $\Delta\le\beta^{-3/8}$ and threshold $\Delta^{-2/3}$, as in the [score correction](covering-the-occupied-sites-by-observed-grid-cells.md#retaining-the-scores-for-the-other-digits). This deterministic choice is made for the full label list after fixing the small constants. Put

~~~math
      Y_E=\left(\frac1\Delta\sum_{i\in E}c_i\right)^2,
                  \qquad \mathcal D=\{0,\ldots,n-1\}\sqcup\mathcal V .
~~~

Draw a character with probability proportional to

~~~math
    \prod_{i\in J}\frac{1+c_i}{2}
       \exp\left(\delta H\sum_{j\in\mathcal D}(c_j-1)
                   +\delta H\Delta\sum_E(Y_E-1)\right).
~~~

Given this character, make the following independent observations, using an independent uniform time $s$ in $[0,\delta/2]$.

* For each cell observe a Poisson count $K_E$ of mean $\delta H\Delta Y_E$.
* At each label $j\in\mathcal D$ observe a Poisson count $N_j$ of mean $sH(1+c_j)$.

Write $w=\delta-s$. The posterior density relative to Haar measure, up to normalization, is

~~~math
     \prod_{i\in J}\frac{1+c_i}{2}
       \prod_E Y_E^{K_E}
       \prod_{j\in\mathcal D}\left(\frac{1+c_j}{2}\right)^{N_j}
                 \exp\left(wH\sum_{j\in\mathcal D}(c_j-1)\right).       \tag{4}
~~~

Write $D$ for minus the log integral of (4). Use $m_j$ and $\Sigma$ for the posterior means and covariance of the cosines indexed by $\mathcal D$. All means are nonnegative by Fourier positivity. Removing the ordinary factor at $i$ if present, with the counts fixed, gives the mean $m_i^-$. Inserting that factor at an absent site changes the observation law by a density at most two, since the likelihood ratio equals the conditional expectation of the normalized inserted factor. Here its initial normalizer is at least $1/2$ by Fourier positivity. At fixed observations the vector of means changes by $\Sigma_{\cdot i}/(1+m_i)$ computed before insertion.

We have, with constants allowed to depend on the fixed list bounds,

~~~math
       \mathbb E D\le\mathbb E[-\ln C(J)]+O_{C_*,l}(\delta nH),
       \qquad
       \mathbb E\|\Sigma\|_F^2\le4|\mathcal D|/(\delta H).             \tag{5}
~~~

For the first inequality take as reference independent Poisson counts of means $\delta H\Delta$ and $2sH$ respectively. The observation law at fixed $J,s$ has density $e^{-D}$ divided by the integral of the original character weight. This follows from the Poisson likelihood, since $(2sH)((1+c_j)/2-1)=sH(c_j-1)$. Nonnegative relative entropy bounds the mean $D$ by minus the log of that initial integral, which gives (5). For the second inequality first observe all the cell counts. Apply the [posterior martingale calculation](a-sparse-return-test-for-the-ordinary-mask-threshold.md#covariance-after-the-extra-observations) on $\mathcal D$ for the remaining observation time. The bound requires only nonnegative posterior means, bounded cosines and the stated conditional rates.

At fixed $J,K,N,s$ the integral of (4) is the probability of a zero sum in the following independent experiment.

1. Use ordinary fair bit differences on $J$, and $N_j$ further fair bit differences on each label $j$.
2. For each cell count use two independent uniform positions in that cell with independent fair signs.
3. At each label use the difference of two independent Poisson variables of mean $wH/2$ each.

We condition this experiment on a zero sum. Its relative entropy against the independent reference is $D$. We will use the chain rule in an order that interleaves grid positions and a part of the Poisson variables. All conditional probabilities and expectations in this experiment are taken at the fixed observations before averaging over them.

## Three parts of the relative entropy

Choose any feasible $x$ from (3), now for the posterior means. Its choice can depend on all the counts. Take $t_v$ as in (3). Split off two Poisson counts $R_v^\pm$ of mean $p_v/2$ each from the last group at $v$, where

~~~math
     p=\delta\eta' H/4,\qquad
     p_v=\begin{cases}p t_v/m_v&t_v>0,\\0&t_v=0.\end{cases}
         \qquad X_v=R_v^+-R_v^- .
~~~

Indeed $p_v\le\delta H/2\le wH$. Splitting at fixed observations preserves (4) and its integral. We call these counts probes. Write $\mathbb E_0$ for expectation conditional on a zero sum and $\mathbb E_\mu$ for posterior character expectation. Fourier insertion as in the [signed Poisson calculation](a-sparse-return-test-for-the-ordinary-mask-threshold.md#predicting-the-probe-digits) gives

~~~math
       \mathbb E_0(R_v^++R_v^-)=p t_v,\qquad
       \mathbb E_0 XX^{\mathsf T}
             =p\mathop{\mathrm{diag}}(t)-\mathbb E_\mu zz^{\mathsf T},
          \qquad z_v=p_v\sin y_v,                                    \tag{6}
~~~

where $y_v=\sum_i v_i y_i$. Use the selection from the [cell covering argument](covering-the-occupied-sites-by-observed-grid-cells.md) on the grid slots given by $K$. It uses only the cell indices. In each selected cell keep one position from the first pair. Write $U$ for its set of active sites. Expose in this order.

1. Expose everything except the selected grid positions and the probes. In particular expose **all** grid signs.
2. Process the complete blocks in increasing time order. In each expose the retained positions in reverse selection order, then the probes starting in that block in increasing order of start with a fixed tie rule.
3. Expose the probes starting in the incomplete terminal block in the same order of starts.

Write $D_1,D_2,D_3$ for the contributions to $D$ of the initial exposure, all retained positions, and all probes, respectively. This groups terms of the chain rule by type, including their conditional averages over earlier choices. These contributions are nonnegative.

Put $`B_J^-=\{i\in J:m_i^-\ge2\eta\}`$. The ordinary nonzero probability at $i\in J$ given a zero sum is $m_i^-/(1+m_i^-)$ by Fourier insertion. Thus by the [ordinary digit estimate](a-sparse-return-test-for-the-ordinary-mask-threshold.md#a-return-with-two-groups-of-auxiliary-digits), with $\mathcal H$ denoting binary entropy in nats,

~~~math
          D_1\ge(L-\mathcal H(2\eta))(|J|-|B_J^-|).                  \tag{7}
~~~

For the second group apply the [interleaved grid inequality (5)](covering-the-occupied-sites-by-observed-grid-cells.md#the-grid-cost-in-an-interleaved-entropy-calculation) to this exposure order. Its covariance updates include all possible probe shifts. The factors $1-X^{m d_\nu}$ make the cost of every such shift small on the grid. We obtain

~~~math
      D_2\ge h|U|-o(M)-\tfrac12 H^3\sum_v\mathbb E_0 X_v^2
                 \ge h|U|-o(M),
~~~

since $\sum_v\mathbb E_0 X_v^2\le p\sum_v t_v=O(nH)$ by (6). The [coverage bound (2)](covering-the-occupied-sites-by-observed-grid-cells.md#the-covering-estimate) with threshold $2\eta$ gives

~~~math
          \mathbb E D_2\ge (h/q)\mathbb E|B_J^-|-o(M).               \tag{8}
~~~

## The information in the difference probes

Use the [triangular matrix](triangular-scores-on-bounded-differences.md#statement) $T$ on the columns of $V$ for the second set of conjugates. Indeed for every fixed $C$,

~~~math
       \sum_{j=1}^{Cm} b_j^2\le (Cm a^3\rho)^{1/2}=o(H).
~~~

We can pass to a subsequence with $g/H$ convergent whenever applying the matrix estimates. Set

~~~math
       B_{ij}=b_{j-i}\mathbf1_{j\ge i},\qquad
       S_{ij}=(B_{ij}^2+B_{ji}^2)/(2a).
~~~

The matrix $S$ is symmetric, nonnegative entrywise, with row sums at most one and $`\|S\|_F^2\le na\rho`$. The matrix $T$ has diagonal $`a\|v\|_2^2+o(H)`$, maximum entry in absolute value $O(H)$, and each row and each column has square sum $O(H)$ and fourth sum $o(H^3)$. Also

~~~math
         \|T-V^{\mathsf T}BV\|_F=o(\sqrt{nH}).
~~~

Put $`T'_v=p^{-1}\sum_u T_{vu}X_u`$. At the turn of $v$ its value is known up to the contributions of future grid positions. Test using its conditional expectation under the zero sum law given the history. By the [score correction (9)](covering-the-occupied-sites-by-observed-grid-cells.md#retaining-the-scores-for-the-other-digits) replacing the conditional means by the actual scores in the summed linear term costs $o(M)$. For the log moment the same replacement gives an upper bound by convexity of $\cosh$. The hypotheses of that correction hold by the matrix estimates just verified, including for extra single-site columns, and by nonnegativity of (4). Set $d_v=(2p)^{-1}\sum_u t_u T_{vu}^2$. Testing relative entropy of the two counts against their independent Poisson reference gives

~~~math
       D_3\ge\sum_v\mathbb E_0
        \left[X_v T'_v-d_v(R_v^++R_v^-)
                        -p_v(e^{-d_v}\cosh T'_v-1)\right]-o(M).           \tag{9}
~~~

This uses the log moment of the first two terms with the conditional mean of the score held fixed. We average over all earlier choices before evaluating the right side. By (6) and the [covariance trace estimate](triangular-scores-on-bounded-differences.md#the-covariance-term-without-an-absolute-sum-bound),

~~~math
       \sum_v\mathbb E_0 X_v T'_v
        \ge a\,\mathrm{tr}\,Q-O_{C_*,l}(\delta nH/\eta')-o(M).
~~~

The expected count charge has the upper bound

~~~math
 \begin{aligned}
       \sum_v d_v p t_v
          &=\tfrac12\sum_{v,u}t_v t_u T_{vu}^2
          \\ &=\tfrac12\mathrm{tr}(B Q B^{\mathsf T}Q)+o(M)
          \\ &\le\tfrac12\mathrm{tr}
                   (B\mathop{\mathrm{diag}}(x)B^{\mathsf T}\mathop{\mathrm{diag}}(x))
                       +o(M)
           =\tfrac a2\langle x,Sx\rangle+o(M).
 \end{aligned}                                                       \tag{10}
~~~

For the second line replace $T$ by $V^{\mathsf T} B V$ using Cauchy–Schwarz in Frobenius norm and $`\|T\|_F=O(\sqrt{nH})`$. For the inequality use (3) in the two occurrences of $Q$ successively. With the other occurrence fixed each trace is monotone in the positive semidefinite order.

For the exponential term in (9) put $W_{vu}=p_u(\cosh(T_{vu}/p)-1)$. By [Fourier insertion and the triangle inequality](a-sparse-return-test-for-the-ordinary-mask-threshold.md#the-only-covariance-error),

~~~math
       \mathbb E_0\cosh T'_v
                 \le\mathbb E_\mu\exp\left(\sum_u W_{vu}c_u\right).
~~~

At fixed parameters $|T_{vu}|/p$ is bounded, so $W_{vu}=O(T_{vu}^2/H)$ and by Taylor expansion $\sum_u W_{vu}m_u=d_v+o(1)$ uniformly, with error $O(H^{-3}\sum_u T_{vu}^4)$. Thus $W$ has bounded row and column sums and $`\|W\|_F^2=o(nH)`$. The centered exponent is bounded. A second order Taylor bound gives

~~~math
 \begin{aligned}
     \sum_v p_v(e^{-d_v}\mathbb E_0\cosh T'_v-1)_+
         &\le o(M)+O(H)\mathrm{tr}(W\Sigma_{\mathcal V} W^{\mathsf T})
         \\ &\le o(M)+O(H)\|W\|\|W\|_F\|\Sigma\|_F,
 \end{aligned}
~~~

using the principal covariance on $\mathcal V$. In expectation this is $o(M)$ by (5), even for a choice of $x$ depending on all observations. Combining (3), (9), (10) and $a=2g+O(H^2)$ gives

~~~math
   \mathbb E D_3\ge
       g\mathbb E\left(2\sum_i x_i-\langle x,Sx\rangle\right)
           -O(\epsilon M)-O_{C_*,l}(\delta M/\eta')-o(M).             \tag{11}
~~~

## Recovering the sum of the masses

Use the [finite optimization](the-ordinary-random-mask-threshold-from-a-spread-projection.md#a-finite-optimization) on the **ordinary** site means. Explicitly set $`u_i=2\min(1,(m_i/\eta-1)_+)`$, start at $x^0=0$ and use

~~~math
           x_i^{j+1}=\min(u_i,\max(0,x_i^j+1-(Sx^j)_i)).
~~~

Choose $x=x^j$ with $j$ uniform on $0,\ldots,J_0-1$ independently, for a fixed positive integer $J_0$. Then

~~~math
     \mathbb E\left(2\sum_i x_i-\langle x,Sx\rangle\right)
          \ge q^{-1}\mathbb E|B_J^-|-O(n/\sqrt{J_0})-o(n).
~~~

Here are the checks for using that argument with the enlarged observation. The box and row sum bounds are unchanged. For $f=Sx$, the error in replacing $\sum_i f_i$ by $q^{-1}\sum_{i\in J}f_i$ in mean is at most $`2\sqrt{n/q}\|S\|_F=o(n)`$ since $q=H/L$ and $a=O(H)$. The summed stability error on inserting a site is bounded, up to fixed factors, by $`\|S\|_F(\mathbb E\|\Sigma\|_F^2)^{1/2}=o(n)`$ by (5) and the same [insertion recursion](the-ordinary-random-mask-threshold-from-a-spread-projection.md#stability-at-the-inserted-position). The observation likelihood ratio remains at most two. These are exactly the bounds used in [recovering the sampled count](the-ordinary-random-mask-threshold-from-a-spread-projection.md#recovering-the-count-on-the-sampled-sites).

Thus (8) and (11) together pay $(h+g)/q=L+o(1)$ per site of $B_J^-$ in expectation up to the stated errors. The other sites of $J$ contribute (7). Since $\mathbb E|J|=nq$, (5) yields

~~~math
      \frac{\mathbb E[-\ln C(J)]}{nH}
       \ge 1-O(\mathcal H(2\eta)+\epsilon+J_0^{-1/2})
                -O_{C_*,l}(\delta/\eta')-o(1).
~~~

Take the input limit first, then $J_0\to\infty$, then $\delta\downarrow0$ at the fixed list and finally $\epsilon,\eta\downarrow0$. The upper bound $-\ln C(J)\le M$ and $M\sim nH$ give convergence in probability at this random size. Couple by an independent binomial size in a uniform permutation. The size differs from $M/L$ by $o(M)$ in probability. Adding a site increases $-\ln C$ by between zero and $L$ by Fourier multiplication or the two-copy collision identity. The bounds $-\ln C(J_k)\le\min(kL,M)$ and monotonicity now give (2). Shannon entropy and log support lie between the same bounds.

The proof in fact permits replacing $m=O(1/H)$ by $\sum_{j=1}^{Cm} b_j^2=o(H)$ for each fixed $C$, still assuming (1). Indeed $m=o(n)$ follows from the grid mass and $d=o(nH)$, and the covariance trace estimate needs only the initial square sum condition. With $h+g$ below $H$ the same reasoning at $q=(h+g)/L$ gives the lower bound $\min(kL,n(h+g))-o(M)$ for negative log collision probability. The matching upper bound at large sizes used $h+g\sim H$.

This result concerns the typical entropy at the scale $M$. It allows that scale to be sublinear. It does not by itself give a uniform exponential lower bound in the original width.
