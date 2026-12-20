# Covering the occupied sites by observed grid cells

Here is the grid contribution to the entropy of a return with several types of digits. It also applies when the observation law depends on the original mask. For the filtered digits we give a uniform estimate on the **grid terms of the relative entropy chain rule**. This allows the filtered digits to use their own terms in that same chain rule.

## The character and the observations

Use the [selected inputs and the grid coordinates](ordinary-random-masks-on-an-angular-grid-of-unbounded-size.md#the-estimate). Thus the lifting unit $\alpha$ has degree $d$ and log measure $H\sim M/n\to0$, with $d\ln n=o(M)$. A conjugation-invariant group of $r$ contracting conjugates has log mass $h\sim cH$ for some $c>0$. On the angular grid of denominator $m$, with masses $h_b$ and nearest angles $2\pi b(z)/m$, suppose for a fixed $\gamma>0$ that

~~~math
    \beta=m\left(\max_z\mathrm{dist}(\arg z,2\pi b(z)/m)
                                   +3\max_b h_b\right)\le H^\gamma.
~~~

Take $\Delta=\lfloor\beta^{-3/8}\rfloor$. The proof permits **any** $\Delta\to\infty$ no larger than this, using threshold $\kappa=\Delta^{-2/3}$. For times $t=\Delta,2\Delta,\ldots,T$ with $T=\Delta\lfloor n/(m\Delta)\rfloor$, take cells

~~~math
         C=(t,s)=\{i:t-\Delta\le i/m\lt t,\quad i\equiv s\bmod m\}.
~~~

Each contains $\Delta$ positions. The terminal remainder has size at most $m\Delta=o(n)$ since $mh\le r\beta/3$.

Retain each position independently in $J$ with probability $q=H/\ln 2$. Given $J$, draw a character on the additive group of $\mathbb Z[\alpha]$, writing $c_i$ for the cosine at $\alpha^i$. Its density relative to Haar is proportional to

~~~math
  G\prod_{i\in J}\frac{1+c_i}{2}
           \exp\left(\delta H\Delta\sum_C(Y_C-1)\right),\qquad
       Y_C=\left(\Delta^{-1}\sum_{i\in C}c_i\right)^2
~~~

with fixed $\delta>0$. Here $G$ is a nonnegative factor independent of $J$ with nonnegative Fourier coefficients. Conditional on the character draw independent Poisson counts $K_C$ of means $\delta H\Delta Y_C$. One may include other conditionally independent observations depending on the character, with observation kernels unchanged on inserting a site. The posterior contains the factors $\prod_C Y_C^{K_C}$ since the exponential factors cancel. We require the other factors to preserve the nonnegativity of the posterior cosine means, also on deleting any ordinary site. This holds, for instance, for the [ordinary observation and probe experiment](the-ordinary-random-mask-threshold-from-a-spread-projection.md#the-random-observation) and other nonnegative Fourier expansions. In all cases the laws used are normalized at positive integrals.

Write $m_i$ for the posterior mean of $c_i$ and $m_i^-$ for its value after deleting the ordinary factor at site $i$ if present, keeping the observations fixed. Conditional on the remaining mask, the observation law with the site present relative to that with it absent has density

~~~math
                    \frac{1+m_i^-}{1+\bar m_i}\le2,                   \tag{1}
~~~

where $\bar m_i$ is the mean before observing with the site absent. This follows by conditional expectation of the density ratio of the character laws.

## The covering estimate

We construct from the counts a union $U$ of cells containing every cell of positive count. For any fixed $\eta>0$ it satisfies

~~~math
 \boxed{\displaystyle
          h\mathbb E|U|\ \ge
          \ \frac hq\mathbb E\#\{i\in J:m_i^-\ge\eta\}-o(M).}           \tag{2}
~~~

The schedule uses the [continuous Gram coordinates (3)](the-critical-pressure-from-a-moving-gaussian-covariance.md#coordinates-at-the-grid-spacing). Write $`D(u)=e^{-uA}e^{-uA^*}`$, $w_s(u)=e^{-uA}v_s$, and $\mu=mh$. In these coordinates $`\|A\|\le\beta`$, $`\|v_s\|=\sqrt2`$, and

~~~math
      -D'(u)=\mu\mathbb E_s w_s(u)w_s(u)^*,\qquad
      \ln\det D(u)=-2\mu u,\qquad D(0)=I .
~~~

The average over residues is uniform. For a uniform $j\in C=(t,s)$ and either fixed sign put $Y=-\sigma A^{-1}(w_s(j/m)-w_s(t))$. The [cell comparison (2)](ordinary-random-masks-on-an-angular-grid-of-unbounded-size.md#an-observation-within-one-cell) supplies a fixed update $W_C$ for each cell such that, for $V\succeq D(t)$ and centered Gaussian densities,

~~~math
       \mathbb E_j\varphi_V(z-Y)\le C_0\varphi_{V+W_C}(z),
       \quad W_C\succeq\Delta^2 w_s(t)w_s(t)^*,\quad
                              \mathrm{tr}\, W_C\le C_0\Delta^2.      \tag{3}
~~~

The proof there works for the smaller lengths as well since $\beta(\Delta+1)^2=o(1)$.

Move backwards with covariance $V=D(u)$ plus all previous updates, starting at $u=T$. At time $t$ examine the cells of positive count in residue order. Select a cell if $`\|V^{-1/2}w_s(t)\|\ge\kappa`$ and immediately add $W_C$. After these examinations declare every cell at $t$ with norm at most $\kappa$ active. The set $U$ consists of all sites in these active cells. It covers every positive count, since the norm after selection is at most $1/\Delta$. In particular at most one count per cell needs to be selected. No updates other than the $W_C$ are used to define the schedule.

The number $l$ of selected cells has a deterministic upper bound $l_0=o(M)$. Indeed each selection increases the log determinant by at least $\ln(1+\Delta^2\kappa^2)$, so

~~~math
        l\ln(1+\Delta^2\kappa^2)
           \le 2\mu T+r\ln(1+C_0 n\Delta^2/r)=O(M).
~~~

Here $l\le n$ and $r\ln n=o(M)$. In fact $l_0=O(M/\ln\Delta)$. The selected cells alone determine $U$ by replaying their updates. In particular the other observed counts need not be known in order to reconstruct it.

### The cells missed by the schedule

Conditional on the character and mask, for any proposed subset $F$ of at most $l_0$ distinct selected cells, reconstruct the active set $U(F)$, discarding invalid choices such as ones not contained in their active region. If these cells are the selection, each has positive count and there are no counts outside $U(F)$. Independence gives the probability upper bound

~~~math
     \prod_{C\in F}\lambda_C\cdot
       \exp\left(-\sum_{C\not\subseteq U(F)}\lambda_C\right),
                       \qquad \lambda_C=\delta H\Delta Y_C .
~~~

The sum of the products over all choices is at most
$\sum_{l\le l_0}(\delta nH)^l/l!=\exp(o(M))$. Consequently, for every fixed $\epsilon>0$, the probability that the actual schedule leaves $\sum_{C\not\subseteq U}\Delta Y_C\ge\epsilon n$ is at most $\exp(-\delta\epsilon nH+o(M))$. By boundedness its expectation is $o(n)$. Since $U$ is observed, conditional Jensen and nonnegativity of $m_i$ give

~~~math
          \mathbb E\sum_{i\notin U}m_i=o(n).                         \tag{4}
~~~

Indeed the squared mean of the $m_i$ on each cell is at most the posterior mean of $Y_C$. Apply Cauchy–Schwarz over the omitted cells, then include the short terminal remainder. By (1),

~~~math
     \mathbb E\#\{i\in J\setminus U:m_i^-\ge\eta\}
       \le\frac{2q}{1-q}\mathbb E\#\{i\notin U:m_i\ge\eta\}=o(M).
~~~

### Counting the sampled sites

For the other direction of comparison generate the counts by thinning independent Poisson proposals of means $\delta H\Delta$ in the complete cells. Generate the proposals independently of the mask and character, and accept each with probability $Y_C$ given the character. These proposals are not part of the posterior observation. Conditional on the proposals, all sets reconstructed from at most $l_0$ proposed cells are independent of $J$. Their expected number, counting all candidate subsets, is at most $\sum_{l\le l_0}(\delta nH)^l/l!=\exp(o(M))$ by factorial moments. For each fixed reconstructed set $V$ the probability that $||J\cap V|-q|V||>\epsilon M$ is exponentially small on scale $M$ by the binomial bound. Thus by a union bound

~~~math
                \mathbb E\big||J\cap U|-q|U|\big|=o(M).
~~~

To pass to the mean use the bound $|J|+qn$, whose second moment is $O(M^2)$. Combined with (4) and (1) this proves (2).

## The grid cost in an interleaved entropy calculation

Fix all observations. In the independent digit model for the posterior integral each factor $Y_C$ is represented by **two** independent uniform positions in the cell with independent fair signs. Retain one position from the first pair in each selected cell. Expose the signs, the remaining positions and all other digits except the following probes. This fixes the target and all translations in (3) before the retained positions or probes are revealed.

Each probe label is $\alpha^i F(\alpha)$ with $0\le i<n$ and

~~~math
        F(X)=\prod_{j=1}^k(1-X^{m u_j}),\qquad
        1\le u_j\le C_1,\qquad \gamma(k-1)>5 ,
~~~

for fixed integers $k,C_1$. There may be any subset of these labels. Aggregate the signed multiplicities as $X_{i,F}$. The time of a probe is determined by its starting index $i$. The following assertion permits any law on the remaining variables supported on the prescribed equality, including a law obtained by conditioning on the return. For fixed signs and previous exposures, the reference law for each retained position is uniform in its cell, independent of the other variables.

Expose in increasing block order. In each block expose the retained positions first in reverse selection order, then its probes in increasing order of start. Use the terminal remainder probes last. Write $I_{\rm grid}$ for the sum, over retained positions, of the mean conditional relative entropies of their actual laws given all earlier exposures against their reference laws. Then

~~~math
 \boxed{\displaystyle
        I_{\rm grid}\ge h|U|-o(M)
                  -\tfrac12 H^3\sum_{i,F}\mathbb E X_{i,F}^2.}        \tag{5}
~~~

All errors outside the last term are uniform in the target, exposures, and law of the probes. In particular the last term is $o(M)$ on a total squared multiplicity budget $n/H$. For independent Poisson probe counts of total mean $O(H)$ per start in the reference experiment conditioned on a return, the last term is $o(M)$ **in mean**, with no truncation. Here the other independent factors are assumed to have nonnegative product on the character torus before exposing any digits. Indeed the unconditioned total reading has maximal atom at zero by Fourier inversion. Inserting any falling factorial of a Poisson count in the conditional expectation translates the target and multiplies by the corresponding power of its mean. This bounds all joint falling factorial moments by their unconditioned values, proving the second moment assertion on summing over starts.

### Simultaneous bounds for the shifts

The operator $S$ corresponding to multiplication by $\alpha$ on grid evaluations is $e^{-A/m}$ times the block diagonal rotation with entries $e^{2\pi\mathrm i b/m}$. It satisfies $S^m=e^{-A}$. Consequently

~~~math
       \|A^{-1}F(S)\|\le C_1^k\beta^{k-1}\le H^5
~~~

eventually, using $`I-e^{-uA}=A\int_0^u e^{-vA}\,dv`$. Under the same linear transformation $-A^{-1}$ as in (3) the probe gives one copy of the vector
$y_{i,F}=-A^{-1}F(S)w_{i\bmod m}(i/m)$. For every start in the block ending at $t$ and $V\succeq D(t)$,

~~~math
         \|V^{-1/2}y_{i,F}\|\le \sqrt2 H^5 e^{\beta\Delta}
                                  \le 2H^5 .
~~~

This uses commutation with $e^{-tA}$ and $`\|V^{-1/2}e^{-tA}\|\le1`$. For the terminal remainder use $t=T$ by contractivity.

For **every** start and every allowed shape add the fixed covariance update $`W=H^{-3}y_{i,F}y_{i,F}^*`$ whether or not the probe occurs. Pointwise, simultaneously for all real multiplicities $b$,

~~~math
      \ln\frac{\varphi_V(z-b y_{i,F})}{\varphi_{V+W}(z)}
                               \le 2H^7+\tfrac12 H^3 b^2 .          \tag{6}
~~~

Indeed the log determinant increase is at most $4H^7$ and the quadratic form for $V+W$ is bounded by using the splitting $z=(z-by_{i,F})+by_{i,F}$. There are $O(n)$ updates.

### The order of the comparisons

Run the comparison covariances backwards from $D(T)$, adding first the terminal remainder probe updates, then for each block the probe updates in reverse order, the selected cell updates in selection order, and finally the continuous increase of $D$ through the block. Time is frozen at $t$ during all discrete updates of the block. This is a comparison for the original schedule. The additional probe covariances never remove a selected cell and can only decrease the norms on active cells.

The total continuous log determinant increase is at most

~~~math
                             2\mu T-2h|U|+o(M).                      \tag{7}
~~~

Indeed its derivative in backwards time is $`\mu\mathbb E_s\|V^{-1/2}w_s(u)\|^2`$. This squared norm is at most two everywhere. In a cell active at $t$ it is bounded by $(\kappa+\sqrt2(e^{\beta\Delta}-1))^2=o(1)$ throughout that block, by the norm at $t$ after the updates and the same commutation estimate. Each active cell accounts for $\Delta$ original positions.

Use these covariances in **forward** order, tracking the log Gaussian density at the residual of the transformed target after subtracting the exposed steps. The residual is known from the past. Each retained position contributes the potential gain

~~~math
           \ln\varphi_V(z-Y)-\ln\varphi_{V+W_C}(z).
~~~

By (3) the expectation of its exponential under the uniform reference position, at fixed past, is at most $C_0$. Hence the conditional relative entropy at this step is at least its expected gain minus $\ln C_0$. At a probe the gain is bounded pointwise by (6), regardless of its conditional law. On continuous segments the gain is at most half the log determinant decrease. The initial covariance dominates $I$ and the final residual is zero with covariance $D(T)$, so the total gain is at least $\mu T$. Subtracting the continuous contribution from (7), then the probe bounds and $l\ln C_0=o(M)$, proves (5). This is the [moving covariance entropy comparison](the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#grid-information) with a fixed update for each possible probe.

For a fixed offset list, (5) bounds the negative log reference probability of a return by conditioning on that event. It also works for offsets determined by the previously exposed positions, with the stated squared budget. For random probes conditioned jointly with the positions, (5) gives the grid contribution while leaving the probe contributions available. This distinction matters. A supremum over offsets chosen after seeing all the positions cannot in general be moved through an earlier Gaussian convolution. The chain rule uses the actual history and requires no union bound over the offset lists.

## Retaining the scores for the other digits

We give the accompanying correction when the probes use the [triangular scores on bounded differences](triangular-scores-on-bounded-differences.md#statement). This allows (5) to be used **before** knowing the probe outcomes. We may choose the cell length tending to infinity sufficiently slowly as permitted above.

Index the probes by $v$ in order of starting site $i_v$. Let $X_v=N_v^+-N_v^-$ be the difference of independent Poisson counts of total rate $p_v\ll H$ in the reference experiment, and write $N_v=N_v^++N_v^-$. Condition on the zero sum of the whole experiment at fixed observations. In this section $\mathbb E_0$ averages also over all the signs, ordinary digits, and positions in the conditioned experiment. The total reference characteristic function is nonnegative, as in the application to (5). Let $\mathcal F_v$ be the history before probe $v$ in the order used in (5).

Let $\Pi$ be the projection for the other group of contracting roots in the triangular score lemma, with its hypotheses (1). Use the notation of that lemma for shifted columns and its triangular matrix $T_{vw}$, independent of the time horizon denoted by $T$ above. Take a fixed scale $p\asymp H$. The score for probe $v$ is

~~~math
               Z_v=p^{-1}\sum_{w\ge v} T_{vw} X_w.
~~~

Then $Z_v+D_v$ is known given $\mathcal F_v$, where $D_v$ sums over retained positions in **later** blocks. Each such position $j$ and sign $\sigma$ contributes

~~~math
            \frac{\sigma}{p}
                  \langle \Pi v^{[i_v]},e_{j-i_v}\rangle .           \tag{8}
~~~

Indeed subtract the known readings, divide by $\alpha^{i_v}$, and evaluate at the other contracting roots as in that lemma. The position indices in (8) are always at least $i_v$ because the positions of the current block were exposed first.

Use the predictable score $\bar Z_v=\mathbb E_0[Z_v\mid\mathcal F_v]$ in a relative entropy test with linear term $X_v\bar Z_v$ and log moment of the form $p_v(e^{-d_v}\cosh\bar Z_v-1)$, with $d_v$ fixed by the observations. By Jensen one may still use the upper bound for the log moment with $Z_v$ in place of $\bar Z_v$. For the linear term we claim

~~~math
       \left|\sum_v\mathbb E_0[X_v(Z_v-\bar Z_v)]\right|=o(M).       \tag{9}
~~~

Set $R_v=X_v-\mathbb E_0[X_v\mid\mathcal F_v]$. The sum inside (9) equals $-\sum_v\mathbb E_0[R_vD_v]$ by predictability of $Z_v+D_v$. Each selected cell therefore costs at most

~~~math
           \mathbb E_0 \max_{j\in C}\left|\sum_v w_{jv} R_v\right|
~~~

where $w_{jv}$ is the unsigned coefficient in (8), set to zero for probes not in earlier blocks. Uniformly over the cells,

~~~math
          \sum_v p_v w_{jv}^2\le Q_0=O(1),\qquad
          \sum_v p_v w_{jv}^4\le U_0=o(1).                            \tag{10}
~~~

Indeed before dividing by $p$, these are the column estimates of the triangular score lemma with single sites allowed as additional columns. The list has bounded multiplicity at each start. Use deterministic upper bounds independent of all observations, for the full list of possible probes.

Here are details of the maximum estimate for the conditioned Poisson variables. The factorial moment comparison following (5) gives for $t_v\ge0$

~~~math
            \mathbb E_0\exp\left(\sum_v t_v N_v\right)
                  \le\exp\left(\sum_v p_v(e^{t_v}-1)\right)
~~~

by expanding in $e^{t_v}-1$. Use $\Delta\to\infty$ slowly enough that $\Delta U_0(\ln(2\Delta))^{3/2}\to0$ and $\Delta H\to0$. Put $\lambda=\sqrt{\ln(2\Delta)}$. For each row remove entries with modulus above $1/(2\lambda)$. The mean cost even after taking the maximum is at most $2\Delta(2\lambda)^3 U_0$ since $\mathbb E_0|R_v|\le2p_v$.

For the remaining entries split $X_v$ into $`Y_v=X_v\mathbf1_{\{N_v=1\}}`$ and the remainder, centering each conditionally on $\mathcal F_v$. The centered remainders are martingale differences, with second moments at most $2p_v^2$ since $`N_v^2\mathbf1_{\{N_v\ge2\}}\le2N_v(N_v-1)`$. Thus by orthogonality the expected maximum of their absolute weighted sums is $O(\sqrt{\Delta H Q_0})=o(1)$.

For the centered $Y_v$ write $`R'_v=Y_v-\mathbb E_0[Y_v\mid\mathcal F_v]`$. As in the [maximum estimate for posterior sums](the-cost-of-future-labels-in-a-sparse-entropy-estimate.md#a-maximum-of-posterior-sums), on each truncated row $w$ we have

~~~math
     \mathbb E_0\left[
       \exp(\lambda w_v R'_v-\lambda^2 w_v^2 N_v)
                                  \mid\mathcal F_v\right]\le1.
~~~

This follows from $e^{x-x^2}\le1+x$ for $|x|\le1/2$ and $Y_v^2\le N_v$. Iterate and use Cauchy–Schwarz with the displayed exponential count bound. This gives
$`\mathbb E_0\exp((\lambda/2)\sum_v w_vR'_v)\le e^{\lambda^2 Q_0}`$ for either sign of the row. Summing over all rows and signs and using Jensen bounds the expected maximum by $2\ln(2\Delta)/\lambda+2\lambda Q_0$. This is $O(\sqrt{\ln(2\Delta)})$. Since the selected cells number $O(M/\ln\Delta)$, (9) follows.

Thus the interleaved order retains the original probe entropy test to within $o(M)$ while charging (5) separately. All constants in this step may depend on the fixed label bounds and the fixed ratios in the probe rates. The length can be chosen after those bounds have been set.
