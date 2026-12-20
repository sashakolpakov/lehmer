# Fractional collision moments from a short description of site weights

At orders below one the [one-coordinate moment inequality](higher-collision-moments-on-one-random-mask.md#a-finite-inequality-on-the-boolean-cube) reverses. We prove the missing upper bound on moments under the hypotheses of the sharp random subset estimates. The proof uses relative entropy of the mask law. Weights chosen **after looking at the mask** can be approximated by a list of subexponential size on the scale of the log count. The approximation controls errors on the sampled positions as well as over the whole word.

## Statement

At the [selected inputs](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) write $M$ for the log number of ordinary binary sums on all $n$ positions and $H\sim M/n\to0$ for the log measure of the lift. Let $C(J)$ denote the probability of equal sums for two independent binary words on the positions in $J$, all bits independent with a common fixed bias $t\in(0,1)$. Put $a=t^2+(1-t)^2$ and $L=\ln(1/a)$.

Use either the lift or its inverse in the following hypotheses. It suffices to assume any one of them.

* A [spread projection](the-ordinary-random-mask-threshold-from-a-spread-projection.md#statement) carries asymptotically all the log mass.
* One [angular grid](ordinary-random-masks-on-an-angular-grid-of-unbounded-size.md#the-estimate) of parameter tending to zero carries asymptotically all the mass.
* The [combined estimate](adding-grid-and-spread-contributions-at-the-ordinary-mask-threshold.md#statement) applies, including its initial square sum variant, or the hypotheses (6) of the [grid step argument](choosing-a-grid-step-for-the-remaining-projection.md#removing-the-additional-mass-assumption) hold.

Fix $r>0$ and put $A=a^r$, $D=1-A$. Write $\mathbb P_q$ for independent retention with probability $q$, and $\mathbb E_k$ for uniform sampling of $k$ positions. For $q/H\to s>0$ and $k/M\to\lambda>0$ we have

~~~math
 \boxed{\begin{aligned}
       -M^{-1}\ln\mathbb E_q C(J)^r
            &\longrightarrow \min(sD,r),
       \\ -M^{-1}\ln\mathbb E_k C(J)^r
            &\longrightarrow G_r(\lambda)
               =\min_{0\le v\le1}\{rv-\lambda\ln(A+Dv)\}.
 \end{aligned}}                                                       \tag{1}
~~~

For $r\ge1$ these limits were already [known without the additional hypotheses](higher-collision-moments-on-one-random-mask.md#real-moments-and-a-local-consequence). Extending through $0<r<1$ determines the exponential rate of the entire lower tail of $-\ln C(J)$ up to the typical value.

## An inequality under biased sampling

Let $\mathbb W$ be **any** mask law such that for each site $i$ and every $J$ omitting it,

~~~math
          \mathbb W(J\cup\{i\})\le bH\,\mathbb W(J)                   \tag{2}
~~~

for a fixed $b>0$. In particular $\mathbb E_{\mathbb W}|J|\le bnH$. The desired law, proportional to $C(J)^r$ relative to $\mathbb P_q$, has this property since $C$ decreases under insertion.

We claim that for any fixed $\tau>0$ we can use random weights $0\le F_i\le1$ with

~~~math
 \boxed{\displaystyle
    \mathbb E_{\mathbb W}[-\ln C(J)]
       \ge\mathbb E\left[L\sum_{i\in J}(1-F_i)+H\sum_i F_i\right]
                    -\tau M.}                                      \tag{3}
~~~

These weights can be taken from a list depending only on an auxiliary seed independent of $J$, of expected length $\exp(o(M))$. Which member is used may depend arbitrarily on $J$ and additional randomness. The expectation on the right includes all such choices. This construction is for sufficiently large inputs, passing if necessary from any given subsequence to a further one. This suffices for the limits in (1).

Write $h,g$ for the grid and spread log masses, taking the absent group to have mass zero. We allow $h+g\ge(1-\epsilon)H$ for arbitrarily small fixed $\epsilon>0$. Under the grid step hypotheses use the further subsequence with this property supplied by the [two alternatives](choosing-a-grid-step-for-the-remaining-projection.md#removing-the-additional-mass-assumption). Each nonempty group used has mass comparable to $H$. We first derive the inequality for weights without the list restriction.

### Entropy on the observed mask

Use the character experiment and [three contributions](adding-grid-and-spread-contributions-at-the-ordinary-mask-threshold.md#three-parts-of-the-relative-entropy) conditional on each mask. Replace only the ordinary character factors on $J$ by $a+(1-a)c_i$. They remain nonnegative with nonnegative Fourier coefficients. Omit the cells if there is no grid. When there is no spread group omit the difference labels and all probes. In that case the grid step requires only $\beta\to0$, since the power bound on $\beta$ is used only to control probes, and the [cell comparison](ordinary-random-masks-on-an-angular-grid-of-unbounded-size.md#an-observation-within-one-cell) holds in this generality. With only a spread group use the [single-site probes](the-ordinary-random-mask-threshold-from-a-spread-projection.md#an-entropy-inequality-for-arbitrary-probe-rates).

Write $m_i$ for the posterior cosine mean and $m_i^-$ for its value with the ordinary factor at $i$ deleted at the same observations. Put

~~~math
      B=\{i:m_i\ge2\eta\},\qquad B_J^-=\{i\in J:m_i^-\ge2\eta\},
~~~

for fixed small $0<\eta<1/4$. Let $U$ be the observed active grid region, empty if there is no grid. For the spread projection put

~~~math
     a_0=1-e^{-2g},\qquad S_{ij}=\frac{b_{|i-j|}^2}{2a_0}(1+\mathbf1_{i=j}),
~~~

where $b_j$ are its projection coefficients. This matrix has row sums at most one and each row has square sum $o(H)$ by the fourth moment hypothesis. In the absence of this projection omit $S$ and its optimization terms.

For fixed $R\ge2$ take $0\le x_i\le R$ vanishing unless $m_i>\eta$. The three bounds give

~~~math
 \begin{aligned}
     \mathbb E_{\mathbb W}[-\ln C(J)]\ge {}&
       L\,\mathbb E|J\setminus B_J^-|+ h\mathbb E|U|
       \\ &+g\,\mathbb E(2\sum_i x_i-\langle x,Sx\rangle)
                   -\mathrm{err}.
 \end{aligned}                                                       \tag{4}
~~~

The error divided by $M$ can be made arbitrarily small at fixed $b,R$ by the auxiliary parameter choices. We check uniformity under the new law.

* The [normalizer and covariance bounds (5)](adding-grid-and-spread-contributions-at-the-ordinary-mask-threshold.md#observed-counts-and-the-remaining-digit-experiment) hold separately for each fixed $J$ in expectation over the observations. The ordinary digit at $i\in J$ is nonzero under the zero sum conditioning with probability $v=(1-a)m_i^-/(a+(1-a)m_i^-)$. Its relative entropy on this indicator is $L+v\ln(a/(1-a))-\mathcal H(v)$ where $\mathcal H$ is binary entropy. On $J\setminus B_J^-$ we have $v\le 2\eta$. The total loss in this part is at most $\mathcal H(2\eta)bnH$.
* We use the [interleaved grid cost](covering-the-occupied-sites-by-observed-grid-cells.md#the-grid-cost-in-an-interleaved-entropy-calculation) before any replacement of $|U|$ by sampled counts.
* For height $R$ apply the [box construction (3)](adding-grid-and-spread-contributions-at-the-ordinary-mask-threshold.md#the-auxiliary-labels) to $2x/R$ and multiply the weights by $R/2$, reducing the trace tolerance accordingly. This gives $0\le t_v\le R$. Use $p=\delta\eta' H/(2R)$ and $p_v=p t_v/m_v$ on positive weights, so $p_v\le\delta H/2$. For the single-site version take $\eta'=\eta$. The [quadratic charge and score estimates](adding-grid-and-spread-contributions-at-the-ordinary-mask-threshold.md#the-information-in-the-difference-probes) use only fixed upper bounds on $t_v,p_v/H,H/p$. Their errors for fixed $R$ are still arbitrarily small by choosing the trace tolerance small, then $\delta$ sufficiently small with the list and mean thresholds fixed, and taking the input large. The estimates require no independence of mask coordinates.

### Covering the positions where the ordinary cost is small

On inserting $i$, the joint law of the mask and observations is bounded by $2bH$ times the law at the corresponding mask omitting $i$, using the original probabilities in both sums. Indeed at any fixed background the observation likelihood ratio on insertion is at most $1/a\le2$. The posterior means change by the previous covariance column times $(1-a)/(a+(1-a)m_i)\le1$.

If $h>0$, the [missed cell bound (4)](covering-the-occupied-sites-by-observed-grid-cells.md#the-cells-missed-by-the-schedule) gives $\mathbb E\sum_{i\notin U}m_i=o(n)$ since its proof conditions on each mask and character. As $U$ is determined by the observations, the insertion comparison gives

~~~math
         \mathbb E|B_J^-\setminus U|
             \le2bH\mathbb E|B\setminus U|=o(M).                     \tag{5}
~~~


If $g>0$, use the [finite optimization](the-ordinary-random-mask-threshold-from-a-spread-projection.md#a-finite-optimization) with box height $R\ge\max(2,2bL)$, upper bounds $`u_i=R\min(1,(m_i/\eta-1)_+)`$, and an independent uniform iterate among the first $N$ starting with zero. Write $f=Sx$ and $`F'_i=\min(1,f_i)`$. Then

~~~math
 \begin{aligned}
  \mathbb E(2\sum_i x_i-\langle x,Sx\rangle)
        &\ge\mathbb E\left(\sum_i f_i+R\sum_{i\in B}(1-F'_i)\right)
                      -O_R(n/\sqrt N),
   \\ \mathbb E\sum_{i\in B_J^-}(1-F'_i)
        &\le2bH\mathbb E\sum_{i\in B}(1-F'_i)+o(M).
 \end{aligned} \tag{6}
~~~

For the first line test in the optimization argument with height $R$ on the sites in $B$ with $f_i<1$. The objective is bounded by $2Rn$, so the same squared step bound applies with a constant depending on $R$. For the second line use the insertion comparison. At fixed observations the sum of the errors in replacing inserted $f_i$ by the original $f_i$ over all absent $i$ is at most

~~~math
       O_{R,\eta,N}(\|S\|_F\|\Sigma\|_F)
~~~

by the [insertion recursion](the-ordinary-random-mask-threshold-from-a-spread-projection.md#stability-at-the-inserted-position), where $\Sigma$ is the posterior cosine covariance. This is $o(n)$ in mean since $`\|S\|_F^2=o(nH)`$ and $`\mathbb E\|\Sigma\|_F^2=O(n/H)`$. Clipping to $F'$ only decreases the errors. Multiplication by $2bH$ gives the second line.

Use the provisional weight

~~~math
              F_i=(h/H)\mathbf1_{i\in U}+(g/H)F'_i ,
~~~

with $F'=0$ if there is no spread part. Equations (4)–(6) pay $H\sum_i F_i$ and the sampled cost in (3). Indeed on $B_J^-$ the uncovered fraction from the grid costs $o(M)$ by (5), and the one from the spread group is paid by the term $`gR\sum_{i\in B}(1-F'_i)`$ in (6). The mass shortfall costs at most $\epsilon LbnH$. Elsewhere on $J$ the ordinary cost suffices. Take $\epsilon,\eta$ and the trace tolerance small, $N$ large and $\delta$ sufficiently small, then let the input grow. This proves (3) with room to spare for approximation.

## A short description independent of the mask

For the grid generate the observed counts by [thinning Poisson proposals](covering-the-occupied-sites-by-observed-grid-cells.md#counting-the-sampled-sites). The proposals have means $\delta H\Delta$ in the complete cells and are independent of the mask and character. Include them in the seed, keeping them outside the posterior observations used above. The set $U$ is recovered by replaying the updates of the selected cells, at most $l_0=o(M)$ in number. They are all among the proposed cells. The list of possible replays thus has expected size at most

~~~math
               \sum_{j\le l_0}(\delta nH)^j/j!=\exp(o(M)).
~~~

For the spread part include in the seed $K$ fresh independent uniform indices $j_1,\ldots,j_K$ with replacement, where

~~~math
           1+n\max_i\sum_j S_{ij}^2=o(K),\qquad K=o(M).
~~~

This is possible by the row square bound. Conditional on the original experiment and $x$, given the indices choose independent bits $e_l$ of means $x_{j_l}/R$. Replace $`F'_i`$ by

~~~math
            \min\left(1,\frac{Rn}K\sum_{l=1}^K S_{i j_l}e_l\right).
~~~

Before clipping, the quantity inside has conditional mean $f_i$ and variance at most $R^2 n\sum_j S_{ij}^2/K=o(1)$ on averaging over both indices and bits. Clipping is 1-Lipschitz. Thus the conditional mean absolute error at each position is $o(1)$ uniformly, **even given its membership in the mask**. The total change in (3) is $o(M)$ as $\mathbb E_{\mathbb W}|J|=O(M)$. There are only $2^K$ bit strings for a given seed. Taking the product of the two lists proves (3) with the stated size bound.


## From the generating function to its coefficients

Use $\mathbb W(J)=\mathbb P_q(J)C(J)^r/Z$, where $Z=\mathbb E_q C(J)^r$. For a vector $F$ write

~~~math
                T_F(J)=L\sum_{i\in J}(1-F_i)+H\sum_i F_i .
~~~

With $K(\cdot\Vert\cdot)$ denoting relative entropy, (3) gives

~~~math
 \begin{aligned}
    \ln Z
      &=-r\mathbb E_{\mathbb W}[-\ln C(J)]-K(\mathbb W\Vert\mathbb P_q)
      \\ &\le r\tau M+
          \ln\mathbb E_{\mathbb P_q,\,\mathrm{seed}}
                    \exp\left(\max_{F\ \mathrm{on\ list}} -r T_F(J)\right).
 \end{aligned}
~~~

Indeed adjoining the independent seed with its original distribution leaves the relative entropy unchanged. Apply the entropy inequality to the maximum, which is a function of just the mask and seed. We can include the zero vector on the list.

For any fixed list member, conditional on the seed, independence and the chord bound for $e^{-rLx}$ on $[0,1]$ give

~~~math
 \begin{aligned}
      \ln\mathbb E_q e^{-r T_F(J)}
          &\le -rH\sum_i F_i-qD\sum_i(1-F_i)
          \\ &\le -n\min(rH,qD).
 \end{aligned}
~~~

Bound the exponential of the maximum by the sum and use the expected list size. Letting $\tau\downarrow0$ proves the required upper bound on $Z$. The reverse bound follows from $C(J)\ge\max(a^{|J|},e^{-M})$, by requiring two identical words or by Cauchy–Schwarz on the full support.

Keeping size $k$ alone in $Z$ and applying Stirling's formula to its binomial probability gives

~~~math
    \liminf -M^{-1}\ln\mathbb E_k C(J)^r
       \ge \sup_{s>0}\{\min(sD,r)-s+\lambda+\lambda\ln(s/\lambda)\}
       =G_r(\lambda).
~~~

Indeed the maximizer is $\lambda/A$ up to $\lambda=rA/D$, then $r/D$ up to $\lambda=r/D$, and $\lambda$ thereafter. The matching estimate uses one interval of $\lfloor vn\rfloor$ positions. It has at most $\exp(vM+o(M))$ sums. Requiring a collision there and identical bits on the other selected positions gives the [interval lower bound](higher-collision-moments-on-one-random-mask.md#bernoulli-masks-and-coefficient-bounds) $\mathbb E_k C(J)^r\ge\exp(-rvM+o(M))(A+Dv)^k$ for every fixed $0\le v\le1$. This proves (1).


## The entire lower tail

Write $S_J=-M^{-1}\ln C(J)$, $y_0=\min(\lambda L,1)$ and $I(y)=\sup_{r>0}(G_r(\lambda)-ry)$. For every $0<y<y_0$ we have

~~~math
            \boxed{\displaystyle
             -M^{-1}\ln\mathbb P_k(S_J\le y)\longrightarrow I(y).}    \tag{7}
~~~

In fact the unique minimizing $v$ in (1) is $v_r=\min(1,\max(0,\lambda/r-A/D))$. Differentiation gives

~~~math
        \partial_r G_r(\lambda)
              =y_r=v_r+\lambda L\frac{A(1-v_r)}{A+Dv_r}.
~~~

This derivative is continuous and nonincreasing by concavity, with limits $y_0$ at zero and zero at infinity. The first limit also follows from $G_r/r\to y_0$ by uniform expansion over $v$. Under weighting by $C(J)^r$, the variable $S_J$ concentrates at $y_r$ with exponentially small probability of each fixed deviation. Indeed the two exponential moments are ratios of (1) at $r$ and $r\pm u$ for sufficiently small $0<u<r$. Markov's inequality on the original law gives the lower bound on the rate in (7). For the upper bound choose $0<y'<y$ and $r$ with $y_r=y'$. Undo the weighting on a shrinking neighborhood of $y'$ by taking fixed tolerances first. This gives rate at most $G_r-ry'=I(y')$. Let $y'\uparrow y$, using continuity of the finite convex function $I$ on the open interval.

In particular $S_J\to y_0$ in probability, since $I(y)>0$ below $y_0$ and $S_J\le\min(kL/M,1)$. The same one-site argument as for fair bits makes the approximation uniform along a random ordering, since each insertion costs between zero and $L$. These results determine rates relative to $M$ under the stated hypotheses. Excluding $M=o(n)$ remains open.
