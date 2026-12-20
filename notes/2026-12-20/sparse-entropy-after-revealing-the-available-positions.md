# Sparse entropy after revealing the available positions

The [sparse digit theorem](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#statement) uses the uncertainty of all the occupied positions. Here we reveal a short list containing them. The entropy of the sum given the list still reaches the same lower bound to any prescribed accuracy. It matters that the expected entropy of the remaining choices can be bounded by a **constant** times the scale of that bound, independently of how sparse we make the sum.

## The entropy bound

Let $\beta$ run through nontorsion algebraic units with $H=\ln M(\beta)\to0$. Let $I$ be any finite set of integers and fix any signs $\sigma_i$ on it. All entropies are in nats.

**Theorem.** Given $\epsilon>0$, on a further subsequence of every subsequence there is $L>0$ such that for every sufficiently small fixed $\delta>0$ the following holds at all sufficiently late units, uniformly over $I$ and the signs. Put $p=\exp(-L/\delta)$. Independently at every $i\in I$ take a Poisson count $N_i$ of mean $\delta H/p$. Reveal the entire list $N$. For each available copy toss a fresh independent coin of mean $p$. Then

~~~math
  \boxed{\displaystyle
   \mathsf H\left(\sum_{i\in I}\sigma_i\beta^i
                        \sum_{j=1}^{N_i}B_{ij}\ \Big|\ N\right)
                   \ge (1-\epsilon)H|I| .}                           \tag{1}
~~~

The expected number of jumps is $\delta H|I|$. The conditional entropy of *all* coins is at most $(L+\delta)H|I|$, by the binary entropy bound. This dependence on $\delta$ permits a small fraction of the allowed jumps to be charged at their full information cost. The conclusion holds also with Bernoulli counts of the same mean, by coupling them with the Poisson counts at expected discrepancy $O_{\delta,L}(H^2)$ per site, conditioning on both counts and dropping unmatched coins at cost at most $\ln2$ each.

The proof first makes an auxiliary sum using integer combinations of a bounded number of powers. The new issue there is that a rare coin can have a **known** availability flag. We then pass to the individual powers by comparing the entropy gain from each auxiliary step with the gain from adding one available coin.

## Independent steps with known flags

We give the details of the modification to the [auxiliary sum construction (4)](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#an-auxiliary-sum-with-few-independent-steps). Work on a further subsequence of any subsequence, fixing a small error $\eta>0$. At each unit take the width $w$ sufficiently large *after* fixing the unit. The following constants can all be taken independent of the sparsity parameter $B$ below.

There are constants $K,C,D>0$ depending on the accuracy and the extracted families. For each sufficiently large fixed $B$ and each fixed $0<p\le e^{-CB}$ there is an auxiliary sum $Y=\sum_j Y_j$ on the interval $[0,w)$, with independent steps given some flags $G$, such that

~~~math
 \begin{aligned}
       \mathsf H(Y\mid G)&\ge(1-\eta)wH,
       \\ \mathbb E_G\sum_j\Pr(Y_j\ne0\mid G)&\le 2wH/B .
 \end{aligned}                                                       \tag{2}
~~~

Every possible value of a step is a sum of at most $K$ signed powers, repetitions allowed. Steps of one kind are either disabled or take one fixed label with probability $p$ and zero otherwise. The others are rounding choices with at most $\lceil e^{DB}\rceil+2$ outcomes. We may increase $C$ to have $C>D+1$.

Use the [pressure construction (2)–(8)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#selecting-the-two-sets-of-roots) with its internal error $\epsilon_0$ small in terms of $\eta$. Its polynomial selection is available by the proved pressure at $2H$ as in the auxiliary sum construction. Fix the labels and the filters before choosing $B$. Their sums of absolute polynomial coefficients for the labels are bounded by $K$. Shorten the working width by the maximum label degree so the powers fit. This costs a bounded width at the given unit. Take all outer signs positive. In the schedule take the grid rounding length $\Delta=e^{DB}$ and the original coin mean $u=H/B$. Omit the corresponding steps when a family is empty.

At each coin step take an independent flag $G_i$ of mean $u/p$ (eventually at most one), and let $X_i$ be zero unless the flag is on, in which case it is a Bernoulli coin of mean $p$. Conditional on the flags the step choices are independent. Unconditionally the $X_i$ are independent Bernoulli variables of mean $u$. There are at most $w$ such steps. The number $l$ of rounding steps satisfies

~~~math
       \limsup_{w\to\infty}\frac{l}{wH}
                      \le\frac{2}{\ln(1+\epsilon_0\Delta^2)}
~~~

by (8) of the pressure construction, which gives the second line of (2) for $D$ large. The schedule is deterministic and includes every coin update irrespective of the flags.

Compute the information of the output $Y$ given $G$ in the same forward order as [the two information sums (10)–(14)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#one-observation-and-two-information-sums). At a rounding step the prior rounding law is unchanged and the covariance comparison at a coin is pointwise for both outcomes. Hence the grid information is still at least

~~~math
         (1-2\epsilon_0)U_0 h'-O_K(wH^2)-l\ln(2C_0),              \tag{3}
~~~

where $U_0/w\to1$ at fixed unit, $h'$ is the retained grid mass and $C_0$ stays bounded as $\Delta$ increases after the unit limit.

### Information of the flagged coins

Here is the coin calculation to justify conditioning on all flags in advance. Write $g$ for the remaining retained mass and $a=1-e^{-2g}$. Use the coefficients $w_k$ of (11)–(12) of the pressure construction with denominator $u$, and let $D_i$ be the contribution of future rounding choices there. With $\mathcal F_i$ the flags and the entire past and $\mathcal G_i$ this information together with $Y$, we have

~~~math
     D_i+\sum_{j\ge i}w_{j-i} X_j
                          \quad\text{known given }\mathcal G_i .
~~~

For a fixed constant $C_1$ independent of $B$ the estimates there give

~~~math
 \begin{aligned}
      uw_0&\ge a-O(\sqrt{\epsilon_0}H)-o(H),\qquad
                  \sup_k |w_k|\le C_1 B,
      \\ u\sum_k w_k^2&\le(1+\epsilon_0)^2 a/u,\qquad
                  u\sum_k |w_k|^3=o(1).
 \end{aligned}                                                       \tag{4}
~~~

Set $p_j=pG_j$ and

~~~math
 T_i=\sum_{j\ge i} w_{j-i}(X_j-p_j),\qquad
 c_i=\sum_{j\ge i}p_j\left(w_{j-i}^2/2+
                                 e^{C_1 B}|w_{j-i}|^3/6\right).
~~~

Given the flags, $\mathbb E e^{T_i-c_i}\le1$ by independence and Taylor's inequality. Test the posterior coin law against its prior using the score $\mathbb E[T_i\mid\mathcal G_i]-c_i$ times the coin. Jensen given the flags bounds the expected log normalizer above by zero, exactly as in the [two centerings calculation](../2026-12-19/entropy-of-a-sparse-walk-with-predictable-signs.md#a-finite-entropy-inequality). For $R_i=X_i-\mathbb E[X_i\mid\mathcal G_i]$ the correction is $\mathbb E R_i T_i=-\mathbb E R_i D_i$, since the centering constants are known. Thus the sum of coin information terms is at least

~~~math
            \sum_i\{u(1-p)w_0-\mathbb E[p_i c_i]\}
                                  +\sum_i\mathbb E R_i D_i .          \tag{5}
~~~

For $i\ne j$ we have $\mathbb E p_i p_j=u^2$, whereas $\mathbb E p_i^2=up$. Therefore

~~~math
       \mathbb E[p_i c_i]\le
          (1+\epsilon_0)^2 a/2+o(H)
               +O\left(up(B^2+e^{C_1 B} B^3)\right).
~~~

This diagonal term is why we choose $C>C_1+1$. Together with the change from $1-u$ to $1-p$ it costs $o_{B\to\infty}(H)$ uniformly at the allowed $p$, in addition to the error in the unit limit at fixed parameters.

The [maximum estimate for posterior sums (1)](../2026-12-19/the-cost-of-future-labels-in-a-sparse-entropy-estimate.md#a-maximum-of-posterior-sums) still applies with parameter $u$. Indeed its one-step exponential inequality uses only the posterior mean and the fact that $X_i$ is binary. The large coefficients use $\mathbb E|R_i|\le2u$, and the product estimate after Cauchy–Schwarz uses only unconditional independence of the $X_i$ with their original means $u$. These facts hold with all flags in the past. By (13) of the pressure construction the candidate vectors have $u$ times squared norm $O(B)$ and $u$ times fourth sum $o(1)$, since their numerators come from filters of bounded absolute coefficient sum and the projection has square sum $O(H)$. The last term of (5) thus costs at most

~~~math
                   l\left(O(\sqrt{B\ln(2\Delta+4)})+o(1)\right).
~~~

In units of $wH$ this is $O(1/\sqrt D)$ in the successive limits. Combining (3)–(5), using $a=2g+O(H^2)$ and $h'+g\ge(1-3\epsilon_0)H$, gives (2). Choose $\epsilon_0$ small, $D$ large, then $C$ as above and $B$ sufficiently large. All little-oh errors with parameters fixed can be made arbitrarily small by taking a sufficiently late unit and then all sufficiently large widths there.

## Comparing a finite choice with one available coin

For independent $X$ and a Bernoulli coin $B_p$ write

~~~math
                 J_p(X,v)=\mathsf H(X+B_p v)-\mathsf H(X).
~~~

This is mutual information between the coin and the sum. It decreases under independent addition to $X$. If $Y$ takes values $v$ with probabilities $q_v$ independently of $X$, and has at most $m$ possible values, then

~~~math
  \mathsf H(X+Y)-\mathsf H(X)
                \le \sum_v \frac{q_v}{p} J_p(X,v)+\ln(1+pm).         \tag{6}
~~~

Indeed let $\mu$ be the law of $X$, $\mu_v$ its translate by $v$, $\bar\mu=\sum_v q_v\mu_v$ and $\nu_v=(1-p)\mu+p\mu_v$. The left side is the average of $D(\mu_v\Vert\bar\mu)$. Replacing $\bar\mu$ by $\nu_v$ gives an average bounded by the sum in (6), since $pD(\mu_v\Vert\nu_v)\le J_p(X,v)$. The remaining average of $\ln(\nu_v/\bar\mu)$ under $q_v\mu_v$ is at most $\ln(1+pm)$ by Jensen, using $\sum_v q_v\mu_v(x)^2/\bar\mu(x)\le\sum_v\mu_v(x)$ on the support. For a step which is exactly an available Bernoulli coin use $J_p$ itself, with no additive error.

If $X$ is the sum of $K$ independent noises $X_j$ and $v=\sum_{j=1}^K v_j$, then

~~~math
                   J_p(X,v)\le\sum_{j=1}^K J_p(X_j,v_j).             \tag{7}
~~~

In fact observe all $X_j+B_p v_j$ with the same coin. Use data processing under addition and entropy subadditivity, since the noises are independent given the coin. Both bounds work conditionally given the availability counts.

## Charging the gains to the list of available positions

On $[0,n)$ take independent Poisson counts of mean $t$ for each site and **each** sign. Use a Bernoulli coin of mean $p$ for each copy. Write $X_t$ for this signed noise, $N$ for the counts and $f(t)=\mathsf H(X_t\mid N)$. Here and below the signs of all copies are specified by the counts. Write $\bar J_p(X_t,v)$ for the mean of $J_p$ at the conditional laws. Then

~~~math
      \sum_{i\lt n,\ \pm}\bar J_p(X_t,\pm\beta^i)
                       \le f(t)/t,\qquad
                  f(t)\le nH+o_n(n) .                               \tag{8}
~~~

For the first inequality, differentiate the independent Poisson series. The derivative is the sum on the left by adding one copy. It is decreasing by independent addition after conditioning on the old and extra lists. The total counts are sufficient for the conditional law of the noise. Differentiation is justified by the linear bound on entropy in the total counts and $f(0)=0$. The second inequality is the [embedding entropy bound (3)](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) at fixed unit and parameters.

Take $t=\lambda H/p$, with $\lambda>0$ small and fixed, and $w=\lfloor(1-\eta)n\rfloor$. Choose $B=b/\lambda$ with $b$ large in terms of the accuracy. Add an independent copy of the auxiliary sum in (2), shifted by $\beta^a$, $0\le a\le n-w$. Condition on all lists and flags and then average. The entropy after addition is at least $\mathsf H(Y\mid G)$ by conditioning further on the noise. Its increase over $f(t)$ is at most the sum of the increases for the individual steps, by independent addition.

Use (6) on rounding steps and the exact increment for each enabled coin. Split the noise into $K$ independent copies at time $t/K$ for (7), by Poisson splitting. Revealing the split leaves the conditional law of the total unchanged. By (8), after averaging over $a$ the expected cost per signed power of a step value, including the factor $1/p$, is at most

~~~math
           \frac{K f(t/K)}{p(n-w+1)t}\le
                       (1+o_n(1))\frac K{\eta\lambda}.
~~~

For an enabled coin the label weight after multiplying by $1/p$ is exactly one, since the jump probability is $p$. The same bound for each signed power therefore applies with the expected number of nonzero steps in (2). The zero value can be represented by no powers. With $m=\lceil e^{DB}\rceil+2$ we get

~~~math
   (1-\eta)wH
     \le f(t)+(1+o_n(1))\frac{2K^2 wH}{B\eta\lambda}
                           +l\ln(1+pm).                              \tag{9}
~~~

Choose $b$ large enough that $2K^2/(b\eta)<\eta$. For sufficiently small fixed $\lambda$ and $p\le e^{-Cb/\lambda}$ the last term is at most $\eta wH$ by $C>D+1$ and the bound on $l$. Taking the width limit proves $\liminf_n f(t)/n\ge(1-4\eta)H$ at every sufficiently late unit.

## Arbitrary positions and signs

The conditional entropy of the two-sign noise as a function of the set of sites is translation invariant, increasing and submodular. Indeed for fixed counts the increment at a new site is a mutual information decreasing under independent addition. Average over the independent lists. As in the [translation cover argument](../2026-12-19/sparse-shannon-entropy-in-every-set-of-prime-cycle-powers.md#every-set-of-powers-at-a-unit), intersect translates of $I$ with $[0,n)$. Each site is covered $|I|$ times. Summing increments in the full interval order gives

~~~math
      (n+\max I-\min I)\,\mathsf H(X_{t,I}\mid N)
                                          \ge |I| f(t)
~~~

for $I$ nonempty, where $X_{t,I}$ uses both signs on $I$. Take $n\to\infty$ at the unit. This gives the two-sign bound $(1-4\eta)H|I|$ uniformly over all sets.

Finally let $F(t)$ denote conditional entropy on $I$ with just the chosen sign $\sigma_i$ per site, keeping $p$ fixed. For three independent copies $X,Y,Z$ at rate $t$, the pair $(X+Z,Y+Z)$ determines $X-Y$, whose conditional entropy is that of the two-sign noise. Given this difference the pair retains at least the conditional entropy of $Z$, by further conditioning on $X,Y$. Throughout, all three lists are revealed. Pooling the counts of two copies is sufficient for the law of their sum. Thus

~~~math
           2F(2t)\ge \mathsf H(X_{t,I}\mid N)+F(t).
~~~

Choose $\eta$ and a finite $j$ with $4\eta+2^{-j}<\epsilon$. Use the two-sign bound at $\lambda=\delta/2,\ldots,\delta/2^j$, with the same $p=e^{-L/\delta}$ by choosing $L\ge 2^j Cb$. Iterating gives (1). The extraction of families and all constants precede the choice of $\delta$, and the unit limit is taken only at fixed $\delta$.

The theorem is used in [transferring independent probes to two coloured signings](transferring-independent-probes-to-two-coloured-signings.md). It supplies a lower bound for a conditional entropy on the small-measure sequence. It leaves open whether any such sequence of units exists.
