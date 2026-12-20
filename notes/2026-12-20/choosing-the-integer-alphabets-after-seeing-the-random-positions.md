# Choosing the integer alphabets after seeing the random positions

Take a uniform random ordering of positions and let $J_k$ be its first $k$ entries. At **each** selected position $i$ one can choose any $b$ distinct digits from $`\{0,\ldots,B\}`$, with $2\le b\le B+1$ fixed. Choices can differ at every site and depend on the entire ordering. They are fixed before drawing independent uniform digits from the chosen sets. We bound the number of sums and their collision entropy simultaneously over all these choices.

## The threshold

Let $p$ be an $n$-bit prime and $x$ have order at least $n$ modulo $p$. Use powers of $x$ on an arbitrary prescribed set $I\subseteq[0,n)$ of $m\ge1$ positions. Define

~~~math
 \gamma=\min\left(\{1/100\}\cup
   \{\ln M(P):P\ \text{monic irreducible in }\mathbb Z[X],
          \ P(0)=\pm1,\ P\ \text{noncyclotomic},
          \ \deg P\le n/20,\ P(x)=0\bmod p\}\right).
~~~

For $0<\sigma\le\gamma$ with $\sigma\to0$ put $M=m\sigma$. Let $C(J)$ be the **maximum**, over all allowed choices on $J$, of the probability that two independent digit words have equal sums of the digits times the powers modulo $p$. Put $L=\ln b$.

**Theorem.** In probability, simultaneously for $0\le k\le m$,

~~~math
               -\ln C(J_k)\ge \min(kL,M)-o(M).                       \tag{1}
~~~

The same lower bound holds for Shannon entropy and log support of **every** allowed choice. When $M\to\infty$ the probability of a deficit $\epsilon M$ at any size is exponentially small in $M$ for each fixed $\epsilon>0$.

In the following two settings replace $I$ by $[0,n)$ and take $M$ as specified. All three statistics are then $\min(kL,M)+o(M)$ uniformly in probability.

* At a nontorsion algebraic unit $\alpha$ of degree $d$, take $H=\ln M(\alpha)\to0$ and $d\ln(3n)=o(nH)$, use equality of readings in $\mathbb Z[\alpha]$ and put $M=nH$.
* At the [selected prime inputs under failure of uniform binary growth](../2026-12-19/all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion), use the multiplier $y$ there and take $M$ to be the natural logarithm of the number of ordinary binary sums on all $n$ positions.

For example, take $b=2^h$ for any fixed $h\ge2$. At every selected site take $h$ fair bits with integer coefficients of bounded absolute value whose $2^h$ subset sums are distinct at that site. Translate the digits to start at zero. All layers are retained or erased **together**. In the last two settings the log count on a single mask rises at rate $h\ln 2$ per retained site until it reaches $M$, to within $o(M)$. For the coefficients $2^j$ with $0\le j<h$, this concerns the set

~~~math
                  S+2\cdot S+\cdots+2^{h-1}\cdot S ,
~~~

where $S$ is the ordinary binary subset sumset on that same mask and the dot denotes dilation. More generally, for every fixed positive integer $l$, the log size of $l$ copies of $S$ added together is $\min(k\ln(l+1),M)+o(M)$, by using digits $0,\ldots,l$.

## Collision moments

Write $\mathbb E_q$ for independent retention with probability $q$ and $\mathbb E_k$ for a uniform $k$-subset. For fixed $r>0$ set $A=b^{-r}$ and $D=1-A$. In the arbitrary prime setting,

~~~math
 \boxed{\displaystyle
       \ln\mathbb E_q C(J)^r=m\ln(1-qD)+o(mq)
                           \qquad (0\lt q\le r\sigma/D).}                \tag{2}
~~~

When $M\to\infty$ and $k/M\to\lambda>0$,

~~~math
       \liminf\frac{-\ln\mathbb E_k C(J)^r}{M}\ \ge G_r(\lambda)=\min_{0\le v\le1}\{rv-\lambda\ln(A+Dv)\}.       \tag{3}
~~~

In both settings with matching upper bounds, (3) is a limit with equality. At $q/H\to s>0$ in those settings,

~~~math
            -M^{-1}\ln\mathbb E_q C(J)^r\longrightarrow\min(sD,r).     \tag{4}
~~~

We prove (4) first. The main issue is that the maximizing alphabets can change at **all** positions when a single site is inserted. A union bound over alphabet lists has exponential cost at the relevant sizes. We replace the maximizing choice by a probability on choices that keeps insertion ratios bounded.

## A probability on the digit sets

Work first at the unit with $d\ln(3n)=o(nH)$. Write $\mathcal A$ for the finite set of allowable alphabets and $C_a(J)$ for a fixed assignment $a\in\mathcal A^J$. At a Haar character $\chi$ write $\theta_i$ for the phase at $\alpha^i$. The factor for the digit set $E$ is

~~~math
        w_E(\theta)=\left|b^{-1}\sum_{u\in E} e^{\mathrm i u\theta}\right|^2
             =b^{-1}+\sum_{l=1}^B c_{E,l}\cos(l\theta)
          \qquad(c_{E,l}\ge0,\ \sum_l c_{E,l}=1-b^{-1}).
~~~

The integral of the product is $C_a(J)$. Inserting any digit set multiplies this integral by a number in $[1/b,1]$, by Fourier positivity and $0\le w_E\le1$. The same bounds apply to $C$ by maximizing. Also $C(J\cup J')\ge C(J)C(J')$ on disjoint sets, by joining assignments.

Take the mask law $\mathbb W(J)=\mathbb P_q(J) C(J)^r/Z$ with $Z=\mathbb E_q C(J)^r$. Given $J$, draw the assignment with probabilities proportional to $C_a(J)^T$, for a large **fixed** $T>0$. Call this joint law $\mathbb V$. The elementary entropy bound on the finite conditional distribution gives

~~~math
         \mathbb E_{\mathbb V}[-\ln C_a(J)]
             \le\mathbb E_{\mathbb W}[-\ln C(J)]
                         +T^{-1}(\ln|\mathcal A|)\mathbb E_{\mathbb W}|J| .
                                                                         \tag{5}
~~~

Indeed the log normalizer is at least $T\ln C(J)$ and equals the conditional mean log weight plus entropy. The joint law satisfies

~~~math
     \mathbb V(J\cup\{i\}, a\cup\{i:E\})
          \le \frac{q}{1-q}\frac{b^T}{|\mathcal A|}\mathbb V(J,a).    \tag{6}
~~~

The conditional normalizer for the larger mask is at least $|\mathcal A|b^{-T}$ times that for the smaller mask. The numerator cannot increase. Thus at $q/H\to s$ the right side of (6), summed over the new digit set, is at most a fixed constant times $H\mathbb V(J,a)$. The large constant is harmless because $T$ is fixed during the width limit. Also $\mathbb E_{\mathbb W}|J|\le nq$ by the insertion bound for $C$.

## The entropy estimate with several harmonics

Here are the details extending the [short description inequality (3)](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#what-needs-to-be-proved). Under any joint law satisfying the insertion bound in (6) with the total factor at most $cH$ for a fixed $c$, for any fixed $\epsilon>0$ we can take random $F_i\in[0,1]$ satisfying

~~~math
    \mathbb E[-\ln C_a(J)]
       \ge\mathbb E\left[L\sum_{i\in J}(1-F_i)+H\sum_i F_i\right]
                                               -\epsilon M.           \tag{7}
~~~

As in the binary estimate, $F$ is chosen from a list of expected size $\exp(o(M))$ depending only on a seed independent of $(J,a)$. It suffices to produce the list on a further subsequence of each subsequence. We use the same parts of the contracting spectrum, independent of the assignment, and verify the changes to the observations, ordinary digits, grid estimate and projection estimate.

Take the [finite grid parts and remaining projection](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#selecting-all-the-parts), with respective masses $h_P$ and $g$, losing at most an arbitrarily small fixed fraction of $H$. For every site label, grid shape and probe shape in the [combined experiment](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#combining-the-information-on-a-single-return), take **all** multiples $l$ of the label with $1\le l\le B$, keeping distinct copies if needed. In particular include the single-site cosines $\cos(l\theta_i)$. For a grid shape use a separate squared cell mean for each multiple. All rates, proposals and scores apart from these repetitions use the same prescriptions. The ordinary factors on the actual mask are now $w_{a_i}(\theta_i)$.

### Observations and ordinary digits

Use the [Poisson observations](../2026-12-19/a-moving-projection-for-distant-differences.md#labels-and-observations) with site and probe parameter $\delta$ and grid parameter $\xi$. All factors are nonnegative with nonnegative Fourier coefficients, including after removing the ordinary factor at any one site. Conditional on the observations let $m_{i,l}$ be the mean of $\cos(l\theta_i)$, $m_{i,l}^-$ its mean with that site's ordinary factor omitted at the same observations, and $\Sigma$ the covariance matrix of all site and probe cosines. The means are nonnegative. With $D_0$ minus the log posterior normalizer in the independent digit convention,

~~~math
       \mathbb E D_0\le \mathbb E[-\ln C_a(J)]+O((\delta+\xi)M),
       \qquad \mathbb E\|\Sigma\|_F^2=O_\delta(n/H).
~~~

Indeed the reference Poisson count comparison costs at most the total added intensity up to a fixed factor. The [posterior martingale estimate](../2026-12-19/a-sparse-return-test-for-the-ordinary-mask-threshold.md#covariance-after-the-extra-observations) uses only bounded cosines with nonnegative posterior means and $O(n)$ labels. Constants may depend on the fixed finite lists.

On inserting set $E$ at $i$ without changing any other digit set, the conditional observation likelihood ratio is the posterior expectation of $w_E$ divided by its pre-observation expectation, at most $b$. The denominator is at least $1/b$ by Fourier positivity. At fixed observations the change of a label mean $m_v$ is

~~~math
        \frac{\sum_l c_{E,l}\Sigma_{v,(i,l)}}
             {1/b+\sum_l c_{E,l}m_{i,l}},
~~~

computed on the absent background. Its absolute value is thus bounded by $b\sum_l|\Sigma_{v,(i,l)}|$.

Set $`A^-=\{i\in J:\max_l m_{i,l}^-\ge 2\eta\}`$ for small fixed $\eta>0$. Given a return of the independent digit experiment, the conditional probability of a nonzero ordinary difference at $i\in J$ equals

~~~math
                \frac{\sum_l c_{a_i,l}m_{i,l}^-}
                     {1/b+\sum_l c_{a_i,l}m_{i,l}^-}.
~~~

This is at most $2b\eta$ outside $A^-$. Under the independent reference the probability of a zero difference is $1/b$. The relative entropy of the nonzero indicator alone is at least $L-o_{\eta\downarrow0}(1)$ outside $A^-$, by continuity. Superadditivity of relative entropy against a product reference and the [initial exposure in the chain rule](../2026-12-19/adding-grid-and-spread-contributions-at-the-ordinary-mask-threshold.md#three-parts-of-the-relative-entropy) thus charge at least $(L-o_{\eta\downarrow0}(1))(|J|-|A^-|)$. The total entropy charged in that chain rule is $D_0$.

### Grid parts

On each grid use **one common covariance** for all multiples. In the [cell selection and estimate (6)](../2026-12-19/charging-several-grids-on-the-same-random-subset.md#observations-and-selection), replace a shape $Q$ by $lQ$. Its transformed direction and translation are multiplied by $l$. The density comparison still holds because the Taylor and rounding bounds change by at most the fixed factor $B$. Use the corresponding scaled direction in the update and the selection rule. The determinant gain at each selection is unchanged as a lower bound. There are still $O(M/\ln\Delta)$ selected labels and $O(n/\Delta)$ candidates, for the cell length $\Delta\to\infty$ there.

For each $l$ separately apply the [box argument for high means](../2026-12-19/charging-several-grids-on-the-same-random-subset.md#high-means-are-covered) to the phases $l\theta_i$. In the vector average divide each coefficient by $l$ in addition to the original shape normalization. The bound on the transformed averaged vector remains valid since $l\ge1$. The same active region $U_P$ therefore misses an arbitrarily small fraction of all $n$ sites with $\max_l m_{i,l}\ge2\eta$ in mean, by taking the individual tolerances small enough. The likelihood bound and (6) turn this into an arbitrarily small multiple of $M$ for $\mathbb E|A^-\setminus U_P|$.

In the [common order of the information terms](../2026-12-19/charging-several-grids-on-the-same-random-subset.md#a-single-order-for-all-the-information-terms), the other grids and probes contribute transformed vectors still of norm $O_B(H^6)$ in the comparison metric. Thus the selected grid positions pay at least $\sum_P h_P\mathbb E|U_P|$ up to an arbitrarily small multiple of $M$. The independent proposals for the enlarged finite lists give expected description count $\exp(o(M))$ as before.

### Remaining projection

Use the [moving matrices (5)](../2026-12-19/a-moving-projection-for-distant-differences.md#the-moving-matrices) on the enlarged probe list, with each probe column and its shift multiplied by its own integer $l$. The matrix of columns still has bounded absolute row and column sums. The shifted projections have squared norms $O_B(H)$ and bounded frame operator. The determinant formula (6) there and weighted column estimate (7) therefore hold with the same leading terms. The latter estimate also applies to the finite multiples in future grid positions, by linearity.

For the [leverage estimate (8)](../2026-12-19/a-moving-projection-for-distant-differences.md#almost-full-leverage-on-the-high-means) apply the high-mean boxes separately at each $l$. Divide the available differences by $l$ in the average, recovering the original direction to the same accuracy. Their weights equal one on each such box. The inverse quadratic form cost after division can only decrease. The same moving weight $f_i$ consequently has $\sum_{i:\max_l m_{i,l}\ge2\eta}(1-f_i)$ at most an arbitrarily small multiple of $n$. When there are no grids the single-site probe $l e_i$ suffices in this argument, with the average consisting of just that column divided by $l$.

The [fourth moment estimate (10)](../2026-12-19/a-moving-projection-for-distant-differences.md#fourth-sums-for-products-of-moving-matrices) uses bounded lists of translations of shapes with bounded coefficients. In particular the fourth sum for the Gram matrix there is unchanged in order since each entry acquires at most a factor $B^2$ and at most $B^2$ copies. The nested triangular truncations, independent sampling and fixed polynomial approximation then apply with the same little-oh estimates. The [future position comparison](../2026-12-19/a-moving-projection-for-distant-differences.md#future-grid-positions) uses the column estimate and nonnegativity of the remaining Fourier factors. Hence the [probe contribution (17)](../2026-12-19/a-moving-projection-for-distant-differences.md#the-probe-contribution) charges at least $g\mathbb E\sum_i f_i$ up to arbitrarily small relative error on scale $M$.

Finally, for the [sampled approximation](../2026-12-19/a-moving-projection-for-distant-differences.md#describing-the-site-weights) $\widehat f$, the change of probe weight on insertion at $i$ is bounded by a fixed multiple of $\sum_l|\Sigma_{v,(i,l)}|$ by the insertion formula above and Lipschitz clipping. The insertion estimate (18) there still holds, summing the absolute errors over the fixed list of possible new digit sets. Indeed the squared Frobenius norm of the matrix of these covariance sums is at most $`B\|\Sigma\|_F^2`$. The comparison (19) there now uses (6) and an observation likelihood ratio at most $b$. It gives $\mathbb E\sum_{i\in A^-}(1-\widehat f_i)$ arbitrarily small on scale $M$, with $\mathbb E\sum_i\widehat f_i\le\mathbb E\sum_i f_i$ up to an arbitrarily small multiple of $n$. The independent seed for this approximation has the same expected list size bound.

Use $F_i=(\sum_P h_P\mathbf1_{i\in U_P}+g\widehat f_i)/H$, omitting absent groups. The costs add because the chain rule charges disjoint exposures. The missing mass costs at most its relative fraction times $L\mathbb E|J|=O_c(M)$. Choose this fraction first, then the mean cutoff and individual tolerances, the fixed shape lists, projection floor and approximation accuracy. With these fixed use the small probe rate parameter, large clipping bound and small grid rate parameter in that order, as in the [combined estimate](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#combining-the-information-on-a-single-return). This proves (7).

## Averaging the maximum

For a list member $F$ write $T_F(J)=L\sum_{i\in J}(1-F_i)+H\sum_i F_i$. By (5) and (7), relative entropy of the mask law $\mathbb W$ against $\mathbb P_q$ gives

~~~math
 \begin{aligned}
       \ln Z
          &\le r\epsilon M+O(rnq/T)
                +\ln\mathbb E_{\mathbb P_q,\,\mathrm{seed}}
                          \max_{F\ \mathrm{on\ list}} e^{-rT_F(J)} .
 \end{aligned}
~~~

Indeed $\ln Z=r\mathbb E_{\mathbb W}\ln C(J)-\mathop{\mathrm{KL}}(\mathbb W\Vert\mathbb P_q)$ and adjoining the independent seed preserves the relative entropy. Taking the maximum eliminates any dependence on the assignment and observations. For any fixed member of the list, the chord bound for $e^{-rLu}$ on $[0,1]$ gives

~~~math
       \ln\mathbb E_q e^{-rT_F(J)}
            \le-rH\sum_i F_i-qD\sum_i(1-F_i)
            \le-n\min(rH,qD).
~~~

Sum over the list. First take the input limit, then send $\epsilon$ to zero and $T$ to infinity. This proves the upper bound on the moment in (4). The reverse bound uses $C(J)\ge b^{-|J|}$ and $C(J)\ge e^{-M-o(M)}$. The latter follows from the embedding box estimate. On an interval of length $u\le n$ the sums for any fixed assignment have at most $\exp(uH+O_B(d\ln(3n)))$ possible readings. Translate the interval to start at zero and bound the modulus at each conjugate $z$ by $Bn\max(1,|z|^u)$. Boxes of side $1/3$ separate readings by the nonzero integer norm.

At the selected prime inputs the lifting unit in the [binary law](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement) has $nH\sim M$ and $d\ln(3n)=o(M)$. A nonzero difference has log absolute norm at most $nH+d\ln(2Bn)<\ln p$ eventually, so the collisions agree exactly for all assignments. Thus (4) holds there as well.

## Passing to every prescribed set at a prime

The [translation and union argument](../2026-12-19/the-critical-fractional-moment-bound-inside-every-set-of-powers.md#from-one-long-interval-to-arbitrary-positions) applies to the maximum. Here are the details to keep the dependence on the sample size explicit. Write

~~~math
       W(J)=b^{r|J|}C(J)^r,\qquad E_I(u)=\ln\mathbb E_u W(J).
~~~

On adding a site, $W$ is multiplied by a factor in $[1,b^r]$. On disjoint sets it is supermultiplicative. Thus $E_I$ is nonnegative, superadditive over disjoint available sets and increasing, with cost $O_r(u)$ for adding one available site, allowing dependence on $b$. The exact change of probabilities is

~~~math
      \ln\mathbb E_q C(J)^r=m\ln(1-qD)+E_I(qA/(1-qD)).
~~~

At a unit with $H\to0$ put $`q_*=rH/D`$ and $`v=q_*A/(1-q_*D)`$. By (4), $E_{[0,N)}(v)=o(NH)$ at arbitrarily long widths with $d\ln(3N)=o(NH)$. For any given $I$ take $N$ so large that $\mathop{\mathrm{diam}} I+m=o(N)$. Place $\lfloor\delta N/m\rfloor$ independent uniform translates of $I$ in the interval for fixed small $\delta>0$. Each pair has expected overlap at most $m^2/(N-\mathop{\mathrm{diam}} I)$. Delete repeated positions in later translates. For some placement the total loss is $O(\delta^2 N)$ sites. Translation preserves the maximum, so

~~~math
      E_{[0,N)}(v)\ge \lfloor\delta N/m\rfloor E_I(v)-O_r(v\delta^2 N).
~~~

Divide by $\delta NH$ and send $\delta$ to zero, obtaining $E_I(v)=o(mH)$.

For $0<u\le v$ take $l=\lfloor v/u\rfloor$ independent masks of density $u$. Their union has independent retention at density at most $v$. Its $W$ is at least the product of the individual $W$ values times $\exp(-rL)$ per pairwise overlap site counted with multiplicity, by deleting repetitions. Under the product law tilted separately by $W$, each inclusion probability is at most $b^r u/(1-u)$. Thus Jensen gives

~~~math
           E_I(v)\ge l E_I(u)-O_r(ml^2u^2).
~~~

Since $lu\ge v/2$, this gives $E_I(u)=o(mu)$ uniformly. We have obtained (2) at the unit throughout $q\le rH/D$.

Return to the original prime. Pass to a subsequence on which the minimum binary log support per site $\rho$ on nonempty subsets of $[0,n)$ has a limit. If $\rho\to0$, the [common lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement) has $H\to0$ and $H\ge\gamma$. On every $J$ each prime reading has at most $\exp(o(|J|))$ different readings at the unit, uniformly for all assignments. Indeed in the [projection proof](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) the radius for differences is now $B\sqrt{|J|}$. This multiplies the radius-squared term in the log count by $B^2$, so the bound per site is still $O_B(t e^{-2t})$ for the threshold $t\to\infty$ there. By Cauchy–Schwarz this multiplies collision probabilities by at most $\exp(o(|J|))$ upon reduction, also for the maximum. Under the Bernoulli law tilted by the unit's $C(J)^r$, every conditional inclusion probability given other sites is at most $q$ by monotonicity. Consequently the expectation of $\exp(o(|J|))$ under that law is at most $\exp(o(mq))$ by exposing sites in turn. This proves (2) here.

If $\rho$ stays bounded below, the [dissociated partition estimate](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#when-all-masks-already-have-large-support) gives, with $\theta_i=2\pi \xi x^i/p$ at uniform frequency $\xi$,

~~~math
            \ln\mathbb E_\xi e^{t\sum_{i\in I}\cos(l\theta_i)}
                                  \ll_\rho mt^2\quad (1\le l\le B).
~~~

Indeed $l\xi$ is uniform eventually. The normalized $b^{|J|} C(J)$ is bounded by the number of modular returns with coefficients in $[-B,B]$ on $J$. For a fixed assignment expand the product of the normalized factors $b w_{a_i}$. Each Fourier coefficient of an individual factor is at most one since there are at most $b$ pairs of digits with a prescribed difference. The return count bounds the maximum too. Its mean at density $u\to0$ is

~~~math
          \mathbb E_\xi\prod_{i\in I}
                   \left(1+2u\sum_{l=1}^B\cos(l\theta_i)\right)
                              \le \exp(O_{\rho,B}(mu^2)).
~~~

For the upper bound the factors are positive eventually. Use $1+z\le e^z$ and Hölder over $l$. This proves $E_I(u)=O_{\rho,B,r}(mu^2)$ for $r\le1$ by Jensen. For $r>1$ apply the [one-coordinate chord argument](../2026-12-19/higher-collision-moments-on-one-random-mask.md#a-finite-inequality-on-the-boolean-cube) to $b^{|J|}C(J)$ with insertion ratios in $[1,b]$. The $r$-norm at $u$ is at most the mean at $u'=((1-u+u b^r)^{1/r}-1)/(b-1)=O_r(u)$. This proves (2) in the remaining case.

## Coefficients and all initial masks

For $0<\lambda\le r/D$ take $q=s\sigma$ with $s=\min(\lambda/A,r/D)$. Keeping size $k$ alone in (2) and using Stirling gives the lower bound

~~~math
       sD-s+\lambda+\lambda\ln(s/\lambda)=G_r(\lambda)
~~~

in (3). For larger $\lambda$ use monotonicity from size $\lfloor rM/D\rfloor$ since $G_r$ stays equal to $r$. The argument at the unit or selected inputs uses (4) instead, with $q=sH$. For equality, use digits $0,\ldots,b-1$ everywhere. Require collision on the initial $\lfloor vn\rfloor$ positions and identical digits elsewhere. The embedding box bound and the [sampling comparison](../2026-12-19/higher-collision-moments-on-one-random-mask.md#bernoulli-masks-and-coefficient-bounds) give

~~~math
            \mathbb E_k C(J)^r\ge e^{-rvM-o(M)}(A+Dv)^k
~~~

for each fixed $v$. Indeed the without-replacement mean of this product of weights in $[A,1]$ differs from its independent counterpart by at most $O_r(k^2/n)=o(M)$ in logarithm, by bounding the remaining mean after each draw. Optimizing gives equality in (3).

At $\lambda=1/L$, $G_r(\lambda)/r\to1$ as $r\downarrow0$ by expanding the logarithm uniformly on $[0,1]$. Markov at a sufficiently small fixed positive $r$ gives the lower bound (1) at $k=\lfloor M/L\rfloor$ with failure exponentially small in $M$. The one-site cost in $[0,L]$ then gives it for all $k$ simultaneously. For bounded $M\le L$ one position suffices deterministically. For $L<M\le C_0$ fixed, $m\to\infty$ and the first $\lceil C_0/L\rceil$ random powers have, with probability tending to one, no nonzero relation with coefficients in $[-B,B]$. For each of the boundedly many proposed relations, reveal all but one position with nonzero coefficient. At most one remaining index can satisfy it since the powers are distinct. This gives (1) also in this range. The matching upper bounds in the two long-width settings follow from the full embedding box bound and the digit count.

## A consequence for disjoint lists of positions

Take a positive integer $l$ fixed and use $b=l+1$, $B=l$. With probability tending to one, on **every subset** $T$ of the first $\lfloor M/\ln(l+1)\rfloor$ sampled positions, the number of sums of $l$ ordinary binary words on $T$ is at least

~~~math
                     (l+1)^{|T|}e^{-o(M)} .
~~~

Indeed every log support increment costs at most $\ln(l+1)$, so deleting any positions cannot increase the deficit. Equivalently these sums can be obtained by choosing $l$ pairwise disjoint possibly empty subsets $T_1,\ldots,T_l$ of $T$ and reading $\sum_{h=1}^l h\sum_{i\in T_h}x^i$. The same argument applies with any other $l+1$ allowed digits at each site. Thus a uniform growth obstruction would still permit nearly all the information of bounded integer digits on one random collection of positions, even after further deletions. The scale $M$ in this statement may be sublinear. Establishing a positive proportion of the original width remains open.

## Varying the number of layers

There is also a joint version. Keep the same bound $B$ and fix the ordering of the digit sizes $2,\ldots,B+1$. For integers $k_b\ge0$ with $\sum_b k_b\le m$, split the first $\sum_b k_b$ entries of the random ordering into successive groups of those lengths. Use any $b$ allowed digits at each site of group $b$. In probability **simultaneously over all length vectors and all assignments**, each of the three statistics in (1) has lower bound

~~~math
                      \min\left(M,\sum_b k_b\ln b\right)-o(M).          \tag{8}
~~~

Again the bounds are sharp in the two long-width settings. For ordinary binary sumsets $S_b$ of the separate groups this gives the lower bound (8) for the log size of the sum of $b-1$ copies of $S_b$ over all $b$. In counting the choices this uses only the possible local sums $0,\ldots,b-1$ after the layers have been added.

To prove it, assign independent tags to sites, with probabilities $q_b$ for digit size $b$ and the remaining probability for absence. Let $C$ denote the maximum over digit sets at these fixed tags. For fixed $r>0$ write $A_b=b^{-r}$ and $D_b=1-A_b$. In the arbitrary prime setting,

~~~math
        \ln\mathbb E C^r
            =m\ln\left(1-\sum_b q_b D_b\right)+o(m\sigma)
                      \qquad\left(\sum_b q_b D_b\le r\sigma\right).     \tag{9}
~~~

At a unit replace $\sigma$ by $H$ and use the full list. Here are the changes needed for (9).

* In the long-width proof tilt the law of all tags by $C^r$, and then use (5) given the tags. For insertion of tag $b$, (6) uses $q_b/(1-\sum_j q_j)$ in place of $q/(1-q)$ and the number of allowed sets for that tag. The total insertion factor is $O_T(H)$. In (7) the sampled term becomes $\sum_{i\ {\rm present}}(\ln b_i)(1-F_i)$ with $b_i$ the assigned sizes. The likelihood and covariance bounds use $B+1$ in place of $b$, and the ordinary zero-difference indicator costs $\ln b_i-o_{\eta\downarrow0}(1)$ at a low site. No other step depends on the tag. The chord bound for the list then uses $-\sum_b q_b D_b$ in place of $-qD$. Identical words give the reverse bound, proving (9) at the unit.
* In passing to arbitrary sets put $W=C^r\prod_{i\ {\rm present}} b_i^r$. The changed probabilities are $u_b=q_b A_b/(1-\sum_j q_jD_j)$. Hold ratios among the $q_b$ fixed and scale their total until $\sum_b q_bD_b=rH$. This preserves the ratios of the changed probabilities. The translation argument is identical. In merging independent masks at smaller total probability keep the first tag at each repeated site. The resulting law still has the same relative tag frequencies, independent over sites. The overlap penalty is at most $r\ln(B+1)$ in logarithm per pairwise overlap, since normalized insertion ratios are at most $(B+1)^r$. These arguments also allow varying tag proportions by passage to subsequences. When all probabilities vanish the formula is immediate.
* The projection count for prime fibers is independent of the tags. In the large-support case use the same count of bounded returns, which dominates $C\prod_{i\ {\rm present}}b_i$ on the underlying untagged mask. For $r>1$ first maximize $C\prod_{i\ {\rm present}}b_i$ over **all** tags on the underlying mask. This maximum has insertion ratios in $[1,B+1]$, by keeping all other tags fixed in the insertion comparison. Its first moment is bounded by the same return count estimate. Applying the chord bound to this maximum proves (9).

For $\sum k_b\ln b\le M$ take $q_b=k_b/m$ in (9). Its constraint follows from $D_b\le r\ln b$. When $M\to\infty$, conditioning on the specified tag counts costs $O_B(\ln(2+M))$ in logarithm by Stirling, since the total selected count is $O(M)=o(m)$. These conditional tags have the law of the indicated groups of the ordering. Also $\sum_b k_b D_b=r\sum_b k_b\ln b+O_B(r^2 M)$ for $0<r\le1$. Take $r$ sufficiently small for any given tolerance. Markov's inequality gives failure exponentially small in $M$, uniformly over these vectors, whose number is polynomial in $M$. For larger totals truncate at the last position before crossing $M$, losing at most $\ln(B+1)$ in the target, then use monotonicity. For bounded $M$ use the same absence of any bounded relation among the first bounded number of sites as for (1). This proves (8).
