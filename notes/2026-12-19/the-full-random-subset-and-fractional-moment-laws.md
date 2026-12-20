# The full random subset and fractional moment laws

The restrictions on the angles, spacings and projection coefficients can be removed. We give the result both for powers in the original prime at the selected inputs and for powers of arbitrary algebraic units of small log measure. The distinction between an average and a typical subset is visible already for fair bits. The mean collision probability changes rates at $M$ and $2M$ positions. The typical collision entropy has just one transition, at $M/\ln 2$ positions.

## Statement

Use either of the following settings.

* At the [selected inputs](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform exponential growth take the selected multiplier in the original prime, the first $n$ powers starting at exponent zero and $M$ the natural log of their number of ordinary binary sums.
* Take any sequence of nontorsion algebraic units $\alpha$ with log Mahler measures $H\to0$ and degrees $d$. Take any widths $n\to\infty$ with $d\ln n=o(nH)$. Use the same powers at $\alpha$ and put $M=nH$.

In the first case the [lifting estimates](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) give such units with $H\sim M/n$, and every collision between two ordinary words agrees exactly with the collision at the unit. In both settings $M\to\infty$ and $M=o(n)$.

For a subset $J$ of the positions let $Y(J)$ count the distinct binary sums. Let $C(J)$ be the probability that two independent binary words on $J$ give the same sum, all bits independent with a common fixed bias $t\in(0,1)$. Put $a=t^2+(1-t)^2$, $L=\ln(1/a)$. Use a uniform random ordering and its first $k$ positions $J_k$.

**Theorem.** In probability,

~~~math
       \boxed{\displaystyle
         \max_{0\le k\le n}
               \left|-\ln C(J_k)-\min(kL,M)\right|=o(M).           \tag{1}
~~~

In particular for fair bits this holds for Shannon entropy of the sum and for $\ln Y(J_k)$ as well, with $L=\ln2$.

For each fixed real $r>0$ put $A=a^r$, $D=1-A$, $Z_{r,k}=\mathbb E C(J_k)^r$. Write $\mathbb E_q$ for independent retention with probability $q$. For $q/H\to s>0$ and $k/M\to\lambda>0$,

~~~math
 \boxed{\begin{aligned}
       -M^{-1}\ln\mathbb E_q C(J)^r&\longrightarrow\min(sD,r),
       \\ -M^{-1}\ln Z_{r,k}&\longrightarrow
              G_r(\lambda)=\min_{0\le v\le1}\{rv-\lambda\ln(A+Dv)\},
       \\ Z_{r,k+1}/Z_{r,k}&\longrightarrow
             A+D\min(1,\max(0,\lambda/r-A/D)).
 \end{aligned}}                                                       \tag{2}
~~~

For $0<y<\min(\lambda L,1)$ the exponential rate of
$\Pr(-\ln C(J_k)\le yM)$ on scale $M$ is $\sup_{r>0}(G_r(\lambda)-ry)$, with the convention that rate means minus the normalized logarithm. The [tight set conclusions for fractional orders](tight-sets-at-fractional-collision-orders.md#statement) apply at the selected inputs without extra hypotheses.

## What needs to be proved

The sufficient statement is the [short description inequality (3)](fractional-collision-moments-from-a-short-description-of-site-weights.md#an-inequality-under-biased-sampling). Namely take any fixed $b>0$ and any mask law $\mathbb W$ satisfying

~~~math
             \mathbb W(J\cup\{i\})\le bH\,\mathbb W(J)
                                      \qquad(i\notin J).
~~~

Given any tolerance $\omega>0$ we need, on a further subsequence of every subsequence, random $F_i\in[0,1]$ with

~~~math
      \mathbb E_{\mathbb W}[-\ln C(J)]\ge
      \mathbb E\left[L\sum_{i\in J}(1-F_i)+H\sum_i F_i\right]
                                                        -\omega M.   \tag{3}
~~~

The vector must be chosen from a list of expected size $\exp(o(M))$ depending only on a seed independent of $J$. The actual choice can depend on $J$. In particular this covers weighting a Bernoulli sample by $C(J)^r$ when $q/H\to s$.

All constructions for (3) use the unit and ordinary signed returns. The conditions on the width used in those constructions are $M\sim nH$, $H\to0$ and $d\ln n=o(M)$. In particular no assertion on the number of sums in the unit setting is required to apply them.


## Selecting all the parts

Fix a small $\epsilon>0$. Use the [finite extraction of grids and a remaining projection](the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#selecting-the-two-sets-of-roots). More explicitly, take the supremum of the limiting fractions of log mass captured on subsequences by a fixed number of grids with parameters bounded by some fixed positive power of $H$. Choose a finite family within $\epsilon$ of that supremum. The number $K$ of grids and the power $`a_*>0`$ are now fixed. The remaining set has a conjugation-invariant subset $Z$ losing at most $\epsilon H+o(H)$ with

~~~math
                          \sum_i |b_i^Z|^4=o(H^3),
               \qquad b^Z=\Pi_Z e_0 ,
~~~

where $\Pi_Z$ projects onto the real span of the real and imaginary parts of the power sequences of the selected contracting conjugates in $Z$. Indeed for each fixed positive threshold repeatedly use the [fourth moment extraction](a-grid-piece-from-a-large-fourth-moment.md#statement) while the normalized fourth moment and the remaining mass fraction exceed that threshold. Each piece has mass bounded below by a fixed fraction of $H$ and satisfies a fixed power bound. By the supremum property the total removed fraction has upper limit at most $\epsilon$. Let the threshold decrease sufficiently slowly along a subsequence. The fourth sum is $o(H^3)$ also when the remaining mass fraction tends to zero, by the projection entry and square sum bounds. Importantly the newly removed pieces are discarded, so the original $K$ stays fixed.

Pass to subsequences with all relevant mass fractions convergent and omit original grids of limiting mass fraction zero. Apply [simultaneous step selection](simultaneous-grid-steps-with-small-remaining-correlations.md#statement) to the union of the original grid sets and $Z$, losing at most another $\epsilon H$. The result consists of parts indexed by nonempty sets $P$ of assigned grid indices together with an unassigned set $Z'\subseteq Z$. Write $h_P$ and $g$ for their respective masses. Thus

~~~math
              (1-3\epsilon)H\le g+\sum_P h_P\le H
~~~

eventually. Each group used has mass comparable to $H$. For the resulting steps $m_j$ we have all of the following properties.

1. The hypotheses of the [several-grid bound](charging-several-grids-on-the-same-random-subset.md#setup-and-conclusion) hold, including (1) there. For the original step $m_j^0$ its product with the original mass, comparable to $H$, is at most $`d H^{a_*}/3`$. By the enlargement bound (1) in simultaneous step selection, $`m_j\le m_j^0 H^{-a_*+a'}=O(d H^{a'}/H)=o(n)`$ for some fixed $a'>0$, even if that grid has lost all its assigned points.
2. If $g>0$ then $b_{l m_j}^{Z'}=o(H)$ for every fixed integer $l\ge1$ and every $j$. Also $\sum_i |b_i^{Z'}|^4=o(H^3)$ by [inheritance](choosing-a-grid-step-for-the-remaining-projection.md#fourth-sums-after-removing-arbitrary-roots).

If there are no original grids, just take $Z'=Z$. The estimates allow either the grid groups or the unassigned group to be absent.

## Combining the information on a single return

Use the [posterior experiment](a-moving-projection-for-distant-differences.md#labels-and-observations), replacing the one grid family by the [cell and shape observations on all parts](charging-several-grids-on-the-same-random-subset.md#observations-and-selection). For the probes on $Z'$ take the products of differences with $p$ factors at each $m_j$ prescribed by the [separation construction](charging-several-grids-on-the-same-random-subset.md#separating-the-parts-with-families-of-differences). Their coefficient sums in absolute value and number of shapes are bounded after fixing the tolerances. They use a fixed list of $Kp$ shifts, so the [extension to several shifts](a-moving-projection-for-distant-differences.md#almost-full-leverage-on-the-high-means) applies. When there are no grids one can just use the [single-site optimization](fractional-collision-moments-from-a-short-description-of-site-weights.md#covering-the-positions-where-the-ordinary-cost-is-small) with the missing mass charged as below. Omit the probes when $g=0$.

We check the interface of the two calculations.

* The observed grid counts have conditional rates $\xi H\Delta Y_{E,F}$ with $Y_{E,F}$ the square of a cell average of cosines. The total reference rate is $O(\xi M)$, with the shape lists fixed. Conditioning first on all these counts preserves the nonnegative Fourier expansion for the posterior covariance calculation. Thus the normalizer, covariance and insertion estimates of the moving projection apply.
* Use the [common order](charging-several-grids-on-the-same-random-subset.md#a-single-order-for-all-the-information-terms) and choose the retained member of the first pair at each selected label deterministically from the observations. Every future position has starting exponent at least the current probe start. The contribution of each possible future position to the prediction is a bounded linear combination of contributions from single sites at or after that start. Hence the weighted column estimate (14) in [the future position argument](a-moving-projection-for-distant-differences.md#future-grid-positions) holds. In (15) there sum the rate over all the cell and shape families. The estimate uses expectation over all the signs of the conditioned return, even though the signs have been exposed in the chain rule. Thus the error is still $O(\xi M)$ before clipping, with the probe and list parameters fixed.
* The grid comparison charges just the selected positions. The [probe estimate (17)](a-moving-projection-for-distant-differences.md#the-probe-contribution) charges just the probes. Both use the same conditioned experiment. Their costs add to the ordinary digit cost on $J\setminus B_J^-$.

Let $U_P$ be the observed regions and $\widehat f$ the [sampled approximation of the moving projection weights](a-moving-projection-for-distant-differences.md#describing-the-site-weights). Set

~~~math
            F_i=H^{-1}\left(\sum_P h_P\mathbf1_{i\in U_P}
                                             +g\widehat f_i\right).
~~~

The grid list uses independent Poisson proposals. The projection list uses fresh independent seeds. Each list has expected length $\exp(o(M))$, so their product does too. These facts and [the final estimate for the moving projection](a-moving-projection-for-distant-differences.md#conclusion) prove (3). In detail the uncovered cost of the missing mass is at most $3\epsilon L\mathbb E|J|\le3\epsilon LbnH$. Choose $\epsilon$ first to make this less than $\omega M/4$. After the number of groups and the step exponents are fixed, take the mean cutoff, grid error and projection error small, choose the finite shape lists, floor and approximation polynomial, then the probe rate parameter small, the clipping bound large and finally the grid rate parameter $\xi$ small. The errors at fixed parameters tend to zero after division by $M$. This order ensures that the cost of the missing mass is independent of the constants in the later estimates.


## Returning to the coefficients

In the unit setting every interval of $w\le n$ positions has at most $\exp(wH+d\ln(6n))$ sums by the [embedding boxes](the-critical-pressure-at-one-real-expanding-conjugate.md#the-limit-at-a-salem-unit). This also bounds the support after reduction. In particular

~~~math
               -\ln C(J_k)\le \ln Y(J_k)\le
                         \min(k\ln 2,M+o(M)),\qquad
               -\ln C(J_k)\le kL .
~~~

By (3) and these interval bounds the [generating function and coefficient argument](fractional-collision-moments-from-a-short-description-of-site-weights.md#from-the-generating-function-to-its-coefficients) gives the first two limits of (2). Its [exponential tilting calculation](fractional-collision-moments-from-a-short-description-of-site-weights.md#the-entire-lower-tail) now gives the lower tail and concentration at the typical value. More explicitly $G_r(\lambda)/r\to\min(\lambda L,1)$ as $r\downarrow0$. Apply Markov at a small fixed positive order for the lower bound in probability. At $k=\lfloor M/L\rfloor$ this gives $-\ln C(J_k)=M+o(M)$ in probability, which implies (1) by monotonicity and the one-site bound $L$ on each increment. For fair bits the asserted entropy and support statements follow by squeezing.

For the last limit of (2), use the [two one-sided estimates and the conditional entropy argument](adjacent-fractional-moments-by-deleting-a-site.md#statement) through order one, and the [variance argument](higher-collision-moments-on-one-random-mask.md#an-adjacent-ratio-from-a-variance) above it. These arguments need the moment limits, insertion ratios in $[a,1]$, and the character integral and digit interpretations of collisions. They apply verbatim on the unit's additive group with Haar characters, where Fourier inversion of the finite products is the zero coefficient identity. The [tight set argument](tight-sets-at-fractional-collision-orders.md#statement) in the original prime requires just (3), these moment and insertion results and the already proved critical exponential estimate on every subset there.

Thus the recovery of the sharp typical value uses an upper estimate for fractional moments approaching order zero. The mean collision probability at order one alone gives a different transition. All rates here are relative to $M$. The argument does not exclude $M=o(n)$.
