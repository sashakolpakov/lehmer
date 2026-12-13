# A geometric box of almost periods and long unit runs in the ordinary Salem sums

Let $`\beta`$ be a Salem number with $`H=\ln\beta`$, $`\lambda=\beta^{-1}`$, and $`d=\deg\beta`$. Let $`\mu_n`$ be the law of the ordinary fair binary sum on the first $`n`$ powers, $`S_n`$ its support, and $`\tau_a`$ translation by $`a`$. The following bounds hold for absolute positive constants, for all sufficiently small $`H`$ and all sufficiently large widths for that source. Whether such $`H`$ can approach zero remains open.

* There is a single nonzero signed palindrome $`D`$ on $`k=O(1/H)`$ positions, with $`D(\beta)\ne0`$, such that $`\|\mu_n-\tau_{\beta^iD(\beta)}\mu_n\|_{\rm TV}\le e^{-c/H}`$ at **every** position $`0\le i\le n-k`$.
* With $`r=\min(d,\lfloor e^{c'/H}\rfloor)`$ and $`L=\lfloor e^{c'/H}\rfloor`$, take the one proper progression
```math
 \mathcal B=D(\beta)\left\{\sum_{i=0}^{r-1}t_i\beta^i:\ |t_i|\le L,\ t_i\in\mathbb Z\right\}.
```
  Every translation in this box changes the fair word law by at most $`e^{-c''/H}`$. With probability at least $`1-e^{-c''/(2H)}`$, a fair endpoint $`Y`$ satisfies $`|(Y+\mathcal B)\cap S_n|\ge(1-e^{-c''/(2H)})|\mathcal B|`$. In particular the box has at least $`\exp(c_1/H^2)`$ distinct elements. The density statement does not assert complete occupation of that box.
* In each original power direction the ordinary support contains the **whole** progression $`Y+j\beta^i`$ for $`|j|\le c_2/H`$, with probability at least $`1-e^{-c_3/H}`$, uniformly in $`0\le i<n`$. The exponent and the radius refer to the ordinary word measure. In direction one, every symmetric progression in the support has radius at most $`1/[2(1-\lambda)]`$. For every fixed $`\varepsilon>0`$ below one, a typical endpoint attains at least $`(1-\varepsilon)`$ times this upper bound, with failure probability at most $`e^{-c_\varepsilon/H}`$.

All three statements transfer to the original prime width $`n=\lceil\log_2p\rceil`$ at every sufficiently large reducing prime of the fixed source. The same polynomial and the same box work at every reducing root. The large-prime threshold may depend on the source.

In direction one the run through that sampled endpoint in fact has $`(1-\lambda^n)/(1-\lambda)+O(1)`$ sites except on probability $`e^{-c/H}`$, with an **absolute** additive error. Its two ends approach the two ends of the entire allowable contracting interval within that error. The fluctuations of the symmetric radius and the distinct multiplicity estimates are recorded below. [Bounded boundary loss](#only-a-bounded-number-of-boundary-sites-can-be-missing) · [Actual word multiplicities at macroscopic shifts](multiplicities-at-macroscopic-integer-translates-of-a-fair-salem-sum.md) The stride construction in the follow-up reaches every allowable integer translate except on exponentially small word mass. [Exact prime run and its length distribution](when-a-prime-unit-run-reaches-every-site-allowed-by-the-salem-embedding.md)

## What a short prefix reveals through the contracting embedding

Use signs $`\xi_i=2B_i-1`$ and $`b=\sqrt{1-\lambda^2}`$. The signed native endpoint $`Y_s`$ gives the real observation $`U_n=b\sum_{i<n}\lambda^i\xi_i`$. Let $`U=b\sum_{i\ge0}\lambda^i\xi_i`$, and degrade the endpoint to $`Z=U_n+\lambda^n U'+\tau G`$ with an independent stationary copy and an independent standard normal, at $`\tau=e^{-a/H}`$ for a sufficiently small absolute $`a>0`$. For the first $`k`$ sign bits $`W`$ the exponentially accurate prefix estimate gives, whenever $`kH\le1`$,

```math
 I(W;Y_s\mid Z)\le Ck\,d\ln(2n)/n+C e^{-a_1/H}
```

for an absolute $`a_1>0`$. In particular the right side is at most $`e^{-a_2/H}`$ for some $`a_2>0`$ at all sufficiently large widths. This estimate uses the Salem hypothesis. The mutual information of $`W`$ and $`Y_s`$ is at most $`k(H+O(d\ln(2n)/n))`$. Self-similarity gives the scalar information as $`kH+h(U+\tau G)-h(U+\tau\lambda^{-k}G)`$, and the difference of differential entropies is exponentially small at this scale. [Prefix information estimate and density bounds](../2026-12-09/many-short-prefix-differences-give-long-progressions-at-a-small-salem-mark.md#keeping-many-true-conditional-laws-close)

For clarity, let $`K`$ be the conditional law of $`Y_s`$ given $`Z`$, without specifying $`W`$. Reconstruct a law for $`Y_s`$ at a specified prefix $`w`$ by applying $`K`$ to the corresponding scalar law. The mean conditional relative entropy before dropping $`Z`$ is the information just bounded. Pinsker's inequality and data processing give, **for every** specified prefix, reconstruction error in total variation at most $`\sqrt{2^k e^{-a_2/H}/2}`$. Choose $`k=\lfloor a_3/H\rfloor`$ with $`a_3`$ small enough that this is at most $`e^{-a_4/H}`$. We further choose $`a_3<(\ln 2)/4`$; Dimitrov's degree bound applied to the reciprocal Salem polynomial then gives $`k<d`$. [Dimitrov, The Schinzel–Zassenhaus conjecture](https://annals.math.princeton.edu/articles/22975)

The common scalar suffix density $`f_k`$ of $`\lambda^k U+\tau G`$ has an absolutely bounded supremum and first derivative for $`kH\le1`$. Indeed the characteristic function of $`U`$ is the product of the cosines of $`b\lambda^jt`$. Up to $`|t|\le 1/b`$ its modulus is bounded by $`e^{-c t^2}`$. For larger frequencies at least $`c/H`$ factors have argument between $`1/2`$ and $`1`$ in absolute value, giving $`e^{-c_0/H}`$. Fourier inversion after multiplication by the Gaussian transform bounds both the density and derivative, since $`a`$ may be chosen with $`2a<c_0`$ and the dilation stays in $`[e^{-1},1]`$. On any interval containing the support of $`\lambda^kU`$ enlarged by two units at both ends the length is $`O(H^{-1/2})`$. Outside it both the original and any translate by at most one have superexponentially small Gaussian tail mass. Thus translating $`f_k`$ by $`|v|\le1`$ costs at most $`C H^{-1/2}|v|+O(e^{-1/(4\tau^2)})`$ in total variation.

## One common difference for all the power shifts

Among the $`2^{\lceil k/2\rceil}`$ palindromic binary words on $`[0,k)`$, the values at $`\lambda`$ lie in $`[0,k]`$. Two of them differ by a nonzero ternary word $`D`$ with $`|D(\lambda)|\le k/(2^{\lceil k/2\rceil}-1)`$. They have distinct native values because $`k<d`$. Throughout, palindromic refers to the prescribed $`k`$ slots, so palindromicity still holds with leading or trailing zeros. The two scalar observations differ by $`2bD(\lambda)`$. The density estimate and the common reconstruction kernel imply that the corresponding native conditional laws of $`Y_s`$ differ by at most $`e^{-c/H}`$. After returning to binary digits these are translates of the same fair suffix by prefix values differing by $`D(\beta)`$. Adding independent prefix bits cannot increase the distance, hence the whole fair word law has this bound for the shift $`D(\beta)`$.

For $`i\le(n-k)/2`$, start the construction on the suffix beginning at $`i`$, multiply by $`\beta^i`$ and restore the preceding bits by convolution. Its width is at least $`n/2`$, so the estimates are uniform there. To obtain the other half, the additive automorphism $`y\mapsto\beta^{n-1}\iota(y)`$ preserves the law, where $`\iota`$ sends $`\beta`$ to $`\beta^{-1}`$. It sends $`\beta^iD(\beta)`$ to $`\beta^{n-k-i}D(\beta)`$ by palindromicity. This uses the exact power recurrence at every intervening site.

For $`r\le d`$ the listed axes of $`\mathcal B`$ are linearly independent over the rationals because powers of degree below $`d`$ are independent and $`D(\beta)\ne0`$. Translation is an isometry in total variation. The triangle inequality gives an error at most $`rL e^{-c/H}`$ everywhere on the box. Choose $`c'<c/4`$. Its cardinality is exactly $`(2L+1)^r`$, and $`d\ge (\ln 2)/(4H)`$ yields the stated lower bound. Each shift misses the support at a random endpoint with probability at most its variation error. Averaging over the box and applying Markov proves the density claim. More generally, the same argument applies to all integer combinations of all the $`n-k+1`$ displayed jumps with total absolute coefficient sum at most $`e^{c/(2H)}`$; the rank restriction was used only to count distinct values.

## A whole interval of the sharp order in an original direction

First consider the binary law $`\nu`$ on just the sites $`1,\ldots,n-1`$ and direction one. For a tail endpoint $`y`$, use the scalar coordinate $`v(y)=b\,\iota_\mathbb R(2y-\sum_{j=1}^{n-1}\beta^j)`$, where the real embedding $`\iota_\mathbb R`$ sends $`\beta`$ to $`\lambda`$. Its increment along one is $`s=2b`$. Write $`f=f_1`$. For the two head choices the exact posterior sign at the common binary endpoint $`y`$ is

```math
 m_y=\frac{\nu(y-1)-\nu(y)}{\nu(y-1)+\nu(y)}.
```

Give it any value where the denominator vanishes. At the corresponding unnoised full scalar $`z=v(y)-b`$, the smoothed scalar score function is $`m_f(z)=(f(z-b)-f(z+b))/(f(z-b)+f(z+b))`$. The prefix information bound with one bit and conditional Pinsker give $`\mathbb E|m_{Y}-m_f(Z)|\le e^{-a_5/H}`$ for large widths. Here $`Y`$ is the full binary endpoint and $`Z`$ includes the independent tail and Gaussian noises.

For every sufficiently small fixed $`\eta>0`$ the smoothed suffix density satisfies $`f(t)\ge e^{-C\eta/H}`$ on $`|t|\le c\eta/\sqrt H`$, with absolute $`c,C>0`$. To see this, fix the first $`j\le\lfloor \eta/H\rfloor`$ suffix signs all equal and choose their sign and number so their scalar contribution is within $`b`$ of $`t`$. The cumulative magnitudes have increments at most $`b`$ and reach at least $`2c\eta/\sqrt H`$. This costs at most $`j\ln2`$ in negative log probability. The remaining scalar law is a copy of the stationary sum scaled by a factor between one half and one, plus the small Gaussian noise. Its density is uniformly bounded below within $`b`$ of zero. Indeed the characteristic functions converge on bounded intervals to those of the correspondingly dilated standard normal laws, by $`\sum_j b^2\lambda^{2j}=1`$ and maximum summand $`b\to0`$. The low- and high-frequency integrals above justify inversion uniformly in these dilations.

On a slightly smaller interval the bounded derivative of $`f`$ now makes $`m_f`$ Lipschitz with constant $`O(e^{C\eta/H})`$, enlarging $`C`$ if necessary. Replacing $`Z`$ by the exact scalar $`z`$ has mean error at most this constant times $`O(\tau+\lambda^n/\sqrt H)`$, plus a Gaussian tail for noise greater than one. Choose $`\eta`$ after the preceding exponential constants. On a band $`|v(y)|\le T`$, with $`T=c_4/\sqrt H`$ for a sufficiently small absolute $`c_4>0`$, this proves

```math
 \sum_{|v(y)|\le T}|e_y|\le e^{-a_6/H},\qquad
 e_y=(\nu(y-1)-\nu(y))-
         m_f(v(y)-b)(\nu(y-1)+\nu(y)).
```

The band may be taken sufficiently small that both its reference densities are between $`e^{-a_6/(4H)}`$ and an absolute constant. Set $`g_y=f(v(y))`$. The exact edge identity is

```math
 e_y=\frac{2g_{y-1}g_y}{g_{y-1}+g_y}
       \left(\frac{\nu(y-1)}{g_{y-1}}-\frac{\nu(y)}{g_y}\right).
```

This allows errors to be added along a run. If $`|v(y)|\le T/2`$ and a site within $`R=\lfloor T/(4s)\rfloor`$ integer steps of $`y`$ is vacant, telescope from $`y`$ to that vacancy. The band bounds give $`\nu(y)\le C e^{a_6/(4H)}\sum_{|l|\le R+1}|e_{y+l}|`$ using only edges in the band. Summing over such $`y`$ counts each edge at most $`2R+3`$ times. The remaining word mass at $`|v(y)|>T/2`$ is at most $`2e^{-T^2/8}`$ by the subgaussian bound for the fair signed scalar. This proves the claimed exponential error and $`R\asymp1/H`$. Restoring the sampled head bit preserves every supplied completion. For any site use a consecutive subword of width at least $`n/2`$ with that site as an endpoint, reversing the word by the reciprocal embedding if needed. Adding back the same outside bits again preserves the interval. In direction one the tail of the geometric series bounds the contracting binary coordinates of the entire support between zero and $`(1-\lambda)^{-1}`$, which proves the upper bound. [Earlier linewise Gaussian and shorter typical interval](../2026-12-09/ordinary-binary-counts-along-consecutive-translates-of-one-power.md#long-completely-occupied-progressions)

## Reaching the leading constant for the radius

Fix $`0<\varepsilon<1`$. At every sufficiently small $`H`$, at all sufficiently large widths for that source, a fair full endpoint at each original site $`i`$ satisfies

```math
 \Pr\left\{Y+j\beta^i\in S_n\ \text{for all integers }
          \ |j|\le\frac{1-\varepsilon}{2(1-\lambda)}\right\}
       \ge 1-e^{-c_\varepsilon/H}.
```

In particular the largest symmetric unit-step radius at a random endpoint, multiplied by $`2(1-\lambda)`$, tends to one in probability in the iterated small-Salem limit. The upper bound is deterministic. The following argument uses the ordinary prefix bits to reach close to the boundary of the contracting interval.

Choose a fixed $`K=K_\varepsilon`$ with $`e^{-K}<\varepsilon/4`$, and take $`q=\lceil K/H\rceil`$. For the prefix $`W`$ of length $`q`$, the information loss $`I(W;Y_s\mid Z)`$ is at most $`e^{-a_K/H}`$ at sufficiently large widths. Indeed the same entropy identity has smoothing parameters $`\tau`$ and $`\tau\lambda^{-q}\le e^{K+1}\tau`$. On this whole range the low-frequency error in comparing their densities is $`O_K(\tau^2)`$ and the high-frequency error is $`O_K(\tau^{-1}e^{-c_0/H})`$, by the Fourier bounds above. Integrating the resulting exponentially small change of density times log density on an interval of length $`O(H^{-1/2})`$ and bounding the outer Gaussian tails gives the same exponential entropy loss. The finite endpoint error $`O(qd\ln(2n)/n)`$ tends to zero for fixed source.

Put $`\nu_q`$ for the binary suffix law and $`v(y)=b\,\iota_\mathbb R(2y-\sum_{j=q}^{n-1}\beta^j)`$ for its centered scalar. For every $`0\le j<q`$, condition on all the other prefix signs and subtract their known shifts from both observations. This leaves the same binary experiment for each assignment. Its information loss is at most the full prefix loss, because
$`I(W_j;Y_s\mid Z,W_{-j})\le I(W;Y_s\mid Z)`$
by the chain rule, and its conditional information is independent of that assignment after translation. Thus there is no factor equal to the number of possible prefixes. With $`a_j=\beta^j`$ and $`g_y=f_q(v(y))`$, define

```math
 e_{j,y}=\frac{2g_{y-a_j}g_y}{g_{y-a_j}+g_y}
       \left(\frac{\nu_q(y-a_j)}{g_{y-a_j}}-\frac{\nu_q(y)}{g_y}\right).
```

The same central score comparison gives $`\sum_{|v(y)|\le T}|e_{j,y}|\le e^{-\gamma_K/H}`$ for every $`j<q`$, with $`T=c_K/\sqrt H`$ and $`g_y,g_{y-a_j}\ge e^{-\gamma_K/(4H)}`$ on the band. To check uniformity in $`j`$, the two scalar shifts around the midpoint are $`\pm b\lambda^j`$ of magnitude at most $`b`$. The suffix density now has scale $`\lambda^q\ge e^{-K-1}`$. Fixing the first $`\lfloor\eta/H\rfloor`$ suffix signs as before covers a band of width $`c e^{-K-1}\eta/\sqrt H`$ with density at least $`e^{-C_K\eta/H}`$. Its derivative is bounded in terms of $`K`$, so one can take $`\eta`$ sufficiently small after the information exponent. These facts give the displayed residual bound on a narrower band.

Consider any prescribed $`t=\sum_{j<q} t_j\beta^j`$ of integer coefficient sum $`B=\sum|t_j|`$ with $`|t(\lambda)|\le1`$, where $`t(\lambda)`$ denotes its contracting value. Order its $`B`$ signed steps so their contracting partial sums stay in $`[-2,2]`$. Whenever the partial sum is positive take an available negative summand, and conversely. Each summand has magnitude at most one; once one sign is exhausted, the rest move monotonically to the prescribed final value. For a suffix point with $`|v(y)|\le T/2`$ this entire path stays in the central band. If the translated endpoint is vacant, telescoping $`\nu_q/g`$ backwards along the path bounds its starting mass by $`C_K e^{\gamma_K/(4H)}`$ times the sum of the absolute residuals on the traversed edges. Summing over starts costs at most $`B`$ copies of the uniform edge bound, by translation at each step. The outside-band probability is at most $`e^{-c'_K/H}`$ by the fair scalar tail. Thus the probability of a missing final point is exponentially small, uniformly for all these prescribed displacements with $`B\le e^{\gamma_K/(4H)}`$.

For the sampled prefix, the sums of $`\lambda^i`$ over its zeros and over its ones each have mean $`(1-\lambda^q)/[2(1-\lambda)]`$. Its independent bounded bits and $`\sum_{i<q}\lambda^{2i}\le(1-\lambda^2)^{-1}`$ give probability at least $`1-e^{-c_\varepsilon/H}`$ that both sums exceed $`(1-\varepsilon)/[2(1-\lambda)]`$. Fix such a prefix. For a positive target integer $`j`$ up to that bound, switch prefix zeros to ones until their total contracting contribution first reaches $`j`$. The excess is at most one. For negative $`j`$ use ones to zeros. If $`w'`$ is the chosen prefix and $`w`$ the initial one, the residual field displacement $`t=j-(w'-w)(\beta)`$ therefore has $`|t(\lambda)|\le1`$ and coefficient sum at most $`|j|+q=O_\varepsilon(1/H)`$. After fixing the prefix, each of these residual paths is independent of the sampled suffix. The preceding bound and a union over the $`O(1/H)`$ possible integers give actual suffix completions for all of them with the stated probability. Restoring the chosen prefix yields the whole interval around the original endpoint. The long-subword and reversal argument again gives every individual site. The same proof permits a fixed menu of integer prefix displacements in place of the integers whenever their contracting values obey the same bound and both the total menu size and individual coefficient costs are at most $`e^{c_\varepsilon/H}`$ for a sufficiently small constant.

This also gives sharp radii for the actual steps $`(1-\beta)^l`$. For fixed $`\varepsilon`$ choose $`a_\varepsilon>0`$ sufficiently small. Simultaneously for all integers

```math
 0\le l\le \frac{a_\varepsilon}{H\ln(2/H)}
```

a fair endpoint has every translate by $`j(1-\beta)^l`$ with $`|j|\le(1-\varepsilon)/[2(1-\lambda)^{l+1}]`$, with failure probability at most $`e^{-c_\varepsilon/H}`$ (decrease the exponent if needed). Indeed $`j(1-T)^l`$ has degree below $`q`$, coefficient sum $`|j|2^l`$, and contracting magnitude $`|j|(1-\lambda)^l`$ within the compensation bound. Both the total number of tested shifts and the maximum coefficient sum lie below the exponential menu budget for small enough $`a_\varepsilon`$. The contracting coordinate gives the upper bound $`1/[2(1-\lambda)^{l+1}]`$ for every symmetric progression in that direction. In particular the steps one and $`1-\beta`$ have typical symmetric radii asymptotic respectively to $`1/(2H)`$ and $`1/(2H^2)`$. At the prime these upper bounds transfer at each fixed source because the finitely many associated consecutive comparisons all lift for sufficiently large $`p`$.

## Only a bounded number of boundary sites can be missing

In direction one the preceding leading constant can be strengthened to an **absolute additive error**. Put $`S=(1-\lambda^n)/(1-\lambda)`$ and write $`y_-`$ for the contracting binary value of an endpoint $`y`$. For some absolute $`C,c>0`$, with probability at least $`1-e^{-c/H}`$ at a fair endpoint $`Y`$, the consecutive unit-step run through $`Y`$ includes every translate $`Y+j`$ with

```math
                 C\le Y_-+j\le S-C,\qquad j\in\mathbb Z.
```

Every occupied translate must have contracting coordinate in $`[0,S]`$. Thus the run through a typical endpoint has $`S+O(1)`$ sites, and its largest symmetric radius $`R_n(Y)`$ differs from $`\min(Y_-,S-Y_-)`$ by at most an absolute constant. In particular the **observable radius alone** has the fluctuation law

```math
 2\sqrt{1-\lambda^2}\,\big(S/2-R_n(Y)\big)\ \Longrightarrow\ |G|,
 \qquad G\sim\mathcal N(0,1)
```

in the width-first small-Salem limit and at the original reducing prime widths.

To verify the uniform constants choose a sufficiently large absolute $`M`$ and a prefix length $`q`$ with $`MH\le\lambda^q\le2MH`$. Such a $`q`$ exists for small $`H`$ and is $`O(\ln(1/H)/H)`$. Normalize the suffix scalar by dividing the preceding $`v(y)`$ by $`\lambda^q`$. Its stationary reference density is now that of $`U+\tau\lambda^{-q}G`$. All the prefix and grouped one-bit estimates used above retain an **absolute** exponential error at this longer prefix. Indeed $`\tau\le\tau\lambda^{-q}\le\tau/H`$, and the density comparison for the prefix entropy loss pays at most polynomial factors in $`1/H`$ before the exponentially small bounds. After normalization the derivative bound is absolute by the same low- and high-frequency integrals. Fixing $`\lfloor\eta/H\rfloor`$ stationary signs gives the same lower density $`e^{-C_0\eta/H}`$ on $`|v/\lambda^q|\le c_0\eta/\sqrt H`$. The normalized additive noise for comparing the unnoised and smoothed score has mean absolute size at most $`C(\tau+\lambda^n/\sqrt H)/\lambda^q`$. Thus the normalized scalar-score error on a narrower central band is still at most $`e^{-\gamma/H}`$, with the reference densities there at least $`e^{-\gamma/(4H)}`$. Choose the small band constant first and $`M`$ afterwards. A single original prefix step now moves the normalized coordinate by at most $`2b/\lambda^q\le C_1/(M\sqrt H)`$, fitting in this band. The score bound uses both shifted scalar arguments inside the band; the same choice of $`M`$ provides this margin. The finite endpoint information error and the finite scalar tail tend to zero at each fixed source as before.

Condition on **any** prefix. For every integer between minus its occupied contracting weight and its unused contracting weight choose prefix flips up to the first crossing. The residual again has contracting magnitude at most one, and the reordered path has all contracting partial sums in $`[-2,2]`$. Its normalized scalar excursions are at most $`4b/\lambda^q`$, within the band by the choice of $`M`$. The initial normalized suffix lies in the inner half of the band except with probability $`e^{-c/H}`$ by subgaussianity. Each deterministic residual path has length $`O(\ln(1/H)/H)`$, and there are only $`O(1/H)`$ integer targets for this prefix. Summing the gradient errors proves completion of every one of them except on probability $`e^{-c/H}`$. The remaining suffix has total available contracting weight at most $`\lambda^q/(1-\lambda)\le4M`$. The completed consecutive range includes zero and leaves at most $`4M+1`$ possible integer sites at either extreme of the full scalar interval, proving the assertion.

Finally the centered scalar $`Y_- - S/2`$ has variance $`(1-\lambda^{2n})/[4(1-\lambda^2)]`$. The largest coefficient in its standardized fair-sign sum tends to zero after the width limit and then $`H\to0`$, so the standardized sum converges to a standard Gaussian. Since $`S/2-\min(Y_-,S-Y_-)=|Y_- - S/2|`$, the bounded error gives the claimed distribution.

## An explicit common scale using the first difference

If integer coefficients are allowed for the scale polynomial, the box of almost periods also works with the explicit step $`D(\beta)=(1-\beta)^l`$, where $`l=\lceil 1/[H\ln(1/H)]\rceil`$. This uses the same scale in every power direction and requires no search through signed words. Indeed $`|D(\lambda)|\le e^{-1/H}`$ and its coefficient sum $`2^l=e^{o(1/H)}`$. Use the suffix comparison with fixed $`K=1`$, so its $`q`$ prefix positions include $`0,\ldots,l`$. On $`|v(y)|\le T/2`$, reorder the original power steps in $`D`$ as in the preceding section. Telescoping the same residuals, now without requiring a vacancy, gives

```math
 \sum_{|v(y)|\le T/2}
 \left|\nu_q(y)-\frac{g_y}{g_{y+D}}\nu_q(y+D)\right|
       \le C\,2^l e^{-3\gamma_1/(4H)} .
```

The derivative bound, the central lower bound for $`g`$ and the displacement $`2bD(\lambda)`$ give $`|g_y/g_{y+D}-1|\le e^{-1/(2H)}`$ on this band for small $`H`$, taking $`\gamma_1<1`$. The positive part of $`\nu_q(y)-\nu_q(y+D)`$ outside the band is bounded in sum by the subgaussian tail of $`\nu_q`$. Together these estimates bound the total variation by $`e^{-c/H}`$. Convolving with the prefix restores the full law. Applying the comparison to consecutive subwords and reversing as above gives all $`0\le i\le n-1-l`$, since reversing $`(1-T)^l`$ changes it only by the sign $`(-1)^l`$. The box and Fourier conclusions follow with this explicit scale at the prime as well.

## A common geometric box when the number of off-circle roots varies

There is a version of the almost-period conclusion beyond Salem numbers. Let $`\alpha`$ be a nontorsion algebraic unit, put $`H=\ln M(\alpha)`$ and let $`s`$ be the total number of roots off the unit circle, counting a complex pair twice. Assume $`1/(sH)`$ exceeds a sufficiently large absolute constant. At sufficiently large widths for the source there is a nonzero signed difference $`D`$ on $`m=\lfloor1/H\rfloor`$ slots such that

```math
 \max_{0\le i\le n-m}
 \|\mu_n-\tau_{\alpha^i D(\alpha)}\mu_n\|_{\rm TV}
       \le C e^{-c/(sH)} .
```

The difference can be chosen independently of all sufficiently large $`n`$. The same variation bound transfers at reducing primes. A proper box of rank $`\min(d,\lfloor e^{c'/(sH)}\rfloor)`$ and side $`2\lfloor e^{c'/(sH)}\rfloor+1`$ follows exactly as for the scalar result. This statement concerns the common translations. The exact occupancy of the full contracting interval above uses the Salem signature.

To verify the assertion, use the stable prefix reconstruction for $`\alpha`$ and $`\alpha^{-1}`$, taking the reversed labeled prefix for the second source. Use each estimate at the smoothing scale prescribed for its contracting rank. At large widths the mean squared square-root reconstruction errors in both experiments are $`O(\sigma^2)`$, where $`\sigma=e^{-a/(sH)}`$ for a sufficiently small absolute $`a`$. For both orientations at least a fixed positive fraction of all prefixes have individual reconstruction errors at most $`C\sigma`$ **in both orientations** by Markov and a union bound. Also both vectors of prefix displacements lie in a fixed ball, after centering, for a fixed positive fraction still satisfying the reconstruction bounds. Indeed their expected squared norms are $`O(mH)=O(1)`$ in each normalized stable space. [Vector prefix comparison and Fisher estimate in variable contracting dimension](../2026-12-09/when-a-slow-multiplier-has-many-indistinguishable-binary-prefixes.md#recovering-the-finite-prefix-law)

Work initially at the same width $`N`$ in the two orientations. The joint vectors have real dimension $`s`$. Cover the fixed ball by at most $`(C/\sigma)^s`$ cells of diameter $`O(\sigma)`$. Take $`a`$ small, so this count is strictly less than the number of good prefixes for $`sH`$ sufficiently small. For a density with Fisher matrix bounded above, the square-root distance of translates is at most a constant times the translation norm by integration of its directional derivative. In suffix coordinates the inverse prefix scaling has bounded norm. Two good prefixes in the same joint cell therefore give a signed difference $`D`$ acting with variation $`O(\sigma)`$ at the left end in the first orientation; its reversal does so at the left end in the inverse orientation. The selected prefixes have different native endpoints at small $`H`$ since $`m<d`$ by the degree bound for Mahler measure used in the reference. Equivalently their difference cannot vanish because its degree is below $`d`$.

Fix such a pair at one sufficiently large width $`N`$. Convolution propagates the two estimates to all longer blocks in their respective orientations. For $`n\ge2N+m`$, every start of $`D`$ has either a forward block of length $`N`$ starting there or a backward block of length $`N`$ ending at its last site. Restoring all outside bits gives the asserted common box. For the backward block, multiplying the inverse-power experiment by the last power of the block changes the reversed difference back into the required translate of $`D`$. This last step does not require a reciprocal minimal polynomial.

## At the prime width

There is a spectral consequence for the **actual fair binary law** on the original prime. Write $`f(y)=\sqrt{\mu_n(y)}`$ there, using the same symbol for the reduced law, and use the unitary Fourier transform on $`C_p`$. For every $`0\le i\le n-k`$ its Fourier weights satisfy

```math
 \sum_h |\widehat f(h)|^2\sin^2(\pi h D(x)x^i/p)\le \tfrac12 e^{-c/H}.
```

In fact the left side is $`\|f-\tau_{D(x)x^i}f\|_2^2/4`$, and squared differences of square roots are at most absolute differences of masses. The remaining $`k-1`$ indices add at most $`k/n`$ to the site average. Thus at least half this Fourier mass lies on frequencies with mean jump energy at most $`e^{-c/H}+2k/n`$. Each frequency has mass at most $`|S_n(x)|/p`$ by Cauchy–Schwarz. Multiplication by $`D(x)\ne0`$ permutes the frequencies, so the original, unscaled jump Laplacians have at least $`p/(2|S_n(x)|)`$ characters meeting this mean energy threshold. The binary square-root weights supply the simultaneous inequalities before that frequency permutation.

Reduction is an additive homomorphism, so variation can only decrease and every native completion reduces to a binary completion. For fixed source and the chosen $`D,r,L`$, all distinct box elements remain distinct at all sufficiently large reducing primes: exclude prime divisors of the nonzero norms of their finitely many differences. The same holds for $`D`$ itself. These assertions do not require identifying a real scalar at the prime. The upper bound on symmetric radius from the contracting coordinate applies natively; at the original width all one-step equalities lift for a fixed source with $`H<\ln2`$ once $`(n+1)^d e^{nH}<p`$, so every occupied prime run lifts step by step as well. The proof gives necessary behavior of hypothetical small Salem sources. It does not exclude those sources or settle the all-signature Mahler gap.
