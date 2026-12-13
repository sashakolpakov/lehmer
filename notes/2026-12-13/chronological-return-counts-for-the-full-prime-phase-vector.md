# Chronological return counts for the full prime phase vector

At a prime $`p`$ take $`x\in\mathbb F_p^\times`$ of order $`q`$ and let $`n=\lceil\log_2p\rceil`$. Give the additive field the translation-invariant distance

```math
 D(u,v)=\max_{0\le j\lt n}\|(u-v)x^j/p\|_{\mathbb R/\mathbb Z}.
```

Put $`B(\rho)=\{u:D(u,0)\le\rho\}`$ and $`v(\rho)=|B(\rho)|/p`$. Count the positive times up to $`T<q`$ when the entire phase vector comes back to accuracy $`\rho`$,

```math
        N_h(T,\rho)=\#\{1\le s\le T:D(x^sh,h)\le\rho\}.
```

Let $`\tau_\rho(h)`$ denote the first positive return, allowing the exact period $`q`$. For every positive integer $`k`$ and a uniform seed $`h`$,

```math
 \mathbb E N_h(T,\rho)=T v(\rho),\qquad
 \Pr(N_h(T,\rho)\ge k)\le T v(\rho)/k,\qquad
 \Pr(N_h(T,\rho)\lt k)\le k/[T v(\rho/4)].                                \tag{1}
```

In particular, a radius for which shrinking by four changes the ball mass only by a subexponential factor determines the full exponential rate of first return and the subsequent number of visits. There is no independence assumption on distinct times.

For the first identity, multiplication by $`x^s-1`$ permutes the field for each of the lags in question. For the last bound take a maximal subset of the field with mutual distances greater than $`\rho/2`$. Its translates of $`B(\rho/4)`$ are disjoint, so it has at most $`1/v(\rho/4)`$ members. Partition all field points by a nearest member. The cells have diameter at most $`\rho`$. In any $`T`$ consecutive starts at most the last $`k`$ occurrences in each cell can have fewer than $`k`$ returns during their next $`T`$ steps. Average over the initial seed, using stationarity under multiplication by $`x`$. This proof of the last bound also works on each individual orbit with its uniform law.

## All signatures at the original binary width

Suppose $`x`$ reduces a nontorsion algebraic unit $`\alpha`$ of degree $`d`$, with $`H=\ln M(\alpha)\to0`$ and $`d\ln(2n)=o(nH)`$. At every such reduction and for every prescribed $`1\le T<q`$,

```math
 \begin{aligned}
 \ln\tau_{1/n}(h)&=\min(\ln q,nH)+o_{\Pr}(nH),
 \\ \ln(1+N_h(T,1/n))&=(\ln T-nH)_++o_{\Pr}(nH).
 \end{aligned}                                                           \tag{2}
```

If $`\ln q\le(1-\epsilon)nH`$ for fixed positive $`\epsilon`$, the first return equals $`q`$ with probability tending to one. In the opposite direction, for $`q>p^\gamma`$ with any fixed $`\gamma>0`$, the typical first return time is $`\exp((1+o(1))nH)`$ in the logarithmic sense of (2).

Indeed the full-field ball masses at $`1/n`$ and $`1/(4n)`$ are both $`\exp[-(1+o(1))nH]`$. For the upper bound the nonnegative Fourier product $`F(u)=\prod_{j\lt n}\cos^2(\pi u x^j/p)`$ has field mean equal to the collision probability of the fair binary sum, which is $`e^{-(1+o(1))nH}`$ in this regime. It is at least $`e^{-C/n}`$ throughout $`B(1/n)`$. The trace-dual box lower bound for radius $`1/(4n)`$ is $`\exp[-nH-O(d\ln(2dn))]`$. These bounds are uniform in the signature and in the reducing prime. [Ball and binary collision estimates](the-precision-of-polynomial-evaluation-on-the-original-prime-powers.md#the-size-of-a-small-prime-ball-at-a-fixed-unit) · [Trace-dual box at every aperture](../../solved-conjectures/research/lehmer-mahler-measure/how-many-frequencies-preserve-a-slow-binary-fourier-product.md#the-starts-with-uniformly-small-phases)

For the first line of (2), test (1) at $`k=1`$ with horizons on either side of $`e^{nH}`$ by factors $`e^{\pm\epsilon nH}`$, using the exact time $`q`$ whenever it is earlier. If $`q`$ is subcritical, sum the first moments only up to $`q-1`$. For the second line apply the two inequalities in (1) to integer thresholds surrounding $`T e^{-nH}`$ by the same factors, using nonnegativity when the lower threshold is below one. In particular when $`T\le e^{(1-\epsilon)nH}`$ there are no visits with probability tending to one.

There is a fixed-source version. Fix $`0<H<\ln2`$ and $`d`$, and take any reducing primes. At every fixed $`s>0`$ and radius $`p^{-s}`$,

```math
 \frac{\ln\tau_{p^{-s}}(h)}{\ln p}=
       \min\!\left(\frac{\ln q}{\ln p},\, H/\ln2+ds\right)+o_{\Pr}(1).
                                                                            \tag{3}
```

Below the saturation exponent $`s_*=(1-H/\ln2)/d`$, (3) follows from $`v(\rho)\asymp_\alpha \rho^d e^{-nH}`$ at both radii in (1). Above and at $`s_*`$, monotonicity bounds $`v(p^{-s})`$ above by $`v(p^{-(s_*-\eta)})`$ for every fixed $`0<\eta<s_*`$, and the zero seed gives $`v(p^{-s}/4)\ge1/p`$. Thus both negative log masses divided by $`\ln p`$ tend to one there. The same fixed-source bound applies at $`\rho=1/n`$ with limiting ball exponent $`H/\ln 2`$. [Fixed-source ball volume and mesh](the-precision-of-polynomial-evaluation-on-the-original-prime-powers.md#the-size-of-a-small-prime-ball-at-a-fixed-unit)

At a fixed unit with $`0<H<\ln 2`$ one can recover both the degree and the logarithmic measure from two returns of the **same seed on its own orbit**. Assume $`q\ge n^{2d}\exp(nH)`$. At the radii $`\rho=1/n,1/n^2`$, the ball estimate and (1) give, jointly,

```math
             \ln\tau_\rho=nH+d\ln(1/\rho)+O_{\Pr,\alpha}(1).
```

Indeed the ball mass and its quarter-radius mass are comparable, up to fixed source constants, to $`\rho^d e^{-nH}`$. The first moment makes a return earlier than that reciprocal scale divided by $`A`$ have probability $`O_\alpha(1/A)`$. At a horizon $`A`$ times the scale, the packing inequality gives the same upper tail, and the period covers horizons reaching $`q`$. Thus rounding $`(\ln\tau_{1/n^2}-\ln\tau_{1/n})/\ln n`$ recovers the integer $`d`$ with probability tending to one. Also $`(2\ln\tau_{1/n}-\ln\tau_{1/n^2})/n=H+O_{\Pr,\alpha}(1/n)`$. The tight-error constants here may depend on the fixed unit. For $`H<(\ln 2)/2`$, an order greater than $`\sqrt p`$ suffices for the stated period condition at large primes.

## Every long multiplicative segment

In the moving-source regime of (2), fix $`\gamma>0`$. For **every** target $`h`$, every $`a\ne0`$ and every interval $`I`$ containing between $`p^\gamma`$ and $`q`$ consecutive exponents, uniformly,

```math
 \frac{\#\{t\in I:D(a x^t,h)\le1/n\}}{|I|}
                         =\exp[-(1+o(1))nH].                             \tag{4}
```

To see this, let $`\nu`$ sample $`a x^t-h`$ uniformly on the indicated interval of times. Its nontrivial additive Fourier means are $`O_\gamma(p^{-\eta})`$ for some $`\eta(\gamma)>0`$, by the incomplete geometric-sum theorem applied with a slightly smaller exponent than $`\gamma`$. The Fourier coefficients of $`F`$ are nonnegative and sum to one, so its mean under $`\nu`$ differs from its uniform mean by $`O_\gamma(p^{-\eta})`$. This gives the upper bound just as in (2). For the lower bound put $`A=B(1/(2n))`$ and $`a_0=|A|/p`$. The normalized autocorrelation $`\mathbf1_A*\mathbf1_{-A}/a_0`$ has values between zero and one, is supported on $`B(1/n)`$, has uniform mean $`a_0`$, and has nonnegative Fourier coefficients summing to one. Its mean under $`\nu`$ is at least $`a_0-O_\gamma(p^{-\eta})`$. Both errors are negligible since $`nH=o(\ln p)`$. [Bourgain, Theorem 3.2](https://www.numdam.org/item/10.1016/j.crma.2004.06.013.pdf#page=5)

At order greater than $`\sqrt p`$, a uniform power-of-$`p`$ lower bound on the median $`\tau_{1/n}`$ on density-one primes would imply Lehmer's conjecture. Indeed every fixed nontorsion unit of arbitrarily small $`H`$, were there such units, would have high-order reductions on a positive proportion of primes, with median exponent $`H/\ln2`$ by (3)'s $`1/n`$ version. Conversely the positive binary-support exponent supplied by Lehmer in that prime formulation gives a linear-sized dissociated mask and hence exponentially small fair collision probability, bounding $`v(1/n)`$ and giving the median estimate by (1). The estimates in (2) and (4) determine what a small unit would produce. The uniform positive exponent remains open. [Prime quantifiers and high-order reduction criterion](../../solved-conjectures/research/lehmer-mahler-measure/one-prescribed-sign-sequence-detects-all-slow-finite-power-sums.md)

## Ball mass down to a single residue

Write $`Q=\ln p`$ and $`V=nH`$. Under the moving-source hypotheses of (2), for any fixed $`C_0>0`$ and uniformly over every aperture $`0<\rho\le C_0/n`$,

```math
       -\ln v(\rho)=\min\{Q,\ V+d\ln(1/(n\rho))\}+o(V).                 \tag{4a}
```

The error is independent of the aperture. In particular, for any fixed $`\theta\ge0`$ let $`\rho_\theta=n^{-1}\exp(-\theta V/d)`$ and $`W=(1+\theta)V`$. The two laws in (2) hold with aperture $`\rho_\theta`$ and with $`nH`$ on their right sides replaced by $`W`$, with errors $`o_{\Pr}(V)`$. For every segment and target allowed in (4), the proportion at this aperture is $`\exp[-W+o(V)]`$, uniformly over the same choices.

For the upper bound on ball size take the real linear functionals $`y`$ on $`\mathbf Z[\alpha]\otimes\mathbf R`$. Their norm $`\|y\|_K=\max_{j<n}|y(\alpha^j)|`$ is nondegenerate because the first $`d`$ powers form a basis. Write $`K`$ for its unit ball and set $`R=C_0/n`$. Every functional has a prime character whose first $`n`$ readings are within circle distance

```math
             \Delta=\frac{d\sqrt n}{2}
                     \exp\left(\frac{(n-1)H-Q}{d}\right).
```

Indeed let $`G=\sum_{j<n}v_jv_j^{\mathsf T}`$ in the power basis and $`I`$ be the reduction ideal of index $`p`$. A nonzero $`a\in I`$ has absolute norm at least $`p`$. Its least Euclidean coefficient norm in a real representation by the $`v_j`$ is $`\|G^{-1/2}a\|_2`$. Cauchy–Schwarz in each embedding bounds its absolute field norm above by $`(\sqrt n\,\|G^{-1/2}a\|_2)^d e^{(n-1)H}`$. Euclidean transference thus bounds the covering radius of the dual $`G^{1/2}I^*`$ by $`\Delta`$. The $`G`$-norm bounds the maximum of all $`n`$ real reading errors, and $`I^*/\mathbf Z^d`$ is the group of prime characters. Here $`\Delta=o(R)`$ since $`d\ln(2n)=o(V)`$ and $`V=o(Q)`$. [Norm and covering-radius proof](a-distance-and-two-laplacians-on-the-prime-cycle-for-the-full-mahler-gap.md#from-the-distance-to-an-approximating-character)

Suppose $`4\Delta\le\rho\le R`$. A maximal subset of $`RK`$ with pairwise norm distances greater than $`4\rho`$ has at least $`(R/(4\rho))^d`$ members, by comparing the volume of $`RK`$ with the volumes of the covering translates of $`4\rho K`$. Within $`RK`$ every real reading difference is at most $`2R<1/2`$, so passing to circle readings preserves all these distances. Round the centers to prime characters. The rounded centers have radius at most $`R+\Delta`$ and pairwise distances greater than $`2\rho`$. Their translates of $`B(\rho)`$ are disjoint in $`B(3R)`$. The Fourier product used in (2) is at least $`e^{-O_{C_0}(1/n)}`$ on $`B(3R)`$, giving

```math
               v(\rho)\le (4\rho/R)^d\exp[-V+o(V)].
```

For the reverse inequality the trace box gives $`v(\rho)\ge(c\rho/d)^d e^{-V}`$, and $`v(\rho)\ge1/p`$ by the zero character. The difference of the two logarithmic errors above the mesh is $`O_{C_0}(d\ln(2dn))+o(V)=o(V)`$. At $`4\Delta`$ the predicted exponent is $`Q+O_{C_0}(d\ln(2n)+H)`$ before clipping at $`Q`$. Monotonicity and the zero character now give (4a) at every smaller radius. This comparison uses a packing in the real norm ball and allows other components of the phase constraints on the torus. [Trace-box bound at arbitrary aperture](../../solved-conjectures/research/lehmer-mahler-measure/how-many-frequencies-preserve-a-slow-binary-fourier-product.md#the-starts-with-uniformly-small-phases)

At fixed $`\theta`$, changing $`\rho_\theta`$ by any fixed factor costs $`o(V)`$ in (4a). Applying (1) proves the two return laws with $`W`$. For the segment statement let $`\delta`$ bound the nonconstant additive Fourier means of its translated sampling measure $`\nu`$. For any $`b`$ the normalized autocorrelation of $`B(b)`$ takes values in $`[0,1]`$, is supported in $`B(2b)`$, and has nonnegative Fourier coefficients summing to one with constant term $`v(b)`$. For $`b=2\rho`$ its value at every point of $`B(\rho)`$ is at least $`v(\rho)/v(2\rho)`$, because the intersection of the two translates contains $`B(\rho)`$. Consequently

```math
 v(\rho/2)-\delta\ \le\ \nu(B(\rho))\ \le
       \frac{v(2\rho)}{v(\rho)}\big(v(2\rho)+\delta\big).
```

For $`\rho=\rho_\theta`$ the segment bias $`\delta=O_\gamma(p^{-\eta})`$ from (4) is negligible compared with $`\exp[-W+o(V)]`$. This proves the asserted count for every target and segment. The same transfer gives the exponent in (4a), with additive error $`o(V)`$, whenever $`V+d\ln(1/(n\rho))\le(\eta-\epsilon)Q`$ for a fixed $`\epsilon>0`$.

## Reading the degree and measure from two observed record distances

For changing fields, assume the hypotheses of (2) and $`q>\sqrt p`$. On a single uniformly sampled nonzero seed take $`T_1=\lfloor p^{1/3}\rfloor`$ and $`T_2=\lfloor p^{1/4}\rfloor`$. Let $`D_i`$ be the smallest distance from the starting phase vector at any of the times $`1,\ldots,T_i`$. These distances are positive since both horizons are below the period. Put $`L_i=\ln T_i`$, $`Z_i=\ln(1/(nD_i))`$. With probability tending to one $`Z_1>Z_2`$. The estimators defined there by

```math
 \widehat d=\frac{L_1-L_2}{Z_1-Z_2},\qquad
 \widehat H=\frac{L_2 Z_1-L_1 Z_2}{n(Z_1-Z_2)}
```

satisfy $`\widehat d/d=1+o_{\Pr}(V/Q)`$ and $`\widehat H/H\to1`$ in probability. Every input is a prime-field observation. The horizons use neither the degree nor the measure.

For each fixed $`\epsilon>0`$ test the radii solving $`V+d\ln(1/(n\rho))=L_i\pm\epsilon V`$. Both radii are below $`1/n`$ and above saturation for large marks because $`L_i`$ is a fixed fraction of $`Q`$ while $`V=o(Q)`$. At the smaller radius the first moment of (1) bounds the probability of any visit by $`\exp[-\epsilon V+o(V)]`$. At the larger radius the packing bound with $`k=1`$ bounds the probability of no visit by the same quantity, since quartering a radius costs $`d\ln4=o(V)`$. Restricting to nonzero seeds costs a factor at most $`p/(p-1)`$. Thus $`dZ_i=L_i-V+o_{\Pr}(V)`$ simultaneously. Subtract the two equations and use $`L_1-L_2\sim Q/12`$ to obtain the degree estimate. Inserting it into $`n\widehat H=L_2-\widehat d Z_2`$ proves the relative measure estimate. The use of $`D_i`$ here asks for one shrinking-target record on one orbit. The earlier quadratic and cubic precision measurements sample several independently chosen targets. [Earlier precision measurements](the-precision-of-polynomial-evaluation-on-the-original-prime-powers.md#testing-an-arbitrary-tuple-and-a-random-tuple)

## The probability of a return before its typical time

Put $`V=nH`$ in the changing-field hypotheses above. For a uniform seed, or for a seed uniform on any interval of at least $`p^\gamma`$ consecutive distinct nonzero orbit points with fixed $`\gamma>0`$, one has, uniformly in $`1\le T<q`$,

```math
          -\ln\Pr(\tau_{1/n}\le T)=(V-\ln T)_++o(V).                    \tag{5}
```

For example, when $`T=\lfloor e^{V/2}\rfloor<q`$, the fraction of seeds returning by that time is $`e^{-(1/2+o(1))V}`$. This determines the exponential cost even when the event has probability tending to zero.

It suffices first to treat $`T\le e^{2V}`$. Put $`a_s=x^s-1\ne0`$. At any individual lag the mean of $`\mathbf1_{B(1/n)}(a_s h)`$ lies between $`\exp[-(1+o(1))V]`$ and $`\exp[-(1-o(1))V]`$ for either seed law. For the segment this is (4), since multiplying the segment by $`a_s`$ preserves its length. Consequently $`\mathbb E N_h=T\exp[-V+o(V)]`$.

For fixed $`s`$, all but $`\exp(o(V))`$ of the $`t`$ in the horizon have

```math
       \mathbb E_{\rm field} F(a_s h) F(a_t h)
                         =(\mathbb E_{\rm field}F)^2 .
```

In fact each frequency contributing to $`F`$ is an evaluation of a signed polynomial of degree below $`n`$. A new relation $`a_s A(x)+a_t B(x)=0`$ between nonzero frequencies requires $`x^t=(B(x)-(x^s-1)A(x))/B(x)`$. The estimate for ratios with one extra scalar applies uniformly with that scalar equal to $`x^s-1`$, since the powers $`x^t`$ form a multiplicative progression. Outside its exceptional list, orthogonality retains precisely the product of the two constant coefficients. Under the segment law the expectation differs by at most $`O_\gamma(p^{-\eta})`$, since the product still has nonnegative Fourier coefficients summing to one. [Bound on the number of exceptional ratios](three-independent-smoothed-phase-records-at-the-original-width.md#a-bounded-height-product-estimate-uniform-in-the-extra-coordinate)

Both return indicators are bounded by their respective $`F`$ times $`e^{C/n}`$. Thus regular pairs cost $`\exp[-2V+o(V)]`$ and the exceptional pairs cost at most the single-lag probability. We obtain

```math
       \mathbb E N_h^2\le T^2 e^{-2V+o(V)}+T e^{-V+o(V)} .
```

Cauchy–Schwarz gives the lower probability bound of (5), and the first moment gives the upper. For $`T>e^{2V}`$ use monotonicity and the estimate at $`\lfloor e^{2V}\rfloor`$.

The two convergences in (2) also hold under every segment seed law just described. The first-moment argument transfers as above. To control too few visits when $`T<p^{\gamma/2}`$, divide the seed segment of length $`L`$ into successive groups of $`T`$ starts. The cell proof of (1) gives $`\Pr(N_h<k)\le k/[T v(1/(4n))]+T/L`$. For larger $`T<q`$, (4) with exponent $`\gamma/2`$ bounds the visit count pointwise for each nonzero starting seed, taking its own forward orbit segment and its own center. These estimates also give the first-return upper bound by testing a horizon $`e^{(1+\epsilon)V}`$ when it lies below the period.

Here is the corresponding early-return estimate at finer resolution. For fixed $`\theta\ge0`$ set $`\rho=n^{-1}\exp(-\theta V/d)`$ and $`W=(1+\theta)V`$. With either seed law in (5),

```math
             -\ln\Pr(\tau_\rho\le T)=(W-\ln T)_++o(V)
                         \qquad (1\le T\lt q).                           \tag{6}
```

We use the ball estimate $`v(c\rho)=e^{-W+o(V)}`$ for each fixed $`c>0`$, from the preceding packing argument. To control rare pairs take $`T\le e^{2W}`$. Add independent circle noise in each of the $`2n`$ difference coordinates at lags $`s,t`$, with density proportional to $`\cos^{2m}(\pi z)`$, where $`m=\lceil K W/\rho^2\rceil`$ for a sufficiently large fixed $`K`$. This positive density is a Fourier polynomial of degree $`m`$. Its normalizing integral is at least $`c/\sqrt m`$ by integration on a short interval at zero. The inequality $`\cos(\pi z)\le e^{-c z^2}`$ on $`|z|\le1/2`$ gives probability at most $`C n\sqrt m\,e^{-c m\rho^2}`$ that any coordinate moves by more than $`\rho`$. This is at most $`e^{-3W}`$ for large fixed $`K`$, since $`\ln(n\sqrt m)=o(W)`$ as $`d\to\infty`$. Bounded degrees are excluded by $`H\to0`$ and finiteness at bounded degree and measure.

For fixed $`s`$, outside $`e^{o(V)}`$ further lags the two perturbed difference records are exactly independent under the uniform field seed. Indeed their mixed Fourier comparisons have the same form $`a_s A(x)+a_t B(x)=0`$ as above, now with coefficient one-norm at most $`nm`$. Every evaluated coefficient polynomial has total logarithmic height at most $`d\ln(nm)+nH=O_\theta(V)`$. The arithmetic bound on exceptional ratios applies in this larger range. Both records have the same one-record law since $`a_s,a_t\ne0`$. Outside the noise error, an original difference in $`B(4\rho)`$ gives a perturbed vector within $`5\rho`$ of zero in the maximum circle norm. The single perturbed probability for this last event is at most $`v(6\rho)+e^{-3W}`$. Independence therefore bounds the field probability of a joint original hit at radius $`4\rho`$ by $`e^{-2W+o(V)}`$ for every regular pair. [Bounded-height estimate and Fourier factorization](three-independent-smoothed-phase-records-at-the-original-width.md#exact-factorization-of-whole-observed-records)

To transfer this upper bound to a segment, use the normalized autocorrelation $`G=\mathbf1_{B(2\rho)}*\mathbf1_{-B(2\rho)}/v(2\rho)`$. It is bounded by the indicator of $`B(4\rho)`$. On $`B(\rho)`$ it is at least $`v(\rho)/v(2\rho)=e^{-o(V)}`$, since the defining intersection contains a translate of $`B(\rho)`$. The Fourier coefficients of $`G(a_s h)G(a_t h)`$ are nonnegative and sum to one. Its segment mean is therefore at most its field mean plus $`O_\gamma(p^{-\eta})`$, which is negligible. The single-lag mass under either seed law is $`e^{-W+o(V)}`$ by the same autocorrelation upper and lower bounds as for (4). Thus the second-moment argument for (5) goes through with $`W`$ in place of $`V`$, including the truncation when $`T>e^{2W}`$. This proves (6).
