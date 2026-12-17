# Monotonicity of the actual score product relative to the modular unit

For the monic minimal polynomial $`P`$ of a nontorsion algebraic unit, put $`d=\deg P`$ and let $`P^{[m]}`$ have the $`m`$th powers of its roots, with multiplicity. Write

~~~math
 G_m=\min_P 2^d\lVert P^{[m]}\rVert_1,\qquad
 s_m=\frac{\log G_m}{m},\qquad H_*=\inf_P\log M(P).
~~~

The coefficient norm sums absolute values. Set $`q=e^{-t}`$ for $`t>0`$, let $`h(v)=-\log(1-e^{-v})`$, and define the following sums over positive odd indices.

~~~math
 D(t)=\sum_{m\ {\rm odd}}h(mt),\qquad
 R(t)=\frac{\sum_{m\ {\rm odd}}s_m h(mt)}{D(t)} .
~~~

The denominator is the negative logarithm of the odd-part product $`q^{1/24}\eta(z)/\eta(2z)`$, where $`z=it/(2\pi)`$. After removing the initial power of $`q`$ and raising to the 24th power one gets the level-two modular unit $`\Delta(z)/\Delta(2z)`$. The numerator is the negative logarithm of the product with the **actual unrestricted scores** $`s_m`$ as exponents. [Discriminant quotient and Fricke identity](fricke-averages-at-prime-orders-and-a-concavity-test-for-a-positive-gap.md#proof)

**Theorem.** $`R'(t)>0`$ for every $`t>0`$, and

~~~math
 \lim_{t\downarrow0}R(t)=H_*,\qquad \lim_{t\to\infty}R(t)=s_1 .
~~~

The ordering holds separately at every score threshold $`0<\theta\le s_1`$. Retain the odd $`m`$ with $`s_m\ge\theta`$ and put

~~~math
 R_\theta(t)=\frac{\sum_{m\ {\rm retained}}h(mt)}{D(t)} .
~~~

This ratio is identically one if all the parts survive. After a first omission $`M`$, its derivative is strictly positive at every height and its endpoint limits are zero and one. There is a unique height $`t_\theta`$ where the product retains half the logarithm of the modular benchmark.

## Why the unknown coefficients cannot reverse the ordering

For a competitor of degree $`d`$ and log measure $`H`$, its log score at width $`m`$ lies between $`mH+d\log2`$ and $`mH+2d\log2`$. The lower bound follows by Jensen's inequality and the upper bound by multiplying the norms of the linear factors. Testing each fixed competitor shows $`s_m\to H_*`$. Testing the optimizer at $`M`$ gives $`s_j\le s_M`$ for every $`j\ge2M`$. Thus every odd index below the first omission $`M`$ survives and every survivor is below $`2M`$. Also $`s_m\le s_1`$ at every width and $`s_1>H_*`$ by the degree term in the lower bound. [Score comparison](three-heights-recover-the-size-of-ordinary-subset-sums-at-the-same-width.md#proof-of-the-estimates-at-the-given-width)

For any positive summable log-convex weights $`w_m`$, the weighted mean of an increasing observable $`\psi`$ on retained indices is at most its mean on omitted indices, provided both absolute first moments are finite. The difference has the sign of

~~~math
 \sum_{s\ {\rm retained},\,m\ {\rm omitted}}w_s w_m[\psi(m)-\psi(s)] ,
~~~

where the means are subtracted in the order omitted minus retained. For an inverted pair $`M\le m<s<2M`$, pair its summand with the one at

~~~math
                     (s',m')=(s-(M+1),\,m+(M+1)).
~~~

The new indices are odd, $`1\le s'<M`$, and $`m'>2M`$. Since $`s'<m<s<m'`$ with the sum preserved, log-convexity gives $`w_{s'}w_{m'}\ge w_s w_m`$. Also $`\psi(m')-\psi(s')\ge\psi(s)-\psi(m)`$. This pairing is injective. For strictly increasing $`\psi`$, unpaired terms with $`s=1`$ and $`m>4M`$ give strict inequality.

Take $`w_m=h(mt)`$. These weights are log-convex in $`m`$ since $`h(v)=\sum_{k\ge1}e^{-kv}/k`$ and positive sums of exponentials are log-convex by Hölder's inequality. Differentiation gives

~~~math
 D(t)^2R_\theta'(t)=
 \sum_{s\ {\rm retained},\,m\ {\rm omitted}}w_s w_m(a_m-a_s),\qquad
 a_m=-\partial_t\log w_m=\frac{m}{(e^{mt}-1)h(mt)} .
~~~

The observable $`a_m`$ is strictly increasing. Indeed

~~~math
 g(v)=(e^v-1)h(v)=\sum_{k\ge1}\frac{1-e^{-kv}}{k(k+1)}
~~~

is strictly concave with $`g(0)=0`$. Hence $`v/g(v)`$ is strictly increasing, and $`a_m=(mt)/[t g(mt)]`$. This proves the derivative inequality. All differentiated sums converge absolutely locally in $`t`$.

At zero, $`D(t)\sim\zeta(2)/(2t)`$ by an odd-index Riemann sum for the decreasing integrable $`h`$. Every fixed finite set contributes only $`O(1+|\log t|)`$. At infinity the first part dominates. These facts give the limits of $`R_\theta`$ and, by $`s_m\to H_*`$, those of $`R`$. Integrating the threshold indicators gives $`R(t)=\int_0^{s_1}R_\theta(t)\,d\theta`$. Locally one can differentiate under the integral since $`|R_\theta'|\le2\sum_m|\partial_t w_m|/D(t)`$. Every threshold in the positive-length interval $`(H_*,s_1)`$ has a finite selector containing one. Therefore $`R'(t)>0`$.

## The scale and slope of the transition

Let $`a>0`$ be the unique solution of

~~~math
            \int_0^a h(v)\,dv=\tfrac12\int_0^\infty h(v)\,dv
                              =\frac{\pi^2}{12}.
~~~

Uniformly over selectors with a late first omission,

~~~math
                 a/2-o(1)\le M t_\theta\le a+o(1)
                         \qquad(M\to\infty).
~~~

At $`t=u/M`$ the shares contributed by all odd $`m<M`$ and all odd $`m<2M`$ tend respectively to the integrals of $`h`$ through $`u`$ and $`2u`$, divided by $`\zeta(2)`$. These bracket the retained share. The logarithmic singularity at zero is integrable, so monotone integral bounds justify the Riemann sums. If the number of extra survivors above $`M`$ is $`o(M)`$, their share tends to zero for each fixed $`u>0`$, and $`M t_\theta\to a`$. This hypothesis holds as the threshold decreases to an unattained infimum. [Survivor estimate, equation (1)](../2026-12-16/where-the-odd-index-score-selector-ends-in-a-moving-window.md)

For each compact interval $`I\subset(0,\infty)`$ of positive length and all sufficiently large $`M`$ we have the uniform slope bound

~~~math
                      tR_\theta'(t)\asymp_I 1\qquad(Mt\in I).
~~~

For the lower bound retain the unpaired terms with $`M/4\le s\le M/2`$ and $`4M\le m\le5M`$. There are at least a constant times $`M^2`$ such pairs. Both weights have positive lower bounds depending only on $`I`$, and $`a_m-a_s\gg_I M`$ by strict increase and compactness applied to $`v/g(v)`$. The denominator $`D(t)^2`$ is $`O_I(M^2)`$. For the upper bound use $`|R_\theta'|\le2\sum_{m\ {\rm odd}}m/(e^{mt}-1)/D(t)\ll 1/t`$ by integral comparison. Consequently $`tR'(t)`$ bounds from below, up to a constant depending only on $`I`$, the length of the set of thresholds whose first omission satisfies $`Mt\in I`$, for all sufficiently small $`t`$.

## The sharp benchmark at level 31

Let $`c_j=(G_{64j^6}/1024)\bmod 2`$ and use the positive $`j`$ prime to 31 as the ambient parts. The bit selects which parts survive. If the degree-ten benchmark persists, all survive and their product to the 24th power, times $`q^{-30}`$, is $`\Delta(z)/\Delta(31z)`$. After a first omission $`M`$, all eligible parts below $`M`$ survive and every survivor is below $`(17/6)^{1/6}M<6M/5`$. [Benchmark parity](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md) · [Bound on the transition](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

Group inverted pairs $`s>m`$ by their sum $`v=s+m`$. Each group has fewer than $`M/5`$ pairs, since $`M<s<6M/5`$. Choose distinct replacement pairs $`(j,v-j)`$ within the group, with $`1\le j\le J=\lfloor M/2\rfloor`$ and $`31\nmid j(v-j)`$. At most $`\lfloor J/31\rfloor+\lceil J/31\rceil`$ choices are forbidden. This leaves at least $`29(M-1)/62-1>M/5`$ choices for $`M\ge6`$. For $`M\le5`$ there is no inversion. The small part survives and $`v-j>3M/2`$ is omitted. Each replacement therefore spreads the endpoints strictly with the sum preserved. Pairs with first entry one and sufficiently large second entry remain unpaired. The ratio of the actual logarithmic sum to $`\sum_{31\nmid m}h(mt)`$ is consequently either identically one or strictly increasing from zero to one.

A late first omission can look arbitrarily close to the modular benchmark at any fixed positive height. At heights of order $`1/M`$ its effect on the logarithmic share is of order one. For the positive-gap question the missing estimate is a uniform positive lower bound on the unthresholded $`R(t)`$ as $`t\downarrow0`$. The strict radial inequality gives an upper bound on $`H_*`$ at each positive height.

## A uniform lower bound for the derivative of the log odds

For either selector after a first omission, the transition has a slope bound at **every** height, even when the retained share is very small or very close to one.

~~~math
 \frac{d}{dt}\log\frac{R_\theta(t)}{1-R_\theta(t)}\ge M/32
 \quad\text{on odd indices},\qquad
 \frac{d}{dt}\log\frac{R_{31}(t)}{1-R_{31}(t)}\ge M/6
 \quad\text{at level 31}.
~~~

Here $`R_{31}`$ denotes the logarithmic share in the preceding section. Thus the interval during which the share increases from $`1/4`$ to $`3/4`$ has length at most $`32\log(9)/M`$ and $`6\log(9)/M`$, respectively.

Write $`E_T,E_S`$ for expectations under the weights $`w_m`$ on omitted and retained indices. The derivative in question is $`E_Ta_m-E_Sa_m`$. Treating $`m`$ as real, $`da_m/dm\ge1/2`$. To see this, give $`k\ge1`$ probability $`1/[k(k+1)]`$, so $`g(v)`$ is the mean of $`1-e^{-kv}`$. For $`y\ge0`$,

~~~math
 1-(1+y)e^{-y}-\tfrac12(1-e^{-y})^2=e^{-y}(\sinh y-y)\ge0 .
~~~

Averaging and using Jensen gives $`g-vg'\ge g^2/2`$. Differentiating $`a_m`$ gives the claim. The ordering argument, applied to $`a_m-m/2`$, now gives a lower bound $`(E_Tm-E_Sm)/2`$ for the log-odds derivative.

On the odd indices, $`M\ge3`$. Pair every odd $`j<M`$ with $`2M-j`$. The lower member survives, the higher one has no larger weight, and the middle index $`M`$ is omitted. Hence $`E_Sm\le M`$. If $`tM\ge1`$, at least half the weight below $`M`$ is at $`j\le M/2`$, since the weights decrease. For these indices $`w_{2M-j}\le e^{-tM}w_j`$ by the exponential series for $`h`$. The retained weight is at most twice the weight below $`M`$. Thus $`M-E_Sm\ge(1-e^{-1})M/8>M/16`$, while $`E_Tm\ge M`$.

If $`tM\le1`$, each missing index $`j`$ in $`[M,2M)`$ has a distinct missing partner $`j+M+1>2M`$. Log-convexity gives

~~~math
 \frac{w_{j+M+1}}{w_j}\ge\frac{h((2M+1)t)}{h(Mt)}\ge\frac1{13}.
~~~

Indeed $`|h'(v)|\le1/v`$ implies that the two kernel values differ by at most $`\log(2+1/M)<1`$, and the smaller exceeds $`e^{-7/3}>1/12`$. Thus at least $`1/14`$ of the omitted weight is above $`2M`$. This yields $`E_Tm-M\ge M/14`$.

At level 31 suppose $`M\ge2`$ (the first part survives). The retained weighted mean is at most the unweighted mean since the weights decrease. Below $`M`$, deleting multiples of 31 removes at most $`1/31`$ of $`\sum_{j<M}(M-j)`$, by grouping in blocks ending at a multiple of 31. Above $`M`$ there are at most $`\ell=\lceil6M/5\rceil-1-M\le(M-1)/5`$ possible extra indices and their total excess above $`M`$ is at most $`\ell(\ell+1)/2`$. Consequently

~~~math
 \sum_{s\ {\rm retained}}(M-s)\ge (M-1)\left(\frac{15M}{31}-\frac{M+4}{50}\right),
 \qquad |S|\le 6(M-1)/5 .
~~~

Dividing gives $`M-E_Sm\ge M/3`$ for $`M\ge2`$. Every omitted index is at least $`M`$, which proves the level-31 derivative bound.

## How a local estimate would give a finite cutoff

At a single prescribed real height it would suffice to bound $`R_{31}'(t)\le B R_{31}(t)(1-R_{31}(t))`$ with an independently known $`B`$. The modular benchmark satisfies this inequality with both sides zero. In the finite case the theorem forces $`M\le6B`$. The odd threshold version gives $`M\le32B`$.

One can also formulate a cutoff directly in a complex neighborhood of one height, without differentiating the retained share. For either selector subtract the actual logarithmic sum from the full sum and call the difference

~~~math
                  L(z)=\sum_{m\ {\rm omitted}}\sum_{k\ge1}e^{-kmz}/k,
                  \qquad \Re z>0 .
~~~

Fix a real $`t_0>0`$ and $`0<r<t_0`$. Suppose some known $`C\ge0`$ gives $`\Re L(z)\ge-C L(t_0)`$ on $`|z-t_0|<r`$. If there is a first omission, then

~~~math
                          M\le \frac{2(1+C)}r .
~~~

Indeed $`-L'(t_0)\ge M L(t_0)>0`$ by the positive coefficients. The function $`F=L+C L(t_0)`$ has nonnegative real part on the disk. The map $`(F-F(t_0))/(F+F(t_0))`$ sends it into the unit disk and vanishes at its center. Schwarz's lemma gives $`|F'(t_0)|\le2F(t_0)/r`$. This proves the bound. In the full case $`L=0`$ throughout. Positivity of $`L`$ on the real axis follows from the coefficients. The required lower bound on a complex disk relative to the central value remains open for the score selector. An absolute approximation error on a compact disk can be tiny when $`M`$ is large and does not give this relative estimate.
