# Fair binary perturbations on a sparse list of sites

## Retaining one random bit in each short interval

Minimize the number of binary sums on the first $n$ powers over $n^3$-bit primes $p$ and multipliers $x$ of order at least $n^3$. At any such input use

~~~math
 \begin{aligned}
    A_v&=\sum_{j=0}^{v-1}\{0,x^j\},\quad A=A_n,\quad
       S_v=\ln|A_v|,\quad S=S_n,\quad s=r(n)=S/n,\quad Z=2S-S_{2n},
    \\ B(u)&=|A+uA|,\qquad
    M(u)=\max_{t\in\mathbb F_p}\#\{(a,b)\in A^2:a+ub=t\}.
 \end{aligned}
~~~

Take $n$ sufficiently large and $s$ sufficiently small. This time use **independent fair bits**, so a sum is sampled according to its number of representations. We can fix almost all the bits in advance.

Let $1\le q\le n$ be an integer. Take any list $J\subseteq[0,n)\cap\mathbb Z$ meeting every interval of $q$ consecutive sites in the word, and write

~~~math
               Y=\sum_{j\in J}\epsilon_j x^j
~~~

with independent fair bits $`\epsilon_j`$. Other sites may be fixed to any values by adjusting the center $z$. For every $`z\in\mathbb F_p`$ and $`w\in(A-A)\setminus\{0\}`$, use the log ratio

~~~math
               R_J(z,w)=\mathbb E\ln\frac{B(z+wY)}{B(z)}.
~~~

The expectation weights all $`2^{|J|}`$ subsets equally. It can be replaced throughout the comparison below by the expectation of the positive part of the log ratio.

Take the [winning algebraic unit](dividing-a-list-of-dilates-at-several-powers-of-the-multiplier.md#a-direction-estimate-at-every-intervening-width) $\alpha$ reducing to $x$. Write $P$ for its minimal polynomial, $d=\deg P$, $H=\ln M(P)$ for its log Mahler measure, $X=S-nH$ and $`i=\lfloor\log_2 n\rfloor`$.

**Theorem.** For some absolute $\eta>0$,

~~~math
 \begin{aligned}
    0\le 2S-\ln B(z)-R_J(z,w)
        &\le \mathbb E\ln M(z+wY)
        \\ &\ll s^\eta Z+d\ln(2q)+qH
                    +\frac{\ln i}{i}X+\frac{S}{i^2}.
 \end{aligned}                                                        \tag{1}
~~~

The last two errors, including the cost of using the actual marked irreducible polynomial, are [summable over the mesh](#the-comparison-over-all-lengths) after normalization by $S$. In particular the Abel comparison with coefficient one holds for the expected log ratio on any such list with

~~~math
                \ln(2q)\le s^{-\rho},\qquad qs\le s^{2\rho}Z           \tag{2}
~~~

for a sufficiently small absolute $\rho>0$. A single residue class modulo $\lfloor s^{-1-\rho}\rfloor$ is enough. In this case the number of random bits is $O(s^\rho S)$, even though the log support size is $S$. We will also obtain a tail estimate at the [selected endpoints](#the-exceptional-fraction-at-selected-endpoints).

## A small ball at one embedding

Take a complex number $\beta$ with $`a=|\ln|\beta||\le1/4`$. Set

~~~math
     \lambda=\ln^+|\beta|,\qquad
     k=\min(n,1/a),\qquad V=\sum_{j\in J}\epsilon_j\beta^j ,
~~~

with $1/0=\infty$ and $\ln^+ t=\ln\max(1,t)$ also at zero. Suppose $u,v$ are complex, $v\ne0$, and $`|v|\le C_0 k e^{n\lambda}`$ for a fixed absolute $`C_0\ge2`$. Set

~~~math
        D=\left(n\lambda+\tfrac12\ln k+\ln|v|
                                  -\ln^+|u+vV|\right)_+ .
~~~

Uniformly,

~~~math
     \Pr(D\ge t)\le C\exp\left(-\frac{ct}{1+\ln(2q)+qa}\right)
                     \qquad(t\ge0),                                  \tag{3}
~~~

with positive absolute constants depending only on $`C_0`$. Indeed for $t>0$ the event is empty unless $`t\le2n\lambda+\tfrac32\ln k+\ln C_0`$, and requires

~~~math
                    |V+u/v|\le e^{n\lambda}\sqrt{k}\,e^{-t}.
~~~

On the $\lfloor k\rfloor$ sites nearest the larger end in modulus, all powers have modulus at least $e^{n\lambda-1}$. If $k\ge4q$ there are $\gg k/q$ retained sites there. By taking real or imaginary parts and complementing some bits, we have a projection with $\gg k/q$ independent positive coefficients at least $e^{n\lambda-1}/\sqrt2$, after conditioning on all unused bits. An interval shorter than this minimum coefficient contains only an antichain of subsets. Its probability is $O(\sqrt{q/k})$ by the central binomial bound, since the expected number of family members in a random maximal chain is at most one. Covering the projected interval therefore gives

~~~math
            \Pr(D\ge t)\ll \sqrt q\,(e^{-t}+k^{-1/2}).                 \tag{4}
~~~

For $`k<4q`$ this holds trivially. For $`t\le 4\ln k+4\ln C_0`$ it implies (3). Indeed $`k^{-1/2}\le C_0^{1/2}e^{-t/8}`$ in this range. For $t\gg\ln(2q)$ absorb the prefactor by weakening the exponent, and for smaller $t$ increase the constant in (3).

For larger $t$ the event requires $\lambda=a>0$ and $t\le4n a$. Assume $`t>C_1(1+qa)`$ with $`C_1`$ sufficiently large since otherwise (3) is already trivial. In the final $\lfloor t/(8a)\rfloor$ sites, choose retained sites separated by at least $\lceil\ln(3)/a\rceil$. Taking the first available site and repeating after the required gap gives $\gg t/(1+qa)$ such sites, by the interval assumption. The moduli are at least $e^{n\lambda-t/8}$ and grow by factors of at least three. Conditional on everything else, distinct sums differ by at least half the least modulus by looking at the largest differing term. Thus the disk of the required radius contains at most one sum since $`2\sqrt k e^{-t}<e^{-t/8}/2`$. This proves (3).

## From the embedding bounds to lines in the prime cycle

Use $K=\mathbb Q(\alpha)$ with all embeddings $\sigma$ counted separately. Let $`a_\sigma,\lambda_\sigma,k_\sigma`$ denote the quantities in (3) for $\beta=\sigma\alpha$. We have

~~~math
       \sum_\sigma \lambda_\sigma=H,\qquad
       \sum_\sigma a_\sigma=2H,\qquad a_\sigma\le H\le s .
~~~

These follow from the unit property and the [ordinary minimum bounds](dividing-a-list-of-dilates-at-several-powers-of-the-multiplier.md#a-direction-estimate-at-every-intervening-width). The same bounds give, for an absolute $\eta>0$ which we may decrease,

~~~math
              d\ll e=s^\eta Z,\qquad
         0\le\ln M(u)-(2S-\ln B(u))\ll e .                            \tag{5}
~~~

Here the lower estimate is averaging and the upper follows by adding a largest fiber to representatives of all outputs and using the doubling bound.

Lift $w$ by a signed word $\tilde w$ at $\alpha$. For slopes $u=z+wy$ with $y\in A$ and $`2S-\ln B(u)>C_2 e`$, the [height and difference argument](the-abel-sum-from-perturbing-one-slope-by-a-binary-word.md#the-high-moment-on-the-prime-cycle) supplies lifts $`\beta_u`$ satisfying

~~~math
           \beta_u=\theta+\tilde w\tilde y,\qquad
           H_K(1,\beta_u)\le \ln B(u)-S+O(e).
~~~

Here $`C_2`$ is a sufficiently large absolute constant and $\tilde y$ is the binary lift at $\alpha$. A common $\theta\in K$ is obtained by fixing any one such slope, since differences of lifts agree with $\tilde w$ times differences of the binary lifts. If there is no such slope, (1) follows from (5) directly. The height is the logarithmic height times the field degree. Its finite-place terms are nonnegative.

In (3) take $u=\sigma\theta$, $v=\sigma\tilde w$. The signed representation and the sum of a geometric progression give $`|v|\le C_0 k_\sigma e^{n\lambda_\sigma}`$, and $v\ne0$ since $w\ne0$. Define $`D_\sigma`$ by the same random bits at every embedding. Because $\tilde w$ is a nonzero algebraic integer, $`\sum_\sigma\ln|\sigma\tilde w|\ge0`$, including any negative summands. Put $`Q=\tfrac12\sum_\sigma\ln k_\sigma`$. On the exceptional slopes,

~~~math
        \ln B(z+wY)-S\ge nH+Q-\sum_\sigma D_\sigma-O(e).
~~~

On all the other slopes (5) bounds $\ln M$ by $O(e)$. Therefore for every realization,

~~~math
 \boxed{\displaystyle
       \ln M(z+wY)\le (X-Q)_++C e+\sum_\sigma D_\sigma .}              \tag{6}
~~~

Writing $L=d(1+\ln(2q))+2qH$, (3) yields

~~~math
      \Pr\left(\sum_\sigma D_\sigma\ge t\right)
                                 \le C e^{-ct/L}\qquad(t\ge0).         \tag{7}
~~~

Indeed $L$ is the sum of the denominator scales in (3). Exponentiate a sufficiently small constant times the normalized sum and apply convexity with these scales as weights. Each expectation is bounded by integrating (3). No independence across embeddings is needed.

## The ordinary count and the radial lengths

We now bound $X-Q$ using the minimal polynomial itself. Take the $d$ by $n$ integral matrix of remainders of the powers modulo $P$ in the power basis. It starts with the identity. The log binary count $S$ is at most the log volume of its image of the unit cube plus $d\ln2$. Indeed disjoint translates of the half-open unit cell centered at the distinct remainders lie inside a translate of the doubled image. The volume of the image is the sum of the absolute maximal minors. Passing from remainder coordinates to the embedding rows $(1,\sigma\alpha,\ldots,(\sigma\alpha)^{n-1})$ multiplies each minor by a determinant of modulus $`\sqrt{|\mathop{\rm disc}P|}\ge1`$. By Cauchy–Schwarz, Cauchy–Binet and the row norm bound on the resulting Gram determinant,

~~~math
      S\le d\ln2+\tfrac12\ln\binom nd+
           \tfrac12\sum_\sigma\ln\left(\sum_{j\lt n}|\sigma\alpha|^{2j}\right)
         \le nH+Q+O(d\ln(2n/d)).
~~~

On the other hand Jensen's inequality gives

~~~math
      2Q\ge-\sum_\sigma\ln(a_\sigma+1/n)
               \ge d\ln\frac{d}{2H+d/n}\ge d\ln d ,
~~~

since $`2H+d/n<1`$ by (5) for sufficiently small $s$.

If $`d<n/i^8`$, then $d\ln(2n/d)\ll S/i^2$ since $s\gg i^{-3}$ by the [ordinary degree bound](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units) and the corresponding comparison on doubling intervals. Otherwise $\ln d\gg i$ and $\ln(2n/d)\ll\ln i$. If also $`Q<X`$, then $d\ll X/i$. Thus

~~~math
          (X-Q)_+\ll X\frac{\ln i}{i}+\frac S{i^2}.                   \tag{8}
~~~

This proves (1) by (6) and (7). The same estimates apply to the positive part of the log ratio inside the expectation since it lies between the log ratio and $2S-\ln B(z)$.

## The comparison over all lengths

Use the [subdivision into left endpoints](the-abel-sum-from-perturbing-one-slope-by-a-binary-word.md#recovering-the-rate-drops). At $N=2^i$ take $`s_i=r(N)`$, $`L_i`$ the least power of two at least $`s_i^{-\beta}`$ capped at $N$, $`h=N/L_i`$ and $n=N+jh$, $`0\le j<L_i`$. Take $\rho>0$ sufficiently small compared with $\eta$ and $\beta$ sufficiently small compared with both. At each endpoint take any winner, $q,J$ as in (2) and any allowed $w$. Use $z=x^h$, or any center in [the short perturbation estimate (3)](the-abel-sum-from-perturbing-one-slope-by-a-binary-word.md#a-short-perturbation-and-a-full-perturbation) with exponent decreased to $\rho$. Thus $`\ln B(z)=S_{n+h}+O(s^{2\rho}Z)`$. Define

~~~math
        W_i=\sum_{j=0}^{L_i-1}
          \left(\frac{R_J(z,w)-S(1-h/n)}{S(1+h/n)}\right)_+ .
~~~

The claim about the admissible spacing in (2) follows from $1\le d\ll s^\eta Z$, $s\gg i^{-3}$, and $`\rho<\eta/4`$. Namely $q=\lfloor s^{-1-\rho}\rfloor$ is eventually at most $n$, and $q s\le s^{-\rho}\le s^{2\rho}Z$ on the small-rate tail.

For all sufficiently large $I$ with $`s_I`$ sufficiently small there is an absolute $\gamma>0$ such that

~~~math
     \boxed{\displaystyle
      \sum_{i\ge I}\left|W_i-\ln(s_i/s_{i+1})\right|\ll s_I^\gamma .}  \tag{9}
~~~

We detail the error involving the actual measure $H$, which is needed even when the optimizing recurrence has other nontorsion factors.

Write $`g_*`$ for the nonincreasing majorant and $`P_i`$ for the errors in the [comparison (10)](a-poisson-integral-of-the-multiplicative-spectrum-and-the-abel-sum.md#the-poisson-kernel-and-the-short-interval), with exponent $\delta\le2\rho$ small enough there. Set $`B_i^*=\ln(g_*(2^i)/g_*(2^{i+1}))`$. Thus $`\sum_{i\le m} B_i^*\ll\ln(2m)`$ on starting sufficiently late, by the degree bound. Choose $`v=2^{i+a_i}`$ with $`a_i=\lceil 3\log_2 i\rceil+2`$. At this width $\alpha$ is a trial in the minimum over units, giving by [embedding norm packing](stable-degrees-on-long-intervals-of-the-ordinary-minimum.md#measuring-all-small-degrees)

~~~math
          v r(v)\le vH+d\ln(1+2v).
~~~

Since $d\ll S$ and $v\ge n i^3$,

~~~math
 \frac X S=1-H/s\le\ln(s/r(v))+O(i^{-2})
      \le\sum_{j=i}^{i+a_i-1} B_j^*+O(P_{i+a_i}+i^{-2}).             \tag{10}
~~~

Here $`s\le g_*(2^i)`$ and $`\ln(g_*(v)/r(v))\ll P_{i+a_i}`$.

Multiply by $`L_i\ln i/i`$ and sum. For each $j$ the number of contributing indices $i$ is $O(\ln j)$, with $i\asymp j$. Since $`L_i\ll i^{3\beta}`$, the sum of the terms from $`B_j^*`$ is

~~~math
             \ll \sum_{j\ge I}j^{3\beta-1}(\ln j)^2 B_j^*
             \ll I^{3\beta-1}(\ln I)^3 .
~~~

The second bound follows by doubling the index $j$ and using its partial sum bound. The $P$ terms are summable with a power saving by the cited majorant estimate since $`i+a_i`$ increases strictly, and the contributions of $`L_i/i^2`$ sum to $O(I^{3\beta-1})$. All these bounds are $`O(s_I^\gamma)`$ for some $\gamma>0$ by $`s_I\gg I^{-3}`$.

The remaining normalized error in (1) is $O(s^{2\rho}Z/S)$ by (2) and (5), bounded by $`O(P_i)`$ as in the [proof of (10) for the uniform support law](the-abel-sum-from-perturbing-one-slope-by-a-binary-word.md#recovering-the-rate-drops). Its tail after multiplying by $`L_i`$ is $`O(s_I^{\delta-\beta})`$ for $`\beta<\delta`$. Thus we may replace that proof's statistic by $`R_J(z,w)`$ throughout, proving (9). As a result,

~~~math
    \sum_{i\ge I}W_i t^{i-I}
        =(1-t)\sum_{i\ge I}\ln(s_I/s_{i+1})t^{i-I}
                               +E_I(t),\qquad |t|<1,\qquad
                   \sum_{l\ge0}|[t^l]E_I|\ll s_I^\gamma .
~~~

In particular bounding the left side even on a sequence of real radii tending to one would suffice for uniform growth by positivity.

## The exceptional fraction at selected endpoints

Under failure of uniform growth one may use the [stable intervals](stable-degrees-on-long-intervals-of-the-ordinary-minimum.md#a-choice-of-endpoints) while requiring also $Z/S\gg i^{-2}$ at their initial endpoints. In the proof there, discard terms with $`a_{i,j}/s<i^{-2}`$ in the loss sum (2). The discarded mass per stage is at most $`i^{-2}\sum_j h/n\le i^{-2}`$, so the remaining mass at good stages is still infinite. Choose the endpoints as there among the retained terms. The [overlap estimate (11)](the-shift-of-an-overlap-at-every-short-scale.md#endpoints-with-arbitrarily-small-relative-losses-over-three-doublings) gives $`Z\sim n a_{i,j}`$ at each winner. The [single nontorsion factor (4)](stable-degrees-on-long-intervals-of-the-ordinary-minimum.md#one-simple-nontorsion-factor-at-every-winner) gives $`H=H_G`$ for the ordinary optimizing gcd and hence $X\ll Z$ by the [native estimates](dividing-a-list-of-dilates-at-several-powers-of-the-multiplier.md#a-direction-estimate-at-every-intervening-width).

Here the small-degree case of (8) cannot occur since $Z\ll S-nH\le d\ln(1+2n)$ by $`S_{2n}\ge2nH`$ and packing. The lower bound on $`S_{2n}`$ uses the [all-width measure estimate before (5)](stable-degrees-on-long-intervals-of-the-ordinary-minimum.md#one-simple-nontorsion-factor-at-every-winner). Therefore $`(X-Q)_+\ll Z\ln i/i\ll s^{2\rho}Z`$, taking $`\rho<1/12`$. In (7), $L\ll s^{2\rho}Z$ by (2). Consequently

~~~math
      \boxed{\displaystyle
       \Pr\big(\ln M(z+wY)\ge C s^{2\rho} Z+t\big)
             \le C\exp\left(-\frac{ct}{d\ln(2q)+qH}\right)
                         \qquad(t\ge0).}                              \tag{11}
~~~

For example, at $z=x^n$ and $q=\lfloor s^{-1-\rho}\rfloor$, with any one residue class retained, the probability that $B(z+wY)\le e^{Z/2}B(z)$ is at most $C\exp(-c s^{-2\rho})$. The [larger exponent for uniform distinct readings](the-abel-sum-from-perturbing-one-slope-by-a-binary-word.md#a-moment-on-every-translate) comes from a different counting law. The restriction here concerns fair subsets of a prescribed sparse list. We do not prove the opposite bound needed to exclude such endpoints.
