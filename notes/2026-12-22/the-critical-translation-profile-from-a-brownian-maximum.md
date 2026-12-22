# The critical translation profile from a Brownian maximum

We determine the width of the transition between detecting the first power and losing the ability to detect an interior power, in the real-conjugate setting of the [visible-position series](two-adjacent-powers-at-the-critical-sample-size.md). The square of the small endpoint entropy in the [finite bound](tilting-the-prefix-to-keep-a-bit-detectable.md#a-finite-estimate) appears in the location of the transition itself.

## Statement in the prime cycle

Put $a=\ln2$. Suppose nontorsion units $\beta$ of degree $d$ have log Mahler measure $H\to0$ and a conjugate $e^{-h}$ with $h/H\to1$. Use lengths $n$ with $d\ln(6n)=o(nH)$, and either $x=\beta$ or a reduction at an $n$-bit prime. The latter has order at least $n$ eventually. These are conditional statements, applicable in particular if Salem numbers approach one.

For fixed $\delta>0$ retain positions $1,\ldots,n-1$ independently at probability $q=(1+\delta)H/a$. With the sites $A$ known, let $`\mu_A`$ be the law of a fair binary subset sum and put

~~~math
        D_j=\mathbb E_A\|\mu_A-\tau_{x^j}\mu_A\|_{\rm TV}.
~~~

Let $`B_s`$ be standard Brownian motion and $R$ the almost surely unique time of the maximum of $`B_s-s`$ over $s\ge0$. For every fixed $s>0$,

~~~math
   \boxed{\displaystyle
       \lim_{\delta\downarrow0}\ \lim_{H\to0}
       D_{\lfloor as/(\delta^2 H)\rfloor}
                         =\Pr(R>s).}                                \tag{1}
~~~

The inner limit is along any sequence as stated. The same holds for the information in **bits** on adding a forced bit at that power, with the sites revealed. In particular the first bit's conditional entropy in bits given the observation tends to $e=\delta/(1+\delta)$ in the inner limit. At the index in (1), $jq e^2\to s$ in the two limits.

Both limits matter. We get a scale of order $1/(H\delta^2)$ in this regime. There is no uniform assertion here for arbitrary joint rates of approach, or for units with general contracting conjugates.

## The random series and its largest shortage of sites

For a locally finite set $\mathcal T\subset(0,\infty)$ of times use independent fair bits $`b_u`$ and write

~~~math
 \nu_{\mathcal T}=\mathcal L\left(\sum_{u\in\mathcal T} b_u e^{-u}
                                  \,\middle|\,\mathcal T\right),
       \qquad N(v)=|\mathcal T\cap(0,v]|.
~~~

Write $\mathcal H(\mathcal T)$ for differential entropy in nats. For fixed $S>0$, $`|\theta|\le1/2`$, use a Poisson process of intensity

~~~math
    t_\theta(v)=\frac{1+\delta+\theta\delta\,1_{\{v\le aS/\delta^2\}}}{a}.
~~~

All estimates below take $`0<\delta<1/8`$. Define

~~~math
   M=\sup_{v\ge0}(v-aN(v)),\qquad
   M^+=\sup_{v\ge0}((1+\delta^2)v-aN(v)).
~~~

We will use the joint convergence

~~~math
 \left(\frac{\delta M}a,\frac{\delta M^+}a,
           -\frac{\delta\mathcal H(\mathcal T)}a\right)
             \ \Longrightarrow\ (Z_\theta,Z_\theta,Z_\theta),
 \quad
 Z_\theta=\sup_{s\ge0}\{B_s-s-\theta\min(s,S)\},                      \tag{2}
~~~

with convergence of the expectations. In the coupling by adding or deleting the extra points of intensity $`|\theta|\delta/a`$ on the initial interval, (2) holds jointly with the process at $\theta=0$ and with the **same** Brownian path.

### The two maxima

On writing $v=as/\delta^2$, the process $\delta(v-aN(v))/a$ has mean $-s-\theta\min(s,S)$. Its centered independent increments converge to Brownian increments by the Poisson central limit theorem. For clarity, the centered increment has the form $-\delta(X-\lambda)$, where $X$ is Poisson and $\delta^2\lambda\to\Delta s$. Expanding its characteristic exponent gives the centered Gaussian limit of variance $\Delta s$. The additional points in the coupling have centered fluctuations tending to zero on each compact interval by the second moment maximal inequality.

On a time interval of length $\ell$ in the $s$ coordinate, the centered fourth moment is $O(\ell^2+\delta^2\ell)$ by the Poisson fourth moment formula. Doob's inequality and a union bound on a mesh of step $\ell$ thus give probability $`O_K((\ell+\delta^2)/\epsilon^4)`$ that any centered oscillation from a left mesh endpoint exceeds $\epsilon$ on $[0,K]$. Approximation by finite grids proves the convergence of the compact maxima, including the extra drift $\delta s$ for the second maximum.

Both drifts are at most $-3s/8$. For any sufficiently small fixed $c>0$, the centered process $`X_s`$ has $`\mathbb E\exp(cX_s)\le\exp(2c^2s)`$ by the Poisson formula. The maximal inequality for the exponential submartingale gives

~~~math
  \Pr\{\sup_{l\le s\le l+1}(X_s-3s/8)>u\}
       \le \exp(2c^2(l+1)-3cl/8-cu)
                   \qquad(l=0,1,\ldots,\ u\ge0).
~~~

This controls the tails in both time and height. It proves the first two claims of (2) and $`\delta\,\mathbb E(M^+-M)/a\to0`$.

### Upper bound on the density norm

We show that $`\nu_{\mathcal T}`$ has an $L^2$ density $f$, and

~~~math
             \mathbb E\ln\|f\|_2^2\le
                        \mathbb E M^+ + O(\ln(1/\delta)).            \tag{3}
~~~

Let $Y,Y'$ be two draws from $`\nu_{\mathcal T}`$ using independent bits and the same times. For $b\ge0$ and $\epsilon>0$,

~~~math
             \Pr(M^+\le b,\ |Y-Y'|\le\epsilon)
                        \ll \epsilon e^b/\delta^2.                   \tag{4}
~~~

To see this, sum over the first site where the bits differ. Use the Poisson insertion formula, which integrates over a new point $v$ against $`t_\theta(v)\,dv`$ and takes the expectation over the other points. On a bounded interval this follows by conditioning on the Poisson count and distinguishing one of the independent points. Apply it first for the distinguished point in a bounded interval, conditioning on the outside, and then increase the interval.

Fix the other points and their gaps, including the interval before the first point. In the gap after $k$ points, the probability of agreeing on the preceding bits is $2^{-k}$. The later bits and the sign at the new point give a difference of the form $w\pm e^{-v}$ with $w$ fixed as $v$ runs through the gap. Immediately before the new point we must have $(1+\delta^2)v\le b+ak$. The length on which the difference can have magnitude at most $\epsilon$ is at most $2\epsilon\exp((b+ak)/(1+\delta^2))$ by the derivative. The intensity is bounded. Summing over $k\ge0$ gives (4), since the geometric ratio is $\exp(-a\delta^2/(1+\delta^2))$.

Apply (4) at dyadic widths to the squared norms of the [dyadic averages of the measure](two-adjacent-powers-at-the-critical-sample-size.md#a-series-with-visible-positions). Those norms increase and their increments come from orthogonal differences. This gives the density and $`\mathbb E[1_{\{M^+\le b\}}\|f\|_2^2]\ll e^b/\delta^2`$. Set $K=\lceil M^+\rceil$. Conditional Jensen on each value of $K$ gives

~~~math
              \mathbb E\ln\|f\|_2^2
               \le \mathbb E K+\mathsf H(K)+O(\ln(1/\delta)).
~~~

The entropy of $K$ is $O(\ln(1/\delta))$ by the geometric bound with mean $O(1/\delta)$, proving (3). The negative part of the log norm is integrable since the support interval has integrable length $`\sum_{u\in\mathcal T}e^{-u}`$.

### Entropy on the same paths

Jensen gives $`-\mathcal H\le\ln\|f\|_2^2`$. For a lower bound on $-\mathcal H$, cutting the series at $v$ covers its support by $2^{N(v)}$ intervals each of length $`e^{-v}W_v`$, where

~~~math
                   W_v=\sum_{u\in\mathcal T,\ u>v}e^{v-u}.
~~~

Consequently $`-\mathcal H\ge v-aN(v)-\ln^+ W_v`$. At every deterministic cut $`\mathbb E W_v`$ is bounded absolutely.

Take the maximum over a fixed finite grid in the scaled variable $s$ including zero. After multiplication by $\delta/a$ the expected cost of all $`\ln^+ W_v`$ there tends to zero. Hence $`\limsup\mathbb E[\delta(M+\mathcal H)_+/a]`$ is at most the difference between the expected Brownian maximum and the expected maximum on this grid, with the specified drift. Exhaust the half-line with finer grids to get zero. By (3) and the first two parts of (2), the opposite positive part tends to zero as well. We have proved the useful stronger estimate

~~~math
                    \delta\,\mathbb E|M+\mathcal H|\to0 .             \tag{5}
~~~

This proves (2), also for the coupled processes.

## From the maximum to the information of a single bit

Take the base process $\theta=0$. Let $J(\mathcal T,v)$ be the mutual information in nats about an independent fair bit on adding its contribution $b e^{-v}$ to a sample of $`\nu_{\mathcal T}`$, at fixed sites. This is the increase of differential entropy. It lies in $[0,a]$ and decreases when more sites are added, by data processing. Put

~~~math
     Q_\delta(S)=\int_0^S J(\mathcal T,as/\delta^2)\,\frac{ds}{a}.
~~~

We claim this integral records the time of the maximum, jointly with the underlying path. More precisely, let $`R_\delta`$ be the time in the $s$ coordinate where the base maximum is reached, using left limits just before jumps. Almost surely the maximum occurs at a finite time by the drift. The compact grid approximation above gives joint convergence of $`R_\delta`$ to $R$ and of the coupled maxima in (2). Indeed the limit path is continuous and has a unique maximizing time, so outside any neighborhood of that time there is a strictly positive loss on a compact interval. The same exponential tail bound controls maxima beyond it. Uniqueness follows by comparing maxima on two disjoint closed intervals with rational endpoints separated by a positive gap. Conditional on the paths within each interval relative to their starting points and the path up to the end of the first interval, the intervening Gaussian increment has a continuous law. Distinct maximizing times would give a tie of this kind.

We prove

~~~math
       \mathbb E|Q_\delta(S)-\min(R_\delta,S)|\longrightarrow0.       \tag{6}
~~~

Write $`L_\theta=\delta\mathcal H(\mathcal T_\theta)/a`$ in the Poisson coupling. For $`0<\theta<1/2`$ add the extra points to the base process. The total entropy gain is at most the sum of the gains with each point added separately. Taking the conditional mean over the extra points gives

~~~math
            Q_\delta(S)\ge
               \mathbb E\left[\frac{L_\theta-L_0}{\theta}
                                          \,\middle|\,\mathcal T\right].
~~~

The normalizing factor comes from $`(\delta/a)(\theta\delta/a)\,dv=\theta\,ds/a`$. In the other direction start with the lower intensity process and add the missing points to reach the base. The total gain is at least the sum of the gains from putting each of these points back last. By the insertion formula for the added process the remaining list in each such comparison has the base law. Hence

~~~math
            \mathbb E Q_\delta(S)
                          \le\mathbb E\frac{L_0-L_{-\theta}}\theta .
~~~

By (2) and (5), in the first bound the difference quotient converges jointly with $`R_\delta`$ to $`(Z_0-Z_\theta)/\theta`$ and $R$, with uniform integrability. As $\theta\downarrow0$ this limiting quotient tends almost surely to $\min(R,S)$. Indeed the perturbation of the path is $-\theta\min(s,S)$, and the maximizing times tend to the unique maximizer at zero perturbation. Evaluating at the old and new maximizers sandwiches the quotient. The quotient from the negative side has the same limit, and both are bounded by $S$.

By conditional Jensen, the expectation of $`(\min(R_\delta,S)-Q_\delta(S))_+`$ is at most the corresponding expectation with the first difference quotient in place of $`Q_\delta(S)`$. First send $\delta$ and then $\theta$ to zero. This gives zero. The upper bound on the mean using the negative perturbation gives the other positive part, proving (6).

## From information to variation

For every fixed $S>0$, (6) implies

~~~math
     \mathbb E\int_0^S
           \left|J(\mathcal T,as/\delta^2)/a-1_{\{s\lt R_\delta\}}\right|
                         ds\longrightarrow0 .                       \tag{7}
~~~

Indeed partition the interval into finitely many equal pieces. On each piece disjoint from $`R_\delta`$ in its interior, the indicator is constant, so the integral of the absolute difference equals the absolute difference of the integrals. Use (6) at the endpoints. The one possible remaining piece costs at most its length. Refine the partition after the limit.

For each site list, the variation $V(\mathcal T,v)$ of the law and its translate by $e^{-v}$ satisfies

~~~math
           J(\mathcal T,v)/a\le V(\mathcal T,v)
                                \le\sqrt{2J(\mathcal T,v)}
~~~

by the binary entropy chord and Pinsker. Therefore (7) holds with $V$ replacing $J/a$, by Cauchy–Schwarz on the part after $`R_\delta`$ and the lower bound before it.

The expectations of both functions are nonincreasing in $v$. To increase $v$ by $b>0$, divide the sum and the translation by $e^{-b}$. The times after $b$ give a fresh base process and the earlier sites add independent noise. Also, $R$ has no atom at any fixed $s\ge0$. The independent Brownian increments immediately to the right almost surely exceed the linear drift somewhere in every interval. For example the probability that $`B_u-u\le0`$ for all $0\le u\le\epsilon$ is at most $`\Pr(\max_{u\le\epsilon} B_u\le\epsilon)=2\Phi(\sqrt\epsilon)-1`$ by reflection, with $\Phi$ the standard normal distribution function. Send $\epsilon$ to zero.

Take expectations in (7) and use the differences of integrals on intervals to the left and right of each $s>0$. Monotonicity and continuity of the limiting tail give

~~~math
 \lim_{\delta\downarrow0}\mathbb E V(\mathcal T,as/\delta^2)
    =\lim_{\delta\downarrow0}\mathbb E J(\mathcal T,as/\delta^2)/a
    =\Pr(R>s).                                                       \tag{8}
~~~

This step from averages to individual translations uses monotonicity only after averaging over the sites.

## Returning to deterministic powers in a finite sum

Fix $\delta>0$ and a scaled position $v>0$. For the finite experiment first sample all positions on $[0,N)$, apart from a target $i$ at which a fresh bit is forced. Take $N/n\to1$. Denote the expected information in nats and the expected variation at $i$ by $`J_{i,N}`$ and $`V_{i,N}`$. We show that whenever $hi\to v$,

~~~math
       J_{i,n}\longrightarrow\mathbb E J(\mathcal T,v),\qquad
       V_{i,n}\longrightarrow\mathbb E V(\mathcal T,v).               \tag{9}
~~~

Here $\mathcal T$ has constant intensity $t=(1+\delta)/a$. For $N$ slightly larger than $n$ we use the unit, or use the same norm comparison, since $NH+O(d\ln(6N))=o(n)$. The prefix posterior argument in the [visible-position proof](two-adjacent-powers-at-the-critical-sample-size.md#a-fixed-number-of-random-sites-in-front-of-the-noise) consequently holds for these lengths too.

Take any scaled interval $I$ with closure inside $(0,K)$ for fixed $K$. For the moment sample **all** the positions with no forcing, and condition on the total output and the sites. For every sampled site with $hi\in I$ compute the absolute value of twice the posterior bit probability minus one and add these values. The expectation is

~~~math
             q\sum_{hi\in I} V_{i,N}
                    \longrightarrow t\int_I\mathbb E V(\mathcal T,u)\,du.
~~~

Indeed conditional on each fixed count in the prefix $[0,K/h)$ the posterior vector of all its bits converges jointly with the sites by the cited proof. Taking marginal probabilities is continuous and the limiting site process avoids the boundary of $I$. The prefix counts have bounded second moments, so we can remove the count restriction. The insertion formula gives the integral on the right. Using $a$ minus binary entropy in nats at each posterior gives the identical averaged assertion for $J$. Both limiting integrands are continuous, by translation continuity of the almost sure $L^1$ density at this fixed rate. For information, the integrand for two densities $f,g$ is the integral of $`(f+g)(a-h_{\rm bin}(f/(f+g)))/2`$ with $`h_{\rm bin}`$ in nats. This functional is continuous under $L^1$ convergence by continuity of the summand at nonnegative pairs, including zero, and the bound $a(f+g)/2$.

For small fixed $\eta>0$ set $D=\lceil 2\eta/h\rceil$. Compare a forced site $i$ on $[0,n)$ with all targets $l$ with $hl\in(v-\eta,v-\eta/2)$ on $[0,n-D)$. Eventually $l\le i$ and $i-l\le D$, so after aligning the target there are fewer available noise sites on each side. Thus the shorter-word averages upper bound each of the desired quantities. For a lower bound take $hl\in(v+\eta/2,v+\eta)$ on $[0,n+D)$. These lengths are asymptotic to $n$. Letting $\eta$ decrease to zero proves (9) by continuity of the limiting averages. The convention in (1) changes availability at only two sites at cost at most $2q$ in expected variation or information in bits. This proves (1) by (8). The endpoint entropy claim follows from [equation (5) for the first bit](two-adjacent-powers-at-the-critical-sample-size.md#how-the-finite-experiment-recovers-the-limit).

## Explicit form of the curve

For $\phi$ the standard normal density,

~~~math
          \Pr(R>s)=2(1+s)\Phi(-\sqrt s)-2\sqrt s\,\phi(\sqrt s)
                      \sim \frac{4\phi(\sqrt s)}{s^{3/2}}
                          \qquad(s\to\infty).                        \tag{10}
~~~

In fact, conditional on the path up to $s$, the chance of a later maximum is $e^{-2b}$ where $b$ is the distance below the running maximum. This follows by stopping the martingale $`\exp(2(B_u-u))`$ at level $b$ of the drifted path or at a deterministic time and sending that time to infinity. By reversal of the increments on $[0,s]$, the distance has the law of $`\max_{u\le s}(B_u+u)`$. Its distribution function on $b\ge0$ is

~~~math
           \Phi((b-s)/\sqrt s)-e^{2b}\Phi((-b-s)/\sqrt s).
~~~

Indeed for drift zero the density at $`z<b`$ with maximum at most $b$ is the difference of the centered normal densities of variance $s$ at $z$ and $2b-z$, by reflection. Weight by $\exp(z-s/2)$ for drift one, as follows by multiplying the Gaussian likelihood ratios on finite time partitions and using continuity of paths. Integrating gives the formula. Integrate that distribution function against $`2e^{-2b}\,db`$ and integrate by parts to get (10). The asymptotic follows by three integrations by parts of the Gaussian tail.

Thus in the indicated iterated limits the exponent in the tail is $-s/2+o(s)$, with $s$ the limiting value of $jq e^2$. This identifies what can be obtained from the dependence on position if the real-conjugate sequence exists. It does not establish existence of such a sequence.

## Prediction from counts on one mask

There is a stronger statement than the mean in (1). For a given mask find a position $`l_*`$ maximizing

~~~math
              H l-a\,|A\cap[1,l)|,\qquad 1\le l\le n ,
~~~

using the smallest maximizer in a tie. Compare this position to the tested index $j=\lfloor as/(\delta^2 H)\rfloor$. Then

~~~math
 \boxed{\displaystyle
   \lim_{\delta\downarrow0}\ \lim_{H\to0}
     \mathbb E_A\left|
          \|\mu_A-\tau_{x^j}\mu_A\|_{\rm TV}-1_{\{l_*>j\}}
                       \right|=0.}                                  \tag{11}
~~~

Only the counts of selected sites in prefixes and the scale $H$ enter this prediction. In particular the individual distances at any fixed number of scaled positions jointly approach the indicators of being to the left of **one common random time**.

First prove the analogue of (11) for the Poisson process. Abbreviate $`V_s=V(\mathcal T,as/\delta^2)`$. We already know the integrated form (7) and convergence of the expectations at each $s>0$. To control the joint law with the time of maximum, let $u$ be uniform on $[0,\eta]$, independently. Prepend a fresh piece of the Poisson process of length $au/\delta^2$, shifting all original sites and the test point to the right by that amount. The new list $\mathcal T'$ has the base law for each $u$. For its test at $s+u$ we have $`V'_{s+u}\le V_s`$ by independent addition after rescaling. Whenever the new maximum is attained after the added piece, its time $`R_\delta'`$ is $`u+R_\delta`$, since on the shifted part the process of heights changes by a common constant. Thus

~~~math
   \mathbb E[(1-V_s)1_{\{R_\delta>s\}}]
    \le \frac1\eta\int_s^{s+\eta}
        \mathbb E|V_v-1_{\{R_\delta>v\}}|\,dv
                    +\Pr(R_\delta\le\eta).
~~~

Take the limits first in $\delta$ then in $\eta$, obtaining zero by (7) and absence of an atom of $R$ at zero. The other half of the absolute error tends to zero too by convergence of the means.

For fixed $\delta>0$ we have joint convergence of the rescaled sites, the two possible real outputs, and $`\delta^2 H l_*/a`$ to their Poisson counterparts with maximizer $`R_\delta`$. On bounded intervals of $Hl$ the sites converge by the geometric gaps, and the outputs converge by truncation at the real conjugate with $h/H\to1$. The maximum on a bounded interval is read off just before the arrivals or at the right endpoint, with ties having limiting probability zero. For the tail let $`N_l=|A\cap[1,l)|`$. For small enough fixed $c>0$ depending on $\delta$,

~~~math
   \exp(c(H l-aN_l))
~~~

is a nonnegative supermartingale in $l$, since the one-step mean multiplier is $e^{cH}(1-q+qe^{-ca})\le e^{-c\delta H/2}$ for all small $H$. Starting at $l=\lceil K/H\rceil$, the maximal inequality bounds the probability of a later nonnegative height by $`O_\delta(e^{-c\delta K/2})`$. This proves the required tightness. Also $`R_\delta`$ has no atom at $s>0$ since it is attained at an arrival having a continuous distribution.

Finally include the indicator of $`l_*>j`$ in both joint observation laws, which already contain the sites. Restricting both laws to this event gives finite measures of equal mass converging weakly to the restrictions at $`R_\delta>s`$. Their variation distance is precisely the expected conditional distance multiplied inside the expectation by the indicator. The same holds for the complementary event. Lower semicontinuity of variation for both pairs, together with convergence of their sum by (9), gives convergence of both terms. This transfers the Poisson absolute error to the finite reading. The norm comparison gives exactly the same conditional variations in the prime cycle. This proves (11).
