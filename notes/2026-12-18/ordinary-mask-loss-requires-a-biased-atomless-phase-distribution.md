# Ordinary mask loss requires a biased atomless phase distribution

We bound the contribution of each limiting phase distribution to the ordinary binary collision integral. All atoms can be removed from the part that might cause a deficit. Their locations need not be rational and the number of atoms in the limit need not be finite.

Use the [critical moment and support assumptions](near-zero-phase-patterns-and-binary-masks-with-bounded-amplitudes.md) for any list $g_1,\dots,g_N\in\mathbb F_p$ with $p\to\infty$ through primes. Thus $a\to0$, $M=aN\to\infty$, $L=\ln2$ and, for uniform $\xi\in\mathbb F_p$,

~~~math
  y_i=y_i(\xi)=\xi g_i/p\pmod1,\qquad
  \ln\mathbb E_\xi\exp\left(a\sum_i\cos(2\pi y_i)\right)=o(M).         \tag{1}
~~~

On any set of at most $2M$ sites the log number of sums with digits in $[-B,B]\cap\mathbb Z$ is at most $M+o(M)$ for each fixed $B$. These hypotheses hold for powers of the multiplier in the [small critical value case with the large coefficient](all-bounded-sums-on-every-sparse-mask-at-the-critical-width.md). For a uniform mask $I$ of $s=\lfloor M/L\rfloor$ sites put

~~~math
        \mu_\xi=\frac1N\sum_i\delta_{y_i(\xi)},\qquad
        \lambda_{\xi,I}=\frac1s\sum_{i\in I}\delta_{y_i(\xi)} .
~~~

Set $f(y)=1+\cos(2\pi y)$. The ordinary fair binary collision probability on $I$ is

~~~math
                     q(I)=2^{-s}\mathbb E_\xi\prod_{i\in I}f(y_i).
~~~

## What a loss forces

Suppose for some $\epsilon>0$ the event $M+\ln q(I)\ge\epsilon M$ has probability bounded below along a subsequence. Then along a further subsequence there are limiting distributions $\mu,\lambda$ of the full and sampled phases. The two have **exactly the same atomic part** $\eta$. Write

~~~math
   \mu=\eta+b\rho,\qquad \lambda=\eta+b\psi,\qquad
      b=1-\eta(\mathbb T)>0 ,
~~~

where $\rho,\psi$ are atomless probabilities on $\mathbb T=\mathbb R/\mathbb Z$. They need not have densities with respect to length. Define

~~~math
   c=\int\cos(2\pi y)\,d\rho(y),\qquad
   r=\sup_{k\ge1}\left|\int e^{2\pi\mathrm i k y}\,d\rho(y)\right| .
~~~

Then $0<c\le r<1$ and, with $D$ denoting relative entropy,

~~~math
 \boxed{\begin{aligned}
   L\epsilon
    &+\int \ln\frac2{f(y)}\,d\eta(y)
      + b D\left(\psi\,\middle\Vert\,\frac{f\rho}{1+c}\right)
      + bL(r-c)
    \\ &\hspace{35mm}\le b\big(\ln(1+c)-Lc\big).
 \end{aligned}}                                                     \tag{2}
~~~

In particular $b$ is bounded below and $c$ stays away from both zero and one by amounts depending only on $\epsilon$. If every subsequential limit of the full distributions $\mu_\xi$ is a sum of atoms and a multiple of Haar measure, ordinary masks reach the sharp threshold. More generally, it suffices that the atomless component of each such limit, when present, have nonpositive first cosine coefficient. The test concerns the full list without any mask.

We also prove a hybrid result. At the critical mask size one can take $\lfloor M\rfloor$ positions with ordinary digits, leaving only the rest to receive [bounded random amplitudes](near-zero-phase-patterns-and-binary-masks-with-bounded-amplitudes.md#the-optimal-size-with-public-amplitudes).

## Counting locations of atoms

Write $`\|y\|`$ for distance to zero in turns. Fix $z\in\mathbb T$. For fixed $\delta,\tau>0$ there is $0<\delta'<\delta$ such that eventually no set of $\ge\tau M$ sites admits **all** binary labellings by frequencies with

~~~math
           \|y_i-z\|\le\delta'\quad\text{on label zero},\qquad
           \|y_i-z\|\ge\delta\quad\text{on label one}.                 \tag{3}
~~~

Indeed subtract the frequency for the all-zero labelling from each witnessing frequency. Their differences would shatter the same set with distances to zero at most $2\delta'$ and at least $\delta-\delta'$ respectively. Use the [packing and shattering lemma](near-zero-phase-patterns-and-binary-masks-with-bounded-amplitudes.md#from-sparse-sum-counts-to-uniform-sampling-of-phase-neighborhoods) with outer radius $\delta/2$.

**Sampling.** If $I$ is uniform of size $s'\asymp M$, for fixed $\delta,\gamma>0$ there is $0<\lambda_0<\delta$ such that with probability tending to one, for every frequency and center,

~~~math
 \begin{aligned}
    \lambda_{\xi,I}(\overline B(z,\lambda_0))
                    &\le\mu_\xi(\overline B(z,\delta))+\gamma,
    \\ \mu_\xi(\overline B(z,\lambda_0))
                    &\le\lambda_{\xi,I}(\overline B(z,\delta))+\gamma .
 \end{aligned}                                                       \tag{4}
~~~

Here the empirical measure uses the actual size $s'$. For a fixed center the [two-sample argument for (10)](near-zero-phase-patterns-and-binary-masks-with-bounded-amplitudes.md#from-sparse-sum-counts-to-uniform-sampling-of-phase-neighborhoods) works unchanged by (3). It requires only $s'\asymp M$ and $s'/N\to0$. For the second inequality, if the population has too many small values compared to the sample at the larger radius, with conditional probability at least $1/2$ the second disjoint sample still gives an excess of at least $\gamma/2$. Exchange the roles in the random split bound there. The radii from (3) work uniformly in the center. First use outer radius $\delta/2$, then use a fixed finite net of centers with mesh less than half the resulting inner radius, halving the inner radius once more.

Use (4) for a countable sequence of $\delta,\gamma$ decreasing to zero, imposing slowly more tests as $M$ grows. On the resulting events of probability tending to one every joint weak limit of the two empirical measures, even at mask-dependent frequencies, has the same atoms. Indeed use the lower limit for an open inner ball and upper limit for the closed outer ball, then shrink the latter to a point.

**Covering the indices.** Fix a finite list of distinct centers $z_1,\ldots,z_h$, pairwise disjoint closed neighborhoods of radius $\delta>0$, and small fixed $\gamma,\omega>0$. There is a fixed $`\delta_*>0`$ and, for all sufficiently large terms, a predetermined list of at most $e^{\omega M}$ assignments of labels $0,1,\ldots,h$ to the $N$ indices with the following property. For every frequency, some assignment labels all sites within $`\delta_*`$ of $z_j$ by $j$ and no site outside its $\delta$-neighborhood by $j$, for all $j$, with a total of at most $\gamma N$ exceptions. Label zero means unassigned.

It suffices to prove the statement for one center with error and log count divided by $h$. Combine the assignments and resolve label conflicts in any fixed order. Outside the exceptional sets no conflict is possible.

For one center, take a large fixed integer $D_0$ and a small $\tau>0$. Choose radii $\delta=\delta_0>\cdots>\delta_{D_0}>0$ by (3) so each successive pair admits no shattered set of $\lceil\tau M\rceil$ sites. For each frequency choose a pair with at most $N/D_0$ sites in the open gap. Label by membership in the inner closed ball of that pair. Use $`\delta_*=\delta_{D_0}`$.

We show that the resulting binary vectors have a Hamming net of radius $\gamma N$ and size at most $e^{\omega M}$. Otherwise choose $\lceil e^{\omega M}\rceil$ vectors separated by more than $\gamma N$. Fix one frequency and pair for each. Sample $m=\lceil A M\rceil$ sites with replacement, with $A$ sufficiently large in terms of $\gamma,\omega$. All selected vectors have distinct restrictions with probability tending to one, by the union bound on coincidence probabilities at most $(1-\gamma)^m$. The expected fraction of selected vectors with more than $2m/D_0$ sampled sites in their gap tends to zero by the binomial variance estimate. Thus at least half of the vectors have distinct restrictions and at most $2m/D_0$ gap positions in some sample.

On such a sample the number of possibilities for these restrictions is at most

~~~math
       D_0\left(\sum_{j\le 2m/D_0}\binom mj\right)
             \left(\sum_{j\le \lceil\tau M\rceil}\binom mj\right).
~~~

Indeed specify the pair and the gap positions, which are outside the inner ball. Apply the binary Sauer–Shelah bound to the remaining sites by (3), since repetitions cannot increase the shattering dimension. For the fixed $A$, take $D_0$ large then $\tau$ small to make this less than $e^{\omega M/2}$ for all large terms. This contradiction proves the net bound by maximal separation.

## The probability cost for the full word

Give probability measures on the circle the weak topology, metrized by any compatible distance. For any $\mu=\eta+b\rho$ with atomic part $\eta$ and atomless remainder $b\rho$ as above, define $br=0$ if $b=0$. Then

~~~math
     \lim_{h\downarrow0}\limsup
     \frac1M\ln\Pr_\xi\{\mathrm{dist}(\mu_\xi,\mu)\lt h\}
                        \le -\eta(\mathbb T)-br .                      \tag{5}
~~~

The inner limit superior is along the given lists. We use that for each fixed positive integer $k$ and **any prescribed** $t_i\in\mathbb T$,

~~~math
        \mathbb E_\xi\exp\left(a\sum_i\cos(2\pi(k y_i-t_i))\right)
                                                     \le e^{o(M)}.
~~~

Expansion in the two exponentials of the angles gives nonnegative coefficients before inserting the shifts. Only zero readings survive integration. Dropping the resulting unit phases gives the unshifted integral, equal to that of (1) since $p>k$ eventually.

Fix $\gamma,\omega>0$. Choose finitely many atoms $z_j$ omitting total atomic mass at most $\gamma$. Choose $k$ and $t$ so the integral of $\cos(2\pi(k y-t))$ against $b\rho$ is at least $br-\gamma$. On the labels from the covering argument put $t_i=kz_j$ if labelled $j$, and $t_i=t$ otherwise. Take $\delta$ sufficiently small that the cosine on each correctly labelled site is at least $1-\gamma$.

For $\mu_\xi$ sufficiently close to $\mu$, the average cosine with all shifts $t$ is at least its $\mu$-integral minus $\gamma$. For each atom the proportion within the inner radius is at least its mass minus $\gamma$ divided by the number of chosen atoms, by the lower bound on open balls. Switching to the listed labels gains, up to $O(\gamma)$ in the average, at least

~~~math
                \sum_j\eta(\{z_j\})(1-\cos(2\pi(k z_j-t))).
~~~

Indeed on the chosen balls the cosine with the old shift differs by at most $2\pi k\delta$ from its value at the center, so take $2\pi k\delta\le\gamma$. Elsewhere a correct change costs at most $\gamma$, and the exceptional sites cost at most $2\gamma$ in the average. The new average is therefore at least $\eta(\mathbb T)+br-O(\gamma)$. For an empty list just use the constant shift. The exponential estimate and the union bound over at most $e^{\omega M}$ assignments prove (5) on letting $\gamma,\omega\downarrow0$.

This estimate adds the full mass of the atoms to the harmonic bound for the remainder. Merely taking the largest harmonic of the original distribution can miss this sum.

## The distribution on the sampled sites

For a fixed frequency and continuous real $v$ on the circle, the [elementary symmetric mean bound](one-doubling-step-and-the-fourth-moment-of-an-ordinary-mask.md#why-four-copies-suffice) gives

~~~math
              \mathbb E_I e^{s\int v\,d\lambda_{\xi,I}}
                     \le \left(\int e^v\,d\mu_\xi\right)^s .
~~~

For small neighborhoods of given $\mu,\lambda$, Markov's inequality thus costs $s$ times $`\int v\,d\lambda-\ln\int e^v\,d\mu`$ in negative log probability, up to an arbitrarily small multiple of $s$ as the neighborhoods shrink. The supremum over $v$ is $D(\lambda\Vert\mu)$. Indeed Jensen after changing measure gives the upper bound, and truncations of the log density approach equality, taking value tending to minus infinity on its zero set. A singular part gives an infinite supremum by taking arbitrarily large values on a null set. Bounded measurable tests here can be approximated in $L^1(\mu+\lambda)$ by continuous tests with the same bound, by regularity.

Restrict the expectation in the collision integral to the mask events enforcing (4), with probability tending to one. The positive probability hypothesis in the statement implies

~~~math
 \liminf\frac1M\ln\mathbb E_{I,\xi}
       \left[\mathbf1_{\mathrm{event\ in\ }(4)}
                                   \prod_{i\in I} f(y_i)\right]\ge\epsilon
~~~

along the selected subsequence. There exists a joint limit $\mu,\lambda$ with

~~~math
     L\epsilon\le\int\ln f\,d\lambda
                      -D(\lambda\Vert\mu)-L(\eta(\mathbb T)+br).       \tag{6}
~~~

For detail, cover the compact space of pairs of probability measures by finitely many sets of diameter at most $1/j$ for each positive integer $j$. Let $j$ grow slowly so the log count is $o(M)$. Keep a set giving the largest contribution, choose a pair from this contribution and pass to a convergent subsequence. All pairs retained approach that limit and (4) gives identical atoms. Use (5) for the full distribution and the preceding sample bound conditionally, with any fixed $v$. Bound the integrand using $\ln(f+\delta)$ in place of $\ln f$. Let $\delta\downarrow0$ and take the supremum over $v$ to get (6), using $s/M\to1/L$.

If $b=0$ the right side of (6) is nonpositive. Otherwise the relative entropy equals $b D(\psi\Vert\rho)$, since the atomic and atomless parts are mutually singular. The identity

~~~math
   \int \ln f\,d\psi -D(\psi\Vert\rho)
           =\ln(1+c)-D\left(\psi\,\middle\Vert\,\frac{f\rho}{1+c}\right)
~~~

now gives (2). Here $1+c>0$ since the zero set of $f$ is a singleton. In particular $\ln(1+c)>Lr\ge L|c|$, proving the asserted restrictions. When the obstruction fails, $-\ln q(I)=M+o(M)$ in probability, since $-\ln q(I)\le sL$. The entire mask profile then follows from the [one-size criterion](one-doubling-step-and-the-fourth-moment-of-an-ordinary-mask.md#quantitative-comparison).

## Keeping ordinary bits on a prescribed proportion

Take the first $s$ sites in a uniform permutation. On the first $\lfloor v M\rfloor$ use ordinary fair bits, for fixed $0<v<1/L$. On the rest choose independent uniform amplitudes in $`\{1,\ldots,B\}`$, revealed before the independent fair binary choices. Write $q_B$ for the collision probability at the fixed permutation and amplitudes. For every fixed $\epsilon>0$, for all sufficiently large fixed $B$, with probability tending to one,

~~~math
     M+\ln q_B\le M\left(\epsilon+
                    \max_{0\le x\le1}\{v\ln(1+x)-x\}\right).          \tag{7}
~~~

In particular the maximum is zero at $v=1$. This gives the claimed threshold to any fixed tolerance with the first $\lfloor M\rfloor$ ordinary. The coefficient cap gives the matching upper bound on log support, and monotonicity and the one-bit bound extend the conclusion to the other initial sizes through $2M$, continuing with bounded amplitudes.

To prove (7), a failure for unbounded fixed $B$ would allow selection of a sequence with $B\to\infty$ slowly and probability at least $e^{-o(M)}$ of failure **on the good mask events** in (4) for both groups. Indeed at each offending fixed $B$ the failure probability has positive upper limit, so first impose the two good events, then take $M$ sufficiently large compared to the negative log of this lower bound. Averaging over the amplitudes replaces $f$ on the second group by

~~~math
            f_B(y)=1+\frac1B\sum_{j=1}^B\cos(2\pi j y).
~~~

It is bounded by two and tends to one uniformly outside every neighborhood of zero. If the empirical measure on the second group tends to $\lambda'$, its average of $\ln f_B$ therefore has upper limit at most $`L\lambda'(\{0\})`$. Use shrinking closed balls after taking the upper limit. By (4) this mass is $`\eta(\{0\})`$.

Repeat the compactness argument for triples. Use the sampling cost just on the first group, whose marginal is uniform regardless of the second group. The resulting upper bound on the normalized log expectation of $2^s q_B$ on the good events is

~~~math
 \begin{aligned}
       &v\left(\int\ln f\,d\eta+b\ln(1+c)\right)
           +(1/L-v)L\eta(\{0\})-\eta(\mathbb T)-br
       \\ &\hspace{25mm}\le b\big(v\ln(1+c)-r\big).
 \end{aligned}
~~~

For $b=0$ use zero for terms involving the atomless distribution. For $c\le0$ the bound is nonpositive, and otherwise use $r\ge c$. This contradicts the lower bound from the selected sequence and proves (7).

For all ordinary digits $v=1/L$, the maximum in (7) is positive. The atomic cost and relative entropy in (2) restrict which continuous biases could matter, but a bound excluding all of them is missing. Even the sharp threshold on this sparse scale is only one step toward uniform exponential growth in $N$.
