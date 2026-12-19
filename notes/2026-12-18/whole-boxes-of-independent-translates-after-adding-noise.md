# Whole boxes of independent translates after adding noise

We strengthen the [sitewise consequence of failure of the ordinary mask threshold](atomless-conditional-phases-for-ordinary-masks-and-their-signed-sums.md). The conclusion holds for an entire box of translates simultaneously. A common extra input may now have collision entropy proportional to $M$. The allowed proportion depends on the size of the box and the desired exceptional fraction.

Use the notation and assumptions (1) of that note, and suppose $\Delta\ge\epsilon>0$ on a subsequence. For a sum law $\pi$ on $\mathbb F_p$ write

~~~math
     q(\pi)=\sum_z\pi(z)^2,\qquad
     R_\pi(y)=q(\pi)^{-1}\sum_z\pi(z)\pi(z+y).
~~~

**Theorem.** After passage to a subsequence there are sum laws $`\pi_*`$, sets $U$ of at least $\gamma N$ sites for a fixed $\gamma>0$, and an atomless probability $\rho$ on the circle with positive first cosine moment. The laws use the site factors of the [interpolation table](atomless-conditional-phases-for-ordinary-masks-and-their-signed-sums.md#sampling-a-site-during-the-interpolation) together with independent signed Poisson inputs of total mean $O(M)$. For every sequence of independent added inputs $Z$ with $-\ln q(\mathcal L(Z))=o(M)$ put $`\pi=\pi_* * \mathcal L(Z)`$. Then for every fixed integer $l$,

~~~math
           \frac1{|U|}\sum_{i\in U}R_\pi(lg_i)
                       \longrightarrow\int\cos(2\pi l y)\,d\rho(y).    \tag{1}
~~~

There is a uniform finite consequence. Fix $m,K\ge1$, $\tau>0$ and $B\ge0$. For some $\kappa,c>0$, eventually for **every** choice of a common independent $Z$ with $-\ln q(\mathcal L(Z))\le\kappa M$, at least a $1-\tau$ fraction of tuples $(i_1,\ldots,i_m)\in U^m$ have the property below. Set $`A=\{0,\ldots,K\}^m`$. For every further independent input $Z'$ with $-\ln q(\mathcal L(Z'))\le B$, put $`\pi'=\pi * \mathcal L(Z')`$. Then

~~~math
  \boxed{\displaystyle
     \left[R_{\pi'}\left(\sum_{j=1}^m (u_j-v_j)g_{i_j}\right)
                   \right]_{u,v\in A}\succeq c I_{|A|}.}             \tag{2}
~~~

The further noise may depend on the individual tuple. The exceptional tuples for (2) may depend on the common noise. By decreasing $\kappa$ if necessary, at least a fixed positive fraction of $U$ also have $R_\pi(g_i)$ bounded away from zero and one. Indeed the positive lower bound on the average follows from (1) by contradiction with $\kappa\downarrow0$, and the two by two case of (2) excludes values close to one outside an arbitrarily small fraction.

A near dependence among all $(K+1)^m$ translates need not give a near dependence along any one direction of bounded length. We handle the full matrix by successively forcing one phase at a time to zero.

## Exponential concentration at a chosen law

For uniform frequency $\xi$ put $y_i=\xi g_i/p\bmod1$, and write

~~~math
 P_\xi=N^{-1}\sum_i\delta_{y_i},\qquad
 C_l+\mathrm i S_l=\int e^{2\pi\mathrm i l y}\,dP_\xi(y).
~~~

Take the random site factors $F_i$ and a Poisson weight as in the [common-law argument](atomless-conditional-phases-for-ordinary-masks-and-their-signed-sums.md#making-the-empirical-phase-law-concentrate), this time with a **fixed** $0<\beta<\epsilon/8$. Thus

~~~math
  W=\exp\left(M\sum_{l=1}^N b_l C_l\right),\qquad
  b_l\ \text{independent uniform on }[\beta 2^{-l-1},\beta 2^{-l}] .
~~~

Let $\nu$ have density proportional to $W\prod_i F_i$ against uniform frequencies. This is the normalized squared Fourier magnitude of a sum law. In fact the extra Poisson input has total mean at most $\beta M/2$. Since $|\ln W|\le\beta M$, the two interpolation endpoints change by at most $2\beta M$ in their difference. Hence, exactly as in the common-law argument, with probability at least some $p_0>0$ in the states and $b_l$, at least $\gamma_0 N$ sites have first cosine means in $[\gamma_0,1-\gamma_0]$ under $\nu$, for a fixed $\gamma_0>0$. Also every limit in law of the marginal at a uniform site is almost surely either $\delta_0$ or atomless, by the [site dichotomy with independent weight](atomless-conditional-phases-for-ordinary-masks-and-their-signed-sums.md#sampling-a-site-during-the-interpolation).

We may impose exponential concentration of every fixed harmonic under $\nu$ while keeping a positive probability of these configurations. For each $l\ge1$ and $\delta=1/k$, $k\ge1$, condition on all variables except $b_l$. Let $F(b)$ be $M^{-1}$ times the log normalizing integral with $b_l=b$. Its derivative is the mean of $C_l$, is nondecreasing and lies in $[-1,1]$. For $u>0$,

~~~math
      \mathbb E_{b_l}\big(F'(b_l+u)-F'(b_l-u)\big)
                         \le 4u/(\beta 2^{-l-1}).
~~~

This follows by integrating translated monotone functions over the original interval. Choose $u=u_{l,k}>0$ so small that the probability of the difference exceeding $\delta/2$ is at most $p_0 2^{-l-k-2}$. Off this exceptional event exponential Markov at $\pm u$ gives

~~~math
        \nu\{|C_l-F'(b_l)|>\delta\}\le 2e^{-u\delta M/2}.
~~~

For $S_l$ there is no exception. For real $s$, combining $b_l C_l+s S_l$ into a shifted cosine with amplitude $\sqrt{b_l^2+s^2}$, then dropping the shift by Fourier positivity, gives

~~~math
         \mathbb E_\nu e^{s M S_l}
                \le \exp\big(M(\sqrt{b_l^2+s^2}-b_l)\big)
                \le e^{M s^2/(2b_l)}.
~~~

This gives exponential concentration about zero. The union bound over $l\le N$ and all $k\ge1$ costs less than $p_0/2$.

Condition on the retained configurations and extract deterministic ones with a limit $A_0$ for the empirical law of the site marginals $\mu_i=\mathcal L_\nu(y_i)$, such that $A_0$ gives full mass to $\delta_0$ and atomless measures. To justify the selection take a subsequential limit in law of the empirical law. Its expectation is supported in the measure-one sense on those two types by the dichotomy, since conditioning has probability bounded below. Thus almost every limiting empirical law has that property. Choose one in the support of the limiting distribution and approximate it along a subsequence by retained configurations. It gives mass at least $\gamma_0$ to the closed set with first cosine means in $[\gamma_0,1-\gamma_0]$.

Write the barycenter as

~~~math
        P=\int\mu\,dA_0(\mu)=\alpha\delta_0+(1-\alpha)\rho ,
             \qquad \alpha=A_0(\{\delta_0\}).
~~~

Here $1-\alpha\ge\gamma_0$, and $\rho$ is atomless. All marginal Fourier coefficients are real nonnegative, by the Fourier expansions of the factors. Hence the intermediate means imply $`\int\cos(2\pi y)\,d\rho>0`$. The deterministic estimates above show that under $\nu$, $P_\xi$ tends to $P$ with exponentially small probability of leaving any fixed weak neighborhood. Indeed the mean harmonics tend to those of the barycenter and finitely many harmonic tests suffice for any such neighborhood.

## Preserving the sites which carry the atom

Take $D$ to consist of indices with $`1-\int\cos(2\pi y)\,d\mu_i(y)`$ at most a threshold tending to zero sufficiently slowly. Then $|D|/N\to\alpha$, by taking continuity thresholds in the empirical convergence. Put $U=[1,N]\setminus D$ and

~~~math
        V=N^{-1}\sum_{i\in D}(1-\cos(2\pi y_i)).
~~~

We have $\mathbb E_\nu V=o(1)$. Reweight $\nu$ by $e^{-MV}$ and normalize to get $`\nu_*`$. The normalizing constant is at least $e^{-o(M)}$ by Jensen. This is the normalized squared Fourier magnitude of a sum law $`\pi_*`$ as asserted, since the change adds independent signed Poisson inputs of mean $a/2$ on each site of $D$.

For any independent $Z$ with law $\zeta$, the new frequency law $\nu_\pi$ has density $`|\widehat\zeta|^2/\int|\widehat\zeta|^2\,d\nu_*`$ against $`\nu_*`$. The denominator is at least $q(\zeta)$ by the constant Fourier coefficient and positivity. For $-\ln q(\zeta)=o(M)$ this gives

~~~math
             d\nu_\pi\le e^{o(M)-MV}\,d\nu .
~~~

It follows both that $P_\xi\to P$ in probability under $\nu_\pi$ and that $V\to0$ in probability. The sites in $D$ still give mass $\alpha$ at zero in this limit. Subtracting their contribution gives

~~~math
       \frac1{|U|}\sum_{i\in U}\delta_{y_i}
                  \longrightarrow\rho\quad\text{in probability}.     \tag{3}
~~~

Integrating gives (1). Also, for a uniform $i\in U$, every subsequential limit in law of $\mathcal L_{\nu_\pi}(y_i)$ gives full mass to atomless measures. Its barycenter is $\rho$, so almost surely the mass at zero vanishes. Nonnegative Fourier coefficients pass to limits and put a largest atom at zero whenever any atom exists, by the [translated kernel argument](atomless-conditional-phases-for-ordinary-masks-and-their-signed-sums.md#sampling-a-site-during-the-interpolation).

## Pinning one coordinate in a polynomial relation

We prove (2) by induction on $m$, for all $K,B,\tau$ at each step. It suffices to exclude sequences with common noise of cost $o(M)$ and a positive fraction of tuples admitting further noises of cost at most $B$ for which the smallest eigenvalue tends to zero. Otherwise take $\kappa,c\downarrow0$ in the negation of (2) and choose successively later failures.

Take a uniform tuple from $U^m$, choosing a witnessing further noise for each offending tuple and zero noise elsewhere. Let $\sigma,\sigma'$ be its joint phase laws under $\nu_\pi,\nu_{\pi'}$, respectively. Pass to a joint limit in distribution of these random measures, using the same notation for the limits. Then $\sigma'\le e^B\sigma$. Almost surely the first marginal of $\sigma$ and hence also of $\sigma'$ is atomless by (3). With positive probability the Gram matrix for $\sigma'$ is singular by continuity of its entries. This means that for a nonzero polynomial $P_0$ of degree at most $K$ in each variable,

~~~math
             P_0(e^{2\pi\mathrm i y_1},\ldots,e^{2\pi\mathrm i y_m})
                         =0\qquad \sigma'\text{-almost surely}.
~~~

The polynomial can depend on the measure. This is impossible for $m=1$. For $m>1$ divide out every factor of $X_1-1$. Since the first marginal is atomless, the resulting polynomial $P_1$ still vanishes almost surely, and $P_1(1,X_2,\ldots,X_m)$ is a nonzero polynomial with the same degree bounds.

For each fixed positive integer $R$ form a new law by multiplying $\sigma'$ by

~~~math
       F_R(y_1)=\frac1R\left|\sum_{j=0}^{R-1}e^{2\pi\mathrm i j y_1}\right|^2
~~~

and normalizing. The denominator is at least one by nonnegative Fourier coefficients. This operation is continuous on the measures here. The new laws concentrate on $y_1=0$ as $R\to\infty$ since $F_R=O(1/R)$ outside any fixed neighborhood of zero. Every limit is still supported on the closed zero set of $P_1$. Thus the smallest eigenvalue for the **last $m-1$ variables** tends to zero on the positive-probability singular event, by the specialization of $P_1$. This assertion is pointwise in the limiting measures and requires no common choice of polynomial.

In the finite experiment, the multiplication and normalization above simply add to the common noise a uniform multiple of $g_{i_1}$ from $0$ through $R-1$. This costs at most $\ln R$ in additional collision entropy, since a sum returns in a collision whenever each input returns independently. The tuple-dependent further noise still costs at most $B$, since the independent additions commute.

Fix $\tau'$ strictly between zero and the probability of the singular event. Take the constants $\kappa',c'$ from the induction hypothesis at $m-1,K,B,\tau'$. For each **fixed** $R$, eventually the new common noise costs at most $\kappa'M$. Conditional on any first index, it is the same for all remaining tuples. The induction hypothesis bounds the probability of a smallest eigenvalue strictly below $c'$ on the remaining box by $\tau'$. This bound passes to the open event in the weak limit for fixed $R$. Letting $R\to\infty$ contradicts the positive-probability conclusion above by the lower limit inequality. This proves (2).

The argument does not bound the new constant $c$ as the box size grows. The common-noise result permits any sequence with sublinear log cost, whereas a new choice for each tuple is only covered at bounded log cost. A uniform exclusion of the biased atomless laws in (1) would give the ordinary mask threshold. The [series at a moving mask density](a-tauberian-test-at-the-information-threshold-of-an-ordinary-random-mask.md) measures the further estimate needed for the full growth question.
