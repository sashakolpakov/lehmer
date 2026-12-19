# Atomless conditional phases for ordinary masks and their signed sums

Let $g_1,\ldots,g_N\in\mathbb F_p$, with $p\to\infty$ through primes, $a\to0$, $M=aN\to\infty$ and $L=\ln2$. Use the [critical moment and sparse support assumptions](near-zero-phase-patterns-and-binary-masks-with-bounded-amplitudes.md). With $y_i=\xi g_i/p\bmod1$, $C_i=\cos(2\pi y_i)$ and uniform frequency $\xi$, these are

~~~math
  \ln\mathbb E_\xi e^{a\sum C_i}=o(M),\qquad
  \ln\#\left\{\sum_{i\in J}c_i g_i:c_i\in\mathbb Z,\ |c_i|\le B\right\}
            \le M+o(M)
                                                                    \tag{1}
~~~

for every fixed $B$ uniformly over $|J|\le2M$. Let $q(I)$ be the collision probability for the ordinary fair binary sum on $I$. For $I$ retaining each site independently at rate $a/L$ set

~~~math
               \Delta=1+M^{-1}\mathbb E_I\ln q(I).
~~~

Thus $\Delta=o(1)$ is the sharp ordinary collision threshold. Indeed adding a site costs between zero and $L$ in negative log collision probability. Coupling to a uniform mask of size $\lfloor M/L\rfloor$ changes the expectation by $O(\sqrt M)$. At fixed size the loss from the input entropy is nonnegative and bounded by $M$, so its expectation is $o(M)$ exactly when it is $o(M)$ in probability. Monotonicity, the one-bit bound and (1) then give the whole profile through $2M$ positions on a random ordering.

We distinguish two types of phase distributions. One fixes the frequency and varies the sites, as in the [aggregate atomless test](ordinary-mask-loss-requires-a-biased-atomless-phase-distribution.md). Here we **fix the site and the other site states**, then vary the frequency with its collision weight. At a typical site an intermediate translate overlap requires a genuinely atomless limiting law in this second sense. The conclusion persists for arbitrary additional independent noise of bounded collision entropy. We also derive a simultaneous restriction on signed sums from any positive fraction of the intermediate sites.

## Sampling a site during the interpolation

Draw $t$ uniformly in $[0,1]$. Given $t$, choose the following independent factors $F_j$ at the sites.

| Probability | Factor |
|---|---|
| $ta/L$ | $1+C_j$ |
| $t(1-a/L)$ | $1$ |
| $1-t$ | $1+(e^a-1)C_j$ |

Take $i$ uniformly among all sites independently. Define the laws $\nu$ and $\nu_{-i}$ on frequencies to have densities proportional to $W\prod_j F_j$ and $W\prod_{j\ne i}F_j$ respectively. At first take $W=1$. The proof also allows any independent nonnegative weight $W$ with nonnegative Fourier coefficients and positive mean. Write

~~~math
        \mu_i=\mathcal L_{\nu_{-i}}(y_i),\qquad
        r_i=\int C_i\,d\nu_{-i}=\int\cos(2\pi y)\,d\mu_i(y).
~~~

All Fourier coefficients of these probability measures are real and nonnegative by multiplication of factors with that property. In particular $0\le r_i\le1$.

**Site dichotomy.** In every subsequential weak limit of the laws of the random measures $\mu_i$, the limiting random measure is almost surely either $\delta_0$ or atomless. The same holds for the marginal under $\nu$. For $W=1$ one has

~~~math
      \Delta=\mathbb E\left[\frac{\ln(1+r_i)}{L}-r_i\right]+o(1).
                                                                    \tag{2}
~~~

Thus a nonvanishing deficit forces positive probability of atomless marginals with first cosine moment in a compact subinterval of $(0,1)$ in the limit. For a mask with no weak factors, the site dichotomy itself holds also at any one fixed retention rate $ca$, $0<c<2$, using $F_j=1+C_j$ or $1$.

### Proof by inserting a site

Use the [uniform near-zero sampling bound (10)](near-zero-phase-patterns-and-binary-masks-with-bounded-amplitudes.md#from-sparse-sum-counts-to-uniform-sampling-of-phase-neighborhoods). For any $\delta,\eta>0$ and fixed $t_0>0$ take a sufficiently small $\lambda\in(0,\delta)$ such that with probability tending to one for $t\ge t_0$, simultaneously for all frequencies,

~~~math
     \frac1{|J|}\sum_{i\in J}\mathbf 1_{\{\|y_i\|\le\lambda\}}
      \le \frac1N\sum_i\mathbf 1_{\{\|y_i\|\le\delta\}}+\eta,
      \qquad J=\{j:F_j=1+C_j\}.                                      \tag{3}
~~~

Here $J$ is defined by the first row of the table, even if two factor functions coincide. The proof of that bound is unchanged for any uniform sample size between $c_0M$ and $2M$ for fixed $c_0>0$. In the two-sample argument the labeling count has log at most $o_{\tau\downarrow0,D\to\infty}(M)+O_D(1)$, while the splitting tail has exponent at most $-\eta^2 c_0 M/8$. Condition on the binomial size and use concentration.

Integrate (3) against the **same** random $\nu$ on both sides. In expectation on the left replace $|J|$ by $taN/L$ at cost $O_{t_0}(M^{-1/2})$ by the binomial variance. Conditioning on the first row at $i$ now weights $\mu_i$ by $(1+\cos(2\pi y))/(1+r_i)$. On the right we may omit the factor of a uniform site at an expected cost $O(a)$, since its strong factor has probability $O(a)$ and its weak factor is uniformly $1+O(a)$. After including the missing range $t<t_0$ we get

~~~math
 \mathbb E\int_{\|y\|\le\lambda}
           \frac{1+\cos(2\pi y)}{1+r_i}\,d\mu_i(y)
       \le \mathbb E\mu_i\{\|y\|\le\delta\}+\eta+t_0+o(1).
~~~

Pass along a convergent subsequence in law to $\mu$, writing $r$ for its first cosine moment. Use an open arc on the left and the closed arc on the right, so weak convergence gives the same inequality for the limit. The left is at least $`\mathbb E[2\mu(\{0\})/(1+r)]`$. Letting $\delta,\eta,t_0$ tend to zero gives

~~~math
              \mathbb E\left[\mu(\{0\})\frac{1-r}{1+r}\right]=0.     \tag{4}
~~~

Every measure with nonnegative Fourier coefficients has largest atom at zero if it has any atoms. Indeed the integral of $|R^{-1}\sum_{h=0}^{R-1}e^{2\pi\mathrm i h(y-z)}|^2$ is maximal at $z=0$ and tends to the mass at $z$ by dominated convergence. This positivity passes to weak limits. If $r=1$ then $\mu=\delta_0$, and otherwise (4) excludes every atom. Omitting the randomly chosen factor made a vanishing change in expected total variation. This proves the assertions for either marginal. The fixed-rate version uses the same argument without the integration in $t$.

### The interpolation identity

Put $D(t)=\mathbb E[\ln\mathbb E_\xi W\prod_j F_j\mid t]$, taking $W$ independent of $t$ and bounded above and away from zero for each finite experiment. Differentiating the product of the site probabilities, with each differentiated site omitted in turn, gives

~~~math
 \frac{D(1)-D(0)}{M}
    =\mathbb E\left[\frac{\ln(1+r_i)}{L}
            -\frac1a\ln(1+(e^a-1)r_i)\right]
    =\mathbb E\left[\frac{\ln(1+r_i)}{L}-r_i\right]+O(a).
~~~

For $W=1$ the left side is $\Delta+o(1)$ by (1), the uniform Taylor error $O(Na^2)$ at the initial point and Fourier inversion at the final point. This proves (2), a random-order form of the [one-site interpolation formula](a-finite-interpolation-from-biased-bits-to-random-masks.md#an-exact-cost-for-every-order-of-replacement). The expression in brackets after the approximation is comparable to $r_i(1-r_i)$ because its quotient by this product extends positively and continuously to $[0,1]$.

## An equivalent test stable under bounded independent noise

For $W=1$, $\nu_{-i}$ is the normalized squared Fourier magnitude of the law of a group-valued random variable $X$, given the other states. Indeed $1+uC_j$ after division by $1+u$ is the squared transform of a bit with $2b(1-b)=u/(1+u)$ and step $g_j$, where $b$ is the bias.

Fix an integer $K\ge1$ and a real $B\ge0$. For any independent $Z$ with collision probability at least $e^{-B}$ put $\pi=\mathcal L(X+Z)$, and define

~~~math
       R_\pi(z)=\frac{\langle\pi,\tau_z\pi\rangle}{\|\pi\|_2^2},
       \qquad
       G_{\pi,K}(z)=\big[R_\pi((u-v)z)\big]_{0\le u,v\le K}.
~~~

The second matrix is the normalized Gram matrix of the first $K+1$ translates. The noise law can be chosen after the mask, site and all other states are known. Then

~~~math
 \boxed{\displaystyle
  \Delta=o(1)\quad\Longleftrightarrow\quad
    \mathbb E\inf_Z\min\{R_\pi(g_i),\lambda_{\min}(G_{\pi,K}(g_i))\}
                                                         =o(1).}     \tag{5}
~~~

Indeed choosing $Z=0$ makes the minimum at most $\min(r_i,1-r_i)$ by the first two rows and columns. Conversely the frequency law for $\pi$ is the law for $X$ reweighted by $|\widehat Z|^2$ and renormalized. The denominator lies in $[e^{-B},1]$ by Fourier positivity and the constant coefficient of $|\widehat Z|^2$. The same positivity in the numerator gives $R_\pi(g_i)\ge e^{-B}r_i$. The new marginal is dominated as a measure by $e^B\mu_i$.

On any subsequence where $\Delta$ stays positive take weak limits jointly for the original marginal and the one for a minimizing noise law. Such choices exist by compactness on the finite group, and only finitely many configurations of site states occur. Domination persists. On the positive probability event $0<r<1$ from (2), the new limiting marginal is atomless. The Gram quadratic form at any nonzero vector $c$ is the integral against this marginal of

~~~math
             \left|\sum_{j=0}^K c_j e^{2\pi\mathrm i j y}\right|^2.
~~~

A nonzero polynomial has finitely many zeros on the circle. The limiting Gram matrix is therefore positive definite and the new overlap is at least $e^{-B}r$. This precludes convergence of the right side of (5) to zero.

In particular no bounded number of extra bits with arbitrary steps can make these intermediate sites nearly invariant or nearly orthogonal to the first translate. The number of points in the support of the noise may even grow with the experiment.

## One common law for almost all bounded signed sums

Suppose $\Delta\ge\epsilon>0$ on a subsequence. After further extraction there are a constant $\gamma>0$, deterministic site configurations from the table, sets $U$ of at least $\gamma N$ sites, and a single sum law $\pi_0$ for each experiment, with the following properties.

* For every $i\in U$ we have $\gamma\le R_{\pi_0}(g_i)\le1-\gamma$.
* Fix any $m,K\ge1$, $B\ge0$ and $\tau>0$. There is a constant $c>0$ such that eventually for at least a $1-\tau$ fraction of the tuples $(i_1,\ldots,i_m)\in U^m$ we have

~~~math
     \lambda_{\min}\left(G_{\pi_0*\mathcal L(Z),K}
            \left(\sum_{j=1}^m n_j g_{i_j}\right)\right)\ge c
        \quad\text{for every }0\ne n\in[-K,K]^m\cap\mathbb Z^m       \tag{6}
~~~

simultaneously for **every** independent $Z$ of collision probability at least $e^{-B}$. The same conclusion holds on any subsets of $U$ of fixed positive relative size, adjusting $c$. The tuples can be taken distinct in their indices at a vanishing cost.

Here $\pi_0$ uses all the chosen sites, together with an additional Poisson input of mean $o(M)$, specified below. Unlike (5), (6) concerns a single common law and every fixed number of terms. In particular, no one of these combinations has a bounded approximate linear recurrence among its successive translates, in the normalized squared norm measured by (6).

### Making the empirical phase law concentrate

Take $\kappa=M^{-1/3}$. Use the independent weight

~~~math
   W=\exp\left(a\sum_{h=1}^{N} b_h\sum_{j=1}^N
                                    \cos(2\pi h y_j)\right),
     \qquad b_h\ \text{uniform on }[\kappa 2^{-h-1},\kappa 2^{-h}]
~~~

with independent coefficients. All Fourier coefficients are nonnegative. After normalization at zero this is the squared Fourier magnitude of an independent sum of Poisson numbers of jumps $h g_j$, with mean count $a b_h/2$ at each pair $(j,h)$. Its expected total number of jumps is at most $\kappa M/2$. The full law including the bit factors is $\pi_0$ and its normalized squared Fourier magnitude is $\nu$.

Pointwise $|\ln W|\le\kappa M$, so in the interpolation identity the endpoint difference divided by $M$ changes by at most $2\kappa$. Since $\ln(1+r)/L-r$ is bounded and vanishes at $r=0,1$, for some $\gamma>0$ there is probability bounded away from zero of having $|U|\ge\gamma N$ for

~~~math
             U=\{i:\gamma\le\textstyle\int C_i\,d\nu\le1-\gamma\}.
~~~

Here we used once more that inserting the omitted factor at a random site changes the marginal by $o(1)$ in expected total variation.

Write $P_\xi=N^{-1}\sum_j\delta_{y_j(\xi)}$. For each fixed $h\ge1$,

~~~math
     \mathbb E\,\mathrm{Var}_\nu\left(\int e^{2\pi\mathrm i h y}
                                                  \,dP_\xi(y)\right)
                                                       \longrightarrow0,
                                                                    \tag{7}
~~~

using squared modulus for complex variance. For the real part the derivative of its $\nu$-mean with respect to $b_h$ is $M$ times its variance. Integrating in $b_h$ bounds the expected variance by $2^{h+2}/(\kappa M)$. For the imaginary part replace $2\pi h y_j$ in just that term of $W$ by $2\pi h y_j+v$ at every site. The normalizing integral is maximal at $v=0$, since its Fourier expansion in $v$ has nonnegative coefficients. Taking two derivatives there gives

~~~math
   b_h M\int\left(\frac1N\sum_j\sin(2\pi h y_j)\right)^2d\nu
          \le\int\frac1N\sum_j\cos(2\pi h y_j)\,d\nu\le1 .
~~~

The imaginary mean is zero by symmetry. This proves (7).

### Passing to tuples

Condition on $|U|\ge\gamma N$ and draw $\xi$ from $\nu$. Take subsequential joint limits in law of the following random objects, using compactness of probabilities on compact metric spaces.

1. The empirical distribution $A$ over all sites of their individual marginal laws $\mathcal L_\nu(y_i)$, and the corresponding $A_U$ over $U$.
2. The phase distributions $P_\xi$ and $P_{\xi,U}=|U|^{-1}\sum_{i\in U}\delta_{y_i(\xi)}$.

Use the same letters for limits. The site dichotomy still holds when conditioning on these events of probability bounded below. Indeed the law of a marginal drawn this way is dominated by a fixed constant times its original law, and domination passes to the joint limits. Thus almost surely $A$ gives full mass to the union of the atomless laws and $`\{\delta_0\}`$. We have $A_U\le\gamma^{-1}A$ and its first cosine moments are restricted to $[\gamma,1-\gamma]$, so $A_U$ gives full mass to atomless laws.

By (7), $P_\xi$ equals the barycenter $`\int \mu\,dA(\mu)`$ almost surely, since every Fourier coefficient agrees and these determine a probability measure. Its only possible atom is at zero. Since $P_{\xi,U}\le\gamma^{-1}P_\xi$, the only remaining issue is its mass at zero. Its expectation as a measure equals the expected barycenter of $A_U$, first for continuous test functions and hence for all Borel sets. This expectation is atomless. Consequently $P_{\xi,U}$ is almost surely atomless.

Now draw $m$ indices independently and uniformly from $U$. For each fixed nonzero integer vector $n$ the expected phase distribution under $\nu$ of $\sum_j n_j g_{i_j}$ is the expectation of the pushforward of $P_{\xi,U}^{\otimes m}$ by $(y_j)\mapsto\sum_j n_j y_j$. This identity refers to the average over both the configuration and the tuple. Its limit has no mass at zero, by fixing all but a coordinate with nonzero coefficient and using atomlessness. It follows that **every** subsequential limit in law of the random individual phase distribution of this combination is concentrated on measures having no atom at zero, since its barycenter has no such atom. The Fourier coefficients of each such marginal are nonnegative, so it has no atom anywhere. As in (5), domination under arbitrary noise and the polynomial argument imply that the probability of a smallest eigenvalue below $c$ after any allowed noise tends to zero as first the experiment grows and then $c\downarrow0$.

For clarity, one can select deterministic configurations simultaneously for all the stated tests. For each nonzero integer vector $n$ let $D_n$ be the conditional distribution, over its tuple in $U$, of the individual phase measure just discussed. Pass to joint limits of the countable list of $D_n$ under the conditioned configuration law. Almost surely every limiting $D_n$ assigns full mass to atomless probabilities, by the barycenter argument. Fix a point of the support with this property and take deterministic configurations approaching it along a further subsequence. Such choices exist by weak convergence on the countable product. Along these configurations the same domination and polynomial argument applies over tuples alone. A union bound over the finite box of vectors proves (6). Passing to subsets of relative size at least $\beta>0$ costs at most a factor $\beta^{-m}$ in the exceptional proportion.

These results exclude finite atomic explanations of an intermediate overlap, even after adding independent noise of bounded collision entropy. They do not exclude an atomless law with a positive first Fourier coefficient. That is still a gap in the ordinary threshold, and the further growth problem asks for an absolute exponent on the larger scale $N$.
