# Multiplicities at macroscopic integer translates of a fair Salem sum

Let $`\beta>1`$ be Salem, $`H=\ln\beta`$, $`\lambda=\beta^{-1}`$, and let $`Y=\sum_{i<n} B_i\beta^i`$ with independent fair binary digits. Write $`\mu_n`$ for its probability mass function. Define

```math
 \Lambda(t)=\int_0^\infty\ln\cosh(te^{-s}/2)\,ds,\qquad
 I(\theta)=\sup_{t\in\mathbb R}\{t\theta-\Lambda(t)\}.
```

For any compact interval $`D\subset(-1/2,1/2)`$ and any $`\eta>0`$ there is a $`c=c(D,\eta)>0`$ with the following property. For all sufficiently small positive $`H`$ and all sufficiently large $`n`$ at that source, a fair endpoint has probability at least $`1-e^{-c/H}`$ of satisfying **simultaneously for every integer $`j`$ with $`Hj\in D`$**

```math
 \exp\bigl((-I(Hj)-\eta)/H\bigr)
 \ \le\ \frac{\mu_n(Y+j)}{\mu_n(Y)}
 \ \le\ \exp\bigl((-I(Hj)+\eta)/H\bigr).                                \tag{1}
```

This is the actual ratio of integer fiber sizes because each tape has the same prior. At $`n=\lceil\log_2p\rceil`$ the same conclusion holds at every sufficiently large reducing prime for each fixed source. All small-$`H`$ conclusions concern hypothetical Salem families with $`H\to0`$.

The function $`I`$ is finite throughout the stated interval. Indeed $`\Lambda''>0`$ and $`\Lambda'(t)\to\pm1/2`$ as $`t\to\pm\infty`$. In particular (1) gives an occupied interval of radius $`(1/2-o(1))/H`$ about a typical endpoint, in the sense of each fixed margin. The contracting binary coordinate has range $`[0,(1-\lambda^n)/(1-\lambda)]`$, so every symmetric native run has radius at most $`(1-\lambda^n)/(2(1-\lambda))`$.

## Upper bound from a single conjugate

For a native endpoint $`y`$ write $`y(\lambda)`$ for its value in the contracting embedding. The centered scalar $`A=Y(\lambda)-\frac12\sum_{i<n}\lambda^i`$ has $`\Pr(|HA|>\delta)\le 2e^{-c_\delta/H}`$ by the bounded-differences inequality and $`\sum_i\lambda^{2i}\le(1-\lambda^2)^{-1}`$. At fixed bounded $`t`$ its rescaled log moment generating function is

```math
 H\ln\mathbb E e^{tA}=H\sum_{i\lt n}\ln\cosh(t e^{-iH}/2)
                   =\Lambda(t)+O_T(H+e^{-2nH}),\qquad |t|\le T.
```

The error follows by monotone integral comparison and the quadratic bound on the tail. For $`\theta\in D`$ all maximizing parameters $`t_\theta`$ lie in a fixed bounded interval. In the expectation of $`\mu_n(Y+j)/\mu_n(Y)`$ restricted to $`|HA|\le\delta`$, the factor $`\mu_n(Y)`$ cancels. The remaining sum is at most the probability that the centered scalar satisfies $`|HA-Hj|\le\delta`$. Exponential Markov with $`t_{Hj}`$ bounds this probability by $`\exp((-I(Hj)+T\delta+o(1))/H)`$. Take $`\delta`$ small and apply Markov to the original ratio. There are $`O_D(1/H)`$ integers to test, which preserves exponential confidence.

## Controlling the change of suffix probabilities at each prefix power

Fix $`K>0`$, put $`q=\lceil K/H\rceil`$, and write $`Y=W+V`$ for the prefix and independent suffix endpoint. We also use $`W`$ for its labeled prefix tape when conditioning. Write $`\nu`$ for the law of $`V`$. Put $`b=\sqrt{1-\lambda^2}`$ and

```math
 u(v)=b\lambda^{-q}\Big(2v(\lambda)-\sum_{q\le i\lt n}\lambda^i\Big),\qquad
 U=b\sum_{i\ge0}\lambda^i(2B_i-1).
```

The variable $`u(V)`$ is subgaussian with variance proxy at most one. There are constants $`a,\gamma,\delta_*>0`$ such that, writing $`g`$ for the density of $`U+\tau\lambda^{-q}G`$ at $`\tau=e^{-a/H}`$ and a standard independent Gaussian $`G`$, the following three properties hold for sufficiently small $`H`$, with the width large at each source.

1. The supremum of $`g`$ and the supremum of $`|g'|`$ are bounded.
2. For $`|v|\le \delta_*/\sqrt H`$ one has $`g(v)\ge c_1e^{-C_1 v^2}`$.
3. Define $`G_v=g(u(v))`$ for $`v\in\mathbb Z[\beta]`$, and $`{\rm HM}(r,s)=2rs/(r+s)`$. For every prefix power $`a_i=\beta^i`$, $`0\le i<q`$, the total over edges with both $`u(v),u(v-a_i)`$ in this central band satisfies

```math
 \sum_{\rm central}
 {\rm HM}(G_{v-a_i},G_v)
 \left|\frac{\nu(v-a_i)}{G_{v-a_i}}-\frac{\nu(v)}{G_v}\right|
 \ \le\ e^{-\gamma/H}.                                                     \tag{2}
```

Here is the information estimate for (2). Given the full endpoint, observe only its centered contracting coordinate multiplied by $`b`$, with an independent stationary tail $`\lambda^n U'`$ and an independent $`\tau G`$ added. Call this observation $`Z`$. Its unconditional law is that of $`U+\tau G`$. Conditional on $`W`$, its law is a known translation and dilation of $`U+\tau\lambda^{-q}G`$. Consequently

```math
 I(W;Z)=qH+h_{\rm diff}(U+\tau G)-h_{\rm diff}(U+\tau\lambda^{-q}G).
```

The lattice entropy bound and decreasing entropy increments give $`\limsup_{n\to\infty} I(W;Y)\le qH`$ for each fixed source and $`q`$. The two differential entropies differ by $`O_K(e^{-c/H})`$. The scalar smoothing proof for prefixes with $`qH\le1`$ applies at every fixed $`K`$. Indeed the ratio of the two smoothing scales lies in $`[1,e^{K+1}]`$. For $`|t|\le1/b`$ the modulus of the characteristic function of $`U`$ is at most $`e^{-c t^2}`$. Above this frequency at least $`c/H`$ successive factors have argument between $`1/2`$ and one in absolute value, giving an upper bound $`e^{-c_0/H}`$. Gaussian damping then bounds the sup-norm difference between the two densities by $`O_K(\tau^2+\tau^{-1}e^{-c_0/H})`$. Take $`a`$ sufficiently small. The densities are bounded, so Hölder continuity of $`x\ln x`$ on their bounded range gives an exponentially small entropy difference on the interval of length $`O(H^{-1/2})`$ covering the support of $`U`$ and a unit margin. Gaussian tails give the same bound outside. Thus the conditional information $`I(W;Y\mid Z)`$ is exponentially small for all sufficiently large $`n`$. [Scalar smoothing and prefix entropy loss](../2026-12-09/many-short-prefix-differences-give-long-progressions-at-a-small-salem-mark.md#keeping-many-true-conditional-laws-close)

For the density bounds, multiplication of these Fourier estimates by $`|t|`$ remains integrable uniformly when $`2a<c_0`$, giving the derivative bound. To get the lower bound tilt $`U+\tau\lambda^{-q}G`$ exponentially so its mean is the specified $`v`$. The second derivative of its log moment generating function is bounded above and below by positive constants throughout tilts $`|t|\le c/\sqrt H`$, because $`|tb|\le Cc`$ and $`\sum (b\lambda^i)^2=1`$. For $`\delta_*`$ small the unique required tilt has $`|t|\le C|v|`$. The centered tilted characteristic functions differ on compact frequency sets by $`o(1)`$ from the centered Gaussian transform having their variance. This follows by Taylor expansion since the sum of the absolute third centered moments of the independent signed terms is $`O(\sqrt H)`$. The same low and high frequency majorants apply uniformly: each tilted squared modulus is $`1-\mathop{\mathrm{sech}}^2(tb\lambda^i)\sin^2(\xi b\lambda^i)`$ at frequency $`\xi`$, with the squared hyperbolic secant bounded below. Choose $`a`$ sufficiently small for the tilted bounds as well. Fourier inversion now bounds the centered tilted density at zero below by a positive constant. Undoing the tilt costs at most $`e^{C_1v^2}`$. This proves properties 1 and 2.

For (2), condition on all prefix bits except bit $`i`$. The binary conditional information lost is at most $`I(W;Y\mid Z)`$ by the chain rule. After subtracting the known prefix, the exact posterior sign mean and the scalar posterior sign mean at the unnoised coordinate are respectively

```math
 \frac{\nu(v-a_i)-\nu(v)}{\nu(v-a_i)+\nu(v)},\qquad
 \frac{G_{v-a_i}-G_v}{G_{v-a_i}+G_v}.
```

The exact posterior is measured with weights $`(\nu(v-a_i)+\nu(v))/2`$. Conditional Pinsker bounds its mean absolute error against the posterior evaluated at the *noisy* scalar observation by an exponentially small quantity. Replacing the two scalar arguments by their unnoised coordinates costs an exponentially small additional error on the central band. Indeed the common displacement is $`\lambda^{n-q}U'+\tau\lambda^{-q}G`$. On a band enlarged by one, the derivative bound and the lower bound on $`g`$ give the scalar posterior a Lipschitz constant at most $`C e^{C\delta_*^2/H}`$. Reduce $`\delta_*`$ after $`a`$ is fixed. The mean displacement and the probability of a displacement larger than one are exponentially small at large widths. Multiplying the difference of the two unnoised scores by $`\nu(v-a_i)+\nu(v)`$ gives exactly the summand of (2) in absolute value. Zero-mass pairs contribute zero.

## Transport along a prescribed path

Fix an arbitrarily small $`\zeta>0`$ and any finite collection of signed prefix-power terms of total physical value $`t`$, with at most $`O_K(1/H)`$ terms. Suppose $`|t(\lambda)|\le M/\sqrt H`$ for a fixed $`M`$. Reorder the scalar increments so all partial sums stay between $`\min(0,t(\lambda))-1`$ and $`\max(0,t(\lambda))+1`$. While both signs remain one can choose a sign opposite to the running sum; once a sign is exhausted the rest approach the final sum monotonically. Their individual magnitudes are at most one.

On the event $`|u(V)|\le \delta/\sqrt H`$, every translated scalar coordinate along this path then has magnitude at most $`2\delta/\sqrt H`$ for sufficiently small $`H`$. The change is at most $`2b\lambda^{-q}(1+M/\sqrt H)=O_{K,M}(1)`$. Choose $`\delta>0`$ sufficiently small relative to $`\delta_*,\gamma,\zeta`$. At all these coordinates $`g\ge e^{-\min(\gamma,\zeta)/(4H)}`$ for small $`H`$.

Write $`a(v)=\nu(v)/G_v`$. Telescope $`|a(v+t)-a(v)|`$ along the reordered path. Sum over central starts, with multiplier $`G_v`$. Translation at a fixed step is injective, so (2) bounds this sum by $`O_K(H^{-1}) e^{-\gamma/H+\min(\gamma,\zeta)/(4H)}`$ times an absolute upper bound on $`g`$. By Markov under $`V\sim\nu`$, except for probability $`e^{-c/H}`$ on central starts, $`|a(V+t)/a(V)-1|\le1/2`$. On these starts $`\nu(V+t)\ge e^{-\zeta/H}\nu(V)`$. The omitted noncentral starts also have probability $`O(e^{-c_\delta/H})`$. All estimates are uniform over the prescribed paths.

## Counting acceptable replacement prefixes

Given a prefix $`W`$ and a target integer $`j`$, keep all replacement prefixes $`W'`$ satisfying

```math
 |W'(\lambda)-W(\lambda)-j|\le M/\sqrt H .
```

Write $`A_q(W)=W(\lambda)-\sum_{i<q}\lambda^i/2`$. Except with probability $`2e^{-c/H}`$ one has $`|H A_q(W)|\le\delta_1`$, for any fixed small $`\delta_1>0`$. On this event the desired centered replacement target on the $`H`$ scale is $`\theta'=Hj+HA_q(W)`$. Under an independent fair replacement, the centered sum has rescaled log moment generating function $`\Lambda_{H,q}(t)=H\sum_{i<q}\ln\cosh(t\lambda^i/2)`$. For fixed $`K`$ it and its first derivative converge uniformly on bounded sets to the integrals defining $`\Lambda,\Lambda'`$ truncated at $`K`$. Those integrals in turn converge to the full ones as $`K\to\infty`$.

Choose a compact enlargement of $`D`$ interior to $`(-1/2,1/2)`$, then $`T`$ so the full mean range on $`[-T,T]`$ contains that enlargement in its interior. Choose $`K`$ sufficiently large, then $`\delta_1`$ sufficiently small. For all small $`H`$ the exact tilting parameter solving $`\Lambda'_{H,q}(t)=\theta'`$ exists in $`[-T,T]`$. Moreover its Legendre cost $`t\theta'-\Lambda_{H,q}(t)`$ is at most $`I(Hj)+\zeta`$ uniformly, by the sup-norm comparisons on this parameter interval and $`T\delta_1`$.

Under the tilted product law the scalar replacement sum has mean exactly the required value and variance at most $`\sum_{i<q}\lambda^{2i}/4=O(1/H)`$. Taking $`M`$ a sufficiently large absolute constant gives probability at least $`3/4`$ to the replacement window by Chebyshev. Undoing the tilt on that window costs at most $`\exp((I(Hj)+\zeta+TM\sqrt H)/H)`$. Thus for small $`H`$ the fraction of all prefixes kept is at least $`\exp((-I(Hj)-2\zeta)/H)`$.

For every kept $`W'`$ the needed suffix displacement $`t=j+W-W'`$ is a sum of at most $`|j|+q`$ signed prefix powers, using $`1=\beta^0`$, and $`|t(\lambda)|\le M/\sqrt H`$. Conditional on $`W`$ each of these displacements is deterministic and the true suffix $`V`$ remains independent of it. The transport bound therefore makes the expected *fraction* of kept prefixes with $`\nu(V+t)<e^{-\zeta/H}\nu(V)`$ exponentially small. Markov leaves at least half the kept prefixes above this threshold except with exponentially small probability, uniformly conditional on good $`W`$. This averaging step is independent of how many replacement prefixes there are.

The exact multiplicity identity $`\mu_n(Y+j)=2^{-q}\sum_{W'}\nu(V+j+W-W')`$ now gives $`\mu_n(Y+j)\ge \tfrac12e^{(-I(Hj)-3\zeta)/H}\nu(V)`$. Finally $`\mathbb E[\mu_n(W+V)/\nu(V)\mid W]\le1`$ by cancellation and summation over the suffix support. Markov yields $`\mu_n(Y)\le e^{\zeta/H}\nu(V)`$ with exponentially high probability. Take $`\zeta<\eta/6`$ and apply the union bound over the $`O_D(1/H)`$ integer shifts. This proves the lower half of (1).

## Returning to the prime cycle

Fix a source with sufficiently small $`H<\ln2`$. At any reducing root of its minimal polynomial modulo $`p`$, every equality between binary words, including comparisons with an integer shift $`|j|\le 2/H`$, agrees with its native counterpart at all large $`p`$ of width $`n=\lceil\log_2p\rceil`$. Indeed any nonzero algebraic integer arising as a shifted difference has absolute norm at most $`(n+2/H)^d e^{(n-1)H}<p`$ eventually at this fixed degree $`d`$. Vanishing modulo the reducing root would force divisibility by $`p`$. Thus complete fibers and all multiplicities entering (1) transfer at the original prime width. The large-width threshold may depend on the source. The uniform lower bound on $`H`$ remains open.
