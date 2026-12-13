# How many positions remain when returning signs are abundant

Let $J$ be a uniform subset of $[0,m)$ and $s_J$ the fraction of signings on $J$ whose signed sum of powers of a fixed nontorsion unit $\alpha$ vanishes. Write $H=\log M(\alpha)$ and fix $0<\delta<1$. Call a mask successful if $s_J\ge e^{-(1-\delta)mH}$, and write $E_m$ for the family of successful masks. Write $h(t)=-t\log t-(1-t)\log(1-t)$ with its continuous endpoint values. Width limits in this note precede any limit in $H$.

If a sequence of units with $H\to0$ exists, a mask chosen uniformly from $E_m$ has

```math
                    |J|/m\ \longrightarrow\ (1-\delta)/2
```

in probability in these successive limits. Deviations by any fixed positive amount have probability exponentially small in the width. In particular a mask chosen uniformly from the middle layer pays an additional exponential cost to enter $E_m$. For $0<\delta<1/2$ its probability exponent is at least

```math
       \log2-(1-\delta)h\left(\frac{1}{2(1-\delta)}\right)-o_{H\to0}(1).
```

This exceeds the unrestricted exponent $\delta\log2$ by a strictly positive number depending only on $\delta$. The assertion for a layer is an upper bound on probability, including layers on which parity forbids every return.

## A generating function for the occupied positions

For real $x$ let $v=e^x/(1+e^x)$ and $a=-\log(1-v)=\log(1+e^x)$. Under the product mask law with site occupancy $v$, the absolute one-site kernel for $q$ joint signings is bounded by $(1-v)+v\prod_i|\cos(2\pi y_i)|$. The binomial bound in the moment proof therefore applies with $K$ of law $\mathrm{Bin}(r,v)$:

```math
 \mathbb E_v s_J^q\le [p+(1-p)G(l)^q]^{m/r},\qquad p=\Pr(K\lt l).
```

Here $G(l)=D_{(\sqrt l/2)e^{-rH}}/D_{\sqrt l/2}$ and $D_s=\sum_{j\in\mathbb Z}e^{-j^2/(2s^2)}$. Take $r$ nearest $1/(2H)$, $l=\lfloor\sqrt r\rfloor$, and $q$ a positive integer nearest $a/H$. Since $v$ is fixed in $(0,1)$, $p\le\exp[-ra+o_x(r)]$ by summing the first $l$ binomial coefficients. Poisson summation gives $\log G(l)=-rH+O(e^{-cl})$ for absolute $c>0$ at small $H$. Thus $r^{-1}\log[p+(1-p)G(l)^q]\le -a+o_x(1)$. These errors tend to zero with $H$, uniformly in the width and the unit. Markov's inequality gives $m^{-1}\log\Pr_v(E_m)\le-\delta a+o_x(1)$. [Binomial estimate for arbitrary retained positions](the-moment-threshold-for-signs-returning-on-a-random-disagreement-mask.md#the-binomial-bound-at-every-width)

The fair-mask counting polynomial now satisfies

```math
 \frac1m\log \sum_{J\in E_m} e^{x|J|}
 \le (1-\delta)\log(1+e^x)+o_x(1).                                  \qquad (1)
```

At $x=0$ there is a matching lower bound $(1-\delta)\log2-O(H e^{-c/H})$ after taking the width limit. Force slightly more than $\delta m$ positions in a terminal interval empty and apply the second-moment estimate on the remaining interval. [Matching lower count](the-moment-threshold-for-signs-returning-on-a-random-disagreement-mask.md#matching-upper-and-lower-probabilities)

For $0<\lambda<1-\delta$, a layer $|J|=\lfloor\lambda m\rfloor$ contributes at most $\exp[m((1-\delta)h(\lambda/(1-\delta))+o_{H\to0}(1)+o_m(1))]$ masks to $E_m$. Substitute $x=\log(\lambda/(1-\delta-\lambda))$ in (1). Division by the layer size gives the excess cost stated above and, for general $\lambda$, the lower bound $h(\lambda)-(1-\delta)h(\lambda/(1-\delta))$ on the conditional probability exponent in successive limits. If $\lambda>1-\delta$, the deterministic bound on a prescribed mask gives $s_J\le\exp[-|J|(H-O(H e^{-c/H}))]$, so the intersection is empty at all sufficiently small $H$. This follows by identifying signs with shifted and doubled binary digits and applying the native maximum-atom estimate on the prescribed sites. [Arbitrary-mask maximum-atom bound](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

Dividing (1) by the count at zero bounds the normalized log moment generating function of $|J|$ under uniform sampling in $E_m$ by $(1-\delta)\log((1+e^x)/2)+o_x(1)$ in successive limits. Its derivative at zero on the right is $(1-\delta)/2$. Applying the exponential Markov bound with a small fixed $x$ of either sign proves the asserted concentration. More precisely, for $0<\lambda<1-\delta$ on either side of $(1-\delta)/2$, the probability exponent for the outward tail is at least

```math
 (1-\delta)\left[\log2-h\left(\frac{\lambda}{1-\delta}\right)\right]-o_{H\to0}(1).
```

## The exact count on the lower-density side

For $0<v\le1/2$ the biased mask has another realization. Choose $b$ with $2b(1-b)=v$ and take the disagreement set of two independent words of independent Bernoulli-$`b`$ bits. Conditional on disagreement, either sign is equally likely at every occupied position. Thus $\mathbb E_v s_J$ is their endpoint collision probability. The same archimedean box of at most $e^{nH+O_\alpha(\log(2n))}$ endpoints works for every choice of bit bias. Cauchy–Schwarz therefore gives $\mathbb E_v s_J\ge e^{-nH-O_\alpha(\log(2n))}$ on a prefix of length $n$.

For the second moment use the biased binomial bound above with $q=2$ and $l=\lfloor vr/2\rfloor$. The binomial lower tail is $e^{-c_v r}$ or smaller, while $\log G(l)=-rH+O_v(e^{-c_v/H})$. Hence $\mathbb E_v s_J^2\le e^{-2nH+C_v nH e^{-c_v/H}}$. Paley–Zygmund shows that $s_J\ge\tfrac12\mathbb E_v s_J$ on a set of biased probability at least $e^{-C_v nH e^{-c_v/H}-O_\alpha(\log(2n))}$. A typical occupancy interval $\big||J|/n-v\big|\le\eta$ can be imposed simultaneously, since its complement has probability at most $2e^{-2\eta^2 n}$ and $H$ can be taken sufficiently small for each fixed $\eta>0$.

Take $n=\lfloor(1-\delta-\epsilon)m\rfloor$ and prescribe an empty suffix. The signing fraction on the full mask then equals that on the prefix. For every fixed $\epsilon>0$, the preceding successful prefix signings meet the full threshold at all sufficiently large widths. Under the biased law the empty suffix costs $(1-v)^{m-n}$. Sending $\epsilon$ to zero after the width limit proves that (1) is sharp in the successive limits for every fixed $x\le0$. One may extract a count at fixed density directly. On the typical prefix interval each mask has biased probability at most $\exp[-n h(v)+n\eta |\log(v/(1-v))|]$. Set $v=\lambda/(1-\delta)$. For $0<\lambda\le(1-\delta)/2$ this proves, along any hypothesized sequence $H\to0$,

```math
 \lim_{a\downarrow0}\ \lim_{H\to0}\ \lim_{m\to\infty}
 \frac1m\log \#\{J\in E_m:\,\big||J|/m-\lambda\big|\le a\}
       =(1-\delta)h\left(\frac{\lambda}{1-\delta}\right).                \qquad (2)
```

Here (2) means that the iterated lower and upper limits agree; no existence of the intermediate limits is required. For its lower bound take $\epsilon,\eta$ small compared with $a$, then use the typical prefix count and send $a$ to zero. Its upper bound is (1) with $x=\log(v/(1-v))$, with an additional $|x|a$ for the density window. This proves sharpness throughout the lower-density half of the predicted profile. Exact weight layers can contain congruence obstructions, hence the shrinking density window in (2).

## Dependence between positions

For independent Bernoulli bits of density $`v_*=(1-\delta)/2`$, the entropy per position is $`h(v_*)`$. The uniform law on $E_m$ has entropy $\log|E_m|$, whose per-position value tends to $(1-\delta)\log2$ in successive limits. Consequently its relative entropy per position with respect to those independent bits tends to

```math
                  h(v_*)-(1-\delta)\log2>0.
```

Indeed its cross entropy against the product law depends only on $\mathbb E(|J|/m)$, which tends to $`v_*`$. Strict concavity of $h$ between $0$ and $1/2$ gives the positive difference. The same difference measures dependence even if the origin is randomized. Apply an independent uniform cyclic rotation to a sampled mask. Each bit then has the same marginal, and mixing the $m$ rotations changes the total entropy by at most $\log m$. Thus the sum of the marginal entropies minus the joint entropy has the displayed positive limit per position. This argument permits macroscopic inhomogeneity and does not assert that every successful mask contains an empty interval.

If the success test also requires the colliding endpoint to have fair-word mass at least $e^{-tm}$ for $t>H$, interpret $s_J$ in the threshold as the joint conditional probability of that event and return. The upper bound (1) applies by domination by $s_J$. The lower count at zero in the cited result holds with the same exponential correction for each fixed source and $t>H$, so the density conclusion and the entropy statement persist. At any fixed source with $H<\log2$, the partitions of all width-$`m`$ words by their native endpoints and by their value at any scalar root modulo $p\ge2^{m-1}$ agree for sufficiently large $m$. Indeed the norm of every nonvanishing difference is at most $m^{\deg\alpha}e^{(m-1)H}<p$. All the statements therefore apply to the corresponding ordinary subset sums in those prime cycles. A positive lower bound for $H$ over all nontorsion units remains open.

A continuation argument for the Boolean noise polynomial extends the matching lower count in (2) through the entire interval $0<\lambda<1-\delta$. [Dense-mask estimate](how-dense-a-returning-signed-polynomial-can-be-at-a-small-unit.md#mask-counts-at-high-density)
