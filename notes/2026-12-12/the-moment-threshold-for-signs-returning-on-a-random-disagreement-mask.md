# The moment threshold for signs returning on a random disagreement mask

Let $J$ be a uniform subset of $[0,m)$ and $\alpha$ a nontorsion algebraic unit with $H=\log M(\alpha)$. Write $s_J$ for the fraction of the $2^{|J|}$ signings satisfying $\sum_{j\in J}\epsilon_j\alpha^j=0$, including $s_\varnothing=1$. All logarithms are natural. For positive integer $q$ define

```math
 L_q(\alpha)=\lim_{m\to\infty}-\frac1m\log\mathbb E_J s_J^q .
```

There is a transition at $qH=\log2$. Along any sequence of units and positive integers with $H\to0$ and $qH\to u\in[0,\infty]$,

```math
                         L_q(\alpha)\longrightarrow \min(u,\log2).       \qquad (1)
```

For $0<\delta<1$, the width exponent $I_\delta(\alpha)$ of the probability that $s_J\ge e^{-(1-\delta)mH}$ satisfies, for every sufficiently small $H$,

```math
 \delta\log2-\frac{CH}{\log(1/H)}\ \le\ I_\delta(\alpha)\ \le
 \ \delta\log2+C(1-\delta)H\exp[-2\log2/(\mathrm e H)] .                  \qquad (2)
```

Both inequalities also hold for a collision ending in a heavy native fiber, defined below. The constants and the upper threshold on $H$ are absolute. The proofs take the width limit at each fixed source. Neither assertion presupposes a sequence with $H\to0$.

## The binomial bound at every width

Choose an integer $r\ge1$ and $k=re$ with $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]$. Iterating $k\mapsto r[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]$ starting at $r$ gives a bounded divisibility chain, hence such a $k$. For $\beta=\alpha^k$ we have $\log M(\beta)=rH$. For real $w>0$ put

```math
 D_s=\sum_{v\in\mathbb Z} e^{-v^2/(2s^2)},\qquad
 G(w)=\frac{D_{(\sqrt{w}/2)e^{-rH}}}{D_{\sqrt{w}/2}} .
```

Take $`K\sim\mathop{\mathrm{Bin}}(r,1/2)`$, $1\le l\le r$ and $p=\Pr(K<l)$. For every width and every degree,

```math
                  \mathbb E s_J^q\le [p+(1-p)G(l)^q]^{m/r}.              \qquad (3)
```

To prove this, sample $q$ independent signings conditional on the same mask. On the ambient torus of $q$ independent Haar characters of $\mathbb Z[\alpha]$ the one-site characteristic function is $\Psi(y)=(1+\prod_i\cos(2\pi y_i))/2$. Fourier inversion on this ambient torus gives the exact joint return probability, including when the increments span a proper sublattice. Group the positions $a+kj$ according to $a=te+h$, with $0\le t<r$ and $0\le h<e$. Hölder over the $r$ groups raises each group integrand to the power $r$. Within a group the progression characters for its $e$ residues and all its lanes are independent Haar characters of $\mathbb Z[\beta]$. Indeed the additive sublattices $\alpha^{te+h}\mathbb Z[\beta]$ form a direct sum, and Haar measure restricts to Haar measure on its character group.

Write $D(y)=\prod_i|\cos(2\pi y_i)|$. At each site $0\le\Psi(y)^r\le\mathbb E D(y)^K$. Use independent copies of $K$ at the sites. Retain the sites with $K\ge l$, drop the others, and replace retained exponents by $l$. On any deterministic retained subset $S$ of a progression we have the one-lane inequality

```math
 \int\prod_{j\in S}|\cos(2\pi\chi(\beta^j))|^w\,d\chi\le G(w)^{|S|}.     \qquad (4)
```

Doubling the Haar character preserves Haar probability. The resulting $|\cos(\pi t)|^w$ is bounded by $`\exp[-w\pi^2\|t\|^2/2]`$, which is majorized by the characteristic function of the discrete Gaussian with parameter $\sqrt w/2$. Integration gives the mass of the Gaussian words vanishing at $\beta$. The reflected-polynomial lattice estimate bounds its unnormalized mass by $D_{(\sqrt{w}/2)/M(\beta)}^{|S|-d_S}$, where $d_S$ is the rational rank of the retained powers. Division by $D_{\sqrt w/2}^{|S|}$ and dropping the rank improvement proves (4) for arbitrary gaps and real $w>0$. Independence over the $q$ lanes gives $G(l)^{q|S|}$. Averaging over $S$ and multiplying the progression factors to the power $1/r$ proves (3). [Gaussian lattice estimate for arbitrary subsets, equation (3)](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

Choose $r$ nearest to $1/(2H)$. For any fixed $0<\eta<\log2$, take $l=\lfloor\gamma r\rfloor$ where $0<\gamma<1/2$ and $-\gamma\log\gamma-(1-\gamma)\log(1-\gamma)<\eta/2$. The binomial tail satisfies $p\le e^{-r(\log2-\eta/2)}$. Poisson summation gives $\log G(l)=-rH+O_\eta(e^{-c_\eta/H})$. Thus whenever $qH\le\log2-\eta$ and $H$ is sufficiently small depending only on $\eta$, (3) yields

```math
             \log\mathbb E s_J^q
                 \le -qmH+C_\eta qmH e^{-c_\eta/H}.                    \qquad (5)
```

## Two thresholds at the transition

Let $1<l\le r$ and $0<b<1$. Set $A=G(1/b)^{bq}$, $B=G((l-1)/(1-b))^{(1-b)q}$. A refinement valid at every width is

```math
 \mathbb E s_J^q\le
   [2^{-r}+\Pr(0\lt K\lt l)A+\Pr(K\ge l)AB]^{m/r}.                           \qquad (6)
```

Condition on all the $K$ values on a progression. Its integrand is bounded by the product of $D(y_j)$ over $K_j>0$ times the product of $D(y_j)^{l-1}$ over $K_j\ge l$. Apply Hölder to these two products with exponents $1/b$ and $1/(1-b)$. Equation (4) in each independent lane bounds the integral by $`A^{\#\{K_j>0\}}B^{\#\{K_j\ge l\}}`$. Independence across sites gives (6). This step uses (4) only on two deterministic subsets for each realization of the binomial draws.

For the same nearest $r$, take $b=H^{1/3}$ and $l=\lceil 1/b\rceil$. When $1/2\le qH\le1$, both Gaussian parameters squared in (6) are of order $H^{-1/3}$. The formula $D_s=\sqrt{2\pi}s(1+2\sum_{a\ge1} e^{-2\pi^2s^2a^2})$ gives $AB\le e^{-qrH}(1+C e^{-cH^{-1/3}})$ and $A\le e^{-cH^{-2/3}}$, with absolute constants. The number of binomial outcomes with $0<K<l$ is at most $\exp[O(H^{-1/3}\log(1/H))]$. In (6) this gives the following finite-width estimate throughout that interval:

```math
 -\frac1m\log\mathbb E s_J^q
 \ \ge\ -\frac1r\log(e^{-rqH}+2^{-r})-CH e^{-cH^{-1/3}}.               \qquad (7)
```

To check the limiting upper bound, concatenating two returning signed words on disjoint consecutive blocks gives $s_{J\sqcup(m+J')}\ge s_Js_{J'}$. Thus the width limit $L_q$ exists by subadditivity of minus the log moment. The empty support has probability $2^{-m}$. Also $\mathbb E s_J$ equals the ordinary collision probability of two independent fair binary words. Their endpoints form a set of size at most $e^{mH+O_\alpha(\log(2m))}$ by counting the algebraic integer lattice in its archimedean box. Indeed embedding radii can be taken as $m\max(1,|\sigma\alpha|)^{m-1}$, all at least one, and the volume after bounded enlargement is at most this estimate. Cauchy–Schwarz and Jensen give $L_q\le qH$. Hence $L_q\le\min(qH,\log2)$. Equations (5) and (7) give the matching limit in (1) when $u\le\log2$. For $u>\log2$, monotonicity of $L_q$ in $q$ and (7) at the integer nearest $\log(2)/H$ give the limit.

## Matching upper and lower probabilities

Let $z_J(t)$ be the probability, conditional on the disagreement set $J$ of two independent fair binary words, that their endpoints agree and have mass at least $e^{-tm}$ under the fair width-$`m`$ law. The common bits outside $J$ are sampled too. Fix any $t>H$. We use $I_\delta$ for the width exponent of $\Pr(s_J\ge e^{-(1-\delta)mH})$ and $I_\delta^{(t)}$ for the corresponding exponent for $z_J(t)$. Both limits exist. Concatenation multiplies lower bounds for $s_J$ and $z_J(t)$: for the latter, the probability mass at the concatenated endpoint is at least the product of the two block masses. The threshold also multiplies, so the event probabilities are supermultiplicative. For $z_J(t)$ they are positive at all sufficiently large widths since on an empty mask the fraction of light endpoints sampled is at most $e^{-m(t-H)+O_\alpha(\log(2m))}$. Eventual positivity suffices for the usual subadditive limit by division with bounded remainders chosen among sufficiently large widths.

For the lower bound on the exponent, tilt the mask to independent occupancy probability $v$. Its signed characteristic function can have either sign, but its absolute value is bounded by $1-v+vD(y)$. The proof of (6) applies with $`K\sim\mathop{\mathrm{Bin}}(r,v)`$ and with $2^{-r}$ replaced by $(1-v)^r$.

Take $r=\lfloor\log(1/H)/(16H)\rfloor$, $b=H^{1/3}$ and $l=\lceil1/b\rceil$. Use $q$ equal to either of the two integers bracketing $\log(2)/H$ and set $v=1-e^{-qH}$, so $v=1/2+O(H)$. At this choice the two main terms in the tilted (6) have the same exponential scale. The smaller squared Gaussian parameter is at least $c H^{-1/3+1/8}$ after multiplication by $e^{-2rH}$. Poisson summation gives $AB\le e^{-qrH}(1+o(1))$. Also $A\le e^{-cbr}$, whereas $\Pr_v(0<K<l)/(1-v)^r\le \exp[O(l\log r)]=e^{o(br)}$. Thus $\mathbb E_v s_J^q\le[3e^{-qrH}]^{m/r}$ for all sufficiently small $H$. For the event $`E=\{s_J\ge e^{-(1-\delta)mH}\}`$ Markov's inequality gives $m^{-1}\log\Pr_v(E)\le-\delta qH+(\log3)/r$.

To return to the fair measure without a rounding loss, put $x=\log(v/(1-v))$ and $Z_E(x)=\sum_{J\in E}e^{x|J|}$. At both choices of $x$ we have $qH=\log(1+e^x)$, so

```math
 \frac1m\log Z_E(x)\le(1-\delta)\log(1+e^x)+\frac{\log3}{r}.
```

The two $x$ values straddle zero and have distance $O(H)$. Convexity of $\log Z_E$ bounds its value at zero by interpolation. The second derivative of $\log(1+e^x)$ is at most $1/4$, so the interpolation adds only $O(H^2)$ to the preceding upper bound at zero. If the two integers coincide, use that point directly. Dividing $Z_E(0)$ by $2^m$ gives $I_\delta\ge\delta\log2-CH/\log(1/H)$. Since $z_J(t)\le s_J$ the same estimate holds for $I_\delta^{(t)}$.

For the matching lower probability use the two-sign estimate

```math
 \mathbb E s_J^2\le e^{-2mH+CmH\exp[-2\log2/(\mathrm e H)]}.
```

It follows by applying the power-progression Gaussian bound separately to the two independent character coordinates of the rotated kernel $(2+\cos(2\pi u)+\cos(2\pi v))/4$. [Two-sign estimate and its sharp scalar majorant](how-often-a-disagreement-mask-has-too-many-returning-signs.md#the-sharper-exponent-for-two-signings)

Fix $0<\epsilon<1-\delta$, and put $n=\lfloor(1-\delta-\epsilon)m\rfloor$. Force the last $m-n$ positions of $J$ empty, at probability $2^{-(m-n)}$. On the first $n$ positions, the light endpoints contribute at most $e^{-tn}$ to the ordinary pair collision. Consequently $\mathbb E z_J(t)\ge e^{-nH-O_\alpha(\log(2n))}-e^{-tn}$. Paley–Zygmund and the second-moment estimate give, for $J$ on these $n$ sites,

```math
 \Pr\bigl(z_J(t)\ge\tfrac12\mathbb E z_J(t)\bigr)
 \ \ge\ \exp[-C nH e^{-2\log2/(\mathrm e H)}-O_{\alpha,t}(\log(2n))].
```

On the forced-empty suffix a common fair word has a heavy endpoint with probability $1-o(1)$ by the endpoint count at width $m-n$. The product of the prefix and suffix conditional success probabilities on this family exceeds $e^{-(1-\delta)mH}$ at every sufficiently large $m$, because $\epsilon Hm$ absorbs the polynomial losses. Multiplying the two event probabilities, passing to the width limit, and then taking $\epsilon\downarrow0$ gives $I_\delta\le I_\delta^{(t)}\le\delta\log2+C(1-\delta)H e^{-2\log2/(\mathrm e H)}$. This proves (2). For fixed $\delta<1$ and sufficiently small $H$, removing the one empty mask has no effect on these exponents.

For any fixed source with $H<\log2$, all these counts at width $m$ are identical at every scalar reduction modulo any prime $p\ge2^{m-1}$ once $m$ is large enough. A nonzero native signed difference has nonzero integral norm of absolute value at most $m^{\deg\alpha}e^{(m-1)H}<p$. Hence reduction preserves the entire endpoint partition, with every fiber mass and the signings for each prescribed support. The argument does not furnish an absolute positive lower bound on $H$. [Transfer of ordinary subset sums to the prime cycle](dense-parity-supports-that-can-be-signed-in-a-large-native-fiber.md#transfer-to-the-actual-ordinary-prime-multiplier)
