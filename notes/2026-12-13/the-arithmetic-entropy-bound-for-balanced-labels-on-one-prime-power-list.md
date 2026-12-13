# The arithmetic entropy bound for balanced labels on one prime power list

Let $`n=\lceil\log_2p\rceil`$, $`2\le t\le n`$, $`k=\lfloor n/t\rfloor`$, and $`r=n-tk`$. Choose $`t`$ disjoint, labeled $`k`$-element subsets uniformly from the $`n`$ positions. For $`x\in\mathbb F_p^\times`$, let $`X_i`$ be the sum of the powers $`x^j`$ in subset $`i`$. Write $`X=(X_1,\ldots,X_t)`$ and $`H_a(X)`$ for its Rényi entropy in nats, including log support at $`a=0`$ and minus log peak at $`a=\infty`$. Put

```math
 F(v)=\left(\frac{\ln v}{\ln\ln v}\right)^3,\qquad
 \mathcal D=\liminf_{\deg\alpha\to\infty}F(\deg\alpha)\ln M(\alpha),
```

where $`v`$ is large and $`\alpha`$ ranges over nontorsion algebraic units. For every integer schedule $`2\le t=t(n)=o(F(n))`$, including each fixed $`t`$, and every Rényi order $`0\le a\le\infty`$,

```math
 \liminf_{p\to\infty}\frac{F(n)}{(t-1)n}
     \min_{\mathop{\rm ord}_p(x)>2n^2}H_a(X)=\mathcal D\ge\frac94.         \qquad (1)
```

The lower bound holds at every eligible multiplier along every such sequence, uniformly in the entropy order. The upper bound uses a sequence of eligible reductions if $`\mathcal D`$ is finite. At fixed $`t`$ this gives the full factor $`t-1`$ at the degree-dependent scale. An earlier comparison identified whether the collision entropy has a positive linear rate under Lehmer and treated sparse groups of growing number. [Entropy of disjoint labeled readings](how-many-disjoint-sparse-readings-retain-the-entropy-of-a-random-labeling.md) · [Arithmetic coefficient and Louboutin’s bound](two-positions-per-block-suffice-for-many-distinct-sums-in-a-prime-cycle.md#passing-the-pairs-through-reduction)

## A bound on the actual prime cycle from one reference label

Use dual characters on the additive prime group with normalized counting measure. Define

```math
 I_n(\theta,x)=\int\prod_{j=0}^{n-1}(1-\theta\sin^2(\pi\chi(x^j)))\,d\chi,
 \qquad L_n(\theta,x)=-\ln I_n(\theta,x),\qquad \theta=1-e^{-1/t}.
```

For an absolute $`C_1`$, with no order restriction on $`x`$,

```math
 H_\infty(X)\ge(t-1)L_n(\theta,x)-C_1 t\ln(k+1).                        \qquad (2)
```

First fix any set of $`r`$ unassigned sites. On the other $`tk`$ sites choose iid uniform labels in $`\{1,\ldots,t\}`$. The first $`t-1`$ readings determine the last by subtracting from the known total of the used sites. In their Fourier transform put $`\chi_t=0`$. For any phases $`u_i=\exp(2\pi i v_i)`$ the squared modulus of the one-site factor is

```math
 \left|t^{-1}\sum_i u_i\right|^2
   =1-\frac4{t^2}\sum_{i\lt l}\sin^2(\pi(v_i-v_l)).
```

Hence its modulus is at most $`\exp[-t^{-1}\mathbb E_b\sum_{i\ne b}\sin^2(\pi(v_i-v_b))]`$ for a uniform reference label $`b`$. Every unordered pair occurs for exactly two reference labels. Use the same $`b`$ over all sites, sum the exponents and apply convexity of the exponential. For each fixed $`b`$, the characters $`(\chi_i-\chi_b)_{i\ne b}`$ are independent uniform characters. Indeed they give an invertible coordinate change on the $`t-1`$ free characters, including when $`b\ne t`$ because $`\chi_t=0`$. Fourier inversion, the triangle inequality and $`e^{-z/t}\le1-\theta z`$ for $`0\le z\le1`$ bound the iid peak by the product of $`t-1`$ identical one-dimensional integrals on the retained sites. Restoring the $`r`$ omitted factors can decrease each integral by at most a factor $`(1-\theta)^r=e^{-r/t}`$. Thus the iid peak is at most $`e^{(t-1)r/t}I_n(\theta,x)^{t-1}`$.

Condition on every label occurring exactly $`k`$ times. Its probability is $`(tk)!/((k!)^t t^{tk})\ge(C\sqrt{k+1})^{-t}`$ by Stirling's inequalities. Conditioning increases any atom by at most the reciprocal. The bound is uniform in the omitted set, so averaging over its uniform choice proves (2). In particular the conditioning and the remainder together cost $`O(t\ln(k+1))`$, even if the remainder is close to $`t`$.

## A finite-group lower bound in terms of dissociation

Let $`b`$ be the maximum size of a subset of the original positions whose binary sums are all distinct. For every $`0<\theta<1`$,

```math
 L_n(\theta,x)\ge\frac{3n}{8}\min\!\left(\theta,\frac b{2n-1}\right).
                                                                            \qquad (3)
```

Set $`V=(2n-1)/b`$. The translated dissociated-set inequality gives $`\ln\mathbb E_\chi\exp(\lambda\sum_j\cos(2\pi\chi(x^j)))\le Vn\lambda^2/2`$. Indeed every site occurs exactly $`b`$ times over the $`2n-1`$ clipped translates of a dissociated set of size $`b`$. Each translate is dissociated, since an index shift multiplies the power values by a common nonzero scalar. Hölder with these translates, followed on each by the exponential chord inequality and character orthogonality, gives the displayed bound. For $`v=\min(\theta,1/V)`$, multiply $`1-\theta\sin^2 u\le e^{-v\sin^2 u}`$ over sites and take $`\lambda=v/2`$. This gives (3). [Translated-set Fourier estimate](how-the-sparser-symbol-in-each-prescribed-block-controls-ordinary-prime-sums.md#a-finite-group-bound-retaining-every-block-weight)

Consequently the finite-group lower bound is $`H_\infty(X)\ge c(t-1)\min(n/t,b)-C_1t\ln(k+1)`$. Since $`b\gg n/F(n)`$ at every eligible mark, this gives $`H_\infty(X)\gg n\min(1,t/F(n))`$ when $`k\to\infty`$. For this conclusion the conditioning error divided by $`(t-1)n/F(n)`$ is $`O(F(n)\ln(n+1)/n)`$ when $`t\le F(n)`$. For $`t>F(n)`$ its ratio to $`n`$ is $`O(\ln(k+1)/k)`$.

## Thinning and the cost of projection to the prime

Fix a sequence on which $`t=o(F(n))`$ and $`F(n)H_\infty(X)/((t-1)n)`$ is bounded. Write $`f=F(n)`$. By (2), $`L_n(\theta,x)=O(n/f)`$. Since $`f\theta\to\infty`$, (3) gives $`b=O(n/f)`$. The all-prime rank filtration therefore supplies a marked nontorsion algebraic unit $`\alpha`$ of degree $`d\le n`$ and a cutoff $`W\asymp n/b\gg f`$. On a mask of $`h`$ sites each modular binary fiber contains at most $`\exp(h\epsilon)`$ distinct native sums, where $`\epsilon=C(1+W)e^{-2W}`$. The same marked unit works for every mask. [Measured rank and the mask fiber bound](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#a-lattice-cutoff-from-the-measured-rank)

Take a random subset $`J`$ of the sites, each included with probability $`\theta`$ independently. The identity $`1-\theta\sin^2 u=1-\theta+\theta\cos^2u`$ expresses $`I_n(\theta,x)`$ as the mean collision probability of fair binary sums on $`J`$. For each mask Cauchy–Schwarz in each projected fiber bounds the prime collision probability by $`e^{|J|\epsilon}`$ times its native analogue. Write $`I_n(\theta,\alpha)`$ for the same integral on the dual of $`\mathbb Z[\alpha]`$. Tilting the independent mask gives

```math
 I_n(\theta,x)\le(1-\theta+\theta e^\epsilon)^n I_n(\theta',\alpha),
 \qquad \theta'=\frac{\theta e^\epsilon}{1-\theta+\theta e^\epsilon}\ge\theta.
```

The native integral decreases with its argument. Thus $`L_n(\theta,x)\ge L_n(\theta,\alpha)-n\theta(e^\epsilon-1)`$. The loss is $`o(n/f)`$ here. In particular the projection comparison is applied only on the actually retained sites in the random mask.

For any $`0<g\le\ln M(\alpha)`$ with $`g/\theta`$ sufficiently small, the native estimate at every width is

```math
 L_n(\theta,\alpha)\ge ng(1-Ce^{-c\theta/g}).
```

This follows from the stride and reflected Gaussian estimate for the thinned cosine product. Its proof chooses $`u=\lceil1/g\rceil`$, uses Hölder at a stride accounting for the degree drop of the power, and bounds the lower tail of $`\mathrm{Bin}(u,\theta)`$. It allows a lower proxy $`g`$ for the actual logarithmic measure uniformly in that measure and the degree. [Thinned scalar estimate following (6)](two-positions-per-block-suffice-for-many-distinct-sums-in-a-prime-cycle.md#a-pair-in-each-block-at-an-algebraic-unit)

For every fixed $`0<A<\mathcal D`$ the marked unit has $`\ln M(\alpha)\ge A/f`$ for all large $`n`$. This follows from $`d\le n`$, eventual increase of $`F`$, and the positive minimum at bounded degree. Choose $`g=A/f`$. Then $`\theta/g\to\infty`$ and $`L_n(\theta,x)\ge(A-o(1))n/f`$. Equation (2) proves the lower inequality in (1) for the peak. Monotonicity in the entropy order gives it at every order. If $`\mathcal D=+\infty`$, applying this to arbitrarily large fixed $`A`$ excludes a bounded normalized subsequence.

## Matching the bound using reductions at the degree scale

Suppose $`\mathcal D`$ is finite. Choose units of degrees $`d\to\infty`$ with $`F(d)\ln M(\alpha)\to\mathcal D`$. The degree-scale prime reduction gives eligible marks at $`\ln p=d(\ln d)^4+O(1)`$. Their unrestricted binary support $`S_n`$ satisfies $`\ln|S_n|\le n\ln M(\alpha)+d\ln(2+4n)`$, where $`F(n)\sim F(d)`$ and $`F(n)d\ln(2+4n)/n\to0`$. [Degree-scale reductions and conjugate box](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale)

The first $`t-1`$ sums and the set of $`r`$ omitted positions determine the last sum. The tuple support has size at most $`|S_n|^{t-1}\binom nr`$. The normalized contribution of the latter factor is at most $`2F(n)\ln(n+1)/n=o(1)`$. This proves the upper inequality for the support and therefore simultaneously for all orders. The argument identifies the coefficient on the $`n/F(n)`$ scale. A positive uniform lower bound at scale $`n`$ for the original binary word is still needed for Lehmer's conjecture.
