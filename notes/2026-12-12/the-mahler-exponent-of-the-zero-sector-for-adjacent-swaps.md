# The Mahler exponent of the zero sector for adjacent swaps

Let $\beta$ be a nontorsion algebraic unit, $H=\ln M(\beta)>0$, and suppose $\mathbb Q(\beta^2)=\mathbb Q(\beta)$. Use $n$ independent fair bits on the first $n$ powers. Condition two independent such words on having the same ordinary sum. Swap the two entries of each adjacent pair independently with probability $t$, using the same swap choices in both words. Let $s(t)$ be the probability they still agree. All site displacements are at most one.

For $H\to0$, degree $d=[\mathbb Q(\beta):\mathbb Q]$, and widths satisfying $d\ln(2n)=o(nH)$, we have for every fixed $0<t\le1/2$

```math
                       -\ln s(t)=(1+o(1))nH.                            \tag{1}
```

The same conclusion holds at the original widths $n=\lfloor\log_2 p\rfloor$ of the marked prime reductions in this regime. It applies in every signature. The result also holds with width tending to infinity first at each fixed unit and then $H$ tending to zero. The existence of units with $H\to0$ is conditional. If the Mahler gap fails, descent preserves the measure and makes all the power fields equal, so the hypothesis on the square covers possible obstructions in every signature. [Descent preserving the measure](which-position-permutations-preserve-all-ordinary-binary-collisions.md#descent-and-the-prime-criterion)

Let $f$ be the indicator of an ordinary collision having at least a quarter of its adjacent pairs unequal in their signed difference digits. Let $\mu_f$ be its spectral measure for the normalized Laplacian of the independent pair swaps, divided by the probability of an ordinary collision. Under the same conditions, for **every** $a_n\ge0$ tending to zero, including $a_n=0$, one has

```math
                     -\ln\mu_f([0,a_n])=(1+o(1))nH .                   \tag{2}
```

The exponent in this finite graph section thus recovers the logarithmic Mahler measure to leading order even when the spectral interval consists of the single eigenvalue zero. A positive absolute lower bound for this exponent per site remains open. [Definition of the measure and all-prime fixed-interval bounds](how-many-ordinary-collisions-can-survive-local-shuffles-of-the-powers.md#a-fixed-spectral-interval-for-adjacent-swaps)

## A fair collision on independently retained sites

Write $h=\ln M(y)>0$ for any unit $y$. In a list of $m$ powers of $y$ retain each position independently with probability $u>0$. Given this mask $J$, let $\rho_J(y)$ be the probability that two independent fair words on the retained sites agree. Uniformly for $0<h\le1/4$ and $h\le u\le1$ there are absolute $c,C>0$ such that

```math
       \mathbb E_J\rho_J(y)
             \le\exp[-m h(1-Ce^{-cu/h})].                              \tag{3}
```

Here the two words use the same random mask. Fourier inversion on the character torus of the additive lattice $\mathbb Z[y]$ writes the expectation as the integral of a product with factor $\phi_u(v)=1-u\sin^2(v/2)$ at each site. For an integer $r\ge1$ and $|v|\le\pi$,

```math
 \phi_u(v)^r\le e^{-ur v^2/\pi^2}
        \le \Theta(s)^{-1}\sum_{j\in\mathbb Z} e^{-sj^2}e^{ijv},
 \quad s=\frac{\pi^2}{4ur},\qquad \Theta(s)=\sum_j e^{-sj^2}.
```

The first inequality uses $\sin(|v|/2)\ge |v|/\pi$. For the second, apply the Poisson formula and pair the terms indexed by opposite shifts, using $\cosh z\ge1$. The majorant is positive.

Choose $k=re$ with $e=[\mathbb Q(y):\mathbb Q(y^k)]$ by iterating from $k=r$ the update $k\mapsto r[\mathbb Q(y):\mathbb Q(y^k)]$. Each term divides its successor by the tower formula and the sequence is bounded by $r[\mathbb Q(y):\mathbb Q]$. Split the sites into $r$ groups, in each period $k$ using $e$ consecutive residue classes per group. Apply Hölder with exponent $r$ to the resulting $r$ products. Within one group the $e$ progressions have independent characters because the first $e$ powers are linearly independent over $\mathbb Q(y^k)$. Also $\ln M(y^k)=rh$ by the degree and height formulas. The triangular Gaussian bound on a progression of length $l$ now bounds the integral by $[\Theta(s e^{2rh})/\Theta(s)]^l$, with an additional rank factor at most one. This bound follows by integrating the Gaussian Fourier series over the relation lattice, reflecting the roots inside the unit circle to get a triangular coefficient map with diagonal magnitude $M(y^k)$, and summing each shifted one-dimensional Gaussian at its maximum. The lengths sum to $m$ over all groups, including incomplete periods. [Finite progression estimate and triangular proof](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

The per-site upper bound on log probability is therefore $r^{-1}[\ln\Theta(s e^{2rh})-\ln\Theta(s)]$. Poisson summation rewrites its negative as

```math
   h+\frac{\ln\Theta(4ur)-\ln\Theta(4ur e^{-2rh})}{r}.
```

Take $r=\lceil1/(2h)\rceil$. Then $2rh\le3/2$, $4ur e^{-2rh}\gg u/h$, and $\ln\Theta(z)\ll e^{-z}$ on every fixed interval $z\ge z_0>0$. This proves (3).

## Two independent lines in the pair of readings

Put $m=\lfloor n/2\rfloor$, $y=\beta^2$, so $h=2H$. For a fixed set $J$ of swapped adjacent pairs consider just the bits originally at even sites in the first $2m$ positions. Their contributions in the two readings are $y^j(1,1)$ for $j\notin J$ and $y^j(1,\beta)$ for $j\in J$. These vectors lie on independent lines. Their joint fair collision probability is exactly $\rho_J(y)\rho_{J^c}(y)$. The other input bits add an independent vector; convolution can only decrease the collision probability by the $\ell^2$ contraction. Thus the original and permuted full readings have joint collision probability at most this product.

The function $J\mapsto\rho_J$ decreases under inclusion by the same convolution argument; $J\mapsto\rho_{J^c}$ increases. Under independent Bernoulli choices of sites the expectation of their product is at most the product of their expectations. This follows by induction on the number of sites, conditioning on the last bit, whose two conditional means vary in opposite directions. Combining with (3) gives for the averaged joint collision $C(t)$, when $u=\min(t,1-t)\ge 2H$ and $2H\le1/4$,

```math
                 C(t)\le \exp[-4mH(1-Ce^{-c u/H})].                    \tag{4}
```

The scalar collision $\rho$ satisfies $\rho\ge\exp[-nH-O(d\ln(2n))]$. Indeed the ordinary support fits in the embedding box with coordinate bounds $n\max(1,|z|^{n-1})$ for the conjugates $z$. Partition each real coordinate and each real and imaginary part of a complex coordinate into intervals of length $1/3$. The difference of two distinct lattice points in one cell would have all conjugate absolute values below one, contradicting its positive integer absolute norm. Counting the cells and applying Cauchy–Schwarz gives the stated uniform estimate. Division of (4) by $\rho$ bounds $s(t)$ above. For $t\le1/2$ the swap operator has nonnegative eigenvalues $(1-2t)^k$ and fixes constants. Hence $s(t)\ge\rho$, proving (1). The argument also gives (1) with $t\to0$ whenever $t/H\to\infty$.

## Shrinking the spectral interval to zero

The lower estimate $`\mu_f(\{0\})\ge\rho-2e^{-9m/32}`$ follows by projecting onto constants and applying Hoeffding's inequality to the unconditional number of unequal pairs. Along the specified widths the subtracted term is $o(\rho)$. For every $0<t<1/2$, the nonnegative transition kernel bounds $\langle f,P_t f\rangle/\rho\le s(t)$, and on $\Delta\le a$ its eigenvalues are at least $(1-2t)^{am}$. It follows that

```math
               \rho-2e^{-9m/32}\le\mu_f([0,a])
                    \le (1-2t)^{-am}s(t).
```

For $a=a_n\to0$, set $t=H/\sqrt{\max(a,H)}$. Then $t\to0$, $t/H\to\infty$ and $at=o(H)$. Substitution proves (2). At the prime width any nonzero native signed word has absolute norm at most $n^d e^{(n-1)H}<p$ eventually. All individual return indicators, including after any of the permutations, are consequently identical before and after reduction. This transfers their entire spectral measures.
