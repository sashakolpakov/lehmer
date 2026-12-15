# A uniform binary width from paired conjugates and radial volumes

Put $\lambda=2049/2048$ and $B=216\cdot10^{23}$. Let $K_n(x)$ count the distinct sums of subsets of $1,x,\ldots,x^{n-1}$. For every nontorsion algebraic unit $\alpha$ and every positive integer $n$,

```math
 K_n(\alpha)>\lambda^{\min(n,B)}.
```

For every prime $p$ and every nonzero residue $x$, the same conclusion holds with exponent $`\min(n,B,\lceil\log_2 p\rceil,\mathop{\mathrm{ord}}_p x)`$. This increases the previous width $4.65\cdot10^{24}$ at this base to $2.16\cdot10^{25}$. A second consequence is $\log M(\alpha)>1/2000$ for every nontorsion algebraic unit of degree at most $2.75\cdot10^{19}$. These are finite initial intervals. The argument leaves unbounded degrees and widths open. [Previous width at this base](disjoint-large-powers-of-slow-multipliers-at-every-prime.md) · [Exact numerical checks](verify_paired_radial_binary_width.py)

## Paired columns supply a uniform discriminant improvement

Write $H=\log M(\alpha)$ and suppose $H\le1/2000$. Multiply the roots within each class of conjugates with root-of-unity quotient. The resulting unit has the same $H$, stable degree $d_0$ dividing the original degree $d$, and distinct conjugates with nontorsion quotients. The previous degree certificate gives $d_0>10^{19}$. The unit is reciprocal by Smyth's nonreciprocal bound. Use the prime multiplicities of the previous width proof, with $T=1760$, $U=705144$, $V=54538$, $v=V/(2TU)$, prime product and derivative factor $A$, and weighted geometric mean $G$ of the root discriminants of the power polynomials. Write $L=d_0T$. [Class products, multiplicities and degree certificate](an-all-prime-binary-subset-bound-through-four-septillion-positions.md#the-width-forced-by-the-powered-discriminants)

Let $y=4c/d_0$ be the fraction of conjugates that are nonreal and off the unit circle. The trace field has real embedding fraction $1-y$. The unconditional discriminant estimate gives $G>60.7^{1-y}22.35^y$. Each of the $c$ complex trace pairs contributes two disjoint pairs of conjugates with equal argument and opposite log radii. At exponent one the multiplicity is $m=200$. Set

```math
 C_m=\sum_{i=0}^{m-1}\log\!\left((2i+1)((2i)!/i!)^2\right),\quad
 \ell_m=m^2\log L-C_m+e_m,\quad
 e_m=\sum_{i=0}^{m-1}\sum_{l=1}^i\log(1-l^2/L^2).
```

Here $\ell_m$ is the log squared derivative-column volume at one. Grouping the two sets of derivative columns in a single volume, then applying Jensen over the $c$ pairs, subtracts at least $2c g_m(t)$ from the upper log squared determinant, where $t=2H/(d_0 y)$ and $g_m(t)=\max(0,2\ell_m-\ell_{2m}-2m^2\log(2\sinh t))$. For $y=0$ the saving is zero. One may keep the full power-polynomial discriminants on the lower side of the same determinant. Thus its comparison gives

```math
 H\ge v\left(\frac{\log A}{V}+\log\frac{G_{\rm eff}}{d_0T}\right),\qquad
 \log G_{\rm eff}=\log G+\frac{y}{2V}g_m(t).
 \tag{1}
```

The pairing bound follows by coalescing the two groups of variables in a Schur alternant. The cross difference supplies the factor $(2\sinh t)^{m^2}$ in each minor. The sum of the squared confluent minors at one is $e^{\ell_{2m}}$. [Paired-column proof and averaging over the signature](../2026-12-14/the-exact-cubic-logarithmic-gram-margin-in-all-signatures.md#pairing-columns-with-the-same-angle) · [Discriminant estimate from the trace field](an-all-prime-binary-subset-bound-through-four-septillion-positions.md#what-the-next-window-requires-of-the-conjugates)

We claim $G_{\rm eff}>2.70\cdot22.35=60.345$ in every signature. Set $a=m^2/V$ and $b=\log(60.7/22.35)$. If $y<1/1000$, the trace-field bound alone gives $\log(G/22.35)>(999/1000)b>\log(2.70)$. Otherwise $t<10^{-18}$. Since $L>10^{19}$, the inequality $-\log(1-z)\le2z$ for $0\le z\le1/2$ gives $-e_m\le2m^4/L^2<10^{-20}$. The derivative factors satisfy $\exp((C_{2m}-2C_m)/(2m^2))>700$ by an integer comparison. Using $e_{2m}\le0$ and $\sinh t\le te^t$ now gives

```math
 \frac{g_m(t)}{2m^2}\ge\log\!\left(\frac{700y}{4TH}\right)+e_m/m^2-t>\log(198y).
```

The log improvement over $22.35$ is at least $(1-y)b+ay\log(198y)$. Its minimum over positive real $y$ is $b-(a/198)\exp(b/a-1)$. Since $.999<b<1$ and $.73<a<.735$, this exceeds $.999-.735\cdot1.45/198>\log(2.70)$. This proves the claim. The earlier integer degree certificate with root discriminant $22$ works through $`D=10\,061\,914\,032\,501\,761\,895`$. Replacing $22$ by $60.345$ in (1) scales this cutoff by $60.345/22$, which gives the asserted degree bound.

## The first width bound

Let $s=\log\lambda$, $\eta=1/2002$, $\epsilon=10^{-9}$, and suppose $E=\log K_n\le sn$ with $n\le B$. At a prime also assume $n\le\lceil\log_2 p\rceil$ and $`n\le\mathop{\mathrm{ord}}_p x`$. Since $s<\eta$ and $B<2^{128}$, the previous resultant argument transfers the complete binary partition to a nontorsion unit. For native sums this step is unnecessary. The previous theta estimate supplies $H<1/2000$ and $E/n>H+3.52d/n-\epsilon$. [Partition transfer and the finite theta estimate](an-all-prime-binary-subset-bound-through-four-septillion-positions.md#transferring-the-entire-binary-partition)

For any $b_0$ for which $E/n>H+b_0 d/n-\epsilon$, put $w=b_0d/(vn)$. Rearranging (1) yields

```math
 n>\frac{G_{\rm eff}\,e\,b_0\,A^{1/V}}{vT}\,e^{-(s+\epsilon)/v}
           \frac{d}{d_0}\frac{e^{w-1}}{w}.
 \tag{2}
```

At $b_0=3.52$, $G_{\rm eff}=22.35$ and $s$ replaced by $\eta$, the coefficient before the last two factors exceeds $4.55\cdot10^{24}$ by the earlier integer certificate. Substituting $s$ multiplies it by $e^{(\eta-s)/v}$. The Taylor polynomial through degree seven gives $4.55e^{(\eta-s)/v}>7.62289$. Including the effective discriminant multiplier $2.70$ therefore gives a width coefficient greater than $20.5818\cdot10^{24}$. If $w\le1/2$, the last factor is at least $2/\sqrt e$, which would already force $n>B$. Consequently

```math
 H\lt s+\epsilon-v/2\lt h_*:=0.00047718,\qquad n/d>3.52/(s+\epsilon)>7200.
 \tag{3}
```

## Radial volumes across a binary progression

Take $r=250$. Choose $k=re$ with $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]$. Put $\beta=\alpha^k$, $D=d/e$, and $H_\beta=rH$. Split the sites into $k$ progressions of common difference $k$. By (3) each has length $l\ge28D$. The native collision bound applies Hölder to $r$ groups, and on each progression bounds the integral by the probability of a zero sum of independent discrete Gaussians of parameter $\sigma^2=r/2$. The logarithm of binary support is at least minus the log collision probability. [Gaussian comparison for the progressions](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

Let $P$ be the minimal polynomial of $\beta$. The integral relations in a progression are generated by the coefficient vectors of the $l-D$ consecutive shifts of $P$. Denote their successive squared Gram–Schmidt lengths by $\rho_j$, $1\le j\le l-D$. They decrease weakly because adding an earlier shift only decreases the distance of the last shift to their span. Each is at least $e^{2rH}$ by the reflected-polynomial bound (equivalently by Jensen on a monic polynomial times $P$). Put $a_j=\log\rho_j-2rH$ and $\widetilde a_j=\min(1,a_j)$. Summing the integer cofactor coordinates successively bounds their Gaussian mass by $\prod_j D_{\sigma/\sqrt{\rho_j}}$, where $D_z=\sum_{h\in\mathbb Z}e^{-h^2/(2z^2)}$. A translated one-dimensional Gaussian mass is largest at zero. Replacing $\rho_j$ by $e^{2rH+\widetilde a_j}$ preserves the upper bound. Every resulting variance is at least $`(r/2)e^{-2rh_*-1}>30`$. Poisson summation then gives a factor at most $1+10^{-9}$ above $\sqrt{2\pi}$ times the Gaussian parameter. The normalization $D_\sigma\ge\sqrt{2\pi}\sigma$ gives, after multiplying the progression bounds to power $1/r$,

```math
 E>n(H-\epsilon)+d\bigl(\tfrac12\log(\pi r)-rH\bigr)
                     +\frac1{2r}\sum_{\rm progressions}\sum_j \widetilde a_j.
 \tag{4}
```

For each progression we bound its clipped sum. Let $v_i$ be the coordinate vector of $\beta^i$ in the power basis, $Q$ multiplication by $\beta$, and $`C_B=\sum_{i<B}v_i v_i^*`$. For $B\ge D$, $\det C_B$ equals the Gram determinant of the first $B-D$ shifts of $P$. Indeed the matrix of the $v_i$ maps $\mathbb Z^B$ onto $\mathbb Z^D$ by its first $D$ columns. Its complementary maximal minors agree up to sign with those of the primitive relation basis, by elimination of those identity columns. Cauchy–Binet gives the identity. Thus the log ratio $\log(\det C_{L'}/\det C_B)$ sums $\log\rho_j$ over $B-D<j\le L'-D$.

Write $`J=\#\{j:a_j>1\}`$. If $J\ge D$, the clipped sum is already at least $D$. Otherwise set $B'=D+J$ and $u=J/D$. Since $14B'\le l$, sum the uncut ratios from $B'$ to $14B'$. Conjugating by $C_{B'}^{-1/2}$ writes $\det C_{14B'}/\det C_{B'}$ as $`\det(\sum_{h<14}S^h(S^*)^h)`$ for $S=C_{B'}^{-1/2}Q^{B'}C_{B'}^{1/2}$. Unitarily triangularize $S$. In the horizontal concatenation of its powers, choose the column at each diagonal index from any one of the fourteen powers. Each resulting minor is triangular after ordering its columns. These choices give distinct terms of Cauchy–Binet. For the conjugates $\gamma_i$ of $\beta$ this proves

```math
 \frac{\det C_{14B'}}{\det C_{B'}}\ge\prod_{i=1}^D\sum_{h=0}^{13}|\gamma_i|^{2B'h}.
```

Factor out the growing endpoint in each geometric sum and subtract the baseline $2(13B')rH$. The remaining summands are $\log\sum_{h<14}\exp(-2B'h|\log|\gamma_i||)$, a convex function of the absolute log radius. Their mean absolute log radius is $2rH/D$ because $\beta$ is a unit. Jensen and the $J$ initially clipped ratios give

```math
 \frac1D\sum_j \widetilde a_j\ge u+\log\sum_{h=0}^{13}\exp[-4rh_*(1+u)h].
```

The right side increases with $u$. Its derivative is one minus $`4rh_*`$ times the mean index in a truncated geometric distribution of parameter $`e^{-4rh_*(1+u)}`$. Even the untruncated mean is at most $`1/[4rh_*(1+u)]`$. Including the case $J\ge D$ gives the uniform lower bound $`D\min(1,\log\sum_{h<14}e^{-4rh_*h})`$. Since the $re$ progressions have $reD=rd$, equation (4) holds with a degree coefficient greater than

```math
 b_* = \tfrac12\log(250\pi)-250h_*+
             \tfrac12\min\!\left(1,\log\sum_{h=0}^{13}e^{-1000h_*h}\right)>3.697.
```

Using $b_0=3.697$ in (2), and $e^{w-1}/w\ge1$ for all positive $w$, gives $n>7.62289\cdot2.70\cdot(3.697/3.52)\cdot10^{24}>B$. This contradicts the chosen width. Larger widths follow by restricting to the first $B$ sites or to the smaller prime or order cutoff.
