# When one-step matching can saturate at bounded order ratios

Take an $n$-bit prime $p$ and a multiplier $x$ of order $r\ge n$. As in the [fixed-size experiment](one-endpoint-on-a-uniform-set-of-fixed-size.md#the-fixed-size-estimate), choose $k$ of the sites $1,\ldots,n-1$ uniformly and consider all subsets on these sites. Write $`d_k`$ for the expected fraction left unmatched when each subset is to be paired with a distinct subset whose sum is larger by one modulo $p$.

We isolate exactly when $`d_k`$ can tend to zero with **bounded** $r/n$ and $k/n$ bounded away from one. The criterion uses an entropy on complex roots of unity. It also extends the [unconditional lower bound](a-lower-bound-for-every-small-endpoint-deficit.md#the-lower-bound) to a larger range of sampling rates.

## The limiting criterion

Write $b=e^{-\gamma}/2$ with Euler's constant $\gamma$. At a primitive complex $`R`$th root of unity, retain each of the first $m$ positions independently with probability $z$. Given the retained set, take a uniform subset of it. Write $`F_R(m,z)`$ for the expected Shannon entropy in nats of the sum **with the retained set known**. Linearly interpolate in $m$ and define for $0\le u,z\le1$

```math
       h_R(u,z)=R^{-1}F_R(uR,z),\qquad
       h(u,z)=\lim_{Q\ {\rm primorial}}h_Q(u,z).
```

This limit is continuous and at most $b$. Here $Q$ runs through the products of all primes up to a growing cutoff.

**Theorem.** For fixed $`0<u\le1`$ and $`0<c<1`$ the following are equivalent.

1. There is a sequence of eligible inputs with $n\to\infty$, $n/r\to u$, $k/n\to c$ and $`d_k\to0`$.
2. $h(u,c)=b$.
3. $`h_Q(u,c)\ge b`$ at every primorial $Q$.

In particular a **single finite** upper bound $`h_Q(u,c)<b`$ forces $`d_k`$ to be bounded below by a positive constant in a neighborhood of these two ratios for all sufficiently large inputs. This concerns bounded order ratios. A separate obstruction is needed for the unbounded ratios in the exponential growth problem.

The necessity gives extra restrictions. Pass to a subsequence on which membership in the prime divisor set of $r$ stabilizes for each fixed prime. If $P$ is the set of primes eventually absent, then

```math
       M=\prod_{\ell\in P}\frac{\ell}{\ell-1}<\infty,\qquad
       bM\le uc\ln2 .                                                 \tag{1}
```

Moreover the expected entropy of the masked sum in the original prime field, at independent density $c$, divided by $r$ tends to $bM$ on this subsequence.

## The entropy comparisons

The reasoning for [ordinary prefixes](../2026-12-17/the-least-ordinary-binary-support-at-a-prescribed-order-ratio.md#a-lower-bound-at-every-complex-order) extends to retained sets. At order $aR$, separate the $a$ residue classes of exponents modulo $a$. Each reads independently at order $R$ up to a scalar and Galois conjugacy, with lengths differing by at most one. The full reading is determined by the tuple, giving $`h_{aR}\le h_R`$ by interpolation. Equality holds when $aR$ and $R$ have the same prime factors, by linear independence of the $a$ scalar multipliers over the field of the $`R`$th roots. The limit thus exists. All functions are $\ln2$-Lipschitz in each variable on the square, by coupling and the entropy bound for each added bit. In particular convergence on primorials is uniform. The bound by $b$ follows from the [full primorial support bound](../2026-12-16/original-width-binary-subset-sums-at-primorial-orders.md#the-native-profiles) since every masked support lies in the full support.

For a prime $\ell\nmid R$ we also have

```math
              h_{R\ell}(u,z)\ge(1-1/\ell)h_R(u,z).                   \tag{2}
```

Indeed the multiplier of the longer list has degree $\ell-1$ over the field of the shorter one. Any $\ell-1$ of the $\ell$ consecutive scalar multipliers are independent, since the unique dependence up to scaling has all coefficients nonzero. One sees this by writing the primitive $`R\ell`$th root as an $`R`$th root times a primitive $`\ell`$th root. Condition on the reading of a single class. The remaining tuple is now recovered from the sum. Average this lower bound over the conditioned class and interpolate.

Consequently, if $Q$ is any fixed primorial, $`M_Q`$ is the product in (1) restricted to primes in $Q$ and $r$ runs along the indicated subsequence, then eventually

```math
                h_r(u,z)\le h_{\gcd(Q,r)}(u,z)
                                  \le M_Q h_Q(u,z).                 \tag{3}
```

This controls the entropy even when $r$ is missing some of the first primes.

## The cost of a cycle when few dimensions remain

Let $`\Lambda_r\subseteq\mathbb Z^r`$ be the relation lattice on one complete cycle of powers at $x$. Suppose $`N\subseteq\Lambda_r`$ is invariant under cyclic shift, saturated in $\mathbb Z^r$ and has rank $r-o(r)$. Then

```math
                   \liminf\frac{\ln\det N}r\ge bM .                  \tag{4}
```

Here $\det$ is the Euclidean covolume in the span. If the product diverges the lower limit is infinite. We give the argument because the usual minimum slope over all ranks would give a smaller constant.

Use the [divisor graph determinant formula](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#a-determinant-on-the-divisor-graph). The rational span is a cyclic ideal, with active Fourier orders a set $E$ of divisors of $r$. The weight of vertex $m$ is $\varphi(m)$, and $E$ has total weight $`\mathop{\mathrm{rank}}N`$. The vertex $r$ lies outside $E$. Indeed the monic generator $`\prod_{m\mid r,\ m\notin E}\Phi_m`$ belongs to the saturated lattice for positive rank, and it vanishes at $x$ only if it contains $`\Phi_r`$. Edges from $m$ to $m\ell^a\mid r$ for primes $\ell$ and $a\ge1$ have capacity $\varphi(m)\ln\ell$. The cut capacity is at most $2\ln\det N$.

Route the weight of each vertex to $r$ by raising its deficient exponents directly to the full ones, in increasing prime order. As in the [routing calculation](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#sending-the-weights-to-the-top-divisor), the load on an edge which raises $\ell$ from vertex $m$ is at most

```math
        \varphi(m)\prod_{q<\ell,\ q\mid r,\ q\ {\rm prime}}
                               (1-1/q)^{-1}.
```

Fix a primorial $Q$ and $\epsilon>0$. Choose a fixed cutoff $T$ larger than all primes in $Q$ and sufficiently large for [Mertens' product estimate](../2026-12-17/the-sharp-root-of-unity-support-rate-for-binary-masks-in-prime-cycles.md#bounding-the-cyclotomic-determinant-at-every-prime). For $\ell>T$ the ratio of capacity to this load is at least $`(1-\epsilon)e^{-\gamma}M_Q`$ for all large $r$. Indeed the complete product through primes below $\ell$ is $(e^\gamma+o(1))\ln\ell$, and every prime counted by $`M_Q`$ is absent from the load product.

The starting weight whose path can be outside $E$ just after processing all primes through $T$ is at most

```math
              \prod_{q\le T,\ q\ {\rm prime}}(1-1/q)^{-1}
                                  (r-\mathop{\mathrm{rank}}N)=o(r).
```

This follows by summing the weights of preimages of each outside vertex under the partial routing. The other $r-o(r)$ units must cross the cut at a larger prime. Thus the cut capacity is at least $`(1-\epsilon)e^{-\gamma}M_Q(r-o(r))`$. Let $\epsilon$ tend to zero and then increase $Q$ to prove (4).

## Why vanishing loss forces the entropy ceiling

Assume statement 1 and fix $`c<z<1`$. Write $`f_m(z)`$ for the same expected entropy at the prime, with positions starting at zero. Use $`D=\max(d_k,1/n)`$ and $w=\lfloor n/\sqrt D\rfloor$. The argument for [the extended observation through (4)](a-lower-bound-for-every-small-endpoint-deficit.md#extending-the-observation-until-a-lift-is-accurate) applies through its codimension estimate without any restriction on $3k/r$. For clarity, the mean unmatched fraction at the first site of each width $m\ge n$ and retention rate $z$ is at most $`d_k+\exp(-\Omega_z(n))`$ by binomial concentration, with the implicit constant depending also on $c$. The length increment of $`f_m`$ is at most $z\ln2$ times that fraction. In particular

```math
              f_w(z)\le f_n(z)+o(n),\qquad f_n(z)\le zn\ln2.
```

For $t>0$ let $`C_t(m)`$ minimize $`\ln\det N+t(m-\mathop{\mathrm{rank}}N)`$ over sublattices of the modular relation lattice at width $m$. At $v=D^{1/16}$ the same scalar estimate gives $`C_v(w)\le f_w(z)+o(n)`$ and the codimension $a$ of the greatest-rank minimizer is $O(n/\ln(1/D))$. Take $U=\sqrt{\ln(1/D)}$. Since $w\ge r$ eventually, monotonicity in width and testing the same lattice give

```math
            C_U(r)\le C_U(w)\le C_v(w)+Ua
                          \le f_n(z)+o(n)<\ln p.                      \tag{5}
```

The strict inequality uses $`z<1`$. The greatest-rank minimizer at $r,U$ is unique, hence shift-invariant, and has codimension $O(n/U)=o(r)$. It is primitive in the kernel by minimality. If its saturation in $\mathbb Z^r$ had a nonzero reading then the index would be at least $p$, impossible by (5). Thus (4) applies.

The modular reading is a function of the reading at a primitive $`r`$th root, by reduction of $`\Phi_r`$ at $x$. For every fixed primorial $Q$, (3) and (5) therefore give

```math
 bM\le\liminf\frac{f_n(z)}r\le\limsup\frac{f_n(z)}r
                \le\min\{uz\ln2,M_Qh_Q(u,z)\}.
```

In particular $M$ is finite. Send $Q$ to infinity. Since $h\le b$ and $M>0$, all three bounds involving the entropy and $bM$ agree, and $h(u,z)=b$. Let $z\downarrow c$ and use the uniform Lipschitz bound for the normalized entropies. This proves statement 2, (1), and the asserted entropy limit. The decreasing primorial limit gives the equivalence with statement 3.

## Constructing the converse

Assume $h(u,c)=b$. Use primorial orders $r=Q$. If $`u<1`$, fix $`u<u'<1`$ and put $n=\lfloor u'Q\rfloor$. At density $c$ the expected information in nats about a forced first bit, given the masked sum and mask at width $n$, equals

```math
                   (F_Q(n,c)-F_Q(n-1,c))/c .
```

The increments are nonincreasing by independent addition away from the endpoint. Their average from $\lfloor uQ\rfloor$ to $n$ tends to zero since $h(u,c)=h(u',c)=b$. Thus the displayed information tends to zero.

If $u=1$, put $n=Q$ and fix $`c<z<1`$. The derivative in density of $`h_Q(1,z)`$ is exactly the same forced-bit information at density $z$. Indeed differentiating in each inclusion probability gives one forced-bit increment, and all $Q$ increments are equal by circular symmetry. This derivative is nonincreasing by data processing. It is bounded above by $`(h_Q(1,z)-h_Q(1,c))/(z-c)`$, which tends to zero.

In either case the mean unmatched fraction at that independent density tends to zero by the binary information lower bound. Choose an $n$-bit prime $p\equiv1\bmod Q$, possible for all large $Q$ by [Siegel–Walfisz in this range](../2026-12-16/original-width-binary-subset-sums-at-primorial-orders.md), and any multiplier of order $Q$. Reduction can only decrease total variation. For any fixed fraction strictly above the independent density and below one, the unmatched fraction at the corresponding fixed sample size tends to zero too. Indeed a binomial sample has at most that size with probability tending to one, and the fixed-size means decrease. Take a diagonal sequence with $u'\downarrow u$ in the first case, $z\downarrow c$ in the second, and the fixed fractions tending to $c$ in both. This proves statement 1.

## An unconditional sampling interval

Two opposite sites suffice to get a usable bound. When both are retained their difference has entropy $(3/2)\ln2$. Thus

```math
 h(u,c)\le h_2(u,c)
       =\left(uc-\frac12(u-1/2)_+c^2\right)\ln2 .
```

In particular put

```math
                   c_2=2\left(1-\sqrt{1-b/\ln2}\right)
                          =0.45728\ldots .
```

If $`\limsup k/n<c_2`$ and $`d_k\to0`$ then $r/n\to\infty$. Indeed bounded ratios are excluded by the criterion, since $h$ increases weakly in $u$. A subsequence with $k/n\to0$ is also impossible at bounded order ratios by the [small-deficit lower bound](a-lower-bound-for-every-small-endpoint-deficit.md#the-lower-bound). Consequently the full lower estimate there, including the order-divisor improvement, applies whenever $`\limsup k/n<c_2`$ and $`d_k\to0`$, without any condition on the order beyond $r\ge n$.
