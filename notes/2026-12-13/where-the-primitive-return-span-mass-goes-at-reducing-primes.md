# Where the primitive return span mass goes at reducing primes

Fix a nontorsion algebraic unit $\alpha$ and let $h$ be the limiting Shannon entropy in nats per fair digit for $\sum_{j<m}B_j\alpha^j$. Put $u=h/\ln2$. At an odd prime $p$ and a nonzero root $x$ of the minimal polynomial modulo $p$, let $H_m$ be the entropy of the corresponding finite sum, $\mu=\log_2p$, and $L$ its random primitive return span. This positive integer-valued variable satisfies

```math
 \mathbb E L=\mu,\qquad
 \mathbb E\min(m,L)=H_m/\ln2 .
```

Its probability at $j$ is the conditional mutual information of the two end bits of the length-$`(j+1)`$ word given its sum, divided by $\ln2$. A positive atom requires a primitive signed return through both ends. The law weights spans by this information. [Definition and finite span identities](how-primitive-returns-control-the-entropy-lost-at-each-span.md#a-probability-law-on-spans-with-a-fixed-mean)

At the degree-one reductions of the fixed source, in density over rational primes and simultaneously in the reducing root,

```math
 \frac L\mu\ \Longrightarrow\ (1-u)\delta_0+u\delta_{1/u},
 \qquad
 \frac{\mathbb E L^r}{\mu^r}\ \longrightarrow\ u^{1-r}\quad(r>0).
```

Here $0<u\le1$. Some conjugate is expanding by Kronecker's theorem, and selecting a fixed stride with modulus of the powered conjugate greater than two gives a positive density of positions with distinct subset sums. Adding independent bits cannot lower their entropy. For each fixed accuracy a power-saving number $O(X^{1-c})$ of rational primes in $[X,2X]$ may be discarded. The exponent, constants and onset can depend on the source and the required accuracy. Equivalently a diagonal choice gives one density-one set for the fixed source on which the limits hold. The prime limit is taken before any change of source.

## An entropy profile from the norms of pairs

For each fixed $t>0$ and $N=\lfloor t\ln p\rfloor$,

```math
 \frac{H_N}{\ln p}\ \longrightarrow\ \min(th,1).
```

This conclusion needs only the norms of individual differences and the native typical-value estimate. Let $\nu_N$ be the native law. The random variable $-\ln\nu_N(\sum_{j<N}B_j\alpha^j)$ is subadditive under independent block concatenation and the corresponding shift of the infinite digit sequence. It lies between zero and $N\ln2$. The subadditive ergodic theorem gives convergence after division by $N$ to $h=\inf_m H(\nu_m)/m$. Thus for each $\epsilon>0$ one can restrict the law to mass $b_N=1-o(1)$ such that the resulting subprobability $\gamma_N$ has every atom at most $e^{-N(h-\epsilon)}$. [Native typical-value proof](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#typical-values-before-and-after-the-entropy-time)

For unequal native values $v,w$, the nonzero integer $|N_{\mathbb Q(\alpha)/\mathbb Q}(v-w)|$ is at most $N^d M(\alpha)^{N-1}$ by bounding the ternary difference at each conjugate; $d$ is the degree. Thus $v,w$ can coalesce at some root over only $O_{\alpha,t}(1)$ rational primes of the dyad. Count at most $d$ roots per prime. Weighting by $\gamma_N(v)\gamma_N(w)$ and summing gives $O_{\alpha,t}(1)$ for the total off-diagonal collision mass over primes and roots. Use each of the $O_t(1)$ possible lengths separately. Outside $O_{\alpha,t}(X^{1-\eta})$ primes, this mass at each remaining root is at most $X^{-1+\eta}$, for each fixed $0<\eta<1$. The equal-native-value contribution is at most $e^{-N(h-\epsilon)}$.

Normalize by $b_N$. Shannon entropy dominates minus the logarithm of collision probability, and concavity bounds the original reduced entropy below by $b_N$ times that of the normalized restriction. Consequently its normalized lower limit is at least $\min(t(h-\epsilon),1-\eta)$. The upper bound follows by reduction of the native law and by the alphabet size $p$. Letting the two margins decrease proves the profile, including at $t=1/h$.

Put $Z=L/\mu$. Then $\mathbb E\min(y,Z)\to\min(uy,1)$ for every fixed $y\ge0$, with rounding error $O(1/\mu)$. Since $\mathbb EZ=1$, the laws are tight. Each subsequential weak limit has this same clipped mean for all $y$, using a countable dense set and Lipschitz continuity. Its right derivative is the survival probability $\Pr(Z>y)$ of the limit. The two slopes $u,0$ and the change at $1/u$ give exactly the stated atoms. This proof of the weak law uses no total-variation mixing estimate.

## Why rare very long spans do not change higher moments

One logarithmic-length mixing block suffices. Fix $C>1/h$. At $K=\lceil C\ln p\rceil$, off a power-saving number of dyadic primes, the law has total-variation distance at most $1/4$ from uniform at all reducing roots. Only this fixed upper bound is used here. The fixed-source Shannon-time cutoff in the repository applies to every nonzero nontorsion algebraic integer. When $2h>\ln M(\alpha)$ the earlier rectangular large-sieve cutoff also gives this block. [Fixed-source cutoff without a measure restriction](../2026-12-09/shannon-time-mixing-at-reductions-of-a-fixed-algebraic-integer.md) · [Rectangular large-sieve version](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md)

At width $kK$ take $k$ independent consecutive blocks. Each is a dilation of the first. Subtracting uniform measure from their convolution equals convolving their signed differences from uniform, since uniform measure absorbs every probability measure. The $\ell^1$ norm is submultiplicative, giving distance $\delta_k\le 2^{-k-1}$. Couple to a uniform residue with error probability $\delta_k$. The entropy deficit is at most $h_{\rm bin}(\delta_k)+\delta_k\ln(p-1)$ by encoding the error indicator and the residue in case of an error. Therefore

```math
 \mathbb E(Z-kK/\mu)_+
       =1-H_{kK}/\ln p\ \ll\ (k+1)2^{-k}\qquad(k\ge1).
```

The implied constant is absolute. The ratio $K/\mu$ is bounded above and below by positive constants for this source. Markov's inequality on the overshoot bounds $\Pr(Z>(k+1)K/\mu)$ by the same geometric rate up to a source constant. This gives uniform integrability of every fixed positive power of $Z$ on the retained primes. The weak law now gives all the asserted moment limits.

## A finite second-moment test near equality

For every odd prime and every nonzero multiplier define

```math
 n=\lceil\mu\rceil,\qquad a=\lfloor\log_2 n\rfloor,\qquad
 s=\frac{H_a}{a\ln2},\qquad W=\frac{\mathbb E L^2}{\mu^2}.
```

The short factor $s$ can be computed from at most $2^a\le n$ ordinary words. Under the size-biased law $Q(L=\ell)=\ell\Pr(L=\ell)/\mu$, put $V=s\max(a,L)/\mu$. The clipped-mean identity gives $\mathbb E_Q(1/V)=1$, while $\mathbb E_Q V=sW+(s/\mu)\mathbb E_Q(a-L)_+$. Hence

```math
 0\le\mathbb E_Q\frac{(V-1)^2}{V}
       =\mathbb E_QV-1\le s(W+a/\mu)-1.
```

In particular $s(W+a/\mu)\ge1$. Along primes tending to infinity, $sW\to1$ if and only if $sL/\mu\to1$ in $L^1(Q)$. Indeed $|V-sL/\mu|\le a/\mu=o(1)$, and Cauchy–Schwarz bounds $\mathbb E_Q|V-1|$ by $[\mathbb E_QV(\mathbb E_QV-1)]^{1/2}$. The converse follows by taking expectations.

Let $`u_*=\inf_\alpha h(\alpha)/\ln2`$ over nontorsion algebraic units. There is an exact extremal formula, with $1/0=+\infty$,

```math
 \lim_{\eta\downarrow0}\ \limsup_{p\to\infty}
 \max_{\substack{x\in\mathbb F_p^\times,\ \mathop{\mathrm{ord}}_p(x)\ge n
                  \\ s(W+a/\mu)\le1+\eta}} W
        =\frac1{u_*}.
```

Use zero for an empty maximum. For the upper bound, every eligible multiplier has $`s\ge u_*`$ at all sufficiently large primes. If all short sums differ, $s=1$. Otherwise take a nonzero short ternary relation at $x$, remove its initial zero coefficients and make it monic. Choose one monic irreducible factor $P$ over the integers that vanishes at $x$ modulo $p$. Its constant coefficient is a unit and $M(P)\le\sqrt a$ by the circle $L^2$ bound on the ternary polynomial. For any ternary word $B$ of degree below $a$, its resultant with $P$ has magnitude at most $a^{3a/2}<p$. Thus $B(x)=0$ forces $P\mid B$ over the integers, and the converse holds. A cyclotomic $P$ would have order $m\le2(\deg P)^2<n$ since $\varphi(m)^2\ge m/2$, contradicting eligibility. The short partition is therefore exactly that of a nontorsion unit, and its normalized entropy is at least its normalized native limiting rate. [Deterministic short-prefix lifting](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime)

For the reverse inequality, fix one nontorsion unit. The native short partition agrees with the reduced partition at every sufficiently large reducing prime because each nonzero short difference has norm at most $a^d M(\alpha)^{a-1}<p$. Hence $s\to u$ there. The moment limit gives $W\to1/u$ in density at its reducing primes. Completely split primes have positive relative density. Among them the additional deletion for orders below $n$ costs only $O_\alpha((\ln X)^2)$ rational primes per dyad, by the product of nonzero norms $N(\alpha^j-1)$ for $j\le\lceil\log_2(2X)\rceil$. Thus for each $\eta>0$ arbitrarily large eligible reducing primes realize the filter and approach $1/u$. Taking the supremum over sources proves equality. The same lower bound survives any further relative-density-zero deletion of rational primes. [Positive-density reducing primes and the order estimate](a-sparse-sign-count-test-at-the-original-binary-width.md)

Consequently $`u_*>0`$ is equivalent to excluding sequences of eligible prime multipliers with $W\to\infty$ and $sW\to1$. For each fixed source the two-atom limit attains this product asymptotically. The open step is to exclude such a sequence while allowing the source to change. The comparison between native Shannon entropy and logarithmic Mahler measure identifies positivity of $`u_*`$ with the uniform Mahler gap. [Breuillard and Varjú, Theorem 5](https://arxiv.org/abs/1510.04043)
