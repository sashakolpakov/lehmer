# Pointwise binary mixing at a prescribed hundred times the prime width

Put $n=\lceil\log_2 p\rceil$, $v=\lfloor\sqrt n\rfloor$, $Q=2^v$ and $E=10^{100}$. For a residue $x$ of order greater than $\sqrt{8p}$ let $S_t$ be its ordinary binary subset sums, and let $\mu_t$ be their probability law under independent fair bits. Assume

~~~math
               2^{(E-1)n}<|S_n|^{100E}\le |Q S_{n+v}|^{100E}<2^{(E+1)n}.
~~~

Define the two integers

~~~math
 t_-=\lfloor100(1-\delta)n\rfloor,\qquad
 t_+=\lceil100(1+\delta)n\rceil,\qquad \delta=10^{-52}.
~~~

* At every sufficiently large prime, every such multiplier has $|S_{t_-}|/p\le p^{-\delta/2}$.
* On a density-one set of primes, every such multiplier satisfies $\max_z|p\mu_{t_+}(z)-1|\le p^{-\delta/10}$. In particular, $S_{t_+}=\mathbb F_p$.

The two widths depend only on the bit length. Both statements allow the algebraic degree attached to the multiplier to increase. The upper statement can discard $O(X^{1-\delta/8})$ primes in $(X,2X]$ for $X=2^{n-1}$ sufficiently large. The [all-prime spectral estimate](ordinary-binary-mixing-at-every-prime-in-the-narrow-support-band.md) instead applies at a width determined by the measured polynomial and gives full pointwise control after additional blocks.

## Locating the measure from the two observed supports

The bounded-word theorem gives a marked monic irreducible unit polynomial $P$ of degree $d\le0.013\sqrt n$ and log Mahler measure $H<0.0071$. Capped endpoint equalities lift at width $n+v$. The embedding estimate gives $\log|S_t|\le tH+d\log(6t)$. At cap $Q$, integral rounding in the power zonotope gives $|QS_{n+v}|\ge e^{(n+v-d)H}$. Indeed the integer count is at least the zonotope volume times $`(Q-2\lceil\|P\|_1/2\rceil-1)^d`$. The latter factor is at least one eventually since $`\|P\|_1\le2^de^H`$. The volume, the sum of the absolute maximal minors of the power matrix, is at least its Gram volume, which is at least $e^{(n+v-d)H}$. Hence uniformly at the indicated multipliers,

~~~math
 H\ge h_*(1-1/E)-O(n^{-1/2}\log n),\qquad
 H\le h_*(1+1/E),\qquad h_*=(\log2)/100 .
~~~

The upper estimate uses $n+v-d\ge n$. In particular $H>0.0068$ eventually. Since $\log p=n\log2+O(1)$, the embedding estimate at $t_-$ proves the first assertion. [Exact modular lifting](a-short-balanced-collision-from-the-large-digit-count-at-one-prime.md#marking-one-nontorsion-unit) · [Zonotope and Gram estimates](a-degree-and-count-bound-from-adding-the-ordinary-subset-sums-to-themselves.md#recovering-the-exact-degree-from-two-larger-sumsets-at-one-prime)

## The fair sum above the threshold

Set $r=64$, $m=32$. At a root $\alpha$ of $P$ choose a power of two $k$ such that, with $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]$, one has $k/e=r$. This quotient starts at one and either stays the same or doubles on squaring, and $e\le d$. Thus $k\le64d$. Write $\beta=\alpha^k$ and $s=\log M(\beta)=64H$. Put $N=k\lfloor t_+/k\rfloor$ and $j=N/k$. Partition the $N$ sites into 64 sets by dividing each period of $k$ indices into 64 consecutive groups of $e$ and taking the same group in each period. The law $\lambda_i$ of part $i$ splits, up to a nonzero scalar, into $e$ independent $\beta$-words of length $j$ on coordinates independent over $\mathbb Q(\beta)$.

For the native $m$-fold convolution of a part, the Gaussian comparison gives

~~~math
  \|\lambda_i^{*m}\|_2^2\le
       \exp[-ej(s-\gamma)],\qquad
  \gamma=\log\frac{\Theta((m/2)e^{-2s})}{\Theta(m/2)},\qquad
  \Theta(v)=\sum_{a\in\mathbb Z}e^{-2\pi^2va^2}.
~~~

Here $ej s=NH$. Since $0.0068<H<0.0071$, one has $\pi^2m e^{-2s}>126$ (use $\pi^2>9.86$ and $e^{-0.9088}>2/5$). Hence $\gamma\le2e^{-126}/(1-e^{-126})$ and $\gamma/s<\delta/10$. Combining this with the preceding uniform bounds on $H$, $k=O(\sqrt n)$ and the definition of $t_+$ gives $ej(s-\gamma)\ge(1+\delta/2)\log X$ eventually. [Gaussian comparison for independent binary digits, equation (6)](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#slowly-growing-prime-cycle-times)

For each polynomial $P$, sum the squared Fourier coefficients of the reduced $`\lambda_i^{*m}`$ over all degree-one primes over $(X,2X]$ and their nonzero characters. The rectangular large sieve bounds this by $`C^d(V+|\Delta_K|X^2)\|\lambda_i^{*m}\|_2^2`$ with an absolute $C$, where $K=\mathbb Q(\alpha)$. The embedding box has $V\le(mN)^d e^{NH}\le X^{3/2}$ eventually. The field discriminant satisfies $|\Delta_K|\le d^d e^{(2d-2)H}=X^{o(1)}$ uniformly. This bound also puts $p$ above the discriminant of $P$ for large $X$, so every scalar root corresponds to a degree-one prime. In applying these upper bounds restrict the sum of polynomials to those recovering some eligible mark on this dyad, which is a finite list. [Rectangular sieve with explicit field dependence, equation (2)](../../research/lehmer-mahler-measure/simultaneous-pointwise-mixing-at-prime-reductions-of-small-measure-units.md#a-rectangular-large-sieve-with-the-discriminant-visible)

The number of possible $P$ is $X^{o(1)}$. Each divides a nonzero ternary word of width $O(\sqrt n\log n)$ by the bounded collision theorem. At width $L$ there are at most $3^L$ words and at most $L$ irreducible factors per word. Summing the large sieve over these polynomials and all 64 parts gives at most $X^{1-\delta/2+o(1)}$. Delete primes at which any one of the 64 energies exceeds $X^{-\delta/5}$ at any listed mark. Their count is $O(X^{1-\delta/8})$. At every remaining mark apply Fourier inversion to the sum of the independent parts. Hölder's inequality with 64 factors bounds the sum over nonzero characters of the product of their Fourier magnitudes by the geometric mean of the 64 energies, since $2m=64$. The relative pointwise error is thus at most $X^{-\delta/5}\le p^{-\delta/10}$. The remaining $t_+-N$ bits preserve the bound by convolution. [Short ternary multiple on every input](a-short-balanced-collision-from-the-large-digit-count-at-one-prime.md#finding-a-balanced-collision)

This determines the time of full coverage on the stated numerical interval up to a fixed relative error. It leaves open whether a uniform positive exponential rate holds outside all such conditional tests at the original width.
