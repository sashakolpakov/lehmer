# A fixed spectral interval for Fourier matrices of the reversed word

Let $B$ be the set of attainable pairs $(U(x),U(x^{-1}))$ from the same binary word $U$ of width $n$ in $\mathbb F_p$. Write $Y=|S_n(x)|$, and let $\nu$ be the maximum number of pairs distinguished separately in both coordinates. One can count a fixed interval in the spectra of $p$ explicit positive operators on $\mathbb C^{\mathbb F_p}$. The matrices only require the attainable pairs at this prime. The construction uses no independent edge signs.

Assign a positive weight $w_{uv}$ to each pair in $B$ as follows. Start at zero and increase all active edges at the same rate until a row or column first reaches total one. Freeze every edge at a saturated row or column and continue with the remaining edges until all freeze. Each stage saturates at least one new vertex. This fixes the weights uniquely, including when many vertices saturate together. For $a\in\mathbb F_p$ put
```math
 W_a(u,v)=\sqrt{w_{uv}}\exp(2\pi i a u v/p),\qquad K_a=W_a^*W_a ,
```
with zero on unattained pairs. At least half the $p$ values of $a$ have
```math
           \frac{\nu}{64}\le
           \#\{\lambda(K_a)\in[1/8,16]\}\le\nu.                      \tag{1}
```

A single regularized sum averaged over all $p$ frequencies obeys
```math
      \frac{\nu}{6}\le \frac1p\sum_{a\bmod p}
             \mathop{\mathrm{tr}}\big(K_a(I+K_a)^{-1}\big)\le\nu.     \tag{2}
```

The fixed interval and both constants are independent of the prime, multiplier, multiplicities of word representations, and width. One list of at most $\lceil3\log_2(p+1)\rceil$ frequencies suffices to see (1) for all multipliers at a given prime and width: a uniform independent list fails for any one graph with probability at most $2^{-|\mathrm{list}|}$, and there are at most $p-1$ graphs. The list need not be known to use the deterministic average in (2).

## Four entries around a rectangle

Let $r_u,c_v$ be the row and column totals of the weights, and $m=\sum w_{uv}$. All totals are at most one. Every attained edge touches a saturated vertex. The endpoints of any matching of size $\nu$ therefore include at least $\nu$ distinct saturated vertices, so $2m\ge\nu$. Conversely a minimum vertex cover, of size $\nu$ by König's theorem, has total at least $m$ over its vertices; thus $m\le\nu$. A matrix supported on $B$ has rank at most $\nu$, by splitting it into its rows and remaining columns in that cover.

For each $a$ the first spectral moment is $\mathop{\mathrm{tr}}K_a=m$. Four entries in the second moment contribute a phase with exponent $a(u-u')(v-v')$. Additive character orthogonality on the prime cycle makes its mean zero whenever both pairs of coordinates are different. Inclusion-exclusion on the two coincidences gives exactly
```math
 \frac1p\sum_a \mathop{\mathrm{tr}} K_a^2
        =\sum_u r_u^2+\sum_v c_v^2-\sum_{(u,v)\in B}w_{uv}^2\le 2m .
```

For at least half the frequencies the second moment is at most $4m$. At each such frequency eigenvalues below $1/8$ contribute at most $\nu/8\le m/4$ to the first moment. Eigenvalues larger than 16 contribute at most $4m/16$. The remaining mass of at least $m/2$ therefore occupies at least $m/32\ge\nu/64$ eigenvalues inside the fixed interval. For (2), Cauchy–Schwarz across all frequencies and eigenvalues gives a lower bound $m^2/(m+p^{-1}\sum_a\mathop{\mathrm{tr}}K_a^2)\ge m/3$. Rank bounds give the upper bounds throughout.

## Consequences in the original cyclic group

At all primes $\sqrt{Y/2}\le\nu\le Y$: use halves of the word to make the forward and reverse marginal peak masses at most $1/|S_{\lfloor n/2\rfloor}(x)|$, then apply the vertex-cover bound. Thus a uniform positive exponent for the regularized sum is equivalent to one for the original support. At $n=\lfloor\log_2p\rfloor$ and $\mathop{\mathrm{ord}}_p(x)>p^{1/3}$, along every sequence with $\ln Y=o(n)$, the reciprocal unit lifting bound gives $\ln\nu=(1-o(1))\ln Y$. Equations (1) and (2) therefore recover the full leading logarithm from the indicated interval at at least half the frequencies, or from the regularized average, even if the support exponent vanishes. [Matching and the loss at slow marks](reading-ordinary-prime-subset-sums-from-the-matching-spectrum.md)

There is an unconditional absolute growth bound on most multipliers at **each** prime. For any $0<\epsilon<1$, outside at most $\epsilon(p-1)$ multipliers one has $\nu\ge\epsilon(p-1)/(2(n+2))$ at the natural width. Indeed the collision probability of two independent fair words, averaged over $x\ne0$, is at most $2^{-n}+(n-1)/(p-1)\le(n+2)/(p-1)$, by counting the roots of each nonzero signed difference. The two marginal laws have the same collision probability $\rho$ by reversal and scaling. A vertex cover has total marginal mass at least one, and by Cauchy–Schwarz this is at most $\sqrt{2\nu\rho}$. Markov's inequality proves the assertion. In particular for all these multipliers at least half the phase matrices have $\gg\epsilon p/\log p$ eigenvalues in the same absolute interval. This estimate leaves specific exceptional high-order multipliers unresolved.

The fourth-moment identity also holds over a field of prime-power size when one averages its full additive character family. Over the prime field the phase at an attained pair is the character of the ordinary word's autocorrelation value $U(x)U(x^{-1})$. [Autocorrelation values on the original binary word](../2026-12-09/how-much-binary-growth-one-autocorrelation-value-retains.md)

## A single signed matrix with uniformly bounded spectrum

Keeping exactly the same weights on every attained pair, one can choose signs $\sigma_{uv}$ so that the single real matrix $W(u,v)=\sigma_{uv}\sqrt{w_{uv}}$ has operator norm at most two. With $`K=W^*W`$, this gives, for every $t\ge0$,

```math
  0\le K\le4I,\qquad
  \#\{\lambda(K)\in[1/4,4]\}\ge\nu/15,\qquad
  \frac{tm}{1+4t}\le R(t):=\mathop{\mathrm{tr}}\big(tK(I+tK)^{-1}\big)\le tm .
```

The signing can be specified by successively choosing a sign minimizing the largest root of the conditional mean characteristic polynomial, in lexicographic edge order with ties resolved in favor of the positive sign. The existence proof uses the interlacing theorem of Marcus, Spielman and Srivastava. The following details verify the hypotheses for these nonuniform weights. [Interlacing families I, Theorems 4.4 and 6.6](https://www.cs.yale.edu/homes/spielman/PAPERS/Marcus_Spielman_SrivastavaIFI.pdf)

Consider the symmetric bipartite adjacency matrix $A_\sigma$ with off-diagonal blocks $`W,W^*`$. Write $b_e=\sqrt{w_e}$ and $h=\max_v\sum_{e\ni v} b_e$. The matrix $hI-A_\sigma$ is the sum of a fixed nonnegative diagonal matrix and the rank-one matrices $`b_e(e_u-\sigma_e e_v)(e_u-\sigma_e e_v)^*`$. Theorem 6.6 makes the expected characteristic polynomial of $A_\sigma$ real-rooted for every independent choice of sign biases, allowing biases zero and one. Thus all convex mixtures of the two child polynomials at each step are real-rooted and the two children therefore share an interlacing polynomial. Theorem 4.4 allows the sign choices above.

With fair independent signs the mean characteristic polynomial is the weighted matching polynomial $\mu_G(z)$. Indeed a surviving determinant term uses only fixed points and transpositions, and a transposition on $e$ contributes $-w_e$. At any real $z>2$ the ratio $\mu_G(z)/\mu_{G-v}(z)$ exceeds one for every vertex $v$ of every nonempty induced graph $G$. Induct on its number of vertices, using the empty polynomial $1$ and the deletion identity

```math
 \frac{\mu_G(z)}{\mu_{G-v}(z)}
  =z-\sum_{u\sim v}\frac{w_{uv}}{\mu_{G-v}(z)/\mu_{G-v-u}(z)} .
```

The sum of the numerator weights at $v$ is at most one. This proves the induction, including positivity of all denominators. Hence $\mu_G$ has largest root at most two. Interlacing gives a signed adjacency with the same upper bound, and bipartite spectral symmetry bounds its norm. Since $`\mathop{\mathrm{tr}}K=m\ge\nu/2`$ and its rank is at most $\nu$, a count $N$ above or at $1/4$ obeys $m\le(\nu-N)/4+4N$. The claimed count and resolvent bounds follow.

At $p=5$, $x=2$ and width eight, the columns of digit contributions repeat the four vectors $v=(1,1)$, $w=(2,3)$, $-v$ and $-w$ twice. Both coefficients in this basis range independently over all five residues. Thus the graph is complete bipartite and all edge weights are $1/5$. For $a=1,2,3,4$ the Fourier matrix is unitary. At $a=0$ its Gram matrix has the one positive eigenvalue five. The phase average of the second moment is exactly nine, as in the rectangle formula. For a real signing put a minus sign on the diagonal and plus signs elsewhere. Its Gram eigenvalues are $9/5$ once and $4/5$ four times.

## Vanishing individual terms at a prescribed activity

For this signed matrix every summand of $R(t)$ is at most $4t$, including its largest one. At the graph-dependent activity $t=1/m$ the resolvent bounds give $R(t)\to1$ whenever $m\to\infty$. This condition holds at every sequence of high-order marks at natural width, since the $n$ single-site words are distinguished in both coordinates for order at least $n$.

There is also a choice depending only on the width. Write $d_n=(\ln\ln n)/\ln n$ for sufficiently large $n$ and set

```math
                      t_n=\exp(-n d_n^4).
```

At every prime with $n=\lfloor\log_2p\rfloor$ and every mark of order at least $n$, the largest summand tends uniformly to zero while $R(t_n)$ tends uniformly to infinity. Indeed if $e^{-E}$ is the largest ordinary atom under fair bits, the two endpoint marginals each give any one vertex mass at most $e^{-E}$. A minimum vertex cover must carry mass at least one, hence $\nu\ge e^E$. The all-prime binary atom estimate gives $E\ge c n d_n^3$ for an absolute $c>0$. Substitution in $m\ge\nu/2$ gives the claim. [All-prime atom estimate, equation (1)](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-geometric-binary-fibers-at-every-prime.md)

For the high-order test $`\mathop{\mathrm{ord}}_p(x)>p^{1/3}`$, going to the smaller activity $t=p^{-c}$ for some fixed $c>0$ is precisely where a new arithmetic estimate is needed. A uniform positive lower limit of $R(p^{-c})$ forces $Y\ge m\gg p^c$. Conversely $Y\gg p^\delta$ at all such marks implies $m\ge\sqrt{Y/2}/2$, so $R(p^{-\delta/2})$ has a uniform positive lower limit. The bound on every individual summand persists at both activities.
