# The expansion time of power jumps uniformly over growing degrees

On a dyad $`X<p\le2X`$ let the degree ceiling $`D\ge2`$ and the margin $`0<\delta\le1/2`$ vary with $`X`$, subject to

```math
                    (D+1)\ln\ln X=o(\delta\ln X).                           \tag{1}
```

For the symmetric additive walk on $`C_p`$ with the $`2n`$ labeled jumps $`\pm x^j`$, $`0\le j<n`$, write $`g_n(p,x)`$ for its normalized Laplacian gap:

```math
           g_n(p,x)=\min_{h\ne0}\frac1n\sum_{j=0}^{n-1}
                                  (1-\cos(2\pi h x^j/p)).
```

There are absolute constants $`a,b>0`$ such that outside $`O(X^{1-a\delta})`$ rational primes the following holds simultaneously for **every** nontorsion algebraic unit $`\alpha`$ of degree $`d\le D`$, measure $`1<M(\alpha)\le2`$, and every root $`x`$ of its minimal polynomial modulo $`p`$. Put $`H=\ln M(\alpha)`$. At every integer width,

```math
     nH\ge(1+\delta)\ln p\quad\Longrightarrow\quad
                   g_n(p,x)\ge b\,\frac{\delta}{\ln(e/\delta)}.              \tag{2}
```

The absolute spectral gap of the walk is at least one quarter of this bound. Conversely, at **every** prime in the dyad, the same sources and roots satisfy

```math
     nH\le(1-\delta)\ln p\quad\Longrightarrow\quad
                   g_n(p,x)\le C d^2 p^{-2\delta/d}.                         \tag{3}
```

Under (1) the latter tends to zero uniformly. The counting is simultaneous even when the polynomial, the mark and the width are chosen after the prime. For an individual fixed polynomial the earlier carry-pattern sieve already proves a positive gap above its logarithmic threshold. [Fixed-source carry-pattern count](../2026-12-09/shannon-time-mixing-at-reductions-of-a-fixed-algebraic-integer.md#counting-equal-carry-patterns-across-primes)

## A finite native heat moment at large powers of the degree

For a nontorsion unit $`\gamma`$ let $`\Phi_{\gamma,m}(z)`$ be the Haar mean over additive characters of $`\mathbb Z[\gamma]`$ of $`\exp(-z\sum_{j<m}v(\chi(\gamma^j)))`$, with $`v(y)=1-\cos(2\pi y)`$ and characters in turns. Choose a power of two $`r`$ so $`s=rH`$ belongs to $`[(\ln2)/2,\ln2]`$. There is a positive integer $`k=re`$, where $`e=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]\le d`$. To see this, start at $`k_0=r`$ and iterate $`k_{i+1}=r[\mathbb Q(\alpha):\mathbb Q(\alpha^{k_i})]`$. The indices form a divisibility chain because the power fields nest, and the integers $`k_i\le rd`$ eventually stabilize. The unit $`\beta=\alpha^k`$ has log measure $`s`$ by the power rule for height.

At every multiple $`N=kL`$ one has

```math
       \ln\Phi_{\alpha,N}(z)
          \le -NH+C_0 NH\,\exp(-c_0 z/H) \qquad(z/H\ge1),                  \tag{4}
```

with absolute constants. Indeed partition sites into $`r`$ masks. In mask $`b`$ the indices have the form $`ki+be+j`$, $`0\le i<L`$, $`0\le j<e`$. The additive groups $`\alpha^{be+j}\mathbb Z[\beta]`$ for distinct $`j`$ form a direct sum by the field degree $`e`$. Haar restriction to its dual makes these $`e`$ factors independent. Hölder across the $`r`$ masks gives $`\Phi_{\alpha,N}(z)\le\Phi_{\beta,L}(rz)^e`$. The finite scalar discrete-Gaussian estimate bounds the right side by

```math
       \left[e^{-s}\sum_{\ell\in\mathbb Z}
                        \exp(-8rz e^{-2s}\ell^2)\right]^{eL}.
```

In that estimate the Gaussian on integer digits has variance parameter $`4rz/\pi^2`$. Its Fourier transform dominates $`e^{-rzv(y)}`$ by pairing opposite terms in Poisson summation. The atom bound on the contracting companion matrix has a factor $`e^{-s}`$ per digit, with the displayed scalar theta correction, even before taking a length limit. Since $`s`$ stays in the given compact interval and $`8rz e^{-2s}=8s e^{-2s}z/H`$, the logarithm of the theta factor is $`O(e^{-c_0z/H})`$. Finally $`eL=N/r=NH/s`$. [Finite scalar Gaussian atom comparison](../../solved-conjectures/research/lehmer-mahler-measure/how-the-mahler-measure-governs-small-set-expansion-in-prime-fields.md#an-ordinary-gaussian-comparison-with-one-scalar-digit) · [Power decomposition for the limiting moment](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#a-relative-error-bound-independent-of-the-degree)

## Sieve for the heat distribution with its degree costs

For each polynomial take the common dyadic width

```math
       N=k\left\lfloor\frac{(1+\delta/2)\ln X}{kH}\right\rfloor,\qquad
       (1+\delta/3)\ln X\le NH\le(1+\delta/2)\ln X                         \tag{5}
```

for sufficiently large $`X`$. Rounding loses at most $`kH=es\le d\ln2=o(\delta\ln X)`$. Dobrowolski's theorem gives $`1/H\ll(\ln(3d))^3`$, uniformly including bounded degrees by increasing the absolute constant. Hence $`\ln(2N)=O(\ln\ln X)`$. Also the polynomial discriminant has $`\ln|\mathop{\mathrm{disc}}P|\le d\ln d+2(d-1)H=o(\delta\ln X)`$, by Hadamard on its Vandermonde determinant. Every such $`p`$ eventually exceeds all these discriminants and every root comes from a degree-one prime of the maximal order. [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

Choose $`t=K H\ln(e/\delta)`$ with $`K`$ an absolute constant sufficiently large that the error in (4) at $`z=2t`$ is at most $`\delta NH/128`$. Use an independent integer digit at each site equal in law to the difference of two Poisson variables of mean $`t/2`$. Let $`\mu`$ be the law of their sum weighted by the native powers of $`\alpha`$. Its character value is $`\exp(-t\sum_jv(\chi(\alpha^j)))`$. Parseval and (4) give

```math
                          \sum_z\mu(z)^2
                             \le e^{-NH+\delta NH/128}.                       \tag{6}
```

Restrict to the event that all digits have magnitude at most $`B=\lceil(\ln X)^2\rceil`$, retaining their unnormalized subprobability $`\nu`$. Then $`0\le\nu\le\mu`$ pointwise. The discarded probability is $`O(X^{-10})`$ uniformly. Indeed (1) gives $`t=O(\ln\ln X)`$, and the total of each Poisson pair has mean $`t`$, so the ordinary Poisson exponential tail at $`B`$ absorbs both this power and the factor $`N`$. The support of $`\nu`$ lies in a rectangular box of archimedean coordinate radii $`NB\max(1,|\sigma\alpha|)^N`$. Its product of radii, counting a complex coordinate twice, is at most $`(NB)^d e^{NH}`$.

Write $`\Delta_K`$ for the absolute field discriminant. The rectangular large sieve for all degree-one primes and their nontrivial characters bounds the sum of $`|\widehat\nu_{\mathfrak p}(h)|^2`$ by $`C^d((NB)^d e^{NH}+\Delta_K X^2)\sum_z\nu(z)^2`$. The absolute constant in $`C^d`$, the coordinate radii, and the explicit discriminant keep this uniform over the chosen growing family. [Rectangular large sieve with discriminant, equation (2)](../../solved-conjectures/research/lehmer-mahler-measure/simultaneous-pointwise-mixing-at-prime-reductions-of-small-measure-units.md#a-rectangular-large-sieve-with-the-discriminant-visible)

Set $`\eta=b_0\delta/\ln(e/\delta)`$ with $`b_0>0`$ small enough that $`2t\eta\le\delta H/128`$. At a normalized eigenvalue at most $`\eta`$ the untruncated Fourier magnitude is at least $`e^{-t\eta N}`$, so the truncated one is at least half this value by (5) and the tail estimate. Equations (5) and (6) show that the number of such triples for a single polynomial is at most

```math
     4C^d\left((NB)^d+\Delta_K X^2 e^{-NH}\right)
                         e^{\delta NH/64}
                  \le X^{1-\delta/5}                                        \tag{7}
```

for sufficiently large $`X`$. Indeed $`\ln((NB)^d C^d)=o(\delta\ln X)`$ and the same holds for $`\ln(\Delta_K C^d)`$. The second term has logarithmic exponent at most $`1-\delta/3+(1+\delta/2)\delta/64+o(\delta)`$. The first is much smaller. There are $`\exp(O(D))`$ possible minimal polynomials, by the fixed measure cap in the Dubickas–Konyagin count, absorbed in $`X^{o(\delta)}`$. Removing each prime involved in a surviving triple therefore costs at most $`O(X^{1-a\delta})`$ altogether. [Dubickas and Konyagin, equation (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4)

For any larger width $`n\ge N`$ partition the first $`N\lfloor n/N\rfloor`$ sites into disjoint shifts of the dyadic block. Each shifted frequency is nonzero because $`x`$ is a unit. Each block contributes at least $`N\eta`$ to its total energy and these blocks use at least $`n/2`$ sites. This proves (2). The negative end of the adjacency spectrum obeys the same assertion with factor $`1/4`$ since doubling a nonzero frequency stays nonzero and $`1-\cos(2y)\le4(1+\cos y)`$. For the ordinary fair binary sum its Fourier magnitude is at most $`e^{-n g_n/4}`$ at every nontrivial frequency by $`|\cos(\pi y)|\le e^{-v(y)/4}`$.

## Before the threshold at every prime

Use $`m=\max(n,d)`$ and the power-basis coordinate vectors $`v_j`$ of $`\alpha^j`$. The positive matrix $`G_m=\sum_{j<m} v_jv_j^{\mathsf T}`$ has

```math
      \sqrt{\det G_m}\le m^{d/2}M^{m-1}.
```

In embedding coordinates the row at $`\sigma`$ has length at most $`\sqrt m\max(1,|\sigma\alpha|)^{m-1}`$. The determinant change from power-basis to embedding coordinates has absolute value $`\sqrt{|\mathop{\mathrm{disc}}P|}\ge1`$, giving the bound by Hadamard. The dual of the index-$`p`$ evaluation kernel has covolume $`1/p`$ in power-basis coordinates. Minkowski's first theorem therefore gives a nonzero element in this dual of $`G_m`$-norm at most $`C\sqrt{dm}(M^{m-1}/p)^{1/d}`$. Under the hypothesis in (3) we have $`mH\le(1-\delta)\ln p`$ even for $`n<d`$, since $`dH=o(\ln X)`$. The squared norm is at most $`Cdm p^{-2\delta/d}=o(1)`$ uniformly by (1) and the bound for $`\ln(2m)`$. Every nonzero integral vector has $`G_m`$-norm at least one from the first $`d`$ sites. Thus the selected vector gives a nontrivial prime character. Its first $`n`$ terms have total cosine energy at most $`2\pi^2`$ times its squared $`G_m`$-norm. Since $`m/n\le d`$ this proves (3).

The proof locates the transition at each source's own width $`(\ln p)/H`$. A bound on that width by an absolute constant times $`\ln p`$ for all nontorsion units would require the uniform Mahler gap.

## An upper profile throughout the transition at every prime

Under (1) one has in fact, at all primes in the dyad, all the specified roots, and all positive integer widths,

```math
                   g_n(p,x)\le
                  \left(1-\frac{\ln p}{nH}\right)_++o(\delta),              \tag{8}
```

where the error is uniform. This includes the critical width itself, where the gap tends to zero, even if the degree increases. At $`n=\lceil(1+\delta)\ln p/H\rceil`$ the upper bound is $`\delta/(1+\delta)+o(\delta)`$ while the sieve gives (2).

To prove (8), choose $`\omega=\sqrt{\delta(D+1)\ln\ln X/\ln X}`$, so $`(D+1)\ln\ln X=o(\omega\ln X)`$ and $`\omega=o(\delta)`$. Use the preceding Minkowski argument at $`m=\lfloor(1-\omega)\ln p/H\rfloor`$, which is at least $`d`$ eventually. The resulting nonzero frequency $`h`$ has **total** prefix energy at most $`C d m\,p^{-2\omega/d}`$. This is $`O((\ln X)^{-A})`$ for every fixed $`A`$, uniformly, because $`\omega\ln X/d`$ dominates $`\ln\ln X`$ and $`\ln(2m)=O(\ln\ln X)`$.

Put $`K=\lceil(\ln X)^2\rceil`$ and choose the integer $`l`$ as the difference of two independent uniform elements of $`\{1,\ldots,K\}`$. On the first $`m`$ sites, $`v(ly)\le K^2v(y)`$ since the sine of an integer multiple is bounded by the multiple of the sine. On every further site, $`\mathbb E v(ly)\le1`$ because the characteristic function of the difference is a squared modulus. Condition on $`l\ne0`$, of probability $`1-1/K`$. The resulting frequencies $`lh`$ are nonzero modulo $`p`$. The expectation bound gives at least one with normalized energy at most

```math
        \frac{(n-m)_+}{n(1-1/K)}
            +\frac{K^2}{n} Cdm\,p^{-2\omega/d}.
```

The second term is $`o(\delta)`$. For $`n\ge m`$, replacing $`m`$ by $`\ln p/H`$ in the positive part costs $`O(\omega+1/m)=o(\delta)`$, and $`1/K=o(\delta)`$. For $`n<m`$ both positive parts vanish. This proves (8).
