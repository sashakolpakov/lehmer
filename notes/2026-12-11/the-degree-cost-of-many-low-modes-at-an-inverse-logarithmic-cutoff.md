# The degree cost of many low modes at an inverse-logarithmic cutoff

Put $`n=\lfloor\log_2p\rfloor`$ and let $`y\in\mathbb F_p^\times`$ have order greater than $`p^{1/3}`$. For a character $`a\in\mathbb F_p`$ let $`b_i(a)`$ be the centered reading of $`ay^i/p`$ modulo one. Use the lazy energy $`E(a)=n^{-1}\sum_{i<n}\sin^2(\pi b_i(a))`$ and the count $`N(v)=\#\{a:E(a)\le v\}`$, including zero. Define

```math
 x=\ln(1/v),\qquad u=\frac1n\ln\frac{p}{N(v)}.
```

There are absolute constants $`C,u_0>0`$ such that at every sufficiently large prime, for sufficiently large $`x`$ and $`u\le u_0`$, the mark is a root of a nontorsion unit polynomial of degree $`d`$ and log Mahler measure $`H`$ with

```math
  (1-C/x^2)H+\frac{d}{n}\left(\frac{x}{2}-C\ln(2x)\right)
      \le (1+C/x^2)u.                                                    \tag{1}
```

In particular at $`v=1/\ln n`$ the small-eigenvalue deficit pays both $`nH`$ and an additional $`(1/2-o(1))d\ln\ln n`$ in its logarithm. The previous additive error $`O(nv\ln(1/v))`$ in the comparison to the infimum can exceed the unconditional savings at this cutoff. Estimate (1) gives relative control of the height of a polynomial at the observed mark and a degree bound $`d\le(2+o(1))nu/\ln\ln n`$. The count of eligible marks at a single prime with deficit at most a specified $`u\le u_0`$ is at most

```math
              \exp\!\left(O\left(1+\frac{nu^2}{\ln\ln n}\right)\right).
                                                                            \tag{2}
```

Moreover every eligible mark satisfies

```math
 \frac1n\ln\frac{p}{N(1/\ln n)}
    \ge (9/4-o(1))\left(\frac{\ln\ln n}{\ln n}\right)^3.                \tag{3}
```

The estimate holds at every sufficiently large prime. A positive lower bound independent of $`n`$ remains the missing step. [Prescribed-cutoff benchmark](counting-the-lowest-eigenvalues-at-a-cutoff-chosen-before-the-prime.md) · [Dissociation and the previous uniform tail bound](../../solved-conjectures/research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#a-tail-estimate-from-a-dissociated-subset)

The same source determines the full original binary partition if $`u\le c\ln\ln n/\ln n`$ at this cutoff, with an absolute small $`c>0`$. Indeed a width-$`n`$ signed word has nonzero resultant with the source bounded by $`n^d e^{nH}<p`$ whenever the resultant is nonzero. A modular return therefore vanishes natively, and reduction gives the opposite direction. In particular in this range the binary rate itself is at least $`H(1-Ce^{-c'/H})`$ for an absolute $`c'>0`$ when $`H`$ is small. Applying the effective height bound at the measured degree cutoff also gives a lower bound of order $`(\ln\ln(e^e+z)/\ln(e^e+z))^3`$ with $`z=nu/\ln\ln n`$. [Native binary growth at small measure](../../solved-conjectures/research/lehmer-mahler-measure/feedback-signs-and-exponential-recovery-of-prescribed-factors.md)

## The measured population supplies a low relation space

Let $`b`$ be the largest number of sites with distinct binary sums on those sites. The exponential moment bound from the translated dissociated masks gives $`N(v)/p\le e^{-c b}`$ for $`v\le1/8`$. Indeed the event forces $`\sum_{i<n}\cos(2\pi b_i)\ge3n/4`$, and (5) in the linked tail estimate applies. Thus $`b\le Cnu`$ and $`nu\gg1`$, the latter because the single first site is dissociated. Enlarging to $`\lceil\log_2p\rceil=n+1`$ increases the maximum rank by at most one.

Use the every-prime small-rank inverse at this width. It supplies a plateau in a padded evaluation lattice $`\Lambda_t\subset\mathbb Z^t`$, $`t\ge n`$, and its low real space $`V`$. The integral points of $`V`$ vanish at a marked nontorsion unit $`\alpha`$, with

```math
          d=[\mathbb Q(\alpha):\mathbb Q]\ll nu,\qquad
          H=\ln M(\alpha)\ll u .
```

Indeed the plateau space consists of real multiples of its rational generator; the unit polynomial is a marked factor after trimming. The projection $`\Gamma`$ of $`\Lambda_t`$ off $`V`$ has rank $`k\ll nu`$. Each rank-$`j`$ positive-rank sublattice of $`\Gamma`$ has determinant greater than $`e^{wj}`$ for some $`w\ge c_1/u`$. This last bound follows from the slope formula $`w=(\ln p-\ln Y)/b'-\ln\ln(2(n+1)/b')-O(1)`$ at rank $`b'\le b+1`$, since $`\ln Y\le b'\ln(\mathrm e(n+1)/b')`$. Take $`u_0`$ sufficiently small. [Rank inverse, plateau and short relations](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#a-lattice-cutoff-from-the-measured-rank)

For every mask $`J\subset[0,n)`$ use independent integer digits with masses proportional to $`e^{-z^2/(2\sigma^2)}`$. Write $`G_{p,J}`$ for their zero-sum probability at $`y`$ and $`G_{\alpha,J}`$ for the native one. The same projection gives, for every mask,

```math
       G_{p,J}\le G_{\alpha,J}\,
       \exp\{Cnu\exp(-c e^{2w}/\sigma^2)\},                            \tag{4}
```

whenever $`e^{2w}/\sigma^2`$ exceeds a sufficiently large absolute constant. To see this, embed the modular masked relation lattice in $`\Lambda_t`$ by zero padding. Its projection is contained in $`\Gamma`$. For a fixed projected vector $`z`$, the Gaussian mass of the fiber is at most $`e^{-\|z\|^2/(2\sigma^2)}`$ times the Gaussian mass of its kernel, by orthogonality and the maximal mass of the centered Gaussian translate. The kernel is contained in the native masked relations. Dividing by the common digit normalizer and summing the projected Gaussian proves (4) by the stable-lattice mass bound for $`e^{-w}\Gamma`$. [Gaussian masses on the projected lattice](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#bounding-the-maximum-mass-of-a-modular-fiber)

## Using all sites with a small Fourier penalty

First suppose $`u\le a/x`$ with a sufficiently small absolute $`a>0`$, so that $`w\ge3x`$. Choose

```math
 r=\lfloor\min(1/H,n/d)\rfloor,\qquad \sigma^2=e^x/x^2 .
```

Then $`rH\le1`$, $`\min(d,n/r)=d`$, and $`1/r\le 2\max(H,d/n)`$. There is an integer $`k'=re`$ with $`e=[\mathbb Q(\alpha):\mathbb Q(\alpha^{k'})]`$. Group the site classes modulo $`k'`$ into $`r`$ consecutive groups of $`e`$ classes each, allowing empty classes. Apply Hölder to these groups for the Laplace factor $`\exp[-(2\pi^2\sigma^2/r)\sum_{i<n}b_i(a)^2]`$. After raising to power $`r`$, each local exponential is bounded by the Fourier transform of the above discrete Gaussian, using Poisson summation and pairing opposite terms. The integrated product on one group is therefore bounded by its modular Gaussian zero-sum probability.

Use (4) before taking the geometric mean of these $`r`$ group probabilities. At the native unit, the corresponding $`e`$ progression lattices in one group are independent over $`\mathbb Q(\alpha^{k'})`$ and $`\ln M(\alpha^{k'})=rH`$. On each progression the reflected Gaussian bound counts the rational rank as well as its number of sites. For a consecutive window the sum of those ranks over all classes divided by $`r`$ is exactly $`\min(d,n/r)=d`$. With $`D_s=\sum_{j\in\mathbb Z}e^{-j^2/(2s^2)}`$, the negative logarithm of the product bound divided by $`n`$ is at least

```math
  \frac1r\ln\frac{D_\sigma}{D_{\sigma e^{-rH}}}
  +\frac{d}{n}\ln D_{\sigma e^{-rH}}
  -Cu\exp(-c e^{2w}/\sigma^2).
```

The native computation is the rank-retaining Gaussian proof of (3) in the linked note, applied after the exponential factors have been replaced by Gaussian characteristics. That computation applies to every variance $`\sigma^2>0`$. [Native Gaussian integrals with the progression ranks retained](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

On the measured event the Laplace factor is at least $`\exp[-C\sigma^2nv/r]`$ because $`\sum b_i^2\le nv/4`$. Thus subtract $`C(H+d/n)/x^2`$ from the last display to obtain a lower bound for $`u`$. By Poisson summation,
$`(\ln D_s)'s=1+O(e^{-c s^2})`$ for large $`s`$. Integration over $`[\ln\sigma-rH,\ln\sigma]`$ proves that the first term is at least $`H(1-O(e^{-c\sigma^2}))`$, also when $`rH`$ tends to zero. The second has $`\ln D_{\sigma e^{-rH}}\ge\ln\sigma-O(1)=x/2-\ln x-O(1)`$. The projection error is at most $`Cu e^{-c e^x}`$. This proves (1) in this range.

## The other range of deficits

Now suppose $`u>a/x`$. Give every site the integer Gaussian with mass proportional to $`e^{-\pi z^2/g^2}`$, with $`g^2=e^x/x^3`$. Use the evaluation-lattice slope cutoff $`w'=x/2-2\ln x`$. One-site Poisson summation bounds the Laplace factor of squared phases by its characteristic function as above. On the measured event the logarithmic cost per site is $`O(g^2 v)=O(x^{-3})`$. The Gaussian zero-fiber bound at any prefix has logarithmic error at most $`Cn e^{-c g^2 e^{-2w'}}=Cn e^{-c x}`$. Enlarging from the prefix to the full width cannot increase its maximum atom.

If a prefix has full low lattice, the negative log of the maximum atom is at least $`\ln p-Cn e^{-cx}`$, incompatible with $`u\le u_0`$ at large $`x`$. Otherwise use the last pair of consecutive equal positive high codimensions. Its common codimension $`k_0\ge1`$ supplies an irreducible marked factor of degree $`d\le k_0`$ and log measure $`H< (\ln p)/n`$. The determinant and Gaussian bounds at this plateau give

```math
   u\ge H+\frac{k_0}{n}(w'-O(1))-O(x^{-3}+e^{-c x}).
```

This is the finite growing-alphabet proof before truncation. High order rules out cyclotomic factors. The inequality makes $`H<\ln2`$ for sufficiently small $`u_0`$, so the marked factor is a unit polynomial. Since $`u>a/x`$, the final error is $`O(u/x^2)`$. This proves (1). [Finite prefix, determinant and Gaussian estimates](../../solved-conjectures/research/lehmer-mahler-measure/effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#a-finite-bound-involving-the-degree-and-the-measure)

## Counting eligible multipliers and a numerical leading constant

At a prescribed deficit bound $`u`$, (1) and the arithmetic–geometric mean inequality yield $`dH\le(1/2+o(1))nu^2/x`$. For each degree use $`H\le[(1+C/x^2)u-(x/2-C\ln(2x))d/n]/(1-C/x^2)`$ as its height cap. The uniform Dubickas–Konyagin estimate at cap $`T`$ bounds the polynomial count by $`\exp(O(d\ln T+\sqrt d))`$. At every contributing degree the effective Dobrowolski lower bound gives $`\sqrt d\ll d\ln T`$. The factors to sum over degrees and count reduction roots are absorbed in $`\exp(O(1+nu^2/x))`$. This proves (2) with $`x=\ln\ln n`$. [Uniform polynomial count and degree absorption](../../solved-conjectures/research/lehmer-mahler-measure/how-much-information-the-next-binary-power-adds.md)

For each fixed sufficiently small $`u>0`$ at this cutoff, the leading constant in the log count is at most $`1/4`$ times $`nu^2/\ln\ln n`$. The relevant marks have $`H<\ln\theta`$ for the plastic number $`\theta`$. Partition $`H\in[0,2u]`$ into intervals of a fixed small mesh. At each positive upper endpoint use the fixed-cap Dubickas–Konyagin estimate $`\exp((1/2+o(1))d\ln T)`$ and the degree bound from the lower endpoint. The trivial count at bounded degrees contributes zero in this normalization. Let the prime tend to infinity, then the mesh to zero. [Reciprocal leading term at a fixed height cap](../../solved-conjectures/research/lehmer-mahler-measure/effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#counting-the-polynomials-and-their-marked-roots)

For (3) only sequences with $`u\to0`$ need consideration. Their marked degrees tend to infinity by (1), Kronecker's theorem and finiteness in bounded degree. Louboutin's asymptotic Mahler lower bound applies at $`d\le n`$, and $`\ln\ln t/\ln t`$ eventually decreases. Thus $`H\ge(9/4-o(1))(\ln\ln n/\ln n)^3`$. Dropping the nonnegative degree term in (1) proves (3). [Louboutin's estimate and the log-measure normalization](../../solved-conjectures/research/lehmer-mahler-measure/effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#the-effective-degree-in-the-lower-bound)
