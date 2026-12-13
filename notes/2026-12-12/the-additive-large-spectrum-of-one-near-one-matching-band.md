# The additive large spectrum of one near-one matching band

Take a prime $p>2^n$, even $n$, and a scalar reduction $x$ of a nontorsion algebraic unit $\alpha$ of degree $d\le2\ln n$ and $H=\ln M(\alpha)\le(25/44)\ln2$. For a uniformly random matching of the $n$ original positions use its eigenvalues $\lambda_M(h)$ at a fixed bias parameter $0<t\le1/2$. Put $\varepsilon=\exp(-n^{5/6})$, and form the following two subsets of the prime cycle:

```math
 B=\{h:\lambda_M(h)\ge1-\varepsilon^2\},\qquad
 S_s=\left\{a:\left|\frac1{|B|}\sum_{h\in B}e^{2\pi i ha/p}\right|\ge s\right\},
 \qquad 0\lt s<1.
```

For each fixed $s$, uniformly along these inputs with $d\to\infty$, with probability tending to one,

```math
 \frac{|B|\,|S_s|}{p}
  =\left(\frac{e\sqrt{2\ln(1/s)}}{\sqrt d}\right)^d\exp(o(d)).       \tag{1}
```

The half-amplitude spectrum thus occupies an $\exp[-\tfrac12d\ln d+O(d)]$ fraction of the nominal Fourier scale $p/|B|$. On a hypothetical sequence with $H\to0$ this is at most $\exp[-c H^{-1}\ln(1/H)]$ by Dimitrov's degree bound. The proof identifies which native elements give the large coefficients even though the test runs over the entire prime cycle. It also gives a single Fourier filter for the digit sums of all ordinary binary words. [Matching bands at moving units](the-last-nonprincipal-eigenvalue-of-a-random-matching-at-a-moving-unit.md) · [Dimitrov's degree bound](https://arxiv.org/abs/1912.12545)

## The finite grid and a local character lift

Use power-basis phase coordinates on the native character torus. Write $A$ for the matrix of the matched power differences in that basis, $W=(A^{\mathsf T}A)^{1/2}$, and change real coordinates by $W$. In the new Euclidean coordinates write $\Gamma=W\mathbb Z^d$ for the torus periods, $\Lambda\supset\Gamma$ for the prime grid so $\Lambda/\Gamma$ has order $p$, and $\Gamma_C\supset\Gamma$ for the lifts of all exact matching centers. Put $J=[\Gamma_C:\Gamma]$ and $R=\varepsilon/(\pi\sqrt{2t})$. The cited matching theorem gives an event with failure probability at most $n\exp[-c n^{1/3}/(d+1)^2]$ on which the native top set lies between the unions of balls of radii $R(1\pm C_t\varepsilon^2)$ at these centers. The balls of twice these radii are disjoint modulo periods when indexed by distinct centers. The grid has translation-equivariant equal-volume cells of radius $b\le e^{C(d+1)^2}\sqrt{n(d+1)}(e^{(n-1)H}/p)^{1/d}$. In particular $b/R$ tends to zero faster than every inverse polynomial in $n$. All statements below are on this event. These facts also give
```math
 \frac{|B|}{p}=(1+O_t(\eta))\frac{J v_d R^d}{\mathop{\mathrm{covol}}\Gamma},
 \qquad \eta=d(\varepsilon^2+b/R),
 \qquad v_d=\frac{\pi^{d/2}}{\Gamma(1+d/2)} .                         \tag{2}
```

The following local lifting argument handles arbitrary characters of this grid. For $a\in S_s$ and $w\in\Lambda$ with $`\|w\|\le L=c sR/d`$, the phase of $a$ on $w$ lies within $1/8$ of zero in circle turns, for a small absolute $c$. Indeed translating $B$ by $w$ changes at most $`O_t(\eta+d\|w\|/R)|B|`$ sites. To check this, thicken each grid site by its cell: the translated and untranslated sets both contain all cells' points inside the balls of radius $`R(1-C_t\varepsilon^2)-b-\|w\|`$ and are contained in the expanded balls with the opposite adjustments. Compare their volumes using (2). The character sum over the two translates then gives $s|1-e_p(aw)|\le |(B+w)\mathbin{\triangle}B|/|B|$, where $w$ is read in the prime quotient.

We show that this small phase condition yields an ordinary real linear functional $\ell$ representing the character on $\Lambda$ with $`\|\ell\|\ll1/L`$. Use a nonnegative continuous bump positive on the ball of radius $3b/2$ and vanishing outside the ball of radius $2b$. Interpolate the grid phases by summing the translates of this bump at the lattice sites, each weighted by its phase. The sum is everywhere nonzero: the covering radius is at most $b$, and all participating sites have pairwise displacements of length at most $4b<L$ and phases differing by at most $1/8$ turn. Its normalization to modulus one is continuous and equivariant for the given character. It admits a continuous real lift on $\mathbb R^d$. Translation by any $\lambda\in\Lambda$ adds a constant to the lift since the displacement takes values in a single coset of $\mathbb Z$. These constants form an additive real function on the lattice and extend to a linear functional $\ell$.

On the ball of radius $L-2b$ all participating grid phases have principal arguments in $[-1/8,1/8]$ turns. The lift therefore ranges over an interval of length at most $1/4$ there. Thus $|\ell(\lambda)|\le1/4$ on the grid inside that ball. Approximating a point at radius $L-3b$ in the maximizing direction by a lattice site gives $`\|\ell\|\le1/[4(L-4b)]`$. The functional belongs to $`\Gamma^*`$ since the original character is trivial on the periods. All other lifts differ by a member of $`\Lambda^*`$. Every nonzero member of $`\Lambda^*`$ has norm at least $1/(2b)$: approximate a real point at which its value is one half by a lattice point at distance at most $b$. This proves uniqueness among lifts of norm at most $C_s d/R$ for any fixed sufficiently large $C_s$.

## Fourier profile and the count

For any lift $`\ell\in\Gamma^*`$ with $`\|\ell\|\le C_s d/R`$, let $\bar\ell$ denote its character on the prime grid. Comparing the grid average to the normalized integral over the exact center balls gives

```math
 \mathbb E_{h\in B} e_p(h\bar\ell)
 =1_{\ell\in\Gamma_C^*}\,\Phi_d(2\pi R\|\ell\|)
     +O_{s,t}(\eta),\qquad
 \Phi_d(z)=\mathbb E e^{izU_1},                                      \tag{3}
```

where $U$ is uniform in the Euclidean unit ball. Indeed the union of the counted cells differs in relative volume from the center balls by $O_t(\eta)$. Within any cell the character changes by at most $`2\pi b\|\ell\|=O_s(\eta)`$. Rotation gives $\Phi_d$ on each ball, and averaging the phases of its center gives the annihilator indicator. By the lifting lemma, every element of $S_s$ is accounted for in (3).

The law of $`\sqrt d\, U_1`$ converges in total variation to a standard Gaussian as $d\to\infty$. Its density is proportional to $(1-y^2/d)_+^{(d-1)/2}$ and the normalizing constant tends to $1/\sqrt{2\pi}$ by the gamma ratio, giving convergence of the densities in $L^1$. Consequently $\Phi_d(z)$ differs uniformly over real $z$ from $\exp(-z^2/(2d))$ by $o(1)$. It follows from (3) that $S_s$ is sandwiched between the reductions of the two balls in $`\Gamma_C^*`$ of radii $(1\pm o(1))\sqrt{2d\ln(1/s)}/(2\pi R)$. These points reduce injectively by the spacing of $`\Lambda^*`$.

The covering radius of $`\Gamma_C^*`$ is at most $d/2$ in these coordinates. Indeed $d$ independent matched rows belong to it and have norm at most one after the dual coordinate change: $AW^{-1}$ has orthonormal columns, so each row has squared norm at most one. Rounding in the lattice these $d$ rows span gives the stated bound for the larger lattice. Its covolume is $`J/\mathop{\mathrm{covol}}\Gamma`$. Covering by cells therefore counts the two balls to within a factor $\exp(o(d))$ by volume over covolume. Multiply by (2) to get $v_d^2[\sqrt{2d\ln(1/s)}/(2\pi)]^d\exp(o(d))$. Stirling's formula gives (1). This cancellation also works before identifying the group of centers.

## What the filter reads on ordinary subset sums

Let $P$ be the minimal polynomial of $\alpha$. The exact-center theorem identifies the centers as the constant phase $c$ on every original power, for $|P(1)|c=0\bmod1$. Every counted frequency near a center has each of its $n$ individual phases within $\varepsilon\exp(C_t(d+1)^2 n^{2/3})$ of $c$, by the block reconstruction in that theorem. The center balls have equal counts to relative error $O_t(\eta)$ by the same grid-cell comparison used in (2), uniformly per center. Consequently, simultaneously for all integral polynomials $F$ of degree below $n$,

```math
 \mathbb E_{h\in B} e_p(hF(x))
 =1_{P(1)\mid F(1)}
  +O_t\!\left(\eta+\|F\|_1\,\varepsilon
                     \exp(C_t(d+1)^2 n^{2/3})\right).                  \tag{4}
```

For all ordinary words and their differences the error tends to zero uniformly. In fact a threshold of $1/2$ for the real part still decodes the congruence for every coefficient vector of total absolute sum at most $\exp(n^{5/6}/2)$. When $|P(1)|=1$ the decoded quotient is trivial. Equation (1) continues to give the size of the ambient large spectrum in that case. [The generated difference lattice and constant centers](the-last-nonprincipal-eigenvalue-of-a-random-matching-at-a-moving-unit.md#which-integer-lattice-the-matched-differences-generate)

This also compares the ordinary additive sumsets directly with the ambient Fourier count. Write $`A=\{\sum_{j<n}b_jx^j:b_j\in\{0,1\}\}`$. Uniformly for all positive integers $k$ with $2kn\le\exp(n^{5/6}/2)$ and all sufficiently large widths,
```math
       |kA|\le |P(1)|\,|S_s|.
```
Indeed every element has a polynomial representative of coefficient sum at most $kn$. Group the representatives by their digit sum modulo $|P(1)|$ and subtract any one representative in each group. Formula (4) puts each translated group inside $S_s$ for every fixed $s<1$. In particular for growing degree the bound (1) on $|B||kA|/p$ acquires only the extra factor $|P(1)|\le 2^d e^H$. The suppression by $\exp[-\tfrac12d\ln d+O_s(d)]$ therefore holds simultaneously on this range of ordinary additive sumsets.

## Which exponentially small coefficients carry the mass

Write $F_B(a)=\mathbb E_{h\in B}e_p(ha)$ and sample a residue $a$ from the probability law $`w(a)=|B|\,|F_B(a)|^2/p`$, normalized by Parseval. On the same high-probability matching event, as $d\to\infty$ the following limit concerns the actual finite-group coefficients:

```math
 -\frac1d\ln|F_B(a)|\ \Longrightarrow
     \ \tfrac12\ln\!\left(\frac{e\sec\Theta}{2}\right),
       \qquad \Theta\ \text{uniform on }(0,\pi/2).                     \tag{5}
```

In particular no fixed positive coefficient cutoff captures a positive limiting fraction of the squared Fourier mass. The distribution in (5) gives the missing fraction at every fixed exponential cutoff. For $y>\tfrac12\ln(e/2)$ the limiting fraction on $|F_B(a)|\ge e^{-dy}$ is $(2/\pi)\arccos(e^{1-2y}/2)$; below or at this boundary the limit is zero.

Put $\nu=d/2$. Consider the distinct grid characters represented by $`\ell\in\Gamma_C^*`$ with radial coordinate $`z=2\pi R\|\ell\|`$. For each fixed interval $1<a_0<a_1<\infty$ their total $w$-mass in $a_0\nu\le z\le a_1\nu$ differs by $o(1)$ from
```math
 d\int_{a_0\nu}^{a_1\nu} J_\nu(z)^2\,\frac{dz}{z}.                  \tag{6}
```
Here is the discrete comparison. Formula (3), proved by the cell argument, is uniform on $z\le a_1\nu$, by taking a sufficiently large fixed norm constant. By (2) and dual-lattice covering, the number of such points multiplied by $|B|/p$ is $O(\exp(C_{a_1}d))$. Thus the total error from replacing their squared coefficients by $\Phi_d(z)^2$ tends to zero. Tiling by dual cells of radius $d/2$ then replaces the sum by its Euclidean integral: $\Phi_d$ is one-Lipschitz, and $z$ changes by at most $\pi R d$ within a cell. The two radial boundary layers have relative volume $O_{a_0,a_1}(dR)$ compared with the outer ball. All these errors still tend to zero after multiplication by $\exp(C_{a_1}d)$ at the chosen bandwidth. The resulting radial density is $d v_d^2 z^{d-1}\Phi_d(z)^2/(2\pi)^d$. The Fourier integral on a ball gives $\Phi_d(z)=\Gamma(\nu+1)(2/z)^\nu J_\nu(z)$ by integrating its one-coordinate marginal. This proves (6). [Bessel's Poisson integral](https://dlmf.nist.gov/10.9.E4)

Write $z=\nu v$. Uniformly on the compact interval $[a_0,a_1]$, the oscillatory large-order expansion has leading term
```math
 J_\nu(\nu v)=
 \left(\frac{2}{\pi\nu\sqrt{v^2-1}}\right)^{1/2}
  \left[\cos\!\left(\nu\big(\sqrt{v^2-1}-\arccos(1/v)\big)-\pi/4\right)
            +O_{a_0,a_1}(1/\nu)\right].
```
The derivative of the phase divided by $\nu$ is $\sqrt{v^2-1}/v>0$. Squaring and integrating (6) therefore replaces the squared cosine by its average $1/2$ in the limit. The limiting mass is the integral of $2/(\pi v\sqrt{v^2-1})$ over $[a_0,a_1]$. These integrals exhaust one as $a_0\downarrow1$ and $a_1\uparrow\infty$, since this is the density of $\sec\Theta$. Parseval then also accounts for residues outside the counted native lifts. [Debye's expansion](https://dlmf.nist.gov/10.19.E6)

It remains to pass from radius to coefficient magnitude despite the oscillations at the Bessel zeros. On these compact intervals Stirling and the same expansion bound $|F_B|\le\exp[-d f(v)+o(d)]$ uniformly, where $f(v)=\tfrac12\ln(ev/2)$. For the reverse estimate in probability, fix $\delta>0$ and partition the compact interval into subintervals $[a,b]$ with $\ln(b/a)<\delta$. The number of lifts up to $b\nu$ multiplied by $|B|/p$ is at most $\exp[d\ln(eb/2)+o(d)]$ by (2), dual volume, and Stirling. Any coefficient below $\exp[-d(f(v)+\delta)]$ there contributes squared amplitude at most $\exp[-2d(f(a)+\delta)]$. Thus their total $w$-mass is $O(\exp[-\delta d+o(d)])$ on each subinterval. Combining the two bounds and exhausting the radial interval proves (5).

## A high-order realization

The spectral concentration in (1) and the mass law (5) occur unconditionally at marks of order greater than $p^{1/3}$ while the degree tends to infinity. For example take the real root $\beta>1$ of $T^3-T-1$. Its other roots are conjugates of modulus $\beta^{-1/2}<1$, so $M(\beta)=\beta<2^{25/44}$. In the unit group of $\mathbb Q(\beta)$ this nontorsion element cannot be an $`\ell`$th power for any sufficiently large prime $\ell$, by finite generation. Thus $T^\ell-\beta$ is irreducible over $\mathbb Q(\beta)$: a proper monic factor of degree $1\le j<\ell$ would have constant term, up to sign, an element $a$ with $a^\ell=\beta^j$, and Bézout then makes $\beta$ an $`\ell`$th power there. Any $`\ell`$th root has degree $3\ell$ and the same Mahler measure as $\beta$.

For each such fixed unit take a sufficiently large completely split prime with reduction of order greater than $p^{1/3}$. In a dyad $[X,2X]$ complete splitting has positive relative prime density for the fixed field. Primes admitting any reduction of order at most $(2X)^{1/3}$ divide the product of the nonzero integral norms of $\alpha^j-1$ through that bound. Its logarithm is $O_\alpha(X^{2/3})$, giving a relative-density-zero exclusion. The prime can be chosen large enough also to satisfy $3\ell\le\ln n$ at the natural even width. This exhibits the two limiting laws without a multiplicative-order restriction beyond the usual high-order hypothesis. The logarithmic measure stays fixed in this example. A uniform lower bound for that measure remains open. [Split primes and the order sieve](https://arxiv.org/pdf/1810.13363#page=4)
