# The largest binary fiber at one multiplier in every prime field

For independent fair bits $`e_i`$, let $`\rho_n(z)=\max_a\Pr[\sum_{i=0}^{n-1}e_i z^i=a]`$. For a nontorsion algebraic unit $`\alpha`$ of degree $`d`$, put $`H=\log M(\alpha)`$ and $`L_n=-\log\rho_n(\alpha)`$. At every width, with an absolute constant $`K`$,

```math
 L_n\ge nI(H)+\frac d2\log\!\left(1+\min\{n/d,1/H\}\right)-Kd,
 \qquad I(H)=\Delta\,\mathrm{arctanh}(\Delta)-H,\quad
 \Delta=\sqrt{1-e^{-2H}}.                                             \tag{1}
```

The bound holds for each fiber of the original word. The degree term comes from independent power bases. It can be added to the measure term because any word completing an exact value must also have a prescribed projection in the contracting directions.

## Combining the degree and the largest atom

Replace $`\alpha`$ by its inverse if needed so that its strictly contracting embeddings have real dimension $`r\le d/2`$, counting a complex pair twice. Reversing words preserves all atom sizes under this change. For all $`k,m\ge1`$,

```math
       \rho_{k+2m}(\alpha)\le 2^{1+r/2}e^{-kI(H)}\rho_m(\alpha).       \tag{2}
```

Use the real stable companion $`A`$, unit vector $`v`$ and fair sign increment $`hv`$ from the finite binary atom estimate. Then $`|\det A|=e^{-H}`$, $`AA^{\mathsf T}=\mathrm{Id}-\Delta^2vv^{\mathsf T}`$ and $`h^2/\Delta^2=I'(H)\le1`$. The stable image of a signed native word is its polynomial evaluated at $`A`$ and applied to $`hv`$. Let $`Y_l`$ be the image at width $`l`$. For an independent standard Gaussian $`G`$ in dimension $`r`$, the density of $`Y_l+A^lG`$ is bounded by $`(2\pi)^{-r/2}e^{l(H-I(H))}`$. Replacing bits by signs is an invertible affine change at each length. [Stable companion and Gaussian density estimate](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Fix a native target $`a`$ at width $`2m`$, with stable image $`z\ne0`$. Its two independent blocks have images $`Y_m`$ and $`A^mY'_m`$. In direction $`z/\|z\|`$ their projections have subgaussian variance proxies $`\sigma_1^2,\sigma_2^2`$ with sum at most one. Indeed fair signs have moment generating function bounded by $`e^{t^2/2}`$, and telescoping gives

```math
 \sum_{i\ge0}h^2 A^ivv^{\mathsf T}(A^i)^{\mathsf T}
       =(h^2/\Delta^2)\,\mathrm{Id}\le\mathrm{Id}.
```

At least one block of positive variance must have projection at least $`\|z\|\sigma_i/(\sigma_1+\sigma_2)`$. If both variances vanish the target is impossible. Since $`(\sigma_1+\sigma_2)^2\le2`$, the probability cost for either block is at most $`e^{-\|z\|^2/4}`$. After revealing that block the other must hit one native value, at cost at most $`\rho_m`$. Thus the mass of $`a`$ is at most $`2\rho_m e^{-\|z\|^2/4}`$. The estimate also holds at $`z=0`$ by conditioning on either block.

Reveal the first $`k`$ digits of the full word. For a full target with stable image $`t`$, the last two blocks must have stable image $`A^{-k}(t-Y_k)`$. A Gaussian density identity gives

```math
 \mathbb E e^{-\|A^{-k}(t-Y_k)\|^2/4}
  =(4\pi)^{r/2}|\det A|^k f_{Y_k+\sqrt2 A^kG}(t)
  \le 2^{r/2}e^{-kI(H)} .
```

The last density is the convolution of the density of $`Y_k+A^kG`$ with a Gaussian probability measure and hence has the same upper bound. This proves (2).

For $`m=d\ell`$, use Fourier inversion on the character torus of $`\mathbb Z[\alpha]`$. Each consecutive block of $`d`$ powers is an integral basis, so its character coordinates are independent Haar coordinates. Hölder applied to the absolute characteristic function gives

```math
 \rho_{d\ell}(\alpha)\le
 \left(\int_0^1|\cos(\pi t)|^\ell\,dt\right)^d
 \le (K_1/\sqrt{\ell})^d .
```

The last estimate follows by bounding the cosine by a Gaussian on its central half-period. Choose $`\ell=\lfloor\min(n/(4d),1/(4I(H)))\rfloor`$. If $`\ell\ge2`$, (2) gives (1) since $`2d\ell I(H)\le d/2`$ and $`I(H)\le H`$. Otherwise the added logarithm is bounded by an absolute constant times $`d`$ and the one-scale estimate $`L_n\ge nI(H)`$ suffices. [Power bases and fair word entropies](coupling-degree-and-shannon-entropy-in-the-count-of-small-binary-supports.md)

## Counting multipliers with a large individual fiber

Fix $`C>0`$, take $`n=\lceil C\log p\rceil`$, and let $`N_p(u)`$ count the $`x\in\mathbb F_p^\times`$ of order at least $`(\log_2p)^2`$ with $`\rho_n(x)\ge e^{-un}`$. For every sufficiently small fixed $`u>0`$,

```math
 \limsup_{p\to\infty}\frac{\log(1+N_p(u))}{\log p}
 \le \frac{Cu^2}{4\log(1/u)}
       \left(1+O_C\!\left(\frac1{\log(1/u)}\right)\right).            \tag{3}
```

The upper limit uses all primes and only one fiber at each counted multiplier needs to pass the size test.

Use the every-prime lifting theorem with $`\delta=2Cu`$, absorbing the ceiling in $`n`$. It supplies a marked irreducible nontorsion unit polynomial of degree $`d\ll_C un`$ and a root $`\alpha`$ with $`L_n/n\le u+E`$, where $`E\ll_C e^{-c_C/u}`$. The one-scale estimate first gives $`H\le u+O_C(u^2)`$. Apply the Haar estimate at $`\ell=\lfloor n/d\rfloor`$ and use monotonicity of $`L_n`$. Since $`n/d\gg_C1/u`$, this gives $`d/n\ll_C u/\log(1/u)`$. Thus at $`\ell=\lfloor1/u\rfloor`$ there is room for $`k=n-2d\ell\ge1`$ for all sufficiently small $`u`$. Applying (2) again, with $`2\ell I(H)=O_C(1)`$, gives

```math
 \frac dn\left(\tfrac12\log(1/u)-O_C(1)\right)
      \le u+E-I(H).
```

Since $`I(H)=H+O(H^2)`$, the maximum of $`H(u+E-I(H))`$ on this range is at most $`u^2/4+O_C(u^3)`$, by completing the square. This bounds $`dH`$. [Every-prime lift of a large atom at the original width](lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md)

Below the plastic number, the Dubickas–Konyagin estimate counts degree-$`d`$ labels under a fixed positive log measure cap $`a`$ by $`\exp((1/2+o_a(1))da)`$. Divide the possible $`H`$ into intervals of fixed width $`\eta`$ below the plastic log measure, and use each right endpoint as the cap. The product of the degree and the cap exceeds $`dH`$ by at most $`d\eta`$. Bounded degrees contribute finitely many labels. Sum over intervals and degrees, count at most $`d`$ marked roots per label and send $`\eta`$ to zero after the upper limit in $`p`$. This proves (3). [Dubickas and Konyagin, Theorem (ii)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3)

## Different fibers at one exact multiplicative order

Let $`h_*`$ be the infimum, over nontorsion algebraic units, of the limiting normalized logarithm of their binary support sizes. Fix $`\epsilon>0`$ and $`c>0`$ with $`ch_*<1`$. In every sufficiently large dyadic prime interval, a positive proportion of primes have $`\gg_{c,\epsilon}\log p`$ distinct multipliers of **one exact order**, exceeding $`(\log_2p)^2`$, with the following properties at $`n=\lfloor c\log p\rfloor`$:

- The normalized log support size differs from $`h_*`$ by less than $`\epsilon`$.
- A singleton fiber occurs. Another fiber exceeds the average size over the support by a factor $`\exp(\kappa_{c,\epsilon} n)`$, with $`\kappa_{c,\epsilon}>0`$.
- For some integer $`M\ge2`$, all the exact fiber sizes $`1,M,\ldots,M^{\lfloor\kappa_{c,\epsilon}n\rfloor}`$ occur.

Choose a fixed unit $`\alpha`$ approaching the infimum. Since $`h_*<\log2`$, we can choose a fixed large $`m`$ such that at every width $`m\le j\le2m+2`$ there is a collision and the normalized log support is below $`\min(h_*+\epsilon,1/c)`$ with a strict fixed margin. The lower bound is $`h_*`$ by subadditivity. At each such width there is a singleton: a real linear functional on the real embedding space that is nonzero on each individual power has a unique maximizing word. Hence the largest multiplicity exceeds the average by a factor strictly larger than one at each of these finitely many widths. [The support infimum and aligned radical blocks](the-smallest-geometric-subset-sum-in-a-prime-cycle.md#an-aligned-loss-on-a-positive-proportion-of-primes)

In $`(X,2X]`$ take all $`b`$ in $`(\lfloor c\log X\rfloor/(2m),\lfloor c\log X\rfloor/m]`$ coprime to a fixed integer $`B_0`$ and to $`p-1`$. Include two and the prime divisors of the content of $`\alpha`$ in the free part of its native unit group in $`B_0`$. Then $`T^b-\alpha`$ is irreducible over $`\mathbb Q(\alpha)`$ by the binomial irreducibility criterion. For $`\beta^b=\alpha`$, the $`b`$ residue classes of digits are independent over that field in the power basis of $`\beta`$. Thus support cardinalities and individual fiber multiplicities multiply from buckets of widths $`\lfloor n/b\rfloor,\lceil n/b\rceil`$. In particular the maximum exceeds the average by $`\exp(\Omega_{c,\epsilon}(n))`$. At least half of the buckets have one common width. In any chosen number of these buckets select a value of largest multiplicity $`M`$, using singleton values elsewhere. This gives the claimed sequence of distinct native multiplicities.

Chebotarev gives a positive dyadic proportion of primes with a root $`x_0`$ of the minimal polynomial of $`\alpha`$. Exclude divisors of the nonzero norms of $`\alpha^j-1`$ through $`4(\log(2X))^2`$, costing only a polylogarithmic number of primes. A positive dyadic proportion of these primes retain $`\gg_{c,\epsilon}\log X`$ choices of $`b`$. Indeed first exclude divisors of $`B_0`$ and all primes through a large fixed $`z`$. The surviving fraction of the interval of possible $`b`$ is $`\gg_{B_0}1/\log z`$ by periodic counting and Mertens' theorem. Over all dyadic primes the mean fraction subsequently lost to a prime $`q>z`$ dividing $`p-1`$ is $`O(1/z+\log\log(3\log X)/\log X)`$: for $`q=O(\log X)`$ Brun–Titchmarsh gives a proportion $`O(1/q)`$ of such primes, and the fraction of multiples in the interval of $`b`$ is $`O_{c,m}(1/q+1/\log X)`$. Choose $`z`$ sufficiently large for Markov's inequality even after restriction to the positive Chebotarev proportion. For every surviving $`b`$ there is a unique $`y^b=x_0`$ with the same order as $`x_0`$. These multipliers are distinct since that order exceeds all differences between the exponents. [Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)

For each $`b`$ and each of the $`O_c(1)`$ possible widths $`n`$ in the dyad, let $`S`$ be the native support at $`\beta`$. By the strict margin $`|S|\le X^{1-\eta}`$ for a fixed $`\eta>0`$. For any target $`v\in S`$, the primes where it merges with another target divide at least one of $`|S|-1`$ nonzero absolute norms. A signed difference word has log norm at most $`b[\mathbb Q(\alpha):\mathbb Q]\log(2n)+nH`$, where here $`H=\log M(\alpha)=\log M(\beta)`$. Thus each target can merge at only $`O_{c,\alpha}(|S|\log\log X)`$ dyadic primes, with no dependence on the target. The contribution over the selected singleton, native modal value and the $`O(n)`$ geometric-sequence witnesses, for all $`b,n`$, costs $`o(X/\log X)`$ primes. Those fibers keep their exact multiplicities. Averaging the same bound over all $`v\in S`$, at all but $`o(X/\log X)`$ dyadic primes the fraction of targets which merge is at most $`X^{-\eta/2}`$ simultaneously for all $`b,n`$. The reduced support has size $`(1-o(1))|S|`$, which preserves both its normalized log size and the exponential ratio to its average. This also works within each class specified by the counts of the finitely many possible bucket multiplicities: there are only polynomially many such classes in $`n`$, and the per-target bound is uniform.
