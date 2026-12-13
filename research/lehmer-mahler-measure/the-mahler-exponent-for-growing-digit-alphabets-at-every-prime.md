# The Mahler exponent for growing digit alphabets at every prime

Let $`S_n(z)`$ be the subset sums of $`1,z,\ldots,z^{n-1}`$ in $`\mathbb F_p`$. The ordinary sumset $`L S_n(z)`$ consists of evaluations of words with digits from $`0`$ to $`L`$. Put $`h=\inf_\alpha\log M(\alpha)`$ over nontorsion algebraic units. Fix $`D>0`$ and $`n=\lceil D\log p\rceil`$. A mark $`z`$ is eligible if its multiplicative order is at least $`(\log_2 p)^2`$.

There are constants $`c_D,C_D>0`$ such that for every sufficiently large prime, every eligible mark and every sufficiently large integer $`L`$,

```math
 \log |L S_n(z)|\ \ge\ \min(\log p,nh)-C_D n\exp(-c_D L).             \tag{1}
```

The thresholds for $`p`$ and $`L`$ depend only on $`D`$. In particular any integer alphabet bound $`L=L(p)\to\infty`$ gives the full lower exponent $`\min(1,Dh)`$. If also $`\log L=o(\log p)`$, that exponent is sharp. For every fixed $`\epsilon>0`$, a positive proportion of primes on each sufficiently large dyad have an eligible mark with

```math
             \frac{\log |L S_n(z)|}{\log p}
                  \le \min(1,Dh)+\epsilon .                             \tag{2}
```

Thus the liminf of the minimum over eligible marks is exactly $`\min(1,Dh)`$, also after omitting any set of primes of relative density zero. The formula applies also when $`h=0`$.

## One fixed width and a finite witness

In particular, set $`D=1`$ and choose $`L(p)=\lceil\log\log p\rceil`$. Since $`h<\log2<1`$, we can recover the infimum at **one prescribed width** by the following formula.
```math
  \inf_{\alpha}\log M(\alpha)=
  \liminf_{p\to\infty}\frac{1}{\log p}
   \log\min_{\mathop{\mathrm{ord}}_p(z)\ge(\log_2p)^2}
      \left|\lceil\log\log p\rceil\,S_{\lceil\log p\rceil}(z)\right|.
```
There is also a finite witness in the inverse direction. Use the constants $`w=4+2/D`$, $`K`$ and $`c_w`$ from the proof, and set
```math
  U=n^{-1}\log|L S_n(z)|+8e^{-c_wL}.
```
If $`U<\min(\log2,(\log p)/n)`$, some monic irreducible nontorsion unit polynomial vanishes at $`z`$ modulo $`p`$ and has log Mahler measure **strictly less than $`U`$**, under the same prime and alphabet thresholds as (1). Indeed (3) excludes every full low prefix. At the last equal pair, $`nU\ge(n-2k)\log M(P)+(w-\log K)k`$ with $`k>0`$ and $`w-\log K>2U`$. Hence $`\log M(P)<U`$, and an irreducible marked factor gives the unit. This supplies an upper bound from one finite cyclic sumset, including when the factor degree was unknown.

## Bounding the maximum mass of a modular fiber

For a prefix of width $`t`$, let $`\Lambda`$ be the index-$`p`$ lattice of integral coefficient vectors evaluating to zero at $`z`$. Take its Euclidean stable filtration at a fixed level $`w>0`$. Write $`U`$ for the subspace through the last slope at most $`w`$, $`\Lambda_0=\Lambda\cap U`$, $`d_0=\det\Lambda_0`$, $`\Gamma`$ for the orthogonal projection of $`\Lambda`$ onto $`U^\perp`$, and $`k=\dim U^\perp`$. In their respective spans, $`e^w\Lambda_0^*`$ and $`e^{-w}\Gamma`$ are weakly stable, meaning that every sublattice has covolume at least one. Use determinant and Gaussian mass one in dimension zero. [Filtration and projection bounds](lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#following-the-congruence-lattice-as-the-word-grows)

Give each integer digit $`a`$ probability proportional to $`e^{-\pi a^2/g^2}`$, independently. Denote the sum of these weights on a lattice $`B`$ by $`\rho_g(B)`$. Poisson summation bounds every translate's Gaussian mass by the centered mass. Summing first over the fibers of the orthogonal projection therefore gives

```math
 \max_y\Pr\!\left(\sum_{i=0}^{t-1} a_i z^i=y\right)
 \le\frac{\rho_g(\Lambda)}{\rho_g(\mathbb Z)^t}
 \le\frac{\rho_g(\Lambda_0)\rho_g(\Gamma)}{g^t}.
```

For any weakly stable rank-$`r`$ lattice, $`\rho_s(B)\le(1-e^{-1/(2e s^2)})^{-r}`$. Set $`K=(1-e^{-1/(2e)})^{-1}`$. By Poisson summation on the low lattice, for $`g`$ sufficiently large depending only on $`w`$,

```math
 \rho_g(\Lambda_0)
   =\frac{g^{t-k}}{d_0}\rho_{1/g}(\Lambda_0^*)
   \le\frac{g^{t-k}}{d_0}
       \exp\!\left(2t\exp\!\left[-\frac{g^2}{2e^{1+2w}}\right]\right).
```

On the projected lattice $`g^{-k}\rho_g(\Gamma)`$ decreases with $`g`$, since it equals $`(\det\Gamma)^{-1}\rho_{1/g}(\Gamma^*)`$. Comparing at $`g=e^w`$ and applying weak stability to $`e^{-w}\Gamma`$ yields $`\rho_g(\Gamma)\le (gKe^{-w})^k`$ for $`g\ge e^w`$. [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19)

Take $`g=\sqrt L`$. The probability of one digit outside $`[-L/2,L/2]`$ is at most $`3e^{-\pi L/8}`$. To see this, remove this factor in the tail and sum $`e^{-\pi a^2/(2L)}`$ over the integers, whose sum is at most $`1+\sqrt{2L}`$, while $`\rho_g(\mathbb Z)\ge g`$. The event that all digits lie in the interval thus has probability at least $`\exp(-6t e^{-\pi L/8})`$ for large $`L`$. Translating its digits by $`\lfloor L/2\rfloor`$ gives an allowed alphabet. Dividing the event probability by the maximum fiber probability proves

```math
 \log |L S_t(z)|\ \ge\ \log d_0+(w-\log K)k-8t e^{-c_w L},
 \qquad c_w=\min\!\left(\frac{\pi}{8},\frac1{2e^{1+2w}}\right).         \tag{3}
```

## Choosing the prefix

Use $`w=4+2/D`$. Then $`w>2\log p/n`$ and $`w-\log K>2h`$, since $`h<\log 2`$ by the golden ratio. If $`k=0`$ at any prefix $`t\le n`$, its low lattice has determinant $`p`$. Equation (3) and padding by zeros give (1).

Otherwise the last consecutive pair of prefixes of equal high codimension gives a width $`t\le n`$ with $`n-t\le k<n/2`$. At this width the low lattice is the lattice of the first $`t-k`$ integral shifts of a primitive polynomial $`P`$, with $`P(z)=0\bmod p`$ and $`\deg P\le k`$. Its determinant satisfies $`d_0\ge M(P)^{t-k}`$. The prefix argument uses both isometric padding maps, and the determinant inequality follows by reflecting the contracting roots in the shift Gram matrix and taking its triangular minor. [Last equal pair and shift determinant](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

Some irreducible factor of $`P`$ vanishes at $`z`$. The factor is different from $`T`$ since $`z\ne0`$. A cyclotomic factor would have degree at least $`\varphi(\mathrm{ord}_p z)>n/2`$ for all sufficiently large eligible primes, by $`\varphi(q)\gg q^{3/4}`$. A nonunit factor has Mahler measure at least two by its two nonzero endpoint coefficients. It follows that $`\log M(P)\ge h`$. Consequently $`\log d_0\ge (n-2k)h`$. Substitution into (3) gives $`\log|L S_n(z)|\ge nh-8n e^{-c_wL}`$, completing (1).

## Sharpness on a positive proportion of primes

If $`Dh\ge1`$, the upper bound in (2) follows from the size of the field. Suppose $`Dh<1`$. Choose a fixed nontorsion unit $`\alpha`$ with $`D\log M(\alpha)<Dh+\epsilon/2`$, and let $`d=[\mathbb Q(\alpha):\mathbb Q]`$. At each embedding divide the values of digit words at $`\alpha`$ by $`\max(1,|\sigma\alpha|^{n-1})`$. The scaled words lie in the product of intervals and disks of radius $`nL`$. Two distinct values have scaled maximum-norm distance at least $`M(\alpha)^{-(n-1)/d}`$ by the integer norm of their difference. Volume comparison in real dimension $`d`$ therefore gives at most $`(1+2nL)^d M(\alpha)^{n-1}`$ native values. Every reduction has at most this many values. The logarithm of the first factor is $`o(\log p)`$ under the stated growth restriction on $`L`$.

Primes splitting completely in the fixed normal closure of $`\mathbb Q(\alpha)`$ have positive density by Chebotarev. Among them, a root of order below $`(\log_2 p)^2`$ on $`X<p\le2X`$ requires $`p`$ to divide a nonzero norm of $`\alpha^i-1`$ for $`i\le(\log_2(2X))^2`$. The logarithm of the product of those absolute norms is $`O_\alpha((\log X)^4)`$. Removing these primes leaves a positive proportion of each sufficiently large dyad, proving (2). [Fixed-source reduction and norm packing](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-two-sides-of-the-threshold)

At the original allowance, the number of multipliers that miss any residue is subpolynomial at each prime. An optimized lower bound also applies individually to every eligible multiplier still in that set. [Count and identification of the exceptions](which-multipliers-miss-residues-at-logarithmic-width.md) · [Individual lower bound](effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md)
