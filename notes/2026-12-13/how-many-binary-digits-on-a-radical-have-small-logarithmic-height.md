# How many binary digits on a radical have small logarithmic height?

Let $`\beta`$ be a fixed nontorsion algebraic unit, $`e=[\mathbb Q(\beta):\mathbb Q]`$, and $`H=\ln M(\beta)`$. For all sufficiently large prime integers $`k`$, choose $`\alpha^k=\beta`$. Then $`d=[\mathbb Q(\alpha):\mathbb Q]=ek`$ and $`\ln M(\alpha)=H`$. Take widths $`n`$ with $`L=\lfloor n/k\rfloor\to\infty`$ and $`L=o(\ln k)`$. Write $`Y`$ for the number of distinct ordinary binary subset sums of the first $`n`$ powers of $`\alpha`$, and $`h_{\rm W}(z)`$ for the absolute logarithmic Weil height. For each fixed positive integer $`J`$ allow the digits of $`z`$ on the first $`n`$ powers to be any integers in $`[-J,J]`$. For all $`B\ge0`$,

```math
 \ln\#\{z:\ d h_{\rm W}(z)\le B\}
      \ll_{\beta,J} k+\frac{BL}{\ln k}.                                 \tag{1}
```

Here $`\ln Y\asymp_\beta kL`$. Thus only $`\exp(o_{\beta,J,C}(\ln Y))`$ distinct digits have $`d h_{\rm W}(z)\le C\ln Y`$ for fixed $`C`$. For some $`c_\beta>0`$, all but an exponentially small fraction of the ordinary binary digits have $`d h_{\rm W}(z)\ge c_\beta k\ln k`$. The elementary upper bound for every such digit is $`d h_{\rm W}(z)\le nH+d\ln(2n)=O_\beta(k\ln k)`$. Consequently bounds obtained by summing the logarithms of the maximum row-sum norms of a digit matrix over the embeddings genuinely cost order $`k\ln k`$ for almost every digit, even when the ordinary endpoint log count is of order $`kL`$.

## The Fourier transform in the radical index

Write $`K=\mathbb Q(\beta)`$. Only finitely many prime $`k`$ have $`\beta\in K^k`$. Indeed each candidate root is an algebraic integer of bounded degree and bounded house, hence belongs to a finite set by bounding the coefficients of its monic minimal polynomial. One root cannot supply two exponents since $`\beta`$ is nontorsion. If $`T^k-\beta`$ has a monic proper factor of degree $`0<s<k`$ over $`K`$, the product $`w`$ of its roots lies in $`K`$ and $`w^k=\beta^s`$. Bézout gives $`\beta\in K^k`$, proving eventual irreducibility. Every embedding $`\sigma`$ of $`K`$ has exactly $`k`$ extensions, with images of $`\alpha`$ the numbers $`\gamma_\sigma e^{2\pi i j/k}`$ for $`0\le j<k`$ and a choice $`\gamma_\sigma^k=\sigma\beta`$. Their moduli give the claimed measure identity.

Split each native digit uniquely as

```math
              z=\sum_{r=0}^{k-1}\alpha^r u_r,\qquad
              u_r=\sum_{i:\,ki+r\lt n} e_{ki+r}\beta^i,
              \qquad |e_{ki+r}|\le J .
```

Uniqueness here concerns the tuple of values $`u_r`$, by linear independence over $`K`$. For ordinary binary coefficients there are exactly as many endpoints as the product of the $`k`$ individual lane counts. Fix an expanding embedding of $`\beta`$ and a stride $`t`$ for which $`|\sigma\beta|^t>2`$. Binary selections on that stride are distinct, since the largest modulus in a nontrivial signed difference dominates all preceding terms. Thus each lane of length at least $`L`$ has log count $`\gg_\beta L`$. The upper bound $`Y\le2^n`$ gives $`\ln Y\asymp_\beta kL`$.

Collect the lane embeddings as a vector $`v=(\sigma u_r)_{\sigma,r}\in\mathbb C^{ek}`$. In each of the $`e`$ blocks multiply coordinate $`r`$ by $`\gamma_\sigma^r`$ and apply the unitary discrete Fourier transform with positive sign. The vector $`w`$ obtained this way has coordinates $`\tau(z)/\sqrt k`$ over all embeddings $`\tau`$ of $`\mathbb Q(\alpha)`$. Both the map and its inverse have operator norms $`O_\beta(1)`$ since the coordinate weights and their inverses are at most $`\max_\sigma\{1,|\sigma\beta|,|\sigma\beta|^{-1}\}`$. The possible lane vectors have norm at most $`e^{O_{\beta,J}(L)}\sqrt k`$ by the length-$`L+1`$ digit bound in the fixed field.

As $`z`$ is integral, $`d h_{\rm W}(z)=\sum_\tau\ln^+|\tau z|`$, with the usual convention for zero and all complex embeddings counted. If this is at most $`B`$, there are at most $`4B/\ln k`$ embeddings with $`|\tau z|>k^{1/4}`$. Record their set $`I`$. There are at most $`2^{ek}`$ choices. Off $`I`$, every coordinate of $`w`$ has modulus at most $`k^{-1/4}`$, so the norm of the whole discarded vector is at most $`\sqrt e\, k^{1/4}`$. Thus $`v`$ is at distance $`O_\beta(k^{1/4})`$ from the inverse image of the coordinate subspace on $`I`$. The latter is a real linear subspace of dimension at most $`2|I|`$.

Cover the ball of radius $`e^{O_{\beta,J}(L)}\sqrt k`$ in this subspace by balls of radius $`\sqrt k`$. A maximal separated set and disjoint half-radius balls show that $`\exp(O_{\beta,J}(|I|L))`$ centers suffice. Enlarging each radius to $`2\sqrt k`$ covers the lane vectors for the specified $`I`$ once $`k`$ is sufficiently large. In any one enlarged ball choose one captured tuple as center of comparison. All differences of captured tuples then have embedding norm at most $`4\sqrt k`$ in the lattice $`\mathbb Z[\beta]^k`$. Put

```math
       \Theta_\beta=\sum_{u\in\mathbb Z[\beta]}
                        \exp\!\left(-\sum_\sigma|\sigma u|^2\right).
```

The fixed embedding lattice is discrete and has finite Gaussian sum. Separating variables bounds the number of these differences by $`e^{16k}\Theta_\beta^k`$. Combining this bound with the subspace cover and the number of possible $`I`$ proves (1).

Taking $`B=C\ln Y`$ gives $`\ln\#\ll_{\beta,J,C} k+kL^2/\ln k=o(kL)`$. Taking $`B=c_\beta k\ln k`$ and then $`c_\beta`$ sufficiently small compared with the constants for $`J=1`$ gives at most $`Y^{1/2}`$ low-height ordinary digits for all large $`k`$. For the matrix with rows $`(z,-1),(1,0)`$ the local maximum row-sum norm equals $`1+|\tau z|`$. Its logarithm summed over all embeddings differs from $`d h_{\rm W}(z)`$ by at most $`d\ln2`$. This explains the claimed cost in the matrix estimate. Products can involve cancellations between different letters, which (1) does not estimate.

## Realization at high-order prime multipliers

Assume in addition $`H<\ln2`$. For a positive proportion, depending on $`\beta`$, of the primes in each sufficiently large dyad $`X<p\le2X`$, there exist a prime radical exponent $`k`$, a root $`x`$ of the minimal polynomial of $`\alpha`$ modulo $`p`$ with $`\mathop{\mathrm{ord}}_p(x)>\sqrt p`$, and the natural width $`n=\lceil\log_2p\rceil`$ such that the native binary endpoints inject at $`x`$ and $`L=\lfloor n/k\rfloor\asymp\sqrt{\ln\ln X}`$. The same injection holds on the entire chosen fixed alphabet $`[-J,J]`$. Thus (1) bounds low-height representatives of the actual modular digits within that alphabet at this native lift.

To see this, put $`n_0=\log_2 X`$, $`L_0=\sqrt{\ln n_0}`$ and $`K_0=\lfloor n_0/L_0\rfloor`$. Allow every prime integer $`k\in[K_0,2K_0]`$ and the at most two dyadic widths. All but $`o(X/\ln X)`$ dyadic primes $`p`$ admit at least one such $`k`$ with $`k\nmid p-1`$. Indeed if they all divide $`p-1`$, then $`p\equiv1`$ modulo their product, whose logarithm is $`(1+o(1))K_0`$ by the prime number theorem. Counting integers in this progression suffices. On a positive proportion of the dyadic primes there is a scalar reduction $`y`$ of $`\beta`$ with order above $`\sqrt p`$. One may restrict to primes splitting completely in its fixed normal closure by Chebotarev and use the fixed-unit order estimate there. For each eligible $`k`$ the power map on $`\mathbb F_p^\times`$ is bijective, so there is a unique $`x`$ with $`x^k=y`$ and it has the same order. It reduces $`P_\beta(T^k)`$, which is the minimal polynomial at this $`k`$. [Fixed-unit high-order reductions](../2026-12-09/which-primes-can-detect-powers-and-radicals-of-one-small-unit.md#orders-at-all-residue-degrees)

For all these $`k,n`$, the number of native signed values is at most $`\exp(nH+O_{\beta,J}(k\ln(2L)))`$. Indeed a length-$`l`$ lane has embedding radii at most $`Jl\max(1,|\sigma\beta|)^{l-1}`$. Partition the real intervals and complex disks into cells of diameter below one. Counting both real dimensions of each complex place gives a number of cells at most $`\exp(lH+O_{\beta,J}(\ln(2l)))`$. Two different algebraic integers cannot occupy the same joint cell by integrality of the norm of their difference. Multiply the lane bounds. Also a nonzero native difference at $`\alpha`$ has log absolute norm at most $`ek\ln(2Jn)+nH`$. Thus it can vanish at a reducing root on at most $`O_{\beta,J}(\ln(2n_0))`$ primes from the dyad. Every difference of two signed values is itself a digit with coefficients in $`[-2J,2J]`$. The same lane count with cap $`2J`$ therefore bounds the number of distinct differences by $`\exp(nH+O_{\beta,J}(k\ln(2L)))`$. A union bound over these nonzero differences, $`O(n_0)`$ exponents and the candidate widths costs at most $`X^{H/\ln2+o_{\beta,J}(1)}=o(X/\ln X)`$ primes. This establishes faithfulness at every retained mark and the required proportion of primes.

The degree-ten Lehmer unit has $`0<H<(\ln2)/2`$ and gives an unconditional example with fixed positive $`H`$. For this unit the monic minimal polynomial has coefficients in $`\{-1,0,1\}`$. Its composition with $`T^k`$ therefore gives a collision of two binary words already at width $`n`$ since $`ek<n`$ eventually. Any algebraic-integer lift realizing the same binary equalities must be a root of this irreducible composition, so its degree and the height conclusion are forced. [The degree-ten polynomial and its root](https://mathworld.wolfram.com/LehmersMahlerMeasureProblem.html)

If units with $`H\to0`$ exist, the same construction can be applied one fixed unit at a time and the dyads chosen successively. At stage $`j`$ choose its dyad so large that the error $`O_{\beta_j}(k\ln(2L))/n`$ is at most $`1/j`$, and so large that the log number of digits with $`d h_{\rm W}(z)\le j\ln Y`$ is at most $`(\ln Y)/j`$. The resulting actual high-order marks then satisfy $`(\ln Y)/n\to0`$, while the subalphabet of logarithmic height cost $`O(\ln Y)`$ has support $`Y^{o(1)}`$ at the specified lift. This conditional diagonalization makes no uniform assertion about the densities of primes associated with different units.
