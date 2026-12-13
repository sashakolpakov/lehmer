# Entropy power growth from independent binary bases

Let $`S`$ be the sum of $`\ell`$ independent blocks of fair binary digits in an abelian group. Each block uses $`d`$ generators that freely generate a copy of $`\mathbb Z^d`$. The generators and their subgroups may vary from block to block. In natural logarithms the Shannon entropy satisfies

```math
 H(S)\ \ge\ \frac d2\log\!\left(\frac{\pi\mathrm e}{2}\ell\right)
                  -O(d/\sqrt{\ell}).                                      \tag{1}
```

The error constant is absolute. Taking the same basis in every block gives $`d H(\mathrm{Bin}(\ell,1/2))`$, which attains the leading term including its constant inside the logarithm. For two blocks the sharp finite bound is $`(3d/2)\log2`$. The usual Fourier collision estimate for many bases gives $`(d/2)\log(\pi\ell)+O(d/\ell)`$. [Earlier collision bound on independent power bases](coupling-degree-and-shannon-entropy-in-the-count-of-small-binary-supports.md#an-entropy-inequality-for-one-algebraic-unit).

## One block and a choice of smoothing length

Write $`b_j=H(\mathrm{Bin}(j,1/2))`$, with $`b_0=0`$. Let $`U`$ be the fair binary cube on a free $`d`$-tuple, independent of a finitely supported random variable $`Z`$. For every integer $`m\ge1`$,

```math
 H(Z+U)-H(Z)
 \ \ge\ \frac{d}{2m}\log\left(1+
                    \exp(2b_{m-1}-2H(Z)/d)\right).                        \tag{2}
```

First take the ordinary cube in $`\mathbb Z^d`$. Let $`Y_j`$ be the sum of $`j`$ independent such cubes. The successive increments of $`H(Z+Y_j)`$ decrease. Each increment is the mutual information between a fresh cube and the total, and adding another independent cube to the observation can only decrease this information. Thus $`m(H(Z+U)-H(Z))\ge H(Z+Y_m)-H(Z)`$.

Add independent continuous uniforms $`D,D'`$ on $`[0,1)^d`$ to $`Z,Y_{m-1}`$, respectively. The two smoothed variables have differential entropies $`H(Z)`$ and $`db_{m-1}`$ by the disjoint unit cells. The continuous entropy power inequality gives, for $`W=Z+D+Y_{m-1}+D'`$,

```math
                       e^{2h(W)/d}\ \ge\ e^{2H(Z)/d}+e^{2b_{m-1}} .
```

The fractional part $`R=\{D+D'\}`$ is uniform on the cube. In one coordinate with fractional part $`r`$, the integer carry is one with probability $`1-r`$ from the triangular density of the sum of the two uniforms. Conditional on $`R`$, the coordinate carries are independent, and averaging the product law over its independent uniform coordinates gives independent fair bits. Hence $`\lfloor W\rfloor`$ has law $`Z+Y_m`$. Partitioning the density into its integer and fractional parts yields $`h(W)=h(R)+H(\lfloor W\rfloor\mid R)\le H(Z+Y_m)`$. This last inequality is also entropy concavity applied to the mixture of the biased carry laws. Combining the estimates proves (2). The proof uses the continuous entropy power theorem. For comparison, Tao bounds the entropy gain on adding an independent copy of a high-entropy variable in a torsion-free group, and the discrete entropic central limit theorem gives the asymptotic for many copies of one lattice law. [Dembo, Cover and Thomas, Theorem 4](https://isl.stanford.edu/~cover/papers/dembo_cover_thomas_91.pdf#page=5) · [Tao, Theorem 1.13](https://arxiv.org/pdf/0906.4387#page=7) · [Gavalakis and Kontoyiannis on the discrete central limit theorem](https://arxiv.org/abs/2106.00514).

For a general free tuple, condition on the coset of its integer span containing $`Z`$. Addition preserves the coset when the summand is $`U`$. Apply the result in basis coordinates on each coset. For fixed $`c>0`$, $`v\mapsto\log(1+c e^{-2v/d})`$ is convex and decreasing. Jensen's inequality and $`H(Z\mid\text{coset})\le H(Z)`$ give (2) with the entropy of the full starting variable.

There is a separate sharp two-block calculation. In cube coordinates write $`Z=2Q+R_0`$, $`R_0\in\{0,1\}^d`$. The parity $`P`$ of $`Z+U`$ is independent of $`Z`$ and uniform. Given $`P=p`$, the remaining quotient is $`K_p=Q+R_0\odot(1-p)`$, where the product is coordinatewise. The pair $`(K_p,K_{1-p})`$ determines $`R_0`$ by taking signed coordinate differences and then determines $`Q`$. Entropy subadditivity, averaged over $`p`$, gives $`H(Z+U)\ge d\log2+H(Z)/2`$. Conditioning on cosets proves the same bound for arbitrary free tuples. Take $`Z`$ to be an independent cube to obtain $`(3d/2)\log2`$, attained by two identical bases.

Equality in the two-block bound characterizes bases that agree up to signs and permutation. Every other pair has an entropy surplus of at least $`1/128`$ nat, independently of $`d`$. If the two integer spans differ, select the order of the blocks so that the first has a generator outside the span of the second. The coset of the first sum has entropy at least $`\log 2`$, by conditioning on all digits except that one. The preceding conditional proof retains half this coset entropy as surplus.

For equal spans write the first basis as an integer matrix in the second basis. Unless the matrix is a signed permutation, some row has absolute coefficient sum at least two. In that coordinate let $`X`$ be the first sum and put $`A_0=\lfloor X/2\rfloor`$, $`A_1=\lceil X/2\rceil`$. Any two consecutive integers have total $`X`$-probability at most $`3/4`$. Indeed, two nonzero coefficients give four equiprobable words whose values span at least two, even after all other bits are fixed. A single coefficient of absolute value at least two gives the bound $`1/2`$. Thus each $`A_i`$ has maximum atom at most $`3/4`$.

Take two samples from each marginal, all four independent. With probability at least $`1/16`$ the first two differ and the last two differ. Then the maximum of the four cross-differences exceeds their minimum by at least two, so at least one lies outside $`\{0,1\}`$. Writing $`q`$ for this latter probability under the product of the marginals gives $`4q\ge1/16`$. The joint law has $`A_1-A_0\in\{0,1\}`$ always. Its relative entropy with respect to the product is therefore at least $`-\log(1-q)\ge1/64`$, by recording this event. For each parity vector $`p`$, the two corresponding coordinates of $`K_p,K_{1-p}`$ are $`A_0,A_1`$ in some order. Data processing gives $`I(K_p;K_{1-p})\ge1/64`$. The exact entropy surplus in the equal-span case is half the average of these mutual informations, by the joint reconstruction above. A signed permutation gives a translate of the same fair cube, attaining equality.

## Iterating the entropy power increment

Set $`t=\exp(2H(Z)/d)`$ and $`t'=\exp(2H(Z+U)/d)`$. Formula (2) gives $`t'\ge t(1+e^{2b_{m-1}}/t)^{1/m}`$. In particular $`t'\ge t+1`$ at $`m=1`$. Stirling's formula gives

```math
 b_j=\tfrac12\log(\pi\mathrm e j/2)+O(1/j),\qquad
                  e^{2b_{m-1}}=(\pi\mathrm e/2)m+O(1).
```

For example, on $`|K-j/2|\le j/4`$ expand $`-\log(2^{-j}\binom jK)`$ at $`j/2`$ using Stirling with remainder. The leading terms are $`\tfrac12\log(\pi j/2)+2(K-j/2)^2/j`$; the expected error is $`O(1/j)`$ by the second and fourth binomial moments. The complementary tail has exponentially small probability and the log is bounded by $`j\log2`$.

Choose $`m=\lceil\sqrt t\rceil`$. Using $`e^v\ge1+v`$ and $`\log(1+v)\ge v-v^2/2`$ at $`v=e^{2b_{m-1}}/t`$ gives an absolute $`K_0`$ with

```math
                    t'\ \ge\ t+\pi\mathrm e/2-K_0/\sqrt t .
```

After $`j`$ blocks the $`m=1`$ estimate already gives $`t\ge j+1`$. Summing the sharper increments yields $`\exp(2H(S)/d)\ge(\pi\mathrm e/2)\ell-O(\sqrt{\ell})`$. Taking the logarithm, with a larger absolute constant for bounded $`\ell`$, proves (1).

## Geometric powers and prime cycles

For an algebraic unit $`\alpha`$ of degree $`d`$, every $`d`$ consecutive powers form an integral basis of $`\mathbb Z[\alpha]`$. Let $`F_n`$ be the fair binary sum entropy at width $`n`$ and $`g=\lim F_n/n`$. The increments of $`F_n`$ decrease to $`g`$, by observing the first bit and adding one independent bit at the other end. For $`\ell d\le n`$, (1) gives

```math
 F_n\ge (n-\ell d)g
       +d\left\{\tfrac12\log(\pi\mathrm e\ell/2)-O(1/\sqrt\ell)\right\}. \tag{3}
```

At width $`2d`$ a nontorsion unit also satisfies $`F_{2d}\ge(3d/2)\log 2+1/128`$. Matching the two consecutive bases up to signs would already give $`\alpha^d=\pm\alpha^i`$ for some $`0\le i<d`$.

The fair entropy transfers exactly to any reduction $`x\in\mathbb F_p`$ of $`\alpha`$ where $`p>n^d M(\alpha)^{n-1}`$. Indeed a difference of two binary words with nonzero native value has absolute norm at most the right-hand side, so those words retain different values. All native equalities specialize. More generally (3) transfers on any window with the same native and reduced equality partition.

For the split small-support census take $`n=\lceil C\log p\rceil`$, $`u=\delta/C`$, with fixed $`C>0`$ and $`0<\delta<1/2`$. Outside a density-zero set of primes the native lifting and counting estimate applies to all multipliers of order at least $`(\log_2p)^2`$ with support size at most $`p^\delta`$. In its Shannon entropy estimate one has $`F_n/n\le u+o(1)`$, $`d/n=O(u/\log(1/u))`$ and $`\log M(\alpha)\le g(1+O(u^2))`$. The small-$`u`$ asymptotic is taken after the prime limit. Put $`\ell=\lfloor1/u\rfloor`$, so $`\ell d\le n`$ for small $`u`$, and put $`A=\tfrac12\log(\pi\mathrm e\ell/2)-K/\sqrt\ell`$ with the absolute constant from (1). By (3) the limiting maximum of $`dg/n`$ is bounded by

```math
        \max_{0\le v\le u}\frac{v(u-v)}{A-\ell v}
             =\frac{u^2}{(\sqrt A+\sqrt{A-\ell u})^2}.
```

The existing degree-and-measure census multiplies this expression by $`(C/2)(1+O(u^2))`$ to bound the exponent of the number of multipliers. Here $`(\sqrt A+\sqrt{A-\ell u})^2=4A-2\ell u+O(1/A)=2\log(\pi/(2u))+O(1/\log(1/u))`$. Consequently the Shannon method bounds that number by $`p^{\Gamma+o(1)}`$ with

```math
 \Gamma\le
 \frac{\delta^2}{4C\{\log(C/\delta)+\log(\pi/2)+O(1/\log(C/\delta))\}} .
```

The previous Shannon calculation has $`\log(\pi/\mathrm e)`$ in that denominator. The separate packing estimate in the same source gives the smaller leading exponent with $`8C`$. [Shannon optimization and the packing estimate](coupling-degree-and-shannon-entropy-in-the-count-of-small-binary-supports.md#counting-the-possible-minimal-polynomials).

A direct cyclic version of (2) is available for one nonzero step $`v\in\mathbb F_p`$, even when the integer equality partition is unknown. For every independent fair bit $`B`$ and every random $`Z\in\mathbb F_p`$, with $`1\le m\le p`$, one has

```math
 H(Z+Bv)-H(Z)
 \ge \frac1{2m}\log(1+e^{2b_{m-1}-2H(Z)})
      -\frac{h_2(m/(2p))}{m},                                          \tag{4}
```

where $`h_2(a)=-a\log a-(1-a)\log(1-a)`$ with endpoint values zero. Use coordinates along $`v`$. Cut the cycle at a uniformly chosen origin and lift $`Z`$ to $`[0,p-1]`$ in these coordinates. Adding an independent $`\mathrm{Bin}(m,1/2)`$ crosses the cut with probability $`m/(2p)`$ averaged over origins, since a fixed increment $`j`$ crosses exactly $`j`$ cuts. Choose an origin with probability at most that average. Given its reduced sum, the integer sum is recovered by one carry bit, so its entropy loss is at most $`h_2(m/(2p))`$. Apply the integer smoothing bound before this reduction and use decreasing entropy increments on adding the $`m`$ fair bits in the cycle. This proves (4).

For example, for any $`n`$ nonzero steps of any sizes in $`\mathbb F_p`$, as $`n\to\infty`$ with $`n\log p=o(p)`$, (4) gives at least $`\tfrac12\log(\pi\mathrm e n/2)-o(1)`$ entropy. To see this, write $`t_j=e^{2H(S_j)}`$ for the partial sums. They increase. If one exceeds $`5n`$ the claimed bound follows. Otherwise $`t_j\le5n`$, and for $`m=\lceil\sqrt{t_j}\rceil`$ the wrap cost in (4) is $`O(\log p/p)`$. On exponentiating as in (2), the loss in one increment of $`t_j`$ is $`O(n\log p/p)`$; the integer comparison factor is bounded by an absolute constant for this choice of $`m`$. With $`m=1`$ the same argument first gives $`t_j\ge1+j/2`$ for large $`p`$. Summation gives $`t_n\ge(\pi\mathrm e/2)n-O(\sqrt n+n^2\log p/p)`$. Equal steps attain the leading constant, since eventually $`n<p`$ and the binomial support embeds in the cycle. The one-dimensional bound controls the Gaussian scale. Exponential binary growth at logarithmic width requires additional information about the steps.

Madiman, Wang and Woo give the sharper rank-one comparison with the exact entropy of a binomial reduced modulo the prime. Their rearrangement theorem applies directly because multiplying a fair bit by any nonzero coefficient preserves its two probability masses. Formula (4) supplies a one-step estimate from an arbitrary starting law. [Madiman, Wang and Woo, Theorem 4.2](https://arxiv.org/pdf/1710.00812#page=10).
