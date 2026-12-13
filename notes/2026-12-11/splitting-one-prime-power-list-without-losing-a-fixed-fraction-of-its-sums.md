# Splitting one prime power list while retaining the full subset-sum growth rate

At a prime $`p`$, put $`n=\lfloor\log_2p\rfloor`$. For a multiplier $`y`$, let $`K_I`$ count the distinct subset sums on sites $`I\subseteq[0,n)`$, including zero. Write $`K=K_{[0,n)}`$ and $`h=(\ln K)/n`$. The following question about ordinary counts alone is equivalent to Lehmer's conjecture.

> Is there a fixed $`0<a<(\ln2)/4`$ such that for every $`\varepsilon>0`$ the following holds on a relative-density-one set of primes? For all sufficiently large primes in that set, whenever $`y`$ has multiplicative order greater than $`p^{1/3}`$ and $`a\le h<2a`$, can the sites be divided into two sets, each giving at least $`K\exp(-\varepsilon n)`$ distinct sums?

The two sets may use arbitrary positions and may depend on the multiplier. Requiring each side to retain a fixed positive fraction of the full support gives another equivalent formulation. The bounds below show that if Lehmer fails, in every such rate interval a positive-density set of primes admits multipliers at which every split loses a fixed positive amount in normalized log support on at least one side.

## A radical amplifies the loss for every division

For a nontorsion algebraic unit $`\beta`$, write $`S_m(\beta)`$ for the binary support on its first $`m`$ powers, $`k_m=|S_m(\beta)|`$, and $`b(\beta)=\lim_m m^{-1}\ln k_m`$. The limit exists by subadditivity. Take any prime $`s`$ sufficiently large in terms of $`\beta`$ and a root $`\alpha^s=\beta`$. Then $`\mathbb Q(\alpha)`$ has degree $`s`$ over $`\mathbb Q(\beta)`$. Indeed, if the relative degree were $`e<s`$, then the norm $`z=N_{\mathbb Q(\alpha)/\mathbb Q(\beta)}(\alpha)`$ would satisfy $`z^s=\beta^e`$. Since $`(s,e)=1`$, Bézout would make $`\beta`$ an $`s`$-th power in that field. Only finitely many prime $`s`$ allow this. The putative roots are algebraic units of bounded degree and bounded height, hence form a finite set by Northcott. A fixed one cannot give the same nontorsion $`\beta`$ at two different exponents.

For any width and any mask, split its sites by their residues $`j\bmod s`$. A sum decomposes into its lane sums at $`\beta`$ times $`1,\alpha,\ldots,\alpha^{s-1}`$. These field coordinates are independent. Thus the masked support cardinality is the **product** of the individual masked cardinalities. In particular, with $`m_j`$ the lengths of the complete lanes, the full count at $`\alpha`$ is $`\prod_j k_{m_j}`$ and $`b(\alpha)=b(\beta)`$.

Divide the sites arbitrarily into red and blue. In lane $`j`$ let their endpoint sets have sizes $`u_j,v_j`$. Their sumset is the entire lane support. In a torsion-free ordered abelian group two finite nonempty sets of sizes $`u,v`$ have at least $`u+v-1`$ sums, by following an increasing path in their product. A lexicographic order in a rational field basis suffices here. Hence

```math
 \frac{\min(K_{\rm red},K_{\rm blue})}{K}
 \le\frac{\sqrt{K_{\rm red}K_{\rm blue}}}{K}
 =\prod_{j=0}^{s-1}\frac{\sqrt{u_j v_j}}{k_{m_j}}
 \le 2^{-s}\prod_{j=0}^{s-1}(1+1/k_{m_j}).
```

For fixed $`s`$, the last product tends to one as the width grows, uniformly over every split. The numbers $`k_m`$ diverge since all singleton powers are distinct. In fact the optimum of $`K_{\rm red}K_{\rm blue}`$ is exactly the product of its separate lane optima. The split in one lane places no restriction on the split in another.

## Repeating one finite lane inside cyclic groups of prime order

Fix a nontorsion algebraic unit $`\beta`$ and a finite lane length $`m`$ such that $`h_m=(\ln k_m)/m<(\ln2)/2`$. Define

```math
 P_m=\max_{E\subseteq[0,m)}
      |S_E(\beta)|\,|S_{[0,m)\setminus E}(\beta)|,\qquad
 \eta_m=\frac1m\ln\frac{k_m}{\sqrt{P_m}}
 \ \ge\ \frac1m\ln\frac{2k_m}{k_m+1}>0 .
```

On a positive-relative-density set of primes there are multipliers of order above $`p^{1/3}`$ for which, at the original width, both limits are given by

```math
 \frac{\ln K}{n}\ \longrightarrow\ h_m,\qquad
 \frac1n\ln\frac{K}{\max_{I\sqcup J=[0,n)}\min(K_I,K_J)}
       \ \longrightarrow\ \eta_m .
```

Here the prime set can be taken to have the density of the completely split primes in the normal closure of $`\mathbb Q(\beta)`$. Only the fixed source is used for that density.

For each dyadic width $`n`$ take the two largest distinct primes $`s_1,s_2<n/m`$. Both satisfy $`s_i\sim n/m`$ by the prime number theorem. For each choice of $`s`$, the full-degree radical above has $`s`$ lanes. Eventually the lane lengths are $`m`$ and $`m+1`$, and all but $`o(s)`$ lanes have length $`m`$. The native support therefore has size $`\exp((h_m+o(1))n)`$. Write $`P_{m+1}`$ for the analogous finite maximum. The product of the appropriate $`P_m,P_{m+1}`$ is exactly the maximal product of the two masked supports. Its square root bounds the smaller support. In each group of equal-length lanes, alternate an optimizing mask and its complement. At most one lane of each length is unpaired, so the two total support sizes differ by a ratio bounded by $`k_m k_{m+1}`$. Thus the best smaller side has normalized log tending to $`(\ln P_m)/(2m)`$.

It remains to preserve both finite optimizations at prime width while the radical degree grows. If $`f`$ is the monic minimal polynomial of $`\beta`$ of degree $`d`$, the radical has minimal polynomial $`f(X^s)`$ and Mahler measure $`M(\beta)`$. For each of the two radicals there are at most $`\exp((2h_m+o(1))n)`$ distinct nonzero differences of binary endpoints. Each has nonzero integer norm of magnitude at most $`n^{ds}M(\beta)^{n-1}`$. Its norm has $`O_{\beta,m}(\ln n)`$ rational prime divisors in $`[2^n,2^{n+1})`$. Since $`2h_m<\ln2`$, all exceptional primes from both radicals have relative density zero, even after summing the dyads. This preserves every masked support simultaneously. [Related moving-radical norm estimate](../2026-12-09/escape-speed-and-binary-growth-at-growing-roots-of-one-unit.md)

On the completely split primes of the **fixed** base field's normal closure choose a reduction $`z`$ of $`\beta`$. We may require order greater than $`p^{1/3}`$, after discarding a relative-density-zero set. The excluded primes in $`[X,2X]`$ divide a product of norms of $`\beta^j-1`$ for $`j\le(2X)^{1/3}`$ whose logarithm is $`O_\beta(X^{2/3})`$. Also discard primes congruent to one modulo both $`s_i`$. Even counting all integers, their number in the dyad is at most $`1+2^n/(s_1s_2)=O_m(1+2^n/n^2)`$, negligible compared with the dyadic prime count. Thus at least one $`s`$ is coprime to $`p-1`$. Take the unique $`y\in\mathbb F_p^\times`$ satisfying $`y^s=z`$. It has the order of $`z`$, and $`f(y^s)=0`$ defines reduction of the corresponding radical order. The dyadic estimates are negligible even relative to the prime count up to the beginning of each dyad, so removing the exceptions preserves relative natural density. This proves both limits.

## The rate interval and the Mahler gap

If Lehmer fails, start with a nontorsion algebraic unit of log Mahler measure below $`a`$. Its binary rate is at most that measure by lattice counting. Successively square the unit until its rate first reaches $`a`$. Such a step exists because an expanding conjugate eventually has modulus at least two, giving all binary sums distinct. The inequality $`b(x^2)\le2b(x)`$ follows by taking even sites. Hence the resulting $`\beta`$ has $`a\le b(\beta)<2a`$. Choose a fixed $`m`$ large enough that $`a\le h_m<2a<(\ln2)/2`$. Every native lane of length $`m`$ or $`m+1`$ has rate at least $`b(\beta)\ge a`$, by subadditivity. The prime examples therefore satisfy the closed lower endpoint even when $`h_m=a`$. They violate the split requirement at any fixed $`0<\varepsilon<\eta_m`$, on a positive-relative-density set.

Conversely, under Lehmer the known finite-field theorem gives a relative-density-one set of primes and an absolute positive lower bound on normalized support growth for all multipliers of order greater than $`p^{1/3}`$. Indeed this order exceeds the cutoff in Theorem 4(c) eventually, support sizes are monotone in the number of sites, and the extra site at degree $`\lfloor\log_2p\rfloor`$ increases the count by at most a factor two. Choosing $`2a`$ below the lower bound makes the test interval empty there. This proves the equivalence, with the density-one set permitted to depend on $`\varepsilon`$. [Finite-field theorem, pp. 2–3](https://arxiv.org/pdf/1810.13363#page=3)

A witness at a *specified* $`a`$ has a numerical consequence independent of the assumed loss. Every nontorsion algebraic unit $`\eta`$ must have $`b(\eta)\ge2a`$. Otherwise either that unit already has rate in the band, or the first dyadic power reaching $`a`$ does. The radical and prime argument then contradicts the witness. Since $`b(\eta)\le\ln M(\eta)`$, the same witness gives the explicit Mahler gap $`M(\eta)\ge e^{2a}`$. In particular the known Lehmer Salem number $`\lambda_L`$, with $`b(\lambda_L)=\ln\lambda_L`$, excludes all choices $`(\ln\lambda_L)/2<a<(\ln2)/4`$. The lower endpoint is approximately $`0.081178806`$. In this interval the radicals supply unconditional examples on positive-density prime sets. [Real-radix count](a-fixed-coloring-recovering-the-full-subset-sum-rate-at-a-small-salem-number.md#preserving-the-partition-count-on-the-remaining-sites)

For a finite check, $`p=521`$, $`y=237`$ has order $`26>p^{1/3}`$ and $`n=9`$. Its square is $`422`$ and satisfies $`(y^2)^2=y^2+1`$. The even and odd lanes give respectively 20 and 12 sums, and the full support has exactly $`240=20\cdot12`$ values. Enumerating all 512 splits gives maximum product $`K_{\rm red}K_{\rm blue}=512`$, equal to the product of the two lane optima. The best smaller side has 16 distinct values.

## A split giving a long arithmetic progression

Let $`A,B`$ be the endpoint sets from a split at a prime, let $`K=|A+B|`$, and write $`D=K/\min(|A|,|B|)`$. Translate each set independently so that a fixed interval of $`\lfloor p/3\rfloor`$ residues retains at least a quarter of its points, for large $`p`$. Its two retained integer lifts $`A',B'`$ have $`|A'+B'|\le K`$, since reduction is injective on their sum interval. Their cardinalities are each at least $`K/(4D)`$, so $`|A'+B'|\ge K/(4D)`$ and each ratio $`|A'+B'|/|A'|, |A'+B'|/|B'|`$ is at most $`4D`$. The integer sumset theorem of Croot, Łaba and Sisask gives a progression of length $`L`$ with

```math
 \ln L\ \ge
 c\sqrt{\frac{\ln(K/(4D))}{D\,(\ln(8D))^3}}
       -\ln(8D\ln(2K)),
```

when $`K>4D`$, for an absolute $`c>0`$. Reduction and undoing the translations give a progression of the same length in the original full sumset. At $`\ln K\ge an`$ for fixed $`a>0`$, the lower bound tends to infinity when $`D=o(n/(\ln n)^5)`$. For bounded $`D`$ it gives $`L\ge \exp(c_{a,D}\sqrt n)`$ for large $`n`$. This quantifies how much of the support a split can lose while still giving the required progression. [Croot, Łaba and Sisask, Theorem 1.4](https://arxiv.org/pdf/1103.6000#page=2)
