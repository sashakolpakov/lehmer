# When one word at several prime multipliers measures the independent factors

Fix distinct monic irreducible unit polynomials $`P_1,\ldots,P_k\in\mathbb Z[X]`$. Write $`d_i=\deg P_i`$, $`H_i=\ln M(P_i)`$, and $`D=\sum_i d_i`$. At a prime $`p`$ choose $`s_i\ge1`$ distinct roots of each $`P_i`$ in $`\mathbb F_p`$. Omit the finitely many primes dividing a pairwise resultant. Put $`n=\lfloor\log_2p\rfloor`$. Evaluate one polynomial of degree less than $`n`$ at every chosen root. Its coefficients are independent and uniform on the same alphabet $`\{0,\ldots,Q-1\}`$.

Suppose $`Q\to\infty`$ and $`\ln Q/\ln p\to\theta\ge0`$. For any Rényi order between zero and infinity, including the Shannon entropy and the negative log largest atom, the joint entropy $`\mathcal H`$ satisfies

```math
 \lim_{p\to\infty}\frac{\mathcal H}{\ln p}
   =\sum_{i=1}^k\min\left(s_i,d_i\theta+\frac{H_i}{\ln2}\right).          \tag{1}
```

The primes tend to infinity through any sequence where the indicated roots exist. Formula (1) holds simultaneously for every subfamily of the available scalar roots by omitting factors with no selected roots. It includes alphabets tending to infinity arbitrarily slowly, in which case $`\theta`$ may be zero. Different rational irreducible factors make additive contributions to the limit. Increasing the number of sampled conjugates of one factor stops changing its contribution once the minimum in (1) is attained.

For ordinary binary digits there are high-order examples at unbounded multiplicative rank for which every selected reading gives *exactly the same partition of the cube*. These appear below.

## Bounding the largest native atom

Put $`F=\prod_iP_i`$ and $`H=\sum_iH_i`$. Let $`A:\mathbb Z^n\to\mathbb Z^D`$ be the coefficient map to $`\mathbb Z[X]/F`$ in its integral power basis. For $`n\ge2D`$, some full minor satisfies

```math
                           |\det A_I|\gg_F e^{nH}.                      \tag{2}
```

Indeed the real embedding space is the product of one real coordinate per real root and one plane per conjugate pair. The zonotope of the first $`D`$ columns contains a fixed translate of a ball of positive radius, since they form a basis. The last $`D`$ columns give its image under multiplication by $`X^{n-D}`$. The sum contains a translated product of boxes with fixed radii in the nonexpanding coordinates and radii comparable to $`|\alpha|^{n-D}`$ in each expanding coordinate. To see this, take a fixed small coordinate box in a ball for the first block, and take boxes in the rotated planes of the ball for the last block. Their sum has volume $`\gg_F e^{nH}`$. Using the volume formula for a zonotope on these $`2D`$ columns bounds that volume by $`\binom{2D}{D}`$ times the largest minor, in the integral power basis as well by the fixed change of volume. [Zonotope volumes and power-basis minors](../../solved-conjectures/research/lehmer-mahler-measure/how-binary-occupancy-in-one-interval-controls-mahler-measure.md#finite-bounds-from-traces-of-roots)

The consecutive shifts of $`F`$ are an integral basis of $`\Lambda=\ker A\cap\mathbb Z^n`$ by monic division. A centered fundamental cell on those shifts moves any individual coefficient by at most $`\|F\|_1/2`$. Moreover $`\det\Lambda=\sqrt{\det(AA^*)}`$, since extending this basis by the first $`D`$ coordinate vectors gives a unimodular basis of $`\mathbb Z^n`$, and $`A`$ maps those vectors to the standard basis. In a real fiber $`Ax=w`$, the section of a cube of side $`L`$ has volume at most $`L^{n-D}\sqrt{\det(AA^*)}/|\det A_I|`$: use the coordinates outside $`I`$ as parameters, solving with $`A_I^{-1}`$ in the remaining coordinates. The graph Jacobian is $`\sqrt{\det(AA^*)}/|\det A_I|`$ by the determinant identity for $`I+BB^*`$ and $`I+B^*B`$ with $`B=A_I^{-1}A_{I^c}`$. This section bound holds at every $`w`$.

Around each integer vector in the native $`Q`$-digit fiber place one of the kernel cells. Their interiors are disjoint and all lie in this real section at side $`L=Q+\|F\|_1`$. Dividing the section bound by the cell volume and then by $`Q^n`$ gives

```math
 \max_w\Pr\{A\mathbf X=w\}
    \ll_F Q^{-D}e^{-nH}\exp(O_F(n/Q)).                                 \tag{3}
```

This argument retains the Jacobian of the native integer lattice. It applies even when its power-basis minors are large.

## Counting the native values in a joint modular fiber

The native order injects into $`\prod_i\mathbb Z[X]/P_i`$. In factor $`i`$, for a root $`\alpha`$ the corresponding embedding coordinate of a native word has magnitude bounded by $`Q\sum_{j\lt n}|\alpha|^j`$. The product of these coordinate radii over all embeddings, counting each complex radius twice, is at most

```math
             V_i=C_iQ^{d_i}e^{nH_i}n^{u_i},
```

where $`u_i`$ is the number of roots of $`P_i`$ of modulus one. Two distinct native values in this factor which coincide at the $`s_i`$ chosen roots differ by a nonzero algebraic integer with absolute norm divisible by $`p^{s_i}`$. Indeed evaluation on the $`s_i`$ distinct linear factors maps the order onto $`\mathbb F_p^{s_i}`$ by the Chinese remainder theorem. Multiplication by the difference has image in the kernel of this map, so its image has index divisible by $`p^{s_i}`$.

Rescale each real line and complex plane by its coordinate radius. Distinct points in the same modular fiber now have sup distance at least $`(p^{s_i}/V_i)^{1/d_i}`$. Packing the resulting separated points in the normalized box bounds their number by $`O_i(1+V_i/p^{s_i})`$. Without any modular agreement the same packing uses the ordinary nonzero norm bound one, giving $`O_i(1+V_i)`$ total points. Thus the modular support of this factor has size $`O_i(\min(p^{s_i},1+V_i))`$. [Norm packing for one reduction](when-inverse-affine-steps-achieve-the-mahler-growth-rate.md#ball-sizes-at-every-reducing-prime) · [Norm divisibility at several roots](../../solved-conjectures/research/lehmer-mahler-measure/how-many-digits-distinguish-different-polynomial-labels.md#how-many-roots-of-one-label-can-still-agree)

The product of the individual fiber bounds controls the number of native values at any joint modular reading. Multiplying by (3), and using the product of the support bounds for the other direction, gives simultaneously for all the stated entropies

```math
 \left|\mathcal H-\sum_i\min(s_i\ln p,d_i\ln Q+nH_i)\right|
                  \ll_F \ln(2n)+n/Q .                                  \tag{4}
```

Indeed all Rényi entropies are between negative log largest atom and log support. The constants include the fixed sum of the neutral dimensions. Dividing (4) by $`\ln p`$ proves (1).

## Multiplicative independence with identical binary observations

Choose a fixed Salem number $`1<\tau<2`$ of degree $`2s`$ and take one root from each of its $`s`$ reciprocal pairs. The resulting units are multiplicatively independent even modulo roots of unity. Given a putative relation, send one participating unit by a Galois automorphism to $`\tau`$. Its inverse is absent, so all the other units in that relation map to points of modulus one. Taking absolute values forces the chosen exponent to vanish. [Independence of Salem directions](../../solved-conjectures/research/lehmer-mahler-measure/integer-moments-with-finitely-many-rotating-expanding-conjugates.md)

Place the units in a common splitting field. At every sufficiently large rational prime splitting completely in it, all $`s`$ scalar readings of the same binary word have identical equality partitions. In fact a nonzero native binary difference has nonzero norm of absolute value at most $`n^{2s}\tau^{n-1}<p`$. It therefore survives at every reduction. Native equality at one conjugate is exactly equality at all, by the common minimal polynomial. The same argument simultaneously handles every choice of masked bits, every input distribution, and every digit alphabet with $`(nQ)^{2s}\tau^{n-1}<p`$. In particular exact redundancy persists for $`Q=p^{\theta+o(1)}`$ whenever $`2s\theta+\ln\tau/\ln2<1`$. For an alphabet above that threshold, (1) gives the separate exponents for one, two, or more scalar readings.

On a density-one subset relative to these split primes all the chosen reductions have order above $`p^{1/3}`$. In each dyad $`[X,2X]`$ the log product of the nonzero absolute norms of all $`\alpha_i^j-1`$, $`1\le j\le(2X)^{1/3}`$, is $`O_\tau(X^{2/3})`$. Moreover for any fixed $`0<\eta<1/(s+1)`$, the reductions have no multiplicative relation with a nonzero integer exponent vector of sup norm at most $`p^\eta`$ outside $`O_\tau(X^{\eta(s+1)+o(1)})`$ primes per dyad. Multiply the norms of $`\prod_i\alpha_i^{a_i}-1`$ over the $`O_\tau(X^{\eta s})`$ possible vectors. Independence makes them nonzero, and each log norm is $`O_\tau(X^\eta)`$. Chebotarev gives positive density to the split primes before these deletions.

For every $`u>\ln\vartheta`$, where $`\vartheta`$ is the real root of $`X^3-X-1`$, one obtains such examples at arbitrarily large fixed ranks, each with binary support at most $`e^{un}`$ for all sufficiently large split primes. Use Salem numbers of unbounded degree tending to $`\vartheta`$ and fix one with $`\ln\tau<u`$ at the desired rank size. The native support is $`O_\tau(\tau^n n^{2s-2})`$ by the embedding box. At every $`u>\ln(1.176280818\ldots)`$ Lehmer's degree-ten number already gives the rank-five example. If Salem numbers approach one, the same obstruction occurs at arbitrarily small positive rates. This rules out a lower bound on information gained from a second binary reading based solely on multiplicative independence or on absence of short modular multiplicative relations. [Salem family tending to the plastic number](../../solved-conjectures/research/lehmer-mahler-measure/the-first-exponential-period-for-the-plastic-salem-family.md) · [Lehmer's degree-ten example](../../solved-conjectures/research/lehmer-mahler-measure/the-exact-digit-cutoff-from-lehmers-degree-ten-polynomial.md)
