# Mixed sums of a binary power cube at large Mahler measure

Let $`\gamma`$ be an algebraic unit, $`s=\ln M(\gamma)\ge 2`$, and $`P_m=\{\sum_{i=0}^{m-1}e_i\gamma^i:e_i\in\{0,1\}\}`$. For every $`m\ge 1`$ and every nonzero complex scalar $`\alpha`$,

```math
 |P_m+\alpha P_m|^{1/m}\ \ge\ 3(1-\eta)e^{-3\eta},
 \qquad \eta=(s e^{-2s})^{1/3}.                                      \tag{1}
```

Thus the lower bound tends to three uniformly in the degree, signature, scalar and width. The limiting constant is optimal for unrestricted scalars. For $`\alpha=1`$, each coefficient of the sum belongs to $`\{0,1,2\}`$, giving the upper bound $`3^m`$. For example, the larger root of $`T^2-NT+1`$ with $`N\ge4`$ exceeds three, so all ternary words have distinct values by comparing the leading differing digit with the sum of the lower powers. This gives equality in that upper bound while $`M(\gamma)\to\infty`$.

## Adding the image of a binary cube

Take a homomorphism $`\pi:\mathbb Z^m\to G`$ to an abelian group and let $`P=\pi(\{0,1\}^m)`$. For an integer $`q\ge2`$, set $`I=\{0,\ldots,q-1\}`$, and let $`D`$ be the largest number of points of $`I^m`$ mapping to one value. Every finite nonempty $`B\subset G`$ satisfies

```math
 |B+P|^{1/m}\ \ge\ \frac{q}{q+1}
           \left(|B|^{1/m}+D^{-1/m}\right).                         \tag{2}
```

For each $`g\in G`$, take $`E_g=\{u\in I^m:g+\pi(u)\in B\}`$. The sets have total cardinality $`q^m|B|`$, and each has cardinality at most $`D|B|`$. For nonempty finite $`E\subset\mathbb Z^m`$, thicken by $`[0,1]^m`$ and apply the Euclidean Brunn–Minkowski inequality with a second unit cube. The resulting set is $`E+\{0,1\}^m+[0,1]^m`$, a union of lattice cells whose interiors are disjoint when indexed by distinct points of $`E+\{0,1\}^m`$. Consequently

```math
 |E+\{0,1\}^m|\ \ge\ (|E|^{1/m}+1)^m .
```

For nonempty $`E_g`$ the right side is at least $`|E_g|(1+(D|B|)^{-1/m})^m`$. On the other hand, every $`u'\in E_g+\{0,1\}^m`$ belongs to $`\{0,\ldots,q\}^m`$ and satisfies $`g+\pi(u')\in B+P`$. Summing over $`g`$ gives an upper bound $`(q+1)^m|B+P|`$, since the pair $`(u',g+\pi(u'))`$ determines $`g`$. Taking $`m`$th roots proves (2). The same translated-box count with a two-sided cube is used for common prefixes. [Two-sided cube estimate](how-much-all-prefix-overlap-survives-wider-digits-and-dilation.md#every-integer-digit-cap-at-once)

## Fibers on a large digit alphabet

Now let $`\pi(u)=\sum_{i<m}u_i\gamma^i`$ and put $`a=e^{-s}`$. For any $`q\ge2`$ and any real $`h>0`$ the largest fiber of this map on $`I^m`$ satisfies

```math
 D^{1/m}\ \le\ K,\qquad
 K=\exp\left(\frac{(q-1)^2h^2}{8(1-a^2)}\right)
 \left(1+(q-1)\exp\left[-\frac{h^2}{8a^2(1-a^2)}\right]\right).    \tag{3}
```

Let $`C_0`$ be the real companion matrix of the monic factor formed by all strictly contracting conjugates of $`\gamma`$. The unit hypothesis gives $`|\det C_0|=a`$, since the product of all conjugate moduli is one. This factor has positive degree because $`s>0`$. For any cyclic vector $`b`$, the convergent matrix sum $`H=\sum_{i\ge0}C_0^i b b^{\mathsf T}(C_0^i)^{\mathsf T}`$ is positive definite. Put $`C=H^{-1/2}C_0 H^{1/2}`$ and $`v=H^{-1/2}b/\|H^{-1/2}b\|`$. Subtracting the first summand of $`H`$ and taking determinants gives

```math
 CC^{\mathsf T}=1-(1-a^2)vv^{\mathsf T}.
```

Here $`1`$ denotes the identity matrix. The minimal polynomial of $`\gamma`$ annihilates $`C`$. Thus two integer words with equal values at $`\gamma`$ give equal vector sums when $`\gamma^i`$ is replaced by $`C^iv`$. [Stable companion construction](../../solved-conjectures/research/lehmer-mahler-measure/binary-entropy-at-small-mahler-measure.md#stable-companion-and-entropy)

Let $`Z`$ be standard Gaussian in this real space with density $`\phi`$, and let $`J`$ be uniform on the $`q`$ centered digits $`j=-(q-1)/2,\ldots,(q-1)/2`$, independent of $`Z`$. If $`f`$ is the density of $`CZ+hJv`$ and $`t=\langle y,v\rangle`$, the rank-one covariance identity and completion of the square give

```math
 \frac{a f(y)}{\phi(y)}
 =\frac{1}{q}\sum_j
 \exp\left(\frac{(jh)^2}{2(1-a^2)}
       -\frac{1-a^2}{2a^2}\left(t-\frac{jh}{1-a^2}\right)^2\right).
```

Every peak height is at most the exponential prefactor in (3). Except for a nearest center to $`t`$, each center lies at distance at least $`h/(2(1-a^2))`$ from $`t`$. Hence $`f\le (K/(qa))\phi`$. The operation sending the law of $`Y`$ to that of $`CY+hJv`$ with a fresh digit preserves domination of densities. After $`m`$ steps from $`Z`$, the output density is bounded by $`(K/(qa))^m\phi`$.

Conditional on one digit word, the final density is a translate of the density of $`C^mZ`$, whose value at its center is $`a^{-m}\phi(0)`$. All words in one $`\pi`$-fiber have the same center by the annihilating-polynomial observation, with positions numbered from the last digit back to the first. Centering the digit alphabet subtracts the same vector from every word. At the center of a fiber of size $`D`$ its contributions therefore total $`Dq^{-m}a^{-m}\phi(0)`$. The iterated density bound and $`\phi(y)\le\phi(0)`$ give (3).

## Choice of the alphabet and spacing

Set $`h=4a\sqrt{s}`$ and $`q=\lfloor\eta^{-1}\rfloor`$. For $`s\ge2`$ we have $`\eta\le(2e^{-4})^{1/3}<1/3`$ and $`q\ge3`$. The logarithm of the first factor in (3) is at most $`2\eta/(1-a^2)`$. The logarithm of the second factor is at most $`q e^{-2s}\le\eta^2/s`$. Their sum is at most $`3\eta`$. Restriction to the binary subcube of $`I^m`$ cannot increase any fiber, so $`|P_m|\ge2^m/D`$. Apply (2) with $`B=\alpha P_m`$, whose cardinality is $`|P_m|`$. This gives

```math
 |P_m+\alpha P_m|^{1/m}\ \ge\
 \frac{3q}{q+1}D^{-1/m}\ \ge\ 3(1-\eta)e^{-3\eta},
```

as claimed.
