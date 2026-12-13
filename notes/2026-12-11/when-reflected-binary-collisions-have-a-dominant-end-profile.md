# When reflected binary collisions have a dominant end profile

Fix two signed integer polynomials $`A,B`$ with nonzero constant and leading coefficients of modulus one. Suppose

```math
                  |A(e^{it})|\ge |B(e^{it})|\qquad(t\in\mathbb R).      \tag{1}
```

Let $`U_a(T)=A(T)+T^a B(T)`$ with $`a>\deg A`$, and form the reflected word $`W=U_a+\epsilon T^b U_a^*`$, where $`P^*(T)=T^{\deg P}P(1/T)`$, $`\epsilon=\pm1`$ and $`b>\deg U_a`$. These four groups can be separated by two independent gaps. Uniformly over $`a,b`$ and over all positive integers $`v`$, every nontorsion unit $`\alpha`$ satisfying $`W(\alpha^v)=0`$ has $`\ln M(\alpha)\ge c(A,B)>0`$. Consequently a single ordinary binary collision of this shape, on any common stride within logarithmic width, forces exponential ordinary binary growth at any sufficiently large prime and multiplier of order at least $`\kappa n`$. The result treats a class of the reciprocal words that survive the four-window reversal theorem. [Four-window necessity](the-exact-reversal-forced-by-four-short-blocks-in-a-slow-binary-collision.md).

For example take $`A=1+T-T^2`$ and $`B=1`$. Here $`|A(e^{it})|^2=3-2\cos(2t)\ge1`$. The resulting eight-term words are

```math
          1+T-T^2+T^a+\epsilon T^b
                 +\epsilon T^{a+b-2}(T^2+T-1).
```

For all sufficiently large $`a`$ (and every $`b>a`$), each of these polynomials has exactly one nontorsion irreducible factor, of multiplicity one. Its Mahler measure tends to the golden ratio uniformly in $`b`$. In particular both independent separations may diverge.

## Why no interior roots escape to the circle

Let $`t`$ be the number of strictly interior zeros of $`A`$, counted with multiplicity. For any $`0<\lambda<1`$, use Rouché on $`A+\lambda T^aB`$ to bound the number of its interior zeros by $`t`$. If $`A`$ has a root on the unit circle, (1) forces $`B`$ to vanish there to at least the same order, by local comparison along the circle. Remove these common circle factors before applying strict Rouché; they have no interior zeros. Passing to $`\lambda\uparrow1`$, each strictly interior root at the limit persists with multiplicity in small interior disks. Thus $`U_a`$ has at most $`t`$ strictly interior zeros. On the unit circle $`|U_a|=|U_a^*|`$. Removing their common circle factors and applying the same strict perturbation to $`U_a+\lambda\epsilon T^bU_a^*`$ shows that $`W`$ has at most $`t`$ strictly interior zeros.

Fix $`r<1`$ larger than the moduli of all strictly interior zeros of $`A`$, with no zero on $`|z|=r`$. For $`a\to\infty`$, uniformly over $`b>\deg U_a`$, the polynomials $`W`$ converge to $`A`$ on $`|z|\le r`$: both the shifted term $`T^aB`$ and the reflected group $`T^bU_a^*`$ have modulus at most a fixed coefficient length times $`r^{\min(a,b)}`$. Thus for large $`a`$, $`W`$ has exactly $`t`$ roots inside $`|z|<r`$ by Rouché. All its strictly interior roots lie there. Every nontorsion factor has such a root since its roots are units, their modulus product is one, and Kronecker excludes the case where all its roots lie on the circle. This also handles $`t=0`$, when there are no nontorsion factors for large $`a`$. In the example $`t=1`$ and the interior zero converges to $`-1/\phi`$, where $`\phi=(1+\sqrt5)/2`$. All irreducible factors are monic units up to sign, so the unique nontorsion factor contains this unique simple interior zero and its measure is its reciprocal modulus.

## A sparse relation for a unit with a conjugate inside a fixed disk

Suppose $`\beta`$ is a nontorsion algebraic unit of degree $`d`$ with $`M(\beta)\le B_0`$, possessing a conjugate $`z`$ with $`|z|\le e^{-\delta}<1`$. If there is an integer relation $`\sum_{j=0}^{s-1}c_j\beta^{m_j}=0`$ with $`0=m_0<m_1<\cdots<m_{s-1}`$ and $`0<|c_j|\le K`$, then there is a nonzero relation with at most $`s`$ terms and width $`O_{s,K,B_0,\delta}(d)`$. Indeed, take the first vanishing prefix and write $`P_i(T)=\sum_{j=0}^i c_jT^{m_j}`$ for every preceding nonvanishing prefix. The full relation at $`z`$ gives $`|P_i(z)|\le Ks e^{-\delta m_{i+1}}`$. The absolute norm of $`P_i(\beta)`$ is at least one. Estimating the other conjugate factors gives

```math
                        \delta m_{i+1}\le d\ln(Ks)+m_i\ln B_0 .
```

Iteration from $`m_0=0`$ bounds the width of the first vanishing prefix by the asserted multiple of $`d`$. The sparse division-line theorem now gives a uniform positive lower bound for $`\ln M(\alpha)`$ for all algebraic $`\alpha`$ with $`\alpha^v=\beta`$. [Sparse division-line theorem](../../solved-conjectures/research/lehmer-mahler-measure/a-sparse-division-line-gap-without-field-torsion-bounds.md).

Apply this result to $`\beta=\alpha^v`$ and the preceding fixed disk. The term count and coefficient length of $`W`$ and hence $`M(\beta)`$ are bounded independently of $`a,b`$. The finitely many small $`a`$ leave fixed seeds $`U_a`$, with the remaining sections $`U_a(T)+\epsilon T^b U_a^*(T)`$ treated for all $`b,v`$ by the fixed-curve theorem. Finally, on lifting an actual binary relation at a sufficiently slow prime-field multiplier, the norm bound is $`d_0\ln\|W\|_1+(n-1)\ln M(\alpha)<\ln p`$ at the common marked unit supplied by the every-prime inverse. This contradicts the positive lower bound just proved. [Uniform factor gap for fixed curve sections](../../solved-conjectures/research/lehmer-mahler-measure/a-factorwise-mahler-gap-for-every-fixed-curve-section.md) · [Every-prime inverse](how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier).

The same argument applies with finitely many profiles in the seed $`U=A_0+\sum_{i=1}^mT^{a_i}A_i`$ whenever $`|A_0(e^{it})|\ge\sum_{i=1}^m|A_i(e^{it})|`$ and the first positive start and the reflected start are sufficiently large. The fixed disk and the lower bound then depend only on the profiles. The norm recurrence requires only a bounded number of terms and a single conjugate in that disk.
