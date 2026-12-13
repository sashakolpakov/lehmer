# Rational directions of pairs of reciprocal powers

Let $`\alpha`$ be a nontorsion reciprocal algebraic unit of degree $`d`$ and write $`H=\ln M(\alpha)`$. For $`0\le i<j<T`$ take both nonzero elements $`\alpha^i+\alpha^j`$ and $`\alpha^i-\alpha^j`$. If

```math
                       (T-1)H/d < (\ln2)/2,                               \tag{1}
```

all $`2\binom T2`$ elements determine distinct one-dimensional rational subspaces of $`\mathbb Q(\alpha)`$. In particular, choosing one power from each of two disjoint index sets in this range produces distinct sums even after the two sets are independently multiplied by arbitrary nonzero rational numbers. The index window can be translated using multiplication by a unit.

## Detecting integer divisors of a chord

Write $`h(\alpha)=H/d`$ for absolute logarithmic height. If $`\beta`$ is a nontorsion algebraic unit and $`\beta\pm1`$ is divisible by an integer $`L\ge3`$ in the ring of integers, taking absolute norms and using $`|z\pm1|\le2\max(1,|z|)`$ gives $`h(\beta)\ge\ln(L/2)>(\ln2)/2`$. If $`2`$ divides one of $`\beta\pm1`$, it divides both, so $`\beta^2-1`$ is divisible by four. Taking norms this time gives $`2h(\beta)\ge\ln2`$. The estimates hold in any number field containing $`\beta`$, because the definition of height averages over the embeddings.

Apply this to $`\beta=\alpha^{j-i}`$. Under (1) every $`\alpha^i\pm\alpha^j`$ is primitive in the additive lattice of integers. Two rationally proportional primitive vectors can differ only by a sign. Write $`\iota(\alpha)=\alpha^{-1}`$. For $`D=\alpha^i+\epsilon\alpha^j`$, with $`\epsilon\in\{-1,1\}`$,

```math
                    \iota(D)=\epsilon\alpha^{-i-j}D.
```

Thus rational proportionality determines both $`\epsilon`$ and $`i+j`$, because $`\alpha`$ is nontorsion. At a fixed midpoint the product of the two powers is known. Equality up to sign of their sums or differences determines the unordered pair up to an overall minus sign. Indeed the squared difference and the product determine the squared sum. A minus sign on both powers is impossible since $`\alpha^l=-1`$ has no integer solution. This proves the assertion.

## The scale can be attained inside the measure range below two

Take $`\beta>1`$ with $`z=\beta+\beta^{-1}=1+\sqrt2`$, so $`z^2-2z-1=0`$. Its other trace conjugate lies in $`(-2,2)`$. Thus $`z^2-4`$ has a negative real conjugate and is not a square in $`\mathbb Q(z)`$. The irreducible polynomial of $`\beta`$ is $`T^4-2T^3+T^2-2T+1`$, and $`M(\beta)=\beta<2`$. The trace equation gives

```math
 \frac{\beta^3-\beta^{-3}}{\beta-\beta^{-1}}
   =z^2-1=2z=2\frac{\beta^2-\beta^{-2}}{\beta-\beta^{-1}},
 \qquad \beta^6-1=2(\beta^5-\beta).
```

For all sufficiently large primes $`l`$ the positive real $`\alpha=\beta^{1/l}`$ has degree $`4l`$. Indeed put $`K=\mathbb Q(\beta)`$ and $`e=[K(\alpha):K]\le l`$. Its relative norm $`y`$ satisfies $`y^l=\beta^e`$. In the finitely generated unit group of $`K`$ modulo torsion, choose an integral linear functional taking a nonzero integer value $`b`$ on $`\beta`$. Then $`l\mid eb`$, hence $`e=l`$ for every prime $`l\nmid b`$. The minimal polynomial is obtained by substituting $`T^l`$ in the displayed quartic. It is reciprocal and $`M(\alpha)=\beta`$. Its chords on $`\{0,6l\}`$ and $`\{l,5l\}`$ are rationally proportional. Thus the first possible collision has order $`d/H`$ in this unbounded-degree family, within fixed factors.

These examples admit arbitrarily large retained reducing primes for each fixed $`l`$. In the normal closure of $`\mathbb Q(\sqrt\alpha,\sqrt{-1})`$ take primes with Frobenius conjugate to complex conjugation. At a suitable prime above each one the positive square root has a degree-one reduction and $`p\equiv3\bmod4`$. Consequently the reduction $`x`$ of $`\alpha`$ has odd order $`q`$. The norm of $`\alpha^q-1`$ gives $`p\le2^d M(\alpha)^q`$. Since $`M(\alpha)<2`$, eventually $`q>n=\lceil\log_2p\rceil`$, and the signed neighbors are distinct. Any walk of length at most $`n^3`$ reaching $`1/2`$ would give a nonzero native $`2W(\alpha)-1`$ of norm divisible by $`p`$ and of absolute norm at most $`(2n^3+1)^d M(\alpha)^{n-1}<p`$. This proves retention. [Complex conjugation and odd-order reducing primes](../../solved-conjectures/research/lehmer-mahler-measure/when-periodic-signs-detect-dense-zero-subsets-of-geometric-powers.md) · [Half-distance norm estimate](a-distance-and-two-laplacians-on-the-prime-cycle-for-the-full-mahler-gap.md#reaching-the-limiting-value)

## Three powers with arbitrary rational coefficients

There is a complete criterion for rational dependence of three powers at arbitrary indices. After translation write them as $`1,\alpha^u,\alpha^v`$ with $`0<u<v`$. They are dependent if and only if $`\alpha^{\gcd(u,v)}`$ has degree two. In that case

```math
                          M(\alpha)\ge(3+\sqrt5)/2.                         \tag{2}
```

A binomial dependence of powers of a nontorsion unit is impossible, since its nonzero rational power would be a rational algebraic unit. Thus a dependence has the form $`a+b\alpha^u+c\alpha^v=0`$ with all coefficients nonzero. Multiply $`(a+b\alpha^u)(a+b\alpha^{-u})=c^2`$ to see that $`\alpha^u+\alpha^{-u}`$ is a rational algebraic integer. Its modulus exceeds two, as the other integer values give roots of unity. Therefore $`\alpha^u`$ generates a quadratic field. The dependence puts $`\alpha^v`$ in that same field, and Bézout gives the assertion for $`\alpha^{\gcd(u,v)}`$. Conversely a power of degree two puts all three terms in its two-dimensional rational span. [Trinomial trace identity](../2026-12-12/ordinary-subset-sums-when-every-three-power-phases-are-uniform.md#a-count-of-short-integer-relations-among-three-powers)

The relative norm $`y`$ of $`\alpha`$ down to $`\mathbb Q(\alpha^u)`$ is nontorsion. The reciprocal involution preserves this field and restricts to its nontrivial automorphism. Equivariance of relative norm gives $`\iota(y)=y^{-1}`$. Hence $`y`$ is a reciprocal quadratic unit, and $`|y+y^{-1}|\ge3`$ gives $`M(y)\ge(3+\sqrt5)/2`$. Bounding the conjugates of a norm by products over its fibers gives $`M(\alpha)\ge M(y)`$. The unit with polynomial $`T^2-3T+1`$ attains (2).

At every sufficiently large retained prime a native lift has measure below two and lifts every relation of coefficient one-norm at most $`c n^2/\sqrt{\ln(2n)}`$ on the original $`n`$ sites. Thus any three-site relation with that coefficient bound forces the lift to be nonreciprocal. By Smyth the lift then has measure at least the real root $`\theta_0>1`$ of $`T^3-T-1`$, and the weighted consecutive overlap is at most $`1/[2(\theta_0^2-1)]`$. This extends the affine triple test to arbitrary coefficients. [Retained triple test and weighted overlap](short-affine-progressions-and-the-measure-of-a-retained-multiplier.md) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

## Only boundedly many exceptional gap pairs at every width

If $`M(\alpha)<(3+\sqrt5)/2`$, at most an absolute number of distinct ordered gap pairs $`r>s>0`$ occur in rationally proportional signed chords, over *all* integer exponents at once. Both chord types must agree and their midpoints must be identical by the involution argument, even without (1). Thus a gap pair specifies the configuration up to common translation. These finitely many pairs can depend on $`\alpha`$.

First, some two conjugates are multiplicatively independent modulo torsion. Otherwise the image of the finite Galois group on the rank-one multiplicative lattice acts by signs. There would be at most two torsion classes of conjugates, and some nontorsion power of $`\alpha`$ would generate a reciprocal quadratic field, contradicting (2). Choose square roots $`\lambda,\mu`$ of two independent conjugates. These are still multiplicatively independent. Writing the chords as a midpoint power times a symmetric or antisymmetric binomial in a chosen square root of $`\alpha`$, a rational proportion implies

```math
 (\lambda^r+\epsilon\lambda^{-r})(\mu^s+\epsilon\mu^{-s})
   =(\lambda^s+\epsilon\lambda^{-s})(\mu^r+\epsilon\mu^{-r}).               \tag{3}
```

Here $`r,s`$ have the same parity, since the midpoints agree. Thus any choices of the embedding square roots give the same ratio. The eight terms of (3) are characters on $`\mathbb Z^2`$ times signs. Partition zeros into minimal vanishing subsums. The rank-two unit-equation argument covers the zero set by an absolute number of cosets, each consisting entirely of solutions, as in the [determinant zero-set proof](how-many-shapes-of-sparse-rational-dependence-can-a-small-unit-have.md#cutting-the-possible-exponent-tuples-down-to-points).

Suppose a coset through $`(r,s)`$, $`r>s>0`$, contained the whole line $`(r+at,s+bt)`$ for some nonzero $`(a,b)`$. If $`ab\ne0`$ and $`|a|\ne|b|`$, all four left exponential bases with exponent vectors $`(\pm a,\pm b)`$ differ from one another and from all right bases with vectors $`(\pm b,\pm a)`$. Multiplicative independence and the Vandermonde determinant exclude the identity on the line. If one coordinate of the direction is zero, the terms with the other varying coordinate have coefficients proportional to one fixed binomial $`\lambda^r+\epsilon\lambda^{-r}`$ or its counterpart at $`s`$ and $`\mu`$. These are nonzero, and the left and right varying bases again differ. If $`a=b\ne0`$, comparison at base $`\lambda^a\mu^a`$ gives $`\lambda^r\mu^s=\lambda^s\mu^r`$, forcing $`r=s`$. If $`a=-b\ne0`$, comparison at base $`\lambda^a\mu^a`$ gives $`\lambda^r\mu^{-s}=\lambda^{-s}\mu^r`$, forcing $`r=-s`$. Consequently every coset meeting $`r>s>0`$ is a singleton. This proves the uniform assertion using both signs. It does not bound the size of an exceptional gap, and the quartic radical family has gaps growing linearly with its degree.
