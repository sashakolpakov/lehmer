# Binary growth at a multiplier satisfying rational affine relations

Write $`S_n(t)=\{\sum_{k=0}^{n-1}b_kt^k:b_k\in\{0,1\}\}`$, let $`\theta`$ be the positive root of $`T^3-T-1`$, and put

```math
 I(\ln M)=\sum_{k\ge1}\frac{(1-M^{-2})^k}{2k(2k-1)}.
```

Let $`\alpha`$ be a nontorsion algebraic unit, $`j\ge1`$, and $`z=\alpha^j`$. A rational affine relation at slope $`a`$ means

```math
       \alpha^u(1+az)^v=q,\qquad
       a,q\in\mathbb Q^*,\quad u,v\in\mathbb Z,\quad v\ne0.
```

Every factor here is nonzero. The exponents and target may vary with the slope.

1. Two such relations at distinct slopes imply $`|S_n(\alpha)|\ge\theta^n`$ for every $`n`$. The exponent is sharp. At $`\alpha=\theta`$, $`j=1`$, the identities $`1+\theta=\theta^3`$ and $`1-\theta=-\theta^{-4}`$ give both slopes, and the limiting growth rate is $`\ln\theta`$. [Sharpness at the plastic number](../../solved-conjectures/research/lehmer-mahler-measure/why-signed-trinomials-attain-the-mahler-rate-for-binary-sums.md)
2. One such relation at $`a\notin\{-1,1\}`$ implies $`|S_n(\alpha)|\ge\exp(n I(\ln\theta))`$ for every $`n`$. If $`\alpha`$ is reciprocal this improves to $`\theta^n`$.

A single relation at either remaining slope gives a uniform positive exponential rate as well, by the bounded-degree rational-function result below.

The conclusions also apply at high-order finite-field multipliers for a density-one set of primes under the parameter bounds below. Both count ordinary binary sums at the original multiplier.

## Counting radii and bounding the degree of a power

For a conjugate of $`z`$ write $`R`$ for its modulus, and keep $`z`$ as notation for this conjugate in the displayed identities. A relation gives

```math
  1+2a\mathop{\mathrm{Re}}z+a^2R^2=A R^s,\qquad
  A=|q|^{2/v}>0,\qquad s=-2u/(jv).
```

Two relations, with data $`(a,A,s)`$ and $`(b,B,t)`$, give

```math
        b A R^s-a B R^t=(b-a)(1-abR^2).
```

Unless this is an identity on the positive reals, it permits at most three positive radii. Indeed a nonzero linear combination of $`k`$ distinct real powers has at most $`k-1`$ positive roots. Divide by its lowest power, differentiate and apply Rolle's theorem inductively. Each radius gives a fixed real part and hence at most two conjugates. Thus $`[\mathbb Q(z):\mathbb Q]\le6`$.

In the identity case $`\{s,t\}=\{0,2\}`$ since both powers on the right have nonzero coefficients. Comparing constant coefficients shows that the squared modulus $`A_0`$ attached to exponent zero is rational. For this slope $`c`$, $`y=1+cz`$ has $`y^v=q`$ and $`|y|^2=A_0`$. Consequently $`y^2/A_0`$ is a root of unity, so $`z`$ lies in an abelian number field, obtained by adjoining a square root of a positive rational and roots of unity.

For a single relation with reciprocal $`\alpha`$, inversion sends $`z`$ to a rational conjugate $`z^{-1}`$. Multiply the radius identity at $`z^{-1}`$ by $`R^2`$ and subtract it from the identity at $`z`$. This gives

```math
        A(R^s-R^{2-s})=(1-a^2)(1-R^2).
```

When $`a^2\ne1`$ the same root count implies $`[\mathbb Q(z):\mathbb Q]\le6`$ unless the equation is identical. In the identity case $`s=0`$ or $`s=2`$. For $`s=0`$, $`y=1+az`$ is a rational radical of squared modulus $`1-a^2`$. For $`s=2`$, $`u=-jv`$, so $`y=z^{-1}+a`$ is a rational radical of squared modulus $`a^2-1`$. The squared modulus is positive in either case, placing $`z`$ in an abelian number field as above.

## Norm descent and the low-degree obstruction

Set $`K=\mathbb Q(\alpha)`$, $`L=\mathbb Q(z)`$, $`e=[K:L]`$, and $`w=N_{K/L}(\alpha)`$. Then $`w`$ is a nontorsion unit, $`w^j=z^e`$, and

```math
   \ln M(\alpha)=[L:\mathbb Q]h(w)\ge\ln M(w).
```

Here $`M`$ and $`h`$ denote the Mahler measure and the absolute logarithmic height. If $`z`$ belongs to an abelian number field then $`L`$ is itself abelian. Complex conjugation commutes with its embeddings. The totally positive unit $`w\bar w`$ differs from one by Kronecker's theorem. Multiplying the inequality $`|1-t|\sqrt t\le(2/(3\sqrt3))\max(1,t)^2`$ over its conjugates gives $`h(w)\ge\tfrac14\ln(3\sqrt3/2)`$. Since the nontorsion unit $`z`$ has degree at least two, $`M(\alpha)\ge\sqrt{3\sqrt3/2}>29/20`$. [Norm inequality and proof](the-plastic-lower-bound-at-every-signed-two-site-multiplicative-relation.md#a-coefficient-bound-over-a-cyclotomic-subfield)

We use the following finite facts about every nontorsion unit $`w`$ of degree at most six and $`M(w)\le29/20`$.

- Its minimal polynomial divides a signed trinomial or it has a real conjugate of modulus at least $`4/3`$ after possibly inverting $`w`$.
- If it is reciprocal, its polynomial belongs to the pair $`T^6-T^4\pm T^3-T^2+1`$. Both have four distinct unit-circle roots. Indeed the trace cubic is $`Y^3-4Y\pm1`$. It has two distinct roots in $`(-2,2)`$ and one outside $`[-2,2]`$, by evaluating at $`-2,-1,1,2`$ and at infinity.

Here is a reproducible integer check. For a monic unit polynomial of degree $`d`$, the trace power sums satisfy $`|p_k|\le d-2+C^k+C^{-k}`$ if $`M\le C=29/20`$. For the absolute values of the roots raised to the $`k`$th power, merging two on the same side of one into their product and one increases their sum. The final product above one is at most $`C^k`$ and is inverse to the product below one. Newton identities therefore enumerate finitely many prefixes of coefficients, ending with constant coefficient $`\pm1`$. Apply the inequalities also to the inverse polynomial. After $`r`$ Graeffe squarings, its coefficient of index $`i`$ has modulus at most $`\binom di C^{2^r}`$, by bounding each elementary symmetric monomial by $`M^{2^r}`$. The calculation uses $`1\le k\le16`$ and $`1\le r\le10`$. For each survivor it exhibits a proper monic divisor already found, a binomial $`T^m-1`$ or signed trinomial multiple of degree at most 50, or a nonpositive value at $`4/3`$ after taking a monic sign change or reciprocal. Every step uses integers or rational numbers. The counts below list survivors after the proper-divisor tests in order of increasing degree. [Executable certificate](verify_low_degree_binary_support.py)

| Degree | Root of unity | Signed trinomial | Real-root certificate |
| --- | ---: | ---: | ---: |
| 1 | 2 | 0 | 0 |
| 2 | 3 | 0 | 0 |
| 3 | 0 | 4 | 0 |
| 4 | 4 | 8 | 0 |
| 5 | 0 | 16 | 4 |
| 6 | 4 | 16 | 2 |

Suppose now $`[L:\mathbb Q]\le6`$, $`M(\alpha)\le29/20`$, and $`\alpha`$ reciprocal. Its inversion automorphism preserves $`L`$ and takes $`w`$ to $`w^{-1}`$ by naturality of the norm. Thus $`w`$ is one of the reciprocal sextic units just classified. It follows that $`L=\mathbb Q(w)`$ and four distinct embeddings carry $`w`$ to the unit circle. As $`w^j=z^e`$, the same four embeddings carry $`z`$ to the unit circle. Their values at $`z`$ must be distinct since $`z`$ generates $`L`$. But even one affine relation fixes $`\mathop{\mathrm{Re}}z=(A-1-a^2)/(2a)`$ on that circle, allowing just two values. This eliminates the small-measure reciprocal case.

If $`\alpha`$ is nonreciprocal and $`M(\alpha)\le29/20`$, the relative coefficient bound excludes nonreal roots of unity in $`K`$. Since $`(\alpha^e/w)^j=1`$, we have $`\alpha^e=\pm w`$. The powers $`1,\alpha,\ldots,\alpha^{e-1}`$ are linearly independent over $`L`$. Splitting an $`n`$-site word into residue classes modulo $`e`$ therefore gives a product of cardinalities $`|S_{n_i}(\pm w)|`$, where $`\sum_i n_i=n`$. Changing the sign preserves cardinality by complementing the odd bits and translating. Under $`[L:\mathbb Q]\le6`$ the finite certificate applies to $`w`$. In the signed-trinomial case its support is at least $`M(w)^k\ge\theta^k`$ at width $`k`$, by the signed-trinomial theorem. In the real-root case use the conjugate, sign change and reversal to work at $`r\ge4/3`$. For $`1<r\le2`$, the interval $`[0,(r-1)^{-1}]`$ is covered by its two images $`r^{-1}(I+b)`$, $`b=0,1`$. Iteration and lengths give $`|S_k(r)|\ge r^k`$. For $`r>2`$ the bits are injective by their leading difference. Each lane thus contributes at least $`\theta^{n_i}`$. [Relative coefficient bound](the-plastic-lower-bound-at-every-signed-two-site-multiplicative-relation.md#a-coefficient-bound-over-a-cyclotomic-subfield) · [Signed-trinomial support theorem](../../solved-conjectures/research/lehmer-mahler-measure/why-signed-trinomials-attain-the-mahler-rate-for-binary-sums.md)

Finally the native atom bound gives $`|S_n(\alpha)|\ge\exp(nI(\ln M(\alpha)))`$. At $`M=29/20`$ its first two terms sum to $`d=(441/841)/2+(441/841)^2/12`$, with $`1+d+d^2/2>53/40>\theta`$. This handles all measures above the cutoff. For the single-slope assertion at a nonreciprocal input use $`M(\alpha)\ge\theta`$ directly. This proves both native assertions. [Finite native atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

## A single relation at a rational function of bounded degree

For each positive integer $`D`$ there is $`c_D>0`$ with the following property. Let $`F\in\mathbb Q(T)`$ have degree at most $`D`$ and suppose $`F(T)F(1/T)`$ is nonconstant. If $`\alpha^u F(\alpha^j)^v=q\in\mathbb Q^*`$ with $`v\ne0`$, then $`|S_n(\alpha)|\ge\exp(c_Dn)`$ for every $`n`$. This includes both slopes $`a=\pm1`$ with arbitrary rational target. It applies to every nonmonomial polynomial $`F`$ of bounded degree since the coefficient at the largest positive Laurent exponent of $`F(T)F(1/T)`$ is the product of the top and bottom nonzero coefficients.

The nonreciprocal case follows from Smyth's bound. In the reciprocal case multiply the relation and its image under inversion. With $`G(T)=F(T)F(1/T)`$, the value $`y=G(z)`$ then satisfies $`y^v=q^2`$. Its conjugates therefore differ by roots of unity. In the previous notation let $`d=[L:\mathbb Q]`$ and let $`w_1,w_2`$ be any two conjugates of $`w`$, obtained by choosing embeddings of $`L`$ with corresponding values $`z_i,y_i`$. Over the maximal abelian extension $`\mathbb Q^{\rm ab}`$ we have $`\mathbb Q^{\rm ab}(y_1)=\mathbb Q^{\rm ab}(y_2)`$. The degree of this common extension over $`\mathbb Q^{\rm ab}`$ is at most $`d`$. Each $`z_i`$ has degree at most $`2D`$ over it by the nonconstant equation $`G(z_i)=y_i`$, and $`w_i\in\mathbb Q(z_i)`$. Consequently

```math
    [\mathbb Q^{\rm ab}(w_1,w_2):\mathbb Q^{\rm ab}]\le (2D)^2 d.
```

If the conjugates of $`w`$ generate a multiplicative group of rank at least two modulo torsion, choose an independent pair. Delsinne's two-dimensional relative height bound gives constants $`b_D>0`$ and $`k>0`$ such that

```math
  \ln M(\alpha)=d h(w)\ge
       b_D\frac{\sqrt d}{(\ln(16d))^k}.
```

Indeed the product of the two heights equals $`h(w)^2`$. It is bounded below by a constant times the inverse relative degree times a negative power of its logarithm. The last display tends to infinity with $`d`$. For bounded $`d`$, Northcott finiteness gives a positive lower bound for $`h(w)`$ among nontorsion units, including the case $`h(w)>1`$ directly. [Amoroso and David, Theorem 2.1 quoting Delsinne](https://iris.unito.it/retrieve/handle/2318/1944882/1212251/LacGal12.pdf#page=3)

In rank one, dependence and equality of heights show that each conjugate of $`w`$ is a root of unity times $`w`$ or $`w^{-1}`$. Choose $`m`$ annihilating these finitely many torsion factors. The field $`E=\mathbb Q(w^m)`$ has degree at most two; degree one is impossible since $`w`$ is a nontorsion unit. The unit $`w_0=N_{L/E}(w)`$ satisfies $`w_0^m=(w^m)^{[L:E]}`$. Thus $`d h(w)=[E:\mathbb Q]h(w_0)=\ln M(w_0)\ge\ln((1+\sqrt5)/2)`$ by the quadratic unit bound. The two rank cases give a uniform positive lower bound on $`\ln M(\alpha)`$ and the native atom bound gives $`c_D`$. One may decrease $`c_D`$ to be at most $`\ln\theta`$.

The same density-one transfer below works for these rational functions. Write $`F=P/Q`$ with coprime integer polynomials, the joint coefficient vector primitive, and $`H`$ the largest absolute coefficient. Replace $`H(a)^2`$ in the cost by $`H^{2D+2}`$ and $`j|v|`$ in its final factor by $`Dj|v|`$. The constant in the prime cutoff may depend on $`D`$. There are $`O_D(H^{2D+2})`$ pairs of polynomials up to height $`H`$. The cleared test has degree at most $`|u|+Dj|v|`$ and coefficient one-norm at most $`2H(q)((D+1)H)^{|v|}`$. It is nonzero since an identity would force $`F`$ to have zeros and poles only at zero and infinity, making it a monomial. These are precisely the counts and norm bounds used in the sieve.

## The finite cyclic support count

For a reduced nonzero rational $`r`$ write $`H(r)`$ for the maximum of its numerator's and denominator's absolute values. For some absolute $`D>0`$, on a set of primes of relative natural density one, uniformly for $`n=\lfloor\log_2p\rfloor`$ and $`x\in\mathbb F_p^*`$ of order greater than $`n^2`$, the two-slope conclusion $`|S_n(x)|\ge\theta^n`$ holds when each relation has cost

```math
  j(1+|u|)(1+|v|)H(a)^2H(q)^2(1+|u|+j|v|)
    \le p\exp\left(-D\frac{\ln p}{\ln\ln p}\right).
```

The same condition on one relation at $`a\notin\{-1,1\}`$ gives $`|S_n(x)|\ge\exp(nI(\ln\theta))`$. Interpret the slopes in lowest terms with nonzero denominators modulo $`p`$ and require each relation to be defined.

Here are the additional details for rational coefficients. For $`|S_n(x)|\le p^{9/20}`$ the exact-partition sieve on a dyad $`X<p\le2X`$ matches every mark to a native label of degree $`O(\ln X)`$ and bounded measure, outside $`X^{9/10+o(1)}`$ primes. The label list has size $`\exp(O(\ln X/\ln\ln X))`$. Write $`a=A/B`$, $`q=C/E`$, and clear denominators in the equation. The resulting polynomial is nonzero since a nonzero complex root of $`A T^j+B`$ occurs in just one term. It has degree at most $`|u|+j|v|`$ and coefficient one-norm at most $`2H(q)(2H(a))^{|v|}`$. Each label at which this polynomial is nonzero contributes $`O((1+|u|+j|v|)(1+\ln(H(a)H(q))))`$ dyadic exceptional primes by the absolute norm. For fixed dyadic upper bounds $`J,U,V,H,Q,F`$ of the six respective factors before squaring the heights, there are $`O(JUVH^2Q^2)`$ parameter choices. Multiply by $`O(F(1+\ln X))`$ and sum over the polynomially many logarithmic boxes and the label list. A sufficiently large absolute $`D`$ makes the total $`o(X/\ln X)`$. Thus every admissible individual relation lifts at every remaining small-support mark. The two relations can be selected together on this very same prime set. At larger supports both bounds are automatic as $`\theta<2^{9/20}`$. [Exact partition and dyadic sieve](the-plastic-lower-bound-at-every-signed-two-site-multiplicative-relation.md#the-sharp-ordinary-support-bound-on-a-density-one-set-of-primes)
