# How much ordinary binary entropy is lost at several prime readings

Let $`Z=\sum_{j=0}^{n-1}b_j\alpha^j`$, where the bits are independent and fair and $`\alpha`$ is an algebraic unit of degree $`d`$. Read the same word modulo a monic divisor $`D_p`$ of the minimal polynomial modulo each of finitely many primes $`p`$. Let $`R`$ be the tuple of residues, $`Q=\sum_p(\deg D_p)\ln p`$ and $`h`$ denote Shannon entropy in nats. For each conjugate $`z`$ put

```math
       v_z^2=\sum_{j=0}^{n-1}|z|^{2j},\qquad
       B_2=\sum_z\ln v_z\le(n-1)\ln M(\alpha)+\tfrac d2\ln n .
```

For every choice of readings,

```math
  h(Z)-h(R)\le \frac d2\ln\big(1+e^{2(B_2-Q)/d}\big)+c_d,\qquad
  c_d=\ln\Gamma(1+d/2)+\tfrac d2\ln(2e/d)=O(\ln(2d)).                \tag{1}
```

In particular, when $`Q\ge B_2`$ the tuple retains all but at most $`(d/2)\ln 2+c_d`$ nats. At $`t`$ distinct scalar marks the product of the ordinary subset-sum support sizes is at least $`\exp h(R)`$. Thus (1) bounds the support of at least one of the original power lists for every specified collection of marks. At a reciprocal unit the two readings $`x,x^{-1}`$ at a root of order greater than two have the same entropy by reversing the fair word. Each therefore retains at least half the lower bound for $`h(R)`$ with $`Q=2\ln p`$.

## Separating native points with the same reductions

Write the real embedding space of $`\mathbb Q(\alpha)`$ in Euclidean coordinates with squared norm $`\|w\|^2=\sum_z|w_z|^2/v_z^2`$, counting both members of a complex pair. Its real dimension is $`d`$. Arithmetic-geometric mean gives $`|N(w)|\le e^{B_2}(\|w\|/\sqrt d)^d`$. For distinct native points with the same readings, $`e^Q`$ divides the absolute norm of their difference. Indeed, the kernel of the joint reduction on $`\mathbb Z[\alpha]`$ has index $`e^Q`$ by the Chinese remainder theorem, and it contains the principal ideal of the difference. Thus the points are at distance at least $`\sqrt d\,\lambda`$, with $`\lambda=e^{(Q-B_2)/d}`$. [Norm divisibility for joint readings](how-many-native-endpoints-survive-several-prime-readings.md#packing-the-fibers)

Let $`U`$ be independent and uniform on the Euclidean ball of radius $`\sqrt d\,\lambda/2`$. Within each fiber of $`R`$, the balls about different native points have disjoint interiors. The differential entropy of $`Z+U`$ conditional on $`R`$ is consequently $`h(Z\mid R)`$ plus the log volume of this ball. Independence of the bits gives $`\mathbb E\|Z-\mathbb EZ\|^2=d/4`$. Adding $`U`$ increases this by $`d^2\lambda^2/[4(d+2)]`$. Differential entropy with a specified total variance is at most that of the centered isotropic Gaussian with this variance, by nonnegativity of relative entropy. Conditioning can only decrease differential entropy. Subtracting the log ball volume gives

```math
 h(Z\mid R)\le \tfrac d2\ln\big(\lambda^{-2}+d/(d+2)\big)+c_d .
```

Since $`R`$ is a function of $`Z`$, this implies (1). Stirling's formula gives the stated size of $`c_d`$. More generally, any nonconstant finitely supported law on native algebraic integers satisfies the same formula when $`v_z`$ is twice the standard deviation of its $`z`$ coordinate, using $`\mathbb E|Z_z-\mathbb E Z_z|^2`$ for the complex variance. In particular the uniform law on distinct native endpoints gives a bound directly in terms of the logarithm of their number and their embedding variances.

## Decoding a typical fair word at the same threshold

Suppose $`d\to\infty`$, $`n\to\infty`$ and $`\ln M(\alpha)`$ is bounded. There is a number $`a_{n,\alpha}=o(1)`$ and a set of native endpoints of probability $`1-o(1)`$ on which every tuple with $`Q>B_2+a_{n,\alpha}d`$ is injective. The same set works simultaneously for all these tuples. A decoder can choose the unique endpoint in this set whenever it exists.

For each conjugate $`z`$ use the unit row vector $`u_z=(z^j/v_z)_{0\le j<n}`$. Let $`A=\sum_z u_z^*u_z`$ be the Gram operator on the coefficient coordinates, real symmetric since the rows come in conjugate pairs. For independent fair signs $`e_j=2b_j-1`$ one has

```math
   4\|Z-\mathbb E Z\|^2=e^{\mathsf T}Ae,\qquad
   \mathbb E(e^{\mathsf T}Ae)=d,\qquad
   \mathop{\mathrm{Var}}(e^{\mathsf T}Ae)\le 2\sum_{z,w}|\langle u_z,u_w\rangle|^2.
```

The variance follows by expanding the off-diagonal terms. The sum on the right is $`o(d^2)`$. To see this, discard roots with $`|\ln|z||>d^{-1/2}`$. There are $`O(\sqrt d)`$ since the sum of the absolute radial logarithms is $`2\ln M(\alpha)`$. Among the remaining pairs with unit arguments at chord distance at least $`\delta>0`$, the normalized inner products are $`O((d^{-1/2}+1/n)/\delta)`$. Indeed scale each geometric row by its largest entry in absolute value. The resulting squared length is at least a constant times $`\min(n,\sqrt d)`$. The product of two such radial profiles is monotone, takes values in $`[0,1]`$ and thus gives an oscillatory sum of size $`O(1/\delta)`$ by summation by parts. As $`h_{\rm Weil}(\alpha)=\ln M(\alpha)/d\to0`$, Bilu's theorem gives convergence of the arguments to Haar measure. The limiting fraction of pairs within distance $`\delta`$ is $`O(\delta)`$ for sufficiently small $`\delta`$. Since each inner product has modulus at most one, sending $`\delta`$ to zero proves the claim. [Bilu, *Limit Distribution of Small Points on Algebraic Tori*, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf#page=1)

By Chebyshev's inequality one ball about the mean of radius $`(\sqrt d/2)(1+o(1))`$ therefore contains $`1-o(1)`$ of the ordinary law. The distance estimate from the preceding section proves the simultaneous injectivity. The maximum over all words previously used $`(n-1)\ln M(\alpha)+(d/2)\ln(n^2/d)+O(d\ln\ln(3n))`$. The fair-word threshold uses the exact row variances, removing the term $`(d/2)\ln(n/d)`$ and the angular error from that sufficient bound. The retained entropy in (1) still depends on the native binary entropy. A uniform positive lower bound for that entropy per position would give the Mahler gap. [Maximum-fiber comparison](how-many-native-endpoints-survive-several-prime-readings.md)

For a finite check take $`\alpha^2=\alpha+1`$ at width 16. There are 4,180 native endpoints, $`h(Z)=8.195899`$ and $`B_2=7.699389`$. The three scalar marks $`4\bmod11`$, $`8\bmod11`$ and $`5\bmod19`$ give $`Q=7.740230`$. Their joint reading loses $`0.487956`$ nats, while (1) bounds the loss by $`1.672936`$. These entropies follow by retaining integer multiplicities in the two-coordinate power-basis recurrence $`(a,b)\mapsto(b,a+b)`$ and summing them at each residue tuple.
