# The sharp transition for a prime stride in the binary digit list

For $`t\ge3`$ put $`k=t^2`$, $`D=4^t-1`$. Write $`s_{k,D}(z)`$ for the number of values of the words $`\sum_{i<k}c_i z^i`$ with $`0\le c_i\le D`$. This is the ordinary binary subset-sum count of the list $`2^j z^i`$, $`j<2t`$, $`i<k`$. Given a prime stride $`q`$, consider rational primes and multipliers satisfying

```math
 p>2^{\max(4t^3,(q+2)t^2)},\qquad
 x\in\mathbb F_p^\times,\qquad \mathrm{ord}_p(x)>2t^2,\qquad
 s_{k,D}(x)<2^k.                                                        \tag{1}
```

Let $`J_t(q)`$ be the infimum over (1) of $`\log s_{k,D}(x^q)/(k\log(D+1))`$, with value one for an empty set. A value of one means every tested digit word at the second stride is distinct. Write $`H_*=\inf_\alpha\log M(\alpha)`$ over all nontorsion algebraic units. Let $`\theta=1.324717\ldots`$ be the real root of $`T^3-T-1`$, and set $`\lambda_0=(\log2-\log\theta)/(3\log4)=0.09905246\ldots`$.

For every sequence of primes $`q=q(t)`$ with $`q/t\to\lambda>0`$,

```math
 \lim_{t\to\infty} J_t(q)=
 \begin{cases}
 0,&0<\lambda<\lambda_0,
 \\ \min(1,\lambda H_*/\log4),&\lambda>\lambda_0 .
 \end{cases}                                                           \tag{2}
```

If $`\lambda H_*>\log4`$, the count at the second stride is exactly $`(D+1)^k`$ for every input in (1) once $`t`$ is large. At $`\lambda_0`$ the way in which $`q/t`$ approaches its limit can select either branch of (2). With two distinct prime strides both asymptotic to $`\lambda t`$, taking the larger of their two normalized log counts always gives the second branch after minimizing over (1), for every $`\lambda>0`$. For this joint statement use the larger prime in (1)'s size bound. [Original single-list test at a freely chosen width](the-mahler-infimum-from-one-binary-list-in-a-prime-field.md)

## A digit bound from any collision

Write $`H(z)=\log M(z)`$, and $`d_z=[\mathbb Q(z):\mathbb Q]`$ for a nontorsion unit. Uniformly in $`z`$ we have

```math
 \min\!\left(1,\frac{H(z)}{\log(kD+1)}\right)
 \le \frac{\log s_{k,D}(z)}{k\log(D+1)}
 \le \min\!\left(1,\frac{H(z)}{\log(D+1)}
                +\frac{d_z\log(10kD)}{k\log(D+1)}\right).              \tag{3}
```

For the lower bound it suffices to consider a collision. Its difference $`F`$ has $`F(z)=0`$ and $`R=\sum |F_i|\le kD`$. In $`\mathbb Z[T]/(T^v+1)`$ the matrix of multiplication by $`F`$ has row sums of absolute values at most $`R`$. Choose arbitrarily large $`v`$ on which the $`v`$th powers of all unit-circle roots of $`F`$ approach one. Such a sequence exists by simultaneous recurrence on a compact torus. Then the matrix is invertible over $`\mathbb Q`$. Rounding inverse coordinates represents each class of its cokernel by an integer word with coordinates in $`[-R/2,R/2]`$. A common integral translation puts all those digits in $`[0,R]`$. This quotient maps onto $`\mathbb Z[z]/(z^v+1)`$, since the minimal polynomial of $`z`$ divides $`F`$. The latter quotient has order $`|\prod_{\sigma}((\sigma z)^v+1)|`$, whose logarithm divided by $`v`$ tends to $`H(z)`$ on the chosen sequence. Subadditivity therefore gives $`s_{k,kD}(z)\ge e^{kH(z)}`$ at every width $`k`$ where we have found such an $`F`$. Comparing the digit alphabets $`D`$ and $`kD`$ proves the lower bound. The upper bound follows from the digit ceiling and counting in the embedding box using the integral norm. [Sharp comparison of digit alphabets](sharp-comparison-of-digit-alphabets-for-subset-sums.md) · [Embedding upper bound (2) and the sharper alphabet for a fixed relation](the-sharp-digit-alphabet-from-one-integral-relation.md)

## What a prime stride does to the source field

The first test in (1) yields a nontorsion algebraic unit $`\alpha`$ reducing to $`x`$ at a chosen place, with $`d=\deg\alpha<t/2`$ and $`H(\alpha)<\log2`$. Its entire first digit partition lifts. At the second stride a nonzero native difference has absolute norm with base-two logarithm at most
```math
     d\log_2(kD)+(k-1)qH(\alpha)/\log2 < (q+2)t^2 .
```
Thus the entire digit partition at $`x^q`$ is that at $`\alpha^q`$. In particular (1) keeps the original prime cutoff $`p>2^{4t^3}`$ whenever $`q\le4t-2`$. For $`q=O(t)`$, applying (3) at $`\alpha^q`$ gives uniformly
```math
 \frac{\log s_{k,D}(x^q)}{k\log(D+1)}
  =\min\!\left(1,\frac{H(\alpha^q)}{t\log4}\right)
     +O\!\left(\frac{\log t}{t}\right).                                \tag{4}
```
Here $`\deg(\alpha^q)\le d`$ and the ratio of the two logarithmic denominators in (3) is $`1+O((\log t)/t)`$. [Lifting the first list](the-mahler-infimum-from-one-binary-list-in-a-prime-field.md#recovering-the-infimum)

Put $`K=\mathbb Q(\alpha)`$, $`K_q=\mathbb Q(\alpha^q)`$ and $`e=[K:K_q]\le q`$. If $`1<e<q`$, write $`w=N_{K/K_q}(\alpha)`$. Since $`w^q=(\alpha^q)^e`$ and $`(e,q)=1`$, Bézout gives a $`q`$th root of $`\alpha^q`$ in $`K_q`$. Its ratio with $`\alpha`$ is a nontrivial $`q`$th root of unity in $`K`$. This intermediate case is impossible for large $`t`$ when $`q/t\to\lambda>0`$.

To see this elementarily, suppose $`E=\mathbb Q(\zeta_q)\subset K`$, so $`s=[K:E]=d/(q-1)`$ is bounded in terms of $`\lambda`$. Fix a rational prime $`l>2^{s_{\max}+1}`$ for a bound $`s_{\max}`$ on these degrees. Eventually $`l\ne q`$. Let $`g`$ be the minimal polynomial of $`\alpha`$ over $`E`$. Cyclotomic Frobenius $`\sigma_l`$ satisfies $`\sigma_l(c)\equiv c^l\bmod l\mathcal O_E`$ for all $`c\in\mathcal O_E=\mathbb Z[\zeta_q]`$. It follows that $`\sigma_l g`$ is congruent to the monic polynomial of the $`l`$th powers of the roots of $`g`$. Their resultant lies in $`l^s\mathcal O_E`$ and is nonzero, since the two root sets have different positive absolute logarithmic Weil heights. Bounding each difference by twice the product of the two moduli truncated below at one, and multiplying over all embeddings of $`E`$, gives
```math
                l^{s(q-1)}\le 2^{s^2(q-1)}\,M(\alpha)^{s(l+1)} .
```
The right side is too small for $`q\to\infty`$ because $`H(\alpha)<\log2`$. Thus either $`e=1`$, when $`H(\alpha^q)=qH(\alpha)`$, or $`e=q`$. Two distinct primes of size $`\asymp t`$ cannot both give $`e=q`$, since both would divide $`d<t/2`$.

## The bounded-degree case and its cutoff

Suppose $`e=q`$ and put $`u=\alpha^q`$, of degree $`d_0=d/q`$. Then $`H(u)=H(\alpha)<\log2`$, and $`d_0`$ stays bounded as $`q/t\to\lambda>0`$. Only finitely many such $`u`$ occur by the coefficient bounds for their minimal polynomials. Since $`1,\ldots,\alpha^{q-1}`$ are independent over $`\mathbb Q(u)`$, the first digit list factors into $`q`$ independent lists at $`u`$, of lengths $`j=\lfloor k/q\rfloor`$ and $`j+1`$.

For fixed $`u`$ and $`j\ge d_0`$, its word count satisfies
```math
 \log s_{j,D}(u)=jH(u)+d_0\log(D+1)+O_u(\log(2j)).
```
For the lower bound put $`R=\|P_u\|_1`$ for its minimal polynomial and $`B=\lfloor(D+1)/(R+1)\rfloor`$, which tends to infinity here. The first $`d_0`$ sites with digits $`0,\ldots,B-1`$ realize distinct classes modulo $`B\mathbb Z[u]`$. To each add $`B`$ times all $`R`$-digit words of length $`j`$, which give at least $`e^{jH(u)}`$ distinct values by cyclic rounding. The sum fits in the original digit box. The embedding bound in (3) gives the upper bound. The error is uniform over the finite list of possible seeds. Consequently
```math
            \frac{\log s_{k,D}(x)}k
               =H(u)+\frac qt\, d_0\log4
                    +O_\lambda\!\left(\frac{\log t}{t}\right).          \tag{5}
```
In the lower direction alone the error is $`O_\lambda(1/t)`$.

The maximum over nontorsion units of $`(\log2-H(u))/(d_0\log4)`$ is $`\lambda_0`$. Indeed degrees $`d_0\ge6`$ give at most $`1/12`$. In degree two the smallest measure is the golden ratio, by inspecting a monic quadratic with constant coefficient $`\pm1`$, giving a ratio less than $`0.077`$. In degrees three and five a reciprocal irreducible would have a root at $`\pm1`$. Smyth's nonreciprocal bound $`M(u)\ge\theta`$ gives the assertion in those degrees and also for nonreciprocal quartics. The plastic unit realizes equality in degree three. [Smyth's nonreciprocal measure bound](https://doi.org/10.1112/blms/3.2.169)

A reciprocal quartic has $`H(u)>0.15`$, which suffices since $`(\log2-0.15)/(4\log4)<0.098<\lambda_0`$. In fact if $`H(u)\le0.15`$, its two trace roots $`y=z+z^{-1}`$ satisfy $`|\mathrm{Im}\,y|\le2\sinh(0.15)<\sqrt3/2`$. They solve a monic integral quadratic, so a nonreal pair is impossible by its discriminant. Some real trace must have $`|y|>2`$, since otherwise all conjugates of $`u`$ have modulus one. At the nearer endpoint $`\pm2`$, this trace is at distance at most $`2\cosh(0.15)-2<0.023`$ and the other at distance at most $`2+2\cosh(0.15)<4.023`$. The product of distances is the absolute value of a nonzero integer, which contradicts these bounds.

## Realizing both branches

When $`\lambda>\lambda_0`$, (5) rules out $`e=q`$ for every input for large $`t`$. Equation (4) then gives the lower bound in (2). If $`\lambda H_*>\log4`$, a collision would give a nonzero polynomial with coefficients bounded by $`D`$ and degree less than $`k`$ vanishing at $`\alpha^q`$. Its measure is at most $`D\sqrt{k}`$ by the coefficient Euclidean norm bound, whereas $`qH(\alpha)\ge qH_*>\log(D\sqrt{k})`$ eventually. This proves exact injectivity.

For the upper bound choose any fixed nontorsion unit $`u`$ of measure below two. For all large $`t`$, its first log count per site tends to $`H(u)<\log2`$ by the fixed-seed bounds above, because $`\log D=o(k)`$. For every fixed $`t`$ one can choose arbitrarily large primes with a linear root of its minimal polynomial, by Schur's theorem on prime divisors of polynomial values. The multiplicative order at these roots tends to infinity since the norms of $`u^j-1`$ are nonzero for each fixed $`j`$. Thus (1) holds. Reduction and the embedding bound at $`u^q`$ give a normalized second log count of at most $`\min(1,(q/t)H(u)/\log4)+o_u(1)`$. Let $`H(u)`$ decrease to $`H_*`$.

When $`\lambda<\lambda_0`$ take $`u=\theta`$ and a $`q`$th root $`\alpha`$. The extension over $`\mathbb Q(u)`$ has degree $`q`$ for all large $`q`$. A smaller degree would give a $`q`$th root in the same cubic field by the norm and Bézout argument. This is impossible by bounded degree and the positive Weil height of such a root tending to zero. For every fixed $`t`$, Schur's theorem supplies arbitrarily large primes at which $`\alpha`$ reduces into the prime field, with the order constraint as above. The native first count passes by (5); its second count at $`u`$ has normalized logarithm tending to zero by the embedding bound. This proves the first branch of (2).

At $`\lambda=\lambda_0`$ one can take the first prime above $`\lambda_0t+t^{2/3}`$, or the last prime below $`\lambda_0t-t^{2/3}`$. Each choice is asymptotic to $`\lambda_0t`$ by the prime number theorem. For the upper choice the lower error in (5) rules out every full degree drop, since the cutoff ratio of each possible seed is at most $`\lambda_0`$. For the lower choice the upper error permits the plastic seed. Thus the two choices give, respectively, the second and first branches of (2). These limits differ if $`H_*>0`$.

Finally, with two distinct prime strides $`q_1,q_2\sim\lambda t`$, at least one preserves the degree at every first-slow input. Equation (4) for that stride gives the second branch as a lower bound for the larger count. The fixed-unit argument for the upper bound applies to both strides simultaneously at the same reduction. This proves the two-stride assertion, including at $`\lambda_0`$.

## The finite decision at the boundary

Suppose $`q/t\to\lambda_0`$. For all sufficiently large $`t`$, the only seeds which can yield a full degree drop at an input in (1) are the maximizers in (5). Indeed the possible seeds are drawn from a fixed finite set. The preceding degree estimates force any maximizer to have degree three and measure $`\theta`$. Such a unit has no unit-circle root, since this would make its irreducible cubic reciprocal. Either exactly one conjugate expands or exactly one contracts, and that conjugate must be real. Since the product of the three moduli is one, some conjugate of the unit or its inverse is therefore $`\pm\theta`$. Conjugating, inverting, and negating a unit preserve every digit cardinality. For negation one reverses the digit interval at the odd positions and translates the outputs.

Put $`j=\lfloor k/q\rfloor`$ and $`v=k-qj`$. There exists a full-drop input in (1) **if and only if**
```math
            s_{j,D}(\theta)^{q-v}s_{j+1,D}(\theta)^v<2^k .              \tag{6}
```
Necessity follows from the exact residue-class factorization. Sufficiency follows by taking a $`q`$th root of $`\theta`$ and reducing it at a sufficiently large prime as above. The two integers in (6) are ordinary cardinalities in the fixed order $`\mathbb Z[T]/(T^3-T-1)`$. They can be computed by integer polynomial remainders. On the indices passing (6), $`J_t(q)=O(1/t)`$. On every remaining sequence of indices, $`J_t(q)-\min(1,(q/t)H_*/\log4)\to0`$. This decides which branch applies even when the offset $`q-\lambda_0t`$ stays bounded.

In particular a displacement tending to $`+\infty`$ suffices for the second branch and one tending to $`-\infty`$ for the first. For the plastic seed the estimate of $`\log s_{j,D}(\theta)`$ has error $`O(1)`$ in both directions. Its expanding real embedding gives a radius $`O(D\theta^j)`$, and its two contracting embeddings have radii $`O(D)`$ by summing geometric series, so the upper bound no longer costs $`O(\log j)`$. The matching lower bound follows from the same congruence classes as in (5).

## A single unconditional stride

Every prime $`q\ge40t^2`$ gives exact injectivity at the second stride for every input (1). Here the larger prime cutoff in (1) enforces the norm transfer. An elementary height estimate suffices.

For the first source of degree $`d`$, choose by Bertrand's postulate a prime $`4d<l<8d`$. The norm and Bézout argument above gives $`\mathbb Q(\alpha^l)=\mathbb Q(\alpha)`$: a proper degree drop would put $`\mu_l`$ in this field, impossible since $`l-1>d`$. If $`P_l`$ is the power polynomial, $`P_l\equiv P\bmod l`$ by Frobenius, so $`l^d`$ divides $`\mathrm{Res}(P,P_l)`$. The two polynomials are separable and disjoint by equality of degree and inequality of the two Weil heights. Apply the discriminant bound to their product and use
$`|\mathrm{Res}(P,P_l)|^2\le|\mathrm{disc}(P P_l)|`$. This gives
```math
 d\log\!\left(\frac l{2d}\right)
     \le(2d-1)(l+1)H(\alpha),\qquad H(\alpha)>\frac{\log2}{18d}.
```
The same degree-preservation argument applies to $`q`$. Since $`d<t/2`$, for $`q\ge40t^2`$ we have $`H(\alpha^q)=qH(\alpha)>\log(D\sqrt k)`$. A collision at the second stride is impossible by the Euclidean coefficient bound. Thus a sufficiently long stride can give the full digit count even at every source for which the first list grows slowly.
