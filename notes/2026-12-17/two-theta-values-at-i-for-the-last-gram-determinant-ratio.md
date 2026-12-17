# Two theta values at $`i`$ for the last Gram determinant ratio

For a monic integer polynomial $`P`$ of degree $`d`$ with constant coefficient $`\pm1`$, let $`\Delta_k`$ be the Gram determinant of the coefficient vectors of $`P,TP,\ldots,T^{k-1}P`$, with $`\Delta_0=1`$. Two rank-$`d`$ theta series give the consecutive ratio at the single argument $`i`$. At $`k=d^2`$ their multiplicative error is $`1+O(d e^{-\pi d})`$, uniformly in the coefficients. A second modular transformation gives an exact exclusion for an arc of the possible theta multipliers.

## The two theta values

Write $`v_j`$ for the row of coefficients of $`T^j\bmod P`$ in the basis $`1,T,\ldots,T^{d-1}`$, and put $`A_N=\sum_{j=0}^{N-1}v_j^{\mathsf T}v_j`$. The first $`d`$ rows form the identity. At $`N=k+d`$ one has $`\det A_N=\Delta_k`$. Indeed each relation column is orthogonal to the $`d`$ columns of the remainder matrix. The complementary maximal minors of the two matrices agree up to signs, since the first $`d`$ remainder rows and the last $`k`$ shift rows both have determinant one. Cauchy–Binet gives the identity. [Complementary-minor proof and finite determinant error](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

For a positive definite rational matrix $`B`$ write

~~~math
 \Theta_B(z)=\sum_{u\in\mathbb Z^d}\exp(\pi i z\,u^{\mathsf T}Bu),
 \qquad
 \theta(t)=\sum_{j\in\mathbb Z}\exp(-\pi t j^2).
~~~

For $`k\ge1`$ set $`b=\lfloor(N-1)/d\rfloor`$ and $`R_N=\Theta_{A_N^{-1}}(i)/\Theta_{A_{N-1}^{-1}}(i)`$. Then

~~~math
 \theta(b)^{-d}\sqrt{\frac{\Delta_k}{\Delta_{k-1}}}
 \ \le\ R_N\ \le\ \sqrt{\frac{\Delta_k}{\Delta_{k-1}}}.                 \tag{1}
~~~

Poisson summation gives $`\Theta_{B^{-1}}(i)=\sqrt{\det B}\,\Theta_B(i)`$. Since $`A_N=A_{N-1}+v_{N-1}^{\mathsf T}v_{N-1}`$, the quotient of the two primal theta values is at most one. To bound its denominator, keep the first $`b`$ disjoint blocks of $`d`$ rows in the remainder matrix for $`A_{N-1}`$. Each block starting at $`s`$ gives a matrix $`C_s`$ for multiplication by $`T^s`$ on the power basis, up to transposition. It acts bijectively on $`\mathbb Z^d`$ because $`T`$ is a unit modulo $`P`$. Dropping the remaining rows and applying Hölder gives

~~~math
 \Theta_{A_{N-1}}(i)\le
 \prod_{j=0}^{b-1}
 \left(\sum_{u\in\mathbb Z^d}e^{-\pi b\|C_{jd}u\|^2}\right)^{1/b}
 =\theta(b)^d .
~~~

The numerator is at least one. This proves (1). At $`k=d^2`$ one has $`b=d`$ and $`\theta(d)\le1+2e^{-\pi d}/(1-e^{-3\pi d})`$. This explains the uniform exponentially small relative error. Each theta series for a positive rational form becomes a classical theta series of an even integral lattice after a rational dilation of the argument. The squares have weight $`d`$. Their quotient is a modular function on a common congruence subgroup, by restricting to a principal subgroup to clear the dilations and characters. Its value at $`i`$ is $`R_N^2`$. The level may depend on both matrices. [Theta series of integral quadratic forms](https://link.springer.com/chapter/10.1007/978-3-030-56694-4_40)

For an irreducible nontorsion unit polynomial put $`H=\ln M(P)`$. At $`k=d^2`$ the finite determinant bound gives

~~~math
 H\le \frac12\ln(\Delta_k/\Delta_{k-1})
 \le H+\frac{(d-1)H+(d/2)\ln(d^2+d)}{d^2}.                            \tag{2}
~~~

Consequently a uniform positive gap for $`H`$ is equivalent to $`R_{d^2+d}\ge1+\epsilon`$ for some fixed $`\epsilon>0`$ throughout all sufficiently large admissible degrees of the determinant reduction. For the forward implication use (1) and the left inequality of (2). In the reverse direction, a sequence with $`H\to0`$ has $`d\to\infty`$ by bounded-degree finiteness. The right inequality of (2) then forces $`R_{d^2+d}\to1`$. An earlier fixed-argument estimate uses a rank-$`k`$ theta value normalized by $`k`$. Here the modular quotient gives the single consecutive determinant increment. [Admissible polynomials and equivalence](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices) · [Rank-$`k`$ estimate](../2026-12-16/a-two-sided-theta-bound-for-the-mahler-measure-of-one-polynomial.md)

## An excluded arc for the translation multiplier

Set $`A=A_{N-1}`$, $`v=v_{N-1}`$, $`y=A^{-1}v^{\mathsf T}`$ and $`\ell=vA^{-1}v^{\mathsf T}`$. The vector $`y`$ belongs to the dual of $`\mathbb Z^d`$ for the pairing $`A`$. The shifted theta series with summands $`\exp(\pi i z (u+y)^{\mathsf T}A(u+y))`$ acquires the multiplier $`\exp(2\pi i\ell)`$ under $`z\mapsto z+2`$. This follows by expanding the square and using $`Ay\in\mathbb Z^d`$. The matrix determinant lemma gives

~~~math
                  \frac{\Delta_k}{\Delta_{k-1}}=1+\ell,\qquad \ell>0 .
~~~

Write the multiplier as $`e^{2\pi i a}`$ with $`0\le a<1`$. If $`a=0`$, positivity forces $`\ell\ge1`$. If $`a\ge\gamma`$ for $`0<\gamma<1`$, then $`\ell\ge\gamma`$. At $`k=d^2`$, in either case (2) gives

~~~math
 H\ge
 \frac{(d^2/2)\ln(1+\gamma)-(d/2)\ln(d^2+d)}{d^2+d-1}.
~~~

Thus $`a=0`$ or $`2/5\le a<1`$ gives $`\liminf M(P)\ge\sqrt{7/5}>1.1763`$ along any sequence of increasing degrees in this class. In particular it excludes sufficiently large first-drop candidates throughout this arc. If the multiplier has order at most two, this exclusion always applies, even when the class of $`y`$ in the discriminant group has large order. More generally multiplier order at most a fixed $`B\ge2`$ gives $`\liminf M(P)\ge\sqrt{1+1/B}`$. A sequence with $`H\to0`$ must therefore have unbounded multiplier orders and $`a\to0`$ through positive values. Proving uniform separation from this remaining one-sided arc is open.

The first-drop exclusion on this arc holds already for every $`d\ge2048`$. Indeed $`e^{1/100}<100/99`$ and $`(1177/1000)^2(100/99)<7/5`$, so $`\ln\sqrt{7/5}-\ln(1.1763)>1/200`$. At $`H\le\ln(1.1763)`$ the error term in (2) is bounded by $`(1+\ln(d+1))/d`$. This decreases with $`d`$ and is below $`9/2048<1/200`$ for $`d\ge2048`$. Thus (2) would give $`\sqrt{\Delta_k/\Delta_{k-1}}<\sqrt{7/5}`$, contrary to the arc condition.

An irreducible cyclotomic example realizes the same one-sided approach to phase zero. For a power of two $`d`$ take $`P=T^d+1=\Phi_{2d}(T)`$ and $`N=d^2+d`$. The remainder rows run through the coordinate basis with alternating block signs. In $`A_{N-1}`$ the last diagonal entry is $`d`$ and all others are $`d+1`$. The next row raises the last entry by one. Hence $`\ell=1/d`$, the multiplier is exactly $`e^{2\pi i/d}`$ and $`R_N=\theta(1/(d+1))/\theta(1/d)\to1`$. This example isolates where an argument from the modular transformation must use the nontorsion hypothesis.
