# Excluding the prime-order words at reductions of a small unit

Write $`Y_n(x)`$ for the number of ordinary subset sums of the first $`n=\lceil\log_2p\rceil`$ powers of $`x`$ in $`\mathbb F_p`$. Put $`R(Y)=(2Y-1)/(2-Y)`$ and $`\gamma_*=\ln5/\ln15`$. Fix $`0<\gamma<\gamma_*`$. The uniform positive exponential growth problem is unchanged by the following restriction.

It suffices to prove that there is $`c>0`$ such that, on a density-one set of primes, $`Y_n(x)\ge e^{cn}`$ for every sufficiently large $`p`$ and every $`x`$ satisfying all of these conditions.

* The order of $`x`$ is greater than $`\sqrt p`$ and at most $`(p-1)/2`$.
* Both $`R(x)`$ and $`R(-x)`$ are defined and nonzero, and neither lies in $`\langle-1,x\rangle`$.
* No nonzero signed relation of span at most $`p^\gamma`$ holds at $`x`$ whose trimmed reduction modulo three is squarefree and whose common residual order $`T`$ has three generating $`(\mathbb Z/T\mathbb Z)^\times`$.

In particular $`\gamma=0.59`$ is allowed. The power-residue exclusion in the second condition holds for all exponents simultaneously. The third condition eliminates an explicit family of collisions extending beyond square-root span. A lower bound for the remaining ordinary subset sums is open. The exceptional-prime quantifiers in the published finite-field formulation are given in Theorem 4 of [Breuillard and Varjú](https://arxiv.org/pdf/1810.13363#page=3). The stronger all-prime target used here is positivity at all sufficiently large primes for multipliers of order at least $`n`$, as in the [earlier square-root reduction](xor-doubling-and-bitwise-intersections-in-an-ordinary-prime-fiber.md#a-restricted-case-sufficient-for-the-full-growth-bound).

## The four residual factors at a prime

When the odd part of $`T`$ is a prime $`r\ge5`$, the squarefree residual polynomial is a product of a subset of

~~~math
          X-1,\quad X+1,\quad \Phi_r(X),\quad \Phi_{2r}(X).
~~~

Apart from an overall sign, its signed integer lift is the corresponding cyclotomic product except for two possibilities,

~~~math
          V_r(X)=1-\sum_{j=1}^{r-1}X^j+X^r,\qquad V_r(-X).
~~~

Indeed $`\Phi_r(X)`$ has all coefficients one, $`\Phi_{2r}(X)=\Phi_r(-X)`$, and their product is $`\Phi_r(X^2)`$. If both linear factors and exactly one higher factor are chosen, cancelling the geometric sum gives $`(X+1)(X^r-1)`$ or $`(X-1)(X^r+1)`$. The two mismatches come from $`(X+1)\Phi_r(X)`$ and its sign reflection. For the first,

~~~math
                  (1-X)V_r(X)=(2-X)X^r-(2X-1).
~~~

At a prime $`p>3`$, a zero of such a word therefore has order dividing $`2r`$, or satisfies $`y^r=R(y)`$ at $`y=x`$ or $`-x`$ when $`x\ne\pm1`$. The conductors $`1,2,4`$ give cyclotomic lifts: at $`T=4`$ the possible additional factor is $`X^2+1`$, and multiplying it by any subset of $`X-1,X+1`$ keeps coefficients signed. The [signed-relation bound](long-signed-relations-with-one-frobenius-orbit-at-each-order.md#a-smaller-list-of-possible-vanishing-factors) deals separately with every conductor containing an odd prime square.

## Two nonunits at a source of sufficiently small measure

Let $`\alpha`$ be a power-stable nontorsion algebraic unit. For all sufficiently small $`H=\ln M(\alpha)>0`$, neither $`R(\alpha)`$ nor $`R(-\alpha)`$ is integral. To see this, suppose there is a sequence with $`H\to0`$ and $`R(y)`$ integral, $`y=\alpha`$ or $`-\alpha`$. Write $`d=[\mathbb Q(y):\mathbb Q]`$. The degrees tend to infinity. All conjugate moduli lie in $`[e^{-H},e^H]`$ by the unit norm. Bilu's equidistribution theorem and Jensen's formula therefore give

~~~math
      \frac{\ln|\mathrm N(2-y)|}{d}\longrightarrow
        \int_0^1\ln|2-e^{2\pi it}|\,dt=\ln2 .
~~~

The logarithm is continuous on a neighborhood of the unit circle. Since $`(2-y)(2+R(y))=3`$, every prime divisor of $`2-y`$ lies above three, and all its valuations normalized by $`v_3(3)=1`$ are at most one. If $`\delta d`$ conjugates reduce to $`2`$ at three, the norm is consequently at most $`3^{\delta d}`$. This gives $`\delta\ge(\ln2-o(1))/\ln3`$. The one-residue case of the powered discriminant estimate gives $`H\ge\delta(\ln3)/2-o(1)`$, contradicting $`H\to0`$. Nonzero values and denominators are automatic for a nontorsion unit. [Bilu's theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf) · [One-residue estimate, equation (3) with an empty prime set](a-uniform-gap-from-the-index-of-frobenius-in-the-residual-unit-group.md#an-estimate-for-moving-sets-of-prime-divisors)

## A common power-residue condition

Fix such a unit and put $`E=\mathbb Q(\alpha,\sqrt{\alpha})`$. Choose an odd prime $`b`$ for which $`\alpha`$ is not a $`b`$th power in $`E`$. There are only finitely many exceptional $`b`$: their roots in $`E`$ would have bounded degree and height, and no fixed root can supply two exponents since $`\alpha`$ is nontorsion. Adjoining $`\zeta_b`$ has degree prime to $`b`$, so by the norm $`\alpha`$ remains a nonpower in $`E_0=E(\zeta_b)`$.

For each of $`R(\alpha),R(-\alpha)`$ choose a finite prime of $`E_0`$ with nonzero valuation. Choose a sufficiently large odd prime $`s`$ different from $`b`$ with $`b\nmid s-1`$, avoiding the prime divisors of both nonzero integer valuations. There are arbitrarily large such primes, for instance by Dirichlet's theorem on the class $`-1`$ modulo $`b`$. Put $`F=E_0(\zeta_s)`$. Its degree over $`E_0`$ divides $`s-1`$, so $`\alpha`$ is still not a $`b`$th power. At the two chosen places the ramification indices divide $`s-1`$. Since $`\alpha`$ is a unit, each of the two $`R`$-values still has a nonzero class modulo the span of $`\alpha`$ in $`F^\times/F^{\times s}`$, as detected by valuation modulo $`s`$.

In the $`s`$-Kummer extension for the three elements $`\alpha,R(\alpha),R(-\alpha)`$, choose an automorphism trivial on the radical of $`\alpha`$ and nontrivial on both other radicals. The Kummer pairing identifies the choices with linear forms, and at most two proper hyperplanes are excluded in the dual of the quotient by the class of $`\alpha`$. This extension has degree a power of $`s`$ and is disjoint over $`F`$ from the cyclic degree-$`b`$ extension obtained by adjoining a $`b`$th root of $`\alpha`$. Prescribe a nonidentity automorphism in the latter extension at the same time. [Kummer theory, Milne](https://www.jmilne.org/math/CourseNotes/FT.pdf)

Chebotarev over $`F`$ supplies a positive proportion, depending on $`\alpha`$, of rational primes in every sufficiently large dyad with a degree-one prime of $`F`$ realizing this Frobenius. Indeed prime ideals of residue degree above one contribute $`O_F(\sqrt X)`$ in the dyad, and one rational prime has at most $`[F:\mathbb Q]`$ primes above it. Omit the finitely many ramified primes and primes at zeros or poles. At the resulting reduction $`x`$, the element $`x`$ is a square and an $`s`$th power, while each of the two $`R`$-values is an $`s`$th-power nonresidue. Since $`s`$ is odd, $`\langle-1,x\rangle`$ consists of $`s`$th powers. Moreover $`b\mid p-1`$ and $`x`$ is a $`b`$th-power nonresidue, so $`b`$ divides its order. [Chebotarev density theorem](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf)

## Returning to the natural binary width

If uniform positive growth fails, the all-prime inverse theorem gives units of arbitrarily small positive $`H`$. Take a power-stable unit of the same measure by torsion-class descent. Fix one with $`H`$ small enough for the preceding argument, the absolute signed-relation growth bound, and the proposed restricted exponent $`c`$. The elementary embedding box bound gives $`Y_n(x)\le C_\alpha n^d e^{nH}`$ at every reduction. In particular $`Y_n(x)<e^{cn}`$ eventually, and the exponent is also below $`1/16`$ and below the constant in the signed-relation theorem if $`H`$ was chosen sufficiently small. [Inverse theorem](how-many-multipliers-at-one-prime-have-a-small-ordinary-subset-sumset.md#applying-the-census-at-a-single-prime)

The order is at least $`n`$ at these reductions outside a density-zero set by summing over primes dividing the nonzero norms of $`\alpha^j-1`$ for $`j\le\lceil\log_2(2X)\rceil`$, whose total logarithm is $`O_\alpha((\ln X)^2)`$ on a dyad. On a density-one set of primes every order between $`n`$ and $`\sqrt p`$ already has binary support at least $`e^{n/16}`$. Thus the chosen reductions there have order greater than $`\sqrt p`$. Being squares, they also have order at most $`(p-1)/2`$. [Growth through square-root order](../2026-12-15/ordinary-subset-sum-growth-through-orders-above-the-square-root.md)

At these reductions the order cannot divide $`2r`$ for any prime $`r`$, since the fixed odd prime $`b`$ would force $`r=b`$, whereas the orders tend to infinity. The power-residue condition excludes the two remaining prime-order words at every span. At a conductor divisible by an odd prime square, one relation of span $`p^\gamma`$ or less already forces a positive exponent on a density-one set of primes. Intersecting these density-one sets with the positive-proportion Frobenius set leaves reductions satisfying all three stated restrictions and violating $`c`$. This proves sufficiency. Necessity follows by restriction. As in the earlier reduction, one can retain the near-maximal XOR-doubling condition on a largest fiber as well: it holds at all sufficiently large scalar reductions of each fixed unit of sufficiently small $`H`$. [Higher prime-power layers](long-signed-relations-with-one-frobenius-orbit-at-each-order.md) · [XOR doubling at fixed-unit reductions](xor-doubling-and-bitwise-intersections-in-an-ordinary-prime-fiber.md#a-restricted-case-sufficient-for-the-full-growth-bound)
