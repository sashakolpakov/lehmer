# The exact reversal forced by four short blocks in a slow binary collision

Let $`n=\lfloor\log_2 p\rfloor`$, $`\kappa>0`$, $`k\ge1`$, and $`x\in\mathbb F_p^*`$ have order at least $`\kappa n`$. There is $`\eta(\kappa,k)>0`$ with the following property at every sufficiently large prime. Suppose the ordinary binary sums of $`1,x,\ldots,x^{n-1}`$ take fewer than $`e^{\eta n}`$ values, and two distinct words have the same value. If their difference is supported on four disjoint ordered intervals of $`k`$ sites on one arithmetic progression, of any positive step $`v`$, the normalized difference has the following exact restrictions.

Remove its first occupied monomial and write the difference as $`W(T^v)`$, where

```math
          W(T)=A(T)+T^a B(T)+T^b C(T)+T^{b+e}D(T).                  \tag{1}
```

All four displayed groups are occupied; a collision using only three is already excluded at this exponent. Each profile has nonzero constant term, degree below $`k`$, and coefficients in $`\{-1,0,1\}`$. The four starts and ends refer to actual occupied sites on the progression, so $`a>\deg A`$, $`b>a+\deg B`$ and $`e>\deg C`$. Then

```math
   e-\deg C=a-\deg A,\qquad e+\deg D=a+\deg B.                    \tag{2}
```

Moreover, if $`J=\gcd(A,B,C,D)`$ is the monic common divisor, $`W/J`$ is reciprocal up to sign. Thus a mismatch of the two outer gaps, or of the two total widths in (2), already implies exponential growth at the original multiplier. When the four profiles are coprime the raw word itself must equal its signed reversal. The threshold in terms of $`k`$ is qualitative.

## The marked reciprocal unit

Let $`h=n^{-1}\ln|S_n(x)|`$. The every-prime inverse gives an algebraic unit $`\alpha`$ of degree $`O_\kappa(nh)`$ and logarithmic Mahler measure $`O_\kappa(h)`$ whose minimal polynomial vanishes at $`x`$ modulo $`p`$. The unit is nontorsion. Taking $`\eta`$ small makes it reciprocal by Smyth's bound. The norm of the word at $`\alpha`$, if nonzero, is divisible by $`p`$ but has logarithm at most $`\deg(\alpha)\ln(4k)+(n-1)\ln M(\alpha)<\ln p`$. Thus (1) vanishes at $`\beta=\alpha^v`$. The unit $`\beta`$ is reciprocal because an embedding sending $`\alpha`$ to $`\alpha^{-1}`$ also sends $`\beta`$ to $`\beta^{-1}`$. No nonempty proper subset of the four entire groups can sum to zero there. It would give $`\beta`$ a three-window relation and a uniform positive lower bound for $`\ln M(\alpha)`$ on its division line. [Every-prime inverse](how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier) · [Three windows on a common progression](what-one-binary-collision-in-three-short-intervals-forces.md#returning-to-the-original-finite-group-sum) · [Smyth's bound](https://doi.org/10.1112/blms/3.2.169).

We repeatedly use the fixed-curve estimate. For a fixed nonzero rational Laurent polynomial $`H(X,Y)`$, the nontorsion algebraic units $`z`$ satisfying $`H(z^v,z^{vt})=0`$ on a nonzero formal section $`H(T,T^t)`$ have a uniform positive lower bound on $`\ln M(z)`$, for all positive integers $`v`$ and all integers $`t`$. Negative $`t`$ use $`Y^{-1}`$ and $`t=0`$ is a fixed univariate section. There will be only finitely many such $`H`$ for fixed $`k`$. [Factorwise Mahler gap for fixed curve sections](../../solved-conjectures/research/lehmer-mahler-measure/a-factorwise-mahler-gap-for-every-fixed-curve-section.md).

## Restricting the four starts

Start with the character variables $`X,Y_2,Y_3,Y_4`$ of a four-dimensional torus, the Laurent polynomial $`F=A(X)+Y_2B(X)+Y_3C(X)+Y_4D(X)`$ and the section with exponents $`(1,a,b,b+e)`$. There are finitely many choices for the four profiles. The rank-one unlikely-intersection descent restricts to finitely many candidate connected subtori. At a terminal torus the restricted $`F`$ has a rational Laurent irreducible factor $`G`$ vanishing at the marked point, and $`G`$ is reciprocal up to a Laurent unit. Indeed the point also annihilates the inverse of $`G`$, by reciprocity of $`\beta`$. For intersections of different irreducible factors of $`F`$ and its inverse, the rank-one theorem gives a bounded nonzero character relation on the section. Restrict to the connected kernel of its primitive direction and continue. Each step reduces the dimension and the number of choices at the step is finite. The nonzero section (1) rules out identically zero restrictions. [Unlikely intersections, Amoroso–Leroux–Sombra, Theorem 3.1](https://www.maia.ub.edu/~sombra/publications/Surdetermine/SparsePolys.pdf#page=11) · [The finite descent for reciprocal factors](../../solved-conjectures/research/lehmer-mahler-measure/reciprocal-factors-in-finite-rank-torus-models-of-sparse-polynomials.md#specializing-at-a-reciprocal-point).

Write $`u`$ for the restricted exponent character of $`X`$, and $`u_i`$ for the start characters, with $`u_1=0`$. The exponent map on the section sends $`u`$ to one. In the rational character space put

```math
        L=\operatorname{span}_{\mathbb Q}\{u,\ \mathrm{supp}(G)-\mathrm{supp}(G)\}.
```

After multiplying by a monomial, $`G`$ is homogeneous of degree zero for the grading by characters modulo $`L`$. Each homogeneous component of $`F`$ is divisible by this shifted $`G`$, hence vanishes at the marked point. Each component comprises the entire profiles for a subset of the starts since all within-profile differences are multiples of $`u`$. No such component vanishes identically under specialization: the four groups specialize on disjoint exponent intervals. By exclusion of proper vanishing subsums, all $`u_i`$ belong to $`L`$. The images of the original torus characters span the terminal character space, so $`L`$ is that space.

Let $`s=\dim L-1`$. Project the polytopes modulo the line of $`u`$. The projected Newton polytope of $`G`$ is centrally symmetric of dimension $`s`$, hence has at least $`2s`$ vertices when $`s>0`$. The projected Newton polytope of $`F`$ is a Minkowski sum with this polytope as a summand, so it has at least as many vertices. All its vertices belong to the at most four projected starts. Therefore $`s\le2`$. When $`s\le1`$, the terminal torus has dimension at most two. The character $`u`$ is primitive since the section takes value one on it. Extending it to a fixed integral basis expresses (1) as a nonzero section $`H(T,T^t)`$ of a member of a finite list. This contradicts the fixed-curve gap at $`\alpha`$. Thus $`s=2`$.

In dimension two the projected polygons of $`G`$ and $`F`$ now both have exactly four vertices. The former is a parallelogram by central symmetry. The normal fan of a Minkowski sum refines the normal fan of its full-dimensional summand. Both polygons have four normal rays, hence the fans coincide. The latter polygon is also a parallelogram with the four projected starts as its vertices. One opposite-pair sum of starts therefore differs from the complementary sum by a rational multiple of $`u`$ in the terminal character space. The subtorus and starts came from a finite family; the multiple belongs to a fixed finite set. Applying the section makes it an integer. For sorted starts $`0,a,b,b+e`$, the three pair-sum differences have absolute values $`|a-e|`$, $`a+e`$, and $`2b+e-a`$. Each is at least $`|a-e|`$. Thus $`c=e-a`$ takes only finitely many integer values depending on $`k`$.

## Recovering the profiles from autocorrelation

Fix the profiles and a possible $`c`$. Form the Laurent polynomials

```math
 U(X,Y)=A(X)+YB(X),\qquad V(X,Y)=C(X)+YX^cD(X).
```

An upper $`\iota`$ denotes simultaneous inversion of all the displayed variables. The equality $`U(\beta,\beta^a)=-\beta^b V(\beta,\beta^a)`$ and its inverse-conjugate imply that

```math
                E(X,Y)=U U^\iota-V V^\iota
```

vanishes at $`(\beta,\beta^a)`$. If $`E`$ is nonzero and its section at $`a`$ is nonzero, the fixed-curve estimate again bounds $`\ln M(\alpha)`$ below. If $`E`$ is nonzero but $`E(T,T^a)`$ vanishes identically, at least two distinct exponent pairs of $`E`$ specialize to the same integer. This restricts $`a`$ to a finite list of slopes. Fixing any such $`a`$, the full word (1) is a nonzero section of a fixed curve in $`(T,T^b)`$, also excluded. Hence $`U U^\iota=V V^\iota`$ identically.

The coefficient of $`Y`$ in this identity is $`B A^\iota=X^c D C^\iota`$. Its lowest exponents are $`-\deg A`$ and $`c-\deg C`$; its highest exponents are $`\deg B`$ and $`c+\deg D`$. This proves both equalities (2), including the sharper bound $`|c|<k`$ in every surviving configuration.

In $`\mathbb Q(X)[Y,Y^{-1}]`$ the two linear polynomials $`U,V`$ are irreducible. Thus $`V`$ is associated either to $`U`$ or to $`U^\iota`$. In the first case $`V=L(X)U`$. The value of $`U`$ is nonzero by the proper-subsum exclusion, so $`1+\beta^b L(\beta)=0`$, a fixed-curve hit. A zero or pole of the fixed coefficient functions already gives a fixed univariate hit. The curve section cannot be identically zero, since it would make (1) identically zero. The second case is the only one that survives. Then

```math
       V=R(X)Y U^\iota,\qquad R R^\iota=1.
```

The polynomial $`F_1=U+ZV`$ therefore satisfies $`F_1=R(X)YZ F_1^\iota`$. Set $`F_0=F_1/J(X)`$. This Laurent polynomial and its inverse are primitive as polynomials in $`Y,Z`$ over $`\mathbb Q[X,X^{-1}]`$: their four coefficient profiles have greatest common divisor one up to Laurent units. Comparing contents in the equality for $`F_0`$ shows that $`R(X)J(X^{-1})/J(X)`$ is a Laurent unit, hence has the form $`\lambda X^m`$. Applying inversion twice gives $`\lambda^2=1`$. Specializing $`Y=T^a`$, $`Z=T^b`$ now proves that $`W/J`$ is reciprocal up to sign.

The result isolates a class of possible collisions for the original sum. It leaves the case of reciprocal four-block words and unrestricted higher-arity collisions open.

## More intervals and the number of possible placements

The character argument gives a restriction for any fixed number $`r\ge3`$ of occupied intervals of length at most $`k`$. Suppose the collision is primitive with respect to the intervals: no nonempty proper union of entire profiles already gives a collision at $`x`$. There is a fixed finite family of affine rational subspaces of the normalized start vector $`(m_2-m_1,\ldots,m_r-m_1)`$ of dimension at most $`\lfloor r/2\rfloor`$ that contains every such vector at sufficiently small $`h`$, independently of the prime and common stride. In particular, among normalized configurations of span at most $`N`$ there are at most $`O_{r,k}(N^{\lfloor r/2\rfloor})`$ possible vectors on such marks. This is one family for all primes and marks together.

Indeed the norm comparison now uses $`\ln(rk)`$, and a proper native vanishing subsum would reduce to the forbidden modular subsum. The same descent and the same quotient grading show that every restricted start lies in $`L`$. The centrally symmetric projection of the reciprocal factor has at most $`r`$ vertices, so $`s\le\lfloor r/2\rfloor`$. For each terminal character lattice extend $`u`$ to a fixed basis. The exponent map is specified by the value one on $`u`$ and by $`s`$ integers on its complement. The normalized starts are fixed affine integer functions of those $`s`$ integers. Only finitely many profiles and terminal subtori occur, giving the finite family. A rational affine subspace of dimension $`s`$ has at most $`(N+1)^s`$ integer points in $`[0,N]^{r-1}`$, by projection to a subset of $`s`$ independent coordinates. This proves the count. Low dimensions $`s\le1`$ can again be excluded by the fixed-curve estimate.

For even $`r=2s\ge4`$ the maximal-dimensional families obey a stronger restriction. If the normalized word divided by the common gcd of all its profiles is nonreciprocal up to sign, the placement vectors above lie in affine subspaces of dimension at most $`s-1`$. Thus there are $`O_{r,k}(N^{s-1})`$ such vectors. For $`r=4`$ lower-dimensional families have already been excluded entirely.

To verify this, consider a terminal torus of maximal dimension $`s+1`$, and extend the within-block character to a basis. Work over the coefficient field $`K=\mathbb Q(X)`$ in the remaining $`s`$ characters. All $`2s`$ projected starts are distinct vertices, so each vertex coefficient is one short profile multiplied by a power of $`X`$. Inversion on coefficients is $`X\mapsto X^{-1}`$. The projected polytope of the reciprocal factor has exactly $`2s`$ vertices and is an affine cross-polytope. Its normal fan equals that of the projected host since a proper refinement increases the number of full-dimensional cones. In dimension two the host is a parallelogram. In dimensions $`s\ge3`$ its corresponding edges are parallel to those of the cross-polytope, and closing vectors on triangular two-faces force the same length ratio on all corresponding edges. These faces connect all edges: at any vertex their incidence graph is the graph of its cross-polytope vertex figure, and the full edge graph is connected. Thus the projected host is a translate and dilation of the cross-polytope. [Polytope equality argument](../../solved-conjectures/research/lehmer-mahler-measure/reciprocal-factors-in-finite-rank-torus-models-of-sparse-polynomials.md#counting-vertices-at-equality).

Use this shape to pass to monomials along its independent directions. For $`s=2`$ the downstairs host has the form $`a+bY+cZ+dYZ`$. If $`ad=bc`$ it splits into two binomials, all of whose factors after monomial pullback over an algebraic closure of $`K`$ depend on one character each. This is incompatible with the full-dimensional common factor $`G`$: after extension of the coefficient field the absolute factors of $`G`$ are conjugate, hence have Newton polytopes equal up to translation. Localization from the rational Laurent ring to $`K`$ preserves irreducibility of $`G`$, which has positive projected dimension and is therefore primitive over the coefficient ring. Otherwise the bilinear form is absolutely irreducible. For $`s\ge3`$, first double the projected exponents by a squaring pullback if their center is half-integral. Center them, and take the $`s`$ independent opposite-vertex representatives as the downstairs characters. The downstairs host $`\sum_i(a_iY_i+b_i/Y_i)`$ is absolutely irreducible over an algebraic closure of $`K`$. As a quadratic in $`Y_1`$ its discriminant has simple zeros in $`Y_2`$, because the part in $`Y_3,\ldots,Y_s`$ is nonconstant. [Quadratic discriminant and finite torus maps](../../solved-conjectures/research/lehmer-mahler-measure/reciprocal-factors-in-finite-rank-torus-models-of-sparse-polynomials.md#inversion-at-the-last-hypersurface).

The host and its inverse share a geometric hypersurface component, by the common reciprocal factor. They continue to share one after a squaring pullback, and its image under the finite monomial map to the downstairs torus is a hypersurface. Irreducibility therefore makes the downstairs host and its inverse associates. The same conclusion holds after pulling back. For doubled exponents it descends as well: if a translated set of even exponent vectors is again a set of even exponent vectors, the translation vector is even. The scalar multiplier belongs to $`K`$ by comparison of any pair of corresponding coefficients. On dividing out the common short gcd as above, primitivity makes it a Laurent unit in $`X`$; applying inversion twice makes its scalar sign $`\pm1`$. Specializing all the variables yields a reciprocal normalized word. This proves the stricter dimension bound.
