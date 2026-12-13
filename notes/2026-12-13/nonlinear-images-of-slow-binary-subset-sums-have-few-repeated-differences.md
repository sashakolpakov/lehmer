# Nonlinear images of slow binary subset sums have few repeated differences

At $`n=\lceil\log_2p\rceil`$ let $`A`$ be the set of distinct binary subset sums of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. Suppose $`x`$ is a reduction of a nontorsion algebraic unit $`\alpha`$ of degree $`d`$ and logarithmic Mahler measure $`H`$, where

```math
                  H\to0,\qquad d\ln(2n)=o(V),\qquad V=nH .
```

Write $`Y=|A|`$. Uniformly over all such sources, $`\ln Y=(1+o(1))V`$. Given any fixed $`k`$, allow **any** nonconstant rational function $`f`$ over $`\mathbb F_p`$ of degree at most $`k`$ other than an affine polynomial. Omit its poles from $`A`$. Then, uniformly over the coefficients and every $`t\ne0`$,

```math
              \#\{(a,b)\in A^2:f(a)-f(b)=t\}\le \exp(o_k(V)).                     \tag{1}
```

Consequently, for every nonempty $`B\subseteq\mathbb F_p`$,

```math
              |f(A)+B|\ge e^{-o_k(V)}Y\min(|B|,Y).                      \tag{2}
```

For example $`A+A`$ has $`Y^{1+o(1)}`$ values, whereas both $`A+\{a^2:a\in A\}`$ and $`\{1/a:a\in A,\ a\ne0\}+A`$ have $`Y^{2-o(1)}`$ values. The estimates allow the map to be chosen after seeing the prime and the full binary cube. The hypotheses apply to arbitrarily large scalar reductions of any hypothetical sequence of units with $`H\to0`$, by choosing primes sufficiently large for each unit. They leave open whether such a sequence exists.

## Integral lifts and small divisors

Use the power order of $`K=\mathbb Q(\alpha)`$. Choose a prime of the full ring of integers over the given reduction of the order. Binary endpoints have a unique native lift among the binary sums at $`\alpha`$. Indeed, at each embedding $`\sigma`$ a lift has modulus at most $`U_\sigma=n\max(1,|\sigma\alpha|)^{n-1}`$. Here $`\sum_\sigma\ln U_\sigma=V+o(V)`$ with complex embeddings counted twice. A nonzero difference has absolute norm below $`p`$, since $`V=o(\ln p)`$. The native fair collision bound and the archimedean upper bound then give the stated size of $`A`$. The same upper bound applies to integer sums or differences of any fixed number of endpoints. In detail, the box $`|\sigma z|\le C U_\sigma`$ has at most $`\exp(V+o(V))`$ integral points. Subdivide each real interval and complex disk by a common linear factor $`D=C'\exp(\sum_\sigma\ln U_\sigma/d)`$. Two points in one product cell have difference of absolute norm less than one for large enough $`C'`$. There are at most $`O(D)^d`$ cells. [Binary collision and support bounds](the-precision-of-polynomial-evaluation-on-the-original-prime-powers.md#the-size-of-a-small-prime-ball-at-a-fixed-unit)

We use the following divisor count also in fields $`E/K`$ of bounded relative degree. Write $`D_E=[E:\mathbb Q]`$. If an integral ideal $`\mathfrak m`$ has norm at most $`e^{O_k(V)}`$, it has $`\exp(o_k(V))`$ divisors. The same estimate counts nonzero $`z\in E`$ of degree-weighted height $`D_E h(z)\le O_k(V)`$ whose reduced numerator and denominator ideals both divide $`\mathfrak m`$. Indeed, split prime ideals at norm $`s=\sqrt{V/(D_E\ln(2+V+D_E))}\to\infty`$. There are at most $`D_E s`$ small prime ideals and every exponent is $`O_k(V)`$. The sum of the large-prime exponents is $`O_k(V/\ln s)`$. For a prescribed principal fractional ideal its possible generators in the given height range have quotient units with archimedean log coordinates bounded by $`O_k(V)`$. The logarithms of distinct units modulo torsion have maximum-coordinate separation $`\gg 1/D_E^2`$ by Dobrowolski and bounded-degree finiteness. Packing and the bound $`|\mu(E)|\le2D_E^2`$ cost $`\exp(O_k(D_E\ln(2+V+D_E)))=\exp(o_k(V))`$. Here $`\mu(E)`$ denotes the roots of unity. [Uniform divisor and unit count](three-independent-smoothed-phase-records-at-the-original-width.md#a-bounded-height-product-estimate-uniform-in-the-extra-coordinate) · [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

## Polynomial images

Suppose first that $`f`$ is a polynomial of degree $`j`$ with $`2\le j\le k`$. For all pairs in (1) form a matrix with columns $`a^\ell-b^\ell`$, $`1\le\ell\le j`$. Its modular column span contains the constant vector one, using the nonconstant coefficients of $`f/t`$. If there are any pairs its rank $`r`$ is positive. Choose a basis of columns and $`r`$ rows giving a nonzero minor there. Replace the entries by their native values and write $`D`$ for this determinant. Cramer's rule on these rows supplies an integral polynomial $`G`$ of degree at most $`j`$ whose coefficients are determinants, such that $`G(u)-G(v)=D`$ after reduction for **every** pair of lifts $`u,v`$. This identity holds on all rows modulo $`p`$ because the selected columns are a basis and the target vector is in their span.

The identity holds for every pair over $`K`$ as well. Each discrepancy is an algebraic integer, bounded at $`\sigma`$ by $`C_k U_\sigma^{C_k}`$ by the determinant expansion. Hence its absolute norm is below $`p`$ unless the discrepancy is zero. Also $`D\ne0`$ and its norm is at most $`e^{O_k(V)}`$. Now $`u-v`$ divides $`G(u)-G(v)=D`$ in the ring of integers and has degree-weighted height $`O(V)`$. The divisor count leaves only $`e^{o_k(V)}`$ choices for this difference. At each of their nonzero residue values $`\delta`$, the original polynomial equation $`f(b+\delta)-f(b)=t`$ has at most $`j-1`$ roots, since its leading coefficient in degree $`j-1`$ is nonzero for $`p>k`$. This proves (1) for polynomials.

For (2), fix any allowed $`f`$ and count two representations of $`f(a)+b`$ with $`a\in A`$ and $`b\in B`$. Equal values of $`b`$ cost at most $`kY|B|`$, since a nonconstant rational function of this degree takes each value at most $`k`$ times. Unequal values cost at most $`e^{o_k(V)}|B|^2`$ by (1). Cauchy–Schwarz with at least $`(Y-k)|B|`$ inputs proves (2).

Affine functions do have heavily repeated differences. For $`f(a)=ua+v`$ with $`u\ne0`$, the nonzero difference $`u x^{n-1}`$ occurs at least $`|S_{n-1}(x)|\ge Y/2`$ times by adjoining the last bit. Consequently, within bounded degree, affine functions are exactly those having any nonzero difference with at least $`Y^\epsilon`$ representations, for every fixed $`0<\epsilon<1`$ and sufficiently large marks.

The same count applies to fair input words when their endpoint masses differ. Write $`\mu`$ for the endpoint law. Its largest atom is at most $`e^{-V+o(V)}`$ by the native peak bound. If $`f`$ has poles condition on avoiding them, which removes only $`e^{-V+o(V)}`$ mass. For $`Z`$ independent of $`f(S)`$, $`S\sim\mu`$, write $`\mathop{\rm Col}(Z)=\Pr(Z=Z')`$ using an independent copy. The equal-$`Z`$ term and the nonzero differences in (1) give

```math
         \mathop{\rm Col}(f(S)+Z)
          \le k e^{-V+o(V)}\mathop{\rm Col}(Z)+e^{-2V+o(V)}.
```

In particular $`-\ln\mathop{\rm Col}(f(S)+S')=(2+o(1))V`$ for an independent ordinary fair sum $`S'`$. The reverse bound on the exponent follows from the support size $`Y^2`$. A single nonlinear transformation thus permits addition to retain the full two-word collision exponent.

There is also an explicit range of growing degrees in the polynomial case. Let $`K_0\ge2`$ be an integer upper bound on the degree, possibly depending on the mark, with

```math
    K_0^2 H=o(1),\qquad
    K_0^2=o\!\left(\ln\frac{V}{d\ln(2n)}\right).
```

Then (1) and (2) hold for every polynomial of degree from two through $`K_0`$, with loss $`e^{o(V)}`$ uniform throughout this range. Indeed the lifted determinant has absolute log norm at most $`O(K_0^2(V+d\ln(2n))+dK_0\ln(2K_0))=O(K_0^2V)`$. This bound also holds for the discrepancies by using the augmented minors with the constant column. It is $`o(\ln p)`$. Split the prime ideals dividing $`D`$ at $`s=\sqrt{V/(d\ln(2n))}`$. The small ones cost $`O(ds\ln(2+K_0^2V))=o(V)`$ in log divisor count, and the large ones cost $`O(K_0^2V/\ln s)=o(V)`$. The heights of the candidate input differences remain $`O(V/d)`$, so the cost for units is unchanged. The factor $`K_0-1`$ in the final count has log $`o(V)`$.

## Lifting a bounded system of coefficient equations

For the case of a rational function with a nonconstant denominator, we record the coefficient-lifting argument. Consider a bounded number of equations and nonvanishing tests in a bounded number of variables, of bounded degree. Their coefficients in $`K`$ are integral at the chosen place over $`p`$ and have absolute logarithmic height at most $`C V/d`$. All bounds here are fixed except $`V,d,p`$. If the system has a solution in the algebraic closure of the residue field, it has a solution in a field $`E/K`$ of bounded degree with coordinate heights $`O(V/d)`$. This conclusion concerns solutions to the same system over characteristic zero.

Here are elimination details for this bounded-complexity assertion. Combine all nonvanishing tests into one by multiplication. Eliminate the last variable, regarding the others as parameters. Branch on the degrees of all equations and of the nonvanishing polynomial $`J`$ after parameter substitution, including identically zero as a separate case. These branches use coefficient equations and nonvanishing tests. If every equation is identically zero, existence amounts to $`J`$ being nonzero as a polynomial. Otherwise compute the gcd of the nonzero equations in the last variable by successive pseudo-remainders, branching on actual degrees after each division. The gcd is recovered up to a nonzero scalar on the branch by recording that the leading coefficients used are nonzero. A nonconstant gcd $`D`$ has a root where $`J`$ is nonzero exactly when it fails to divide $`J^{\deg D}`$. Test the remainder by the same procedure. A nonzero constant gcd allows no root. This eliminates one variable on finitely many branches by addition, subtraction and multiplication. The degrees, coefficient-operation counts and numbers of tests at the lower level are bounded in terms of the original complexity. Repeat, picking branches which succeed at the residue solution.

At the base of this elimination every constant involved has height $`O(V/d)`$ by the elementary height inequalities. A nonzero integral-at-the-place constant with zero reduction would have degree-weighted height at least $`\ln p`$, which exceeds $`O(V)`$. Consequently the chosen branches succeed over $`K`$. Back-substitute in the reverse order. In the free-variable case choose a nonroot of $`J`$ among the integers from zero to its degree inclusive. In the gcd case adjoin a root where $`J`$ is nonzero. The degrees of these extensions are bounded. The local polynomial root bound and the product formula bound the root height by the sum of the heights of its boundedly many coefficients plus a bounded constant. The coefficients are polynomials in earlier coordinates with a bounded number of terms and operations, hence all new heights are again $`O(V/d)`$. This proves the assertion.

## Rational functions with poles

Normalize $`f`$ by dividing by $`t`$ so that the requested difference is one. Write its numerator and denominator degrees as $`e,b`$, with $`b\ge1`$, in lowest terms. Introduce unknown polynomial coefficients $`P,Q`$ of the same degrees. For each observed ordered pair take its native lifts $`u,v`$ and impose

```math
      P(u)Q(v)-P(v)Q(u)=Q(u)Q(v).
```

There are only boundedly many distinct monomials in the unknowns. Keep a basis over $`K`$ of the coefficient rows of these equations. A characteristic-zero solution to that basis satisfies them all. Require the two leading coefficients and the resultant of $`P,Q`$ to be nonzero. The modular coefficients of the normalized original function meet all of the selected tests. Their defining equations over $`K`$ have coefficients integral at the prime and heights $`O_k(V/d)`$ by the endpoint bounds. The lifting argument gives $`P,Q`$ over a bounded extension $`E/K`$ with coefficient heights $`O_k(V/d)`$, satisfying the native equations. If $`Q(u)=0`$ then $`Q(v)=0`$ by coprimality, costing at most $`b^2`$ pairs. All others satisfy $`P(u)/Q(u)-P(v)/Q(v)=1`$ over $`E`$.

For the remaining pairs write $`r=Q(u)/Q(v)`$. There are only $`\exp(o_k(V))`$ possible values of $`r`$. To see this write $`S`$ for the nonzero resultant of $`P,Q`$. At each finite prime ideal $`\mathfrak l`$ of $`E`$, let $`m_{\mathfrak l}`$ be the minimum of zero and the valuations of all nonzero coefficients. Scale both polynomials locally by a uniformizer to the power $`-m_{\mathfrak l}`$, giving integral polynomials $`P',Q'`$ with resultant of valuation

```math
            a_{\mathfrak l}={\rm ord}_{\mathfrak l}(S)
                                            -(e+b)m_{\mathfrak l}\ge0 .
```

For each integral input $`z`$ the minimum valuation of $`P'(z),Q'(z)`$ is at most $`a_{\mathfrak l}`$ by the integral resultant identity. The pole valuation of the quotient $`P'(z)/Q'(z)`$, namely $`\max(0,-{\rm ord}_{\mathfrak l}(P'(z)/Q'(z)))`$, equals the valuation of $`Q'(z)`$ minus that minimum, with value zero when the quotient is zero. Two quotients differing by one have the same pole valuation. Thus $`|{\rm ord}_{\mathfrak l}(r)|\le a_{\mathfrak l}`$. The ideal with these exponents has log norm $`O_k(V)`$: the positive valuations of $`S`$ sum with log-norm weights to at most $`D_E h(S)=O_k(V)`$, and the negative coefficient valuations cost at most the sum of the degree-weighted coefficient heights. Also $`D_E h(r)=O_k(V)`$ by evaluation and the quotient height bound. The divisor count proves the assertion.

For fixed $`r\ne0`$ consider the irreducible plane curve which is the closure over $`\overline E`$ of $`z\mapsto(Q(z),P(z))`$. Its degree is at most $`k`$ by intersection with a generic line. Since $`Q`$ is nonconstant, every parameter fiber has at most $`b`$ elements. Equivalently the parametrization is finite onto its image because $`z`$ is integral over $`\overline E[Q(z)]`$. Our pair equations send one point of this curve to another by the map

```math
                        (U,W)\longmapsto (rU,rW+rU).
```

The curve cannot be invariant. Otherwise its irreducible equation would be multiplied by a scalar under this invertible linear substitution. Each nonzero homogeneous part would itself be an eigenvector of $`(U,W)\mapsto(U,W+U)`$ after removing its degree-dependent scalar $`r^j`$. Comparing the highest power of $`W`$ forces the shear eigenvalue to be one. Comparing the next coefficient then forces the degree in $`W`$ to be zero in characteristic zero. The full equation would depend only on $`U`$, impossible for nonconstant $`Q`$. Bézout now gives at most $`k^2`$ intersection points, hence at most $`k^2b^2`$ parameter pairs at this $`r`$. Summing proves (1). [Plane Bézout theorem, Theorem 1.18](https://www.cse.iitk.ac.in/users/nitin/courses/Elliptic-curves-Milne.pdf#page=21)
