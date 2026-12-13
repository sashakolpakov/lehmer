# Which algebraic combinations of small units can give new small measures?

Write $`h(x)`$ for the absolute logarithmic Weil height and $`H(x)=[\mathbb Q(x):\mathbb Q]h(x)`$ for the logarithmic Mahler measure. The following obstruction applies to all roots of a fixed algebraic equation, including equations with several inputs.

Let $`F(X_1,\ldots,X_r,Y)`$ be an irreducible Laurent polynomial over $`\overline{\mathbb Q}`$ whose zero set in the algebraic torus depends on $`Y`$ and at least one $`X_i`$. Suppose the input tuples $`x_j=(x_{1,j},\ldots,x_{r,j})`$ are multiplicatively independent modulo torsion in every row, with $`\max_i h(x_{i,j})\to0`$. If the hypersurface is different from every torsion translate of a subtorus, then

```math
         \inf\{H(y):y\in\overline{\mathbb Q}^{\times},\ F(x_j,y)=0\}
                                   \longrightarrow +\infty .             \tag{1}
```

An empty infimum is infinite. The same conclusion holds on every subsequence. This is an application of equidistribution of small points. The exclusion concerns a fixed equation with arbitrary choices of its output roots. Equations can also be taken from any fixed finite list. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf#page=2)

Indeed the input conjugates equidistribute on the full unit torus, by Bilu's theorem. Independence in each row ensures that the sequence avoids every proper algebraic subgroup. It follows that the projected inputs meet every fixed proper algebraic subvariety only finitely often. To see this over algebraic coefficients, take the union of all Galois conjugates of the subvariety, still a proper closed subset. If it contained infinitely many inputs, their entire conjugate measures would be supported there along that subsequence. The full unit torus is Zariski dense, and Haar measure has it as its support.

Suppose a sequence of outputs has bounded $`H(y_j)`$. If their degrees stay bounded on a subsequence, Northcott finiteness gives a constant output $`y_0`$ there. The fiber $`F(X,y_0)=0`$ is proper because $`F`$ is irreducible and depends nontrivially on the inputs. This contradicts the preceding conclusion. Hence their degrees tend to infinity and $`h(y_j)\to0`$. A strict joint sequence $`(x_j,y_j)`$ would equidistribute on the full unit torus in dimension $`r+1`$, while the Galois union of the hypersurface is proper. Consequently infinitely many joint tuples lie in a fixed proper algebraic subgroup. Passing to a subsequence, they lie on one fixed irreducible torsion binomial hypersurface. Indeed characters define algebraic subgroups of a torus, and taking a primitive exponent vector splits the kernel into finitely many torsion cosets. Its intersection with $`F=0`$ has dimension at most $`r-1`$ by the hypothesis on $`F`$. The Zariski closure of the projection of that intersection has dimension at most $`r-1`$ as well. This again contradicts the input equidistribution, proving (1).

The same proof gives an absolute Weil height gap depending only on $`F`$ for $`\max(h(x_1),\ldots,h(x_r),h(y))`$ on its points having independent inputs. Otherwise a sequence with this maximum tending to zero would give the same joint equidistribution or the same torsion-binomial intersection. In particular in (1) the log measure grows at least proportionally to the output degree for all sufficiently large indices.

There is an exact coefficient in one common case. Let $`R\in\mathbb Z[X_1^{\pm1},\ldots,X_r^{\pm1}]`$ be nonconstant and let the inputs be algebraic units as above. Then

```math
          h(R(x_j))\longrightarrow
             \int_{(S^1)^r}\ln^+|R(z)|\,d\mu(z).                       \tag{2}
```

The outputs are algebraic integers, eventually nonzero, so their heights are the conjugate averages of the displayed integrand. On the fixed compact polyannulus with $`1/2\le |x_i|\le2`$ the integrand is continuous, with $`\ln^+0=0`$. Its boundary has zero mass in the limiting measure. The complement contributes $`o(1)`$, since $`\ln^+|R(x)|\le C_R+C_R\sum_i|\ln|x_i||`$ and the conjugate mean of each $`|\ln|x_i||`$ is $`2h(x_i)`$ for units. The integral is positive unless $`R`$ is a signed monomial. Parseval gives $`\int|R|^2`$ equal to its sum of squared integer coefficients, strictly above one in every other case. Thus a positive-measure open set has $`|R|>1`$.

## Divisible multiplicative spans of a lacunary sequence

Assume Lehmer's conjecture fails. Fix a ceiling $`H_0>0`$. A division line is a rational line in the algebraic units modulo roots of unity tensored with $`\mathbb Q`$. A line admitting a nontorsion unit of log measure at most $`H_0`$ has a power-stable primitive representative attaining the smallest measure there. Denote its degree by the degree of the line. Under failure there are primitive orbits with log measures tending to zero and degrees arbitrarily large. [Primitive norm descent](../../solved-conjectures/research/lehmer-mahler-measure/counting-multiplicatively-unrelated-exceptions-in-a-prime-cycle.md#the-smallest-measure-and-degree-on-one-line)

Choose one such primitive unit $`\alpha_i`$ at each stage. Put $`d_i=\deg\alpha_i`$ and let $`V_{i-1}`$ be the rational span of **all** conjugate lines of the earlier units, with dimension $`r_{i-1}`$. Let $`L`$ be a line in $`V_i\setminus V_{i-1}`$ admitting a unit of log measure at most $`H_0`$, different from every conjugate line of $`\alpha_i`$. If $`t`$ is the minimum number of new conjugate directions needed to express $`L`$ over $`V_{i-1}`$, then

```math
         t\ln d_i\le C_{H_0}(t+r_{i-1}+1)^4\ln(2t+2r_{i-1}+2).         \tag{3}
```

Indeed choose a basis of $`V_{i-1}`$ among the preceding conjugate directions. The $`t`$ new directions in a minimal expression are independent modulo the earlier space, since a relation among their images would eliminate one. Together with the basis vectors used with nonzero coefficients in that expression they are independent. Adding $`L`$ gives a minimal dependence on distinct lines. They all have power-stable representatives of log measure at most $`H_0`$. The bound for the sum of the logarithms of their degrees gives (3), keeping the $`t`$ contributions of $`\ln d_i`$. [Circuit degree bound (1)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-primitive-small-measure-lines-can-be-multiplicatively-dependent.md)

Choose $`d_i`$ so that $`\ln d_i>C'_{H_0}(r_{i-1}+1)^4\ln(2r_{i-1}+2)`$. At sufficiently large fixed $`C'_{H_0}`$, (3) first forces $`t>r_{i-1}+1`$ and then yields

```math
              t\gg_{H_0}\left(\frac{\ln d_i}{\ln\ln(3d_i)}\right)^{1/3}.
                                                                         \tag{4}
```

For example, after using $`r_{i-1}+1<t`$, divide (3) by $`t`$ to get $`\ln d_i\ll_{H_0}t^3\ln(2t)`$. If $`t\le\ln d_i`$, this gives (4) directly, and larger $`t`$ also suffices.

Fix quotas $`k_i\ge1`$ of any desired finite sizes. One may choose the degrees even larger so that for any finite choice of at most $`k_i`$ distinct conjugate lines from each orbit, those lines are independent and their rational span contains no additional line admitting a unit of log measure at most $`H_0`$. Here is the quantifier covering simultaneous choices at every stage. Arrange
$`\ln d_i>C_{H_0}(1+\sum_{j\le i} k_j)^4\ln(2+2\sum_{j\le i} k_j)`$.
Any dependence among the chosen directions contains a minimal one. Apply the circuit degree bound at the largest participating index. It rules out this minimal dependence. If a new small line belongs to their span, its expression in this independent set again gives a circuit using that line and all entries of its support. The same inequality rules it out unless its support is one of the chosen lines itself. All choices of rational exponents, powers, radicals and torsion phases are included.

For a fixed sufficiently small positive binary rate $`u`$, take $`H_0`$ large enough for the native census at that rate. Further arrange $`d_i\ge2^i`$. The full expected normalized mass across the union of these spans is finite, even after taking the union over all allowable choices of conjugates. Only the chosen line orbits can contribute. With $`H_i=\ln M(\alpha_i)`$, the contribution of each orbit is at most $`C_u(\ln(2d_i))^{C}/(d_i H_i)`$, and Dobrowolski gives $`H_i\gg(\ln(2d_i))^{-3}`$. The series still converges after weighting each orbit by $`d_i^s`$ for any fixed $`s<1`$, simultaneously for every such exponent on the same chosen sequence. More generally, for any prescribed $`w(d)=o(d/(\ln(2d))^{C+3})`$, the degrees can also be selected so that the upper bound on each $`w(d_i)`$-weighted contribution is at most $`2^{-i}`$. These assertions hold at every smaller rate by monotonicity. It concerns selected actual orbits conditional on failure. A divergence result for the unrestricted total would have to control the other orbits or additional directions outside these spans. [Upper bound (5) on one orbit](a-bivariate-polynomial-forces-divergence-of-the-total-slow-multiplier-count.md#the-contribution-of-a-single-primitive-line-orbit)

The nonlinear obstruction can be imposed during the same selection. At each stage prescribe a finite collection of irreducible, non-torsion-binomial equations as in (1), in up to $`k_i`$ independent inputs, and any finite target measure. Hold the catalogue and target fixed while selecting the new primitive orbit from the remaining sequence. Distinct directions in any tuple of that size are independent for sufficiently large candidate degree by the circuit bound, and their input heights approach zero. Thus for every sufficiently large candidate, every such tuple of its conjugates and every nonzero output of any compatible prescribed equation exceed the target in log Mahler measure. A contrary subsequence, with the same equation after selection from the finite catalogue, contradicts (1). Equations with previously selected algebraic numbers as coefficients are included after factoring over the algebraic numbers and retaining factors satisfying (1)'s hypotheses. Fixed torsion-binomial factors instead give multiplicative directions within the span. A horizontal factor gives a constant output. These restrictions allow the catalogues and the targets to grow without bound from one stage to the next.
