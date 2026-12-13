# How many pairs of binary subset sums can lie on a plane curve

Let $`n=\lceil\log_2p\rceil`$, let $`x\in\mathbb F_p^\times`$ be a reduction of a nontorsion algebraic unit $`\alpha`$ of degree $`d`$, and put $`H=\ln M(\alpha)`$, $`V=nH`$. Write $`A_m`$ for the binary subset sums of $`1,x,\ldots,x^{m-1}`$ in $`\mathbb F_p`$, and $`A=A_n`$. Suppose $`H\to0`$ and $`d\ln(2n)=o(V)`$. For every fixed integer $`k\ge1`$, uniformly in **all** absolutely irreducible plane curves $`C`$ of total degree $`k`$ over this prime field,

```math
                  |C(\mathbb F_p)\cap(A\times A)|
                         \le \exp[(1/k+o_k(1))V].                       \tag{1}
```

For the largest such intersection the coefficient $`1/k`$ is sharp at each mark in the sequence. In fact there is a translate $`Y=X^k+c`$ attaining $`\exp[(1/k+o_k(1))V]`$ points, and the same holds with $`X^k`$ replaced by any fixed degree-$`k`$ integer polynomial. As $`\ln|A|=(1+o(1))V`$, the largest intersection is $`|A|^{1/k+o_k(1)}`$. A curve irreducible over $`\mathbb F_p`$ which splits geometrically has only $`O_k(1)`$ rational points. Indeed a rational point on a geometric component lies on all its Frobenius conjugates, and distinct components have at most the product of their degrees many common points by Bézout.

This applies conditionally in every signature if small units exist. It constrains the arrangements of **distinct endpoints** of their prime cubes. The growth exponent of those cubes relative to $`p`$ can still approach zero in this argument. The proof uses the integral determinant method for curves, keeping the errors uniform as the number field changes. [Heath-Brown, *The density of rational points on curves and surfaces*](https://ora.ox.ac.uk/objects/uuid%3A61776df1-3232-4fdc-87de-f3c01f6bce3f) · [Paredes and Sasyk, bounds over global fields](https://arxiv.org/abs/2101.12174)

## Lifting a curve with unknown modular coefficients

Put $`K=\mathbb Q(\alpha)`$ and $`R_\sigma=n\max(1,|\sigma\alpha|)^{n-1}`$ for its embeddings, counting both members of a complex pair. Native binary sums $`u`$ satisfy $`|\sigma u|\le R_\sigma`$, with

```math
           B=\sum_\sigma\ln R_\sigma=(n-1)H+d\ln n=V+o(V).
```

Choose a place of $`K`$ above the given reduction on $`\mathbb Z[\alpha]`$. Distinct native endpoints have distinct residues by the integral norm bound $`\exp(B+d\ln2)<p`$ for nonzero differences. Here $`V=o(\ln p)`$. Take the native lift of each point of $`C\cap A^2`$, writing its coordinates $`(u,v)`$. Suppose the point count exceeds $`k^2`$. On the prime points, the evaluation matrix of all $`s=\binom{k+2}2`$ monomials of degree at most $`k`$ has rank exactly $`s-1`$. Every polynomial in its kernel is divisible by the equation of $`C`$, by Bézout, and the degree bound makes the kernel one-dimensional.

Choose $`s-1`$ rows that retain this rank modulo the place. Their native signed maximal minors are coefficients of an integral polynomial $`F(X,Y)`$ over $`K`$. At least one coefficient is a unit at the place, and its nonzero reduction is an equation of $`C`$ up to a scalar. For each lifted point $`F(u,v)`$ reduces to zero. Its absolute value at any embedding is at most $`s!R_\sigma^{ks}`$ by the determinant expansion. Its absolute norm, if nonzero, would be at most $`\exp(O_k(B+d))<p`$. Thus every lifted point satisfies $`F=0`$ in $`K`$.

The homogenization of $`F`$ in degree $`k`$ is geometrically irreducible. Otherwise pass to a finite splitting field for two positive-degree homogeneous factors and extend the place. Over its discrete valuation ring, scale each factor to have integral coefficients and a unit coefficient. The product still has a unit coefficient because its reduction is the product of two nonzero polynomials. The remaining scalar is a local unit by the primitivity of $`F`$ there. Reducing gives a factorization in the residue field into homogeneous factors of the same positive degrees. This contradicts absolute irreducibility of the projective closure of $`C`$. In particular $`F`$ itself has total degree $`k`$ and is absolutely irreducible. At most $`k(k-1)`$ of the lifted points are singular by intersecting with any nonzero partial derivative, using characteristic zero.

## Residue classes at auxiliary rational primes

For each remaining point choose a nonzero partial derivative $`F_X(u,v)`$ or $`F_Y(u,v)`$. The selected derivative is an algebraic integer whose nonzero absolute norm is at most $`\exp(O_k(V))`$ by the same coefficient bounds. Assign to this point a rational prime $`\ell\le V^3`$ which does not divide that norm. Such a prime exists for large $`V`$ by the prime number theorem, since only $`O_k(V)`$ distinct rational primes can divide the norm. Group the points by their assigned prime and coordinate derivative. There are $`O(V^3)`$ groups.

Fix $`\epsilon>0`$ and, in each group, take the least positive integer $`b`$ with

```math
     \ln N((\ell^b))=bd\ln\ell\ \ge\ (1/k+\epsilon)V .
```

This log norm is at most $`(1/k+\epsilon)V+o(V)`$, since $`d\ln V=o(V)`$. The derivative is invertible at **every** prime ideal above $`\ell`$. At a prime ideal $`\mathfrak l`$ with residue cardinality $`q`$, there are at most $`kq`$ smooth residue pairs with the chosen derivative nonzero. For instance if the $`Y`$ derivative is chosen, each $`X`$ has at most $`k`$ such roots. Fibers where the $`Y`$ polynomial is identically zero have none with nonzero derivative. From each pair modulo $`\mathfrak l^a`$ there are exactly $`q`$ solution lifts modulo $`\mathfrak l^{a+1}`$, since each lift of $`X`$ fixes $`Y`$ in that next residue digit by the invertible derivative. Apply this through $`a=b\,\mathop{\rm ord}_{\mathfrak l}(\ell)`$. Chinese remaindering bounds the total number of pair classes modulo $`(\ell^b)`$ in this group by $`k^d N((\ell^b))`$. The argument includes ramified auxiliary primes.

## Vanishing of a determinant in each class

Use any graded monomial order and let $`X^iY^j`$ be the leading monomial of $`F`$, with $`i+j=k`$. Fix a large integer $`D\ge k`$. Let $`\mathcal M`$ consist of the monomials of total degree at most $`D`$ which are not multiples of $`X^iY^j`$. At each degree $`a\ge k`$ there are exactly $`k`$ of them, so their count $`m`$ and the sum $`S`$ of their degrees satisfy

```math
           m=kD+O_k(1),\qquad S=kD^2/2+O_k(D),\qquad
               \frac{2S}{m(m-1)}\longrightarrow 1/k .
```

Take any $`m`$ points of the same pair class and form the $`m`$-by-$`m`$ determinant $`\Delta`$ evaluating $`\mathcal M`$ there. Its absolute norm is at most $`(m!)^d e^{S B}`$ if nonzero. On the other hand,

```math
                     \Delta\in(\ell^b)^{m(m-1)/2}.                     \tag{2}
```

For a proof choose the $`Y`$ derivative, interchanging coordinates if required. Complete at any $`\mathfrak l\mid\ell`$ and center the coordinates at one point $`(u_0,v_0)`$ in the class. Write $`z=X-u_0`$. The implicit equation $`F(u_0+z,v_0+w)=0`$ has a unique formal solution $`w(z)`$ with integral coefficients and zero constant term. Recursively each new coefficient is determined by division by the unit $`F_Y(u_0,v_0)`$. At any other point of the class, $`z`$ has valuation at least $`a=b\,\mathop{\rm ord}_{\mathfrak l}(\ell)`$. The series converges there to $`Y-v_0`$, since two roots in the same residue class have difference times a unit equal to zero by factoring the difference of their polynomial values. Each evaluated monomial is thus the value of an integral power series in $`z`$. Expanding the determinant by multilinearity in these series, only distinct powers $`z^{j_1},\ldots,z^{j_m}`$ contribute. Their exponents sum to at least $`m(m-1)/2`$. Every term has valuation at least $`a m(m-1)/2`$. Passage from truncations to the convergent series proves (2) at this prime ideal, and doing this at all the prime ideals proves (2) in the full ring of integers.

Choose $`D=D(k,\epsilon)`$ with $`2S/[m(m-1)]<1/k+\epsilon/2`$. The norm lower bound in (2) now exceeds the upper bound for any nonzero determinant, since $`B=V+o(V)`$ and $`d=o(V)`$. Thus the evaluations have rank less than $`m`$ in this class. The same is automatic if fewer than $`m`$ points occur. There is a nonzero polynomial over $`K`$ supported on $`\mathcal M`$ which vanishes on all these points. Its leading monomial is not divisible by the leading monomial of $`F`$, so $`F`$ does not divide it. Bézout bounds the class size by $`kD`$. Multiplying by the class and group counts and allowing for the singular points gives an upper exponent $`1/k+\epsilon+o_{k,\epsilon}(1)`$. Taking arbitrary positive $`\epsilon`$ proves the uniform assertion (1).

## Translates attaining the exponent

Fix a degree-$`k`$ integer polynomial $`f`$ and put $`m=\lfloor n/k\rfloor`$. The native fair binary collision bound at this width gives $`|A_m|\ge\exp[(1-o(1))V/k]`$, and at the full width gives $`|A|\ge\exp[(1-o(1))V]`$, since all native binary comparisons transfer by the earlier norm estimate. Indeed the native finite-width lower bound on the negative log collision probability per digit is $`H-O(H^3)`$ uniformly across signatures. [Native fair-collision estimate](../../solved-conjectures/research/lehmer-mahler-measure/biased-binary-differences-and-the-largest-polynomial-residue-class.md)

For native endpoints $`u`$ at width $`m`$ and $`v`$ at width $`n`$, the values $`v-f(u)`$ are algebraic integers. At each embedding they lie in the disk or real interval of radius $`R'_\sigma=C_f n^k\max(1,|\sigma\alpha|)^n`$. Write $`B'=\sum_\sigma\ln R'_\sigma=V+o(V)`$. This box contains at most $`\exp[B'+O(d)]`$ algebraic integers, uniformly in the field. To see this partition each real coordinate of every real or complex embedding representative into intervals of length $`R'_\sigma e^{-B'/d}/3`$. Two entries in the same product cell would have difference of absolute field norm less than one. There are at most $`(1+6e^{B'/d})^d`$ cells. This also gives $`|A|\le\exp[V+o(V)]`$ using the original box.

Consequently the $`|A_m||A|`$ ordered pairs occupy at most $`\exp[V+o(V)]`$ distinct residue values of $`v-f(u)`$, even after allowing any further identifications on reduction. One $`c`$ occurs for at least $`\exp[V/k-o(V)]`$ distinct pairs. For large $`p`$ the graph $`Y=f(X)+c`$ is absolutely irreducible of degree $`k`$. This proves the matching lower bound and (1) shows it is optimal. Individual translates can have many fewer pairs.

## A growing degree cutoff

The coefficient of $`V/k`$ is also uniform for growing curve degrees. Allow any integer $`k=k(n)\ge1`$ with

```math
                 k^3 H=o(1),\qquad k d\ln(2n)=o(V).
```

Then the upper bound in (1) is $`\exp[(1+o(1))V/k]`$. If $`k^2d\ln(2n)=o(V)`$, some translate $`Y=X^k+c`$ also attains $`\exp[(1+o(1))V/k]`$. In particular the stated growing-degree range includes a sequence tending to infinity whenever $`H\to0`$ and $`d\ln(2n)=o(V)`$.

To check the errors, $`k\le n`$ for large marks and $`V/k\gg\ln(2n)`$. The native cofactor evaluations above have log norms bounded by $`ks B+d\ln(s!)=O(k^3 V)`$, which is $`o(\ln p)`$. The derivative norm obeys the same estimate after an extra $`d\ln k`$. Thus some prime $`\ell\le n^3`$ can always be assigned. The number of singular points is polynomial in $`n`$.

Now take $`D=kn`$, and let $`M=m(m-1)/2`$ with $`m=|\mathcal M|`$ as in (2). Counting by degree gives $`m=kD+O(k^2)`$ and $`S=kD^2/2+O(kD+k^3)`$ with absolute constants. Choose $`b`$ least such that $`bd\ln\ell>(S B+d\ln(m!))/M`$. The determinant argument then applies exactly. The threshold is $`(1+o(1))V/k`$, since $`S/M=(1+O(1/n))/k`$ and $`d\ln(m!)/M=O(d\ln(2n)/m)=o(V/k)`$. The extra log norm from rounding $`b`$ is at most $`3d\ln n=o(V/k)`$. The log of $`k^d`$, the prime selection count and the log of the per-class bound $`kD`$ are also $`o(V/k)`$. This proves the upper statement.

For the lower statement take $`f=X^k`$, so the difference box can use $`C_f=2`$ for every $`k`$. Its log count is at most $`V+O(kd\ln(2n))=V+o(V/k)`$ under the strengthened hypothesis. The native finite-width collision estimate gives $`\ln|A|\ge V-O(VH^2)=V-o(V/k)`$ since $`kH^2\to0`$, and $`\ln|A_{\lfloor n/k\rfloor}|\ge(1-o(1))V/k`$. Pigeonholing the differences proves the claimed intersection size.
