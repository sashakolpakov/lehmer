# Which two power pairs on a fixed curve force exponential subset growth

Let $p$ be prime, $n=\lceil\log_2p\rceil$, and let $x$ in the prime field have multiplicative order at least $n$. Let $Y_n(x)$ count the subset sums of the first $n$ powers starting with one. Write $E_n(x)$ for minus the natural logarithm of the largest atom for independent fair bits. Thus $\ln Y_n(x)\ge E_n(x)$.

**Two reflected patterns.** Fix a finite set $I$ of nonnegative integers with least element zero and greatest element $m$. Suppose $I\ne m-I$ and fix $A>0$. If two distinct ordered pairs of positive integers $(a,b)$ with $a,b\le An$ satisfy
~~~math
       \sum_{j\in I}x^{aj}=\sum_{j\in I}x^{b+a(m-j)}\pmod p,            \tag{1}
~~~
then $E_n(x)\ge c(I,A)n$ at every sufficiently large eligible prime, with $c(I,A)>0$. Taking $b+am<n$ puts both sums in the original word. Their positions may overlap. The pattern may have arbitrarily many sites provided it is fixed before the prime varies.

For example take $`I=\{0,1,2,3,5\}`$. Two different pairs equating the sum on $`\{0,a,2a,3a,5a\}`$ to that on $`\{b,b+2a,b+3a,b+4a,b+5a\}`$ suffice. Translating both sides together gives the same test.

## Thirteen incidences on one curve, or two outside its symmetries

Fix a primitive integral Laurent polynomial $F(X,Y)$ irreducible over the algebraic closure of the rationals in the Laurent ring. Assume the convex hull $\Pi$ of the exponent vectors of its nonzero terms has positive area. Write $C$ for the curve $F=0$ in the two-dimensional torus. An incidence is a nonzero integer column $e=(a,b)^{\mathsf T}$ satisfying $|a|,|b|\le An$ and $F(x^a,x^b)=0$.

For each affine symmetry of $\Pi$ write $S$ for its linear part and $L=S^{\mathsf T}$. These matrices are rational and form a finite list since the images of three noncollinear vertices determine the symmetry. For an integral matrix $M$ let $\phi_M$ denote the torus map whose coordinates are the monomials given by its rows, and use $\phi_{qI}$ for the scalar power map. Choose a positive integer $q$ clearing the denominators of $L$. Retain $L$ only if the two image curves coincide,
~~~math
                              \phi_{qI}(C)=\phi_{qL}(C).                            \tag{2}
~~~

**Theorem.** There exists $c(F,A)>0$ such that if $E_n(x)<c(F,A)n$ at a sufficiently large eligible prime, every two incidences satisfy $e_2=Le_1$ for some retained $L$. There are at most twelve distinct incidences. When simultaneous coordinate inversion fails to preserve $C$, even one incidence suffices for a positive exponential rate.

To see the count, the affine group fixes the vertex centroid, so its linear representation is faithful. An averaged inner product conjugates the finite linear group into the orthogonal group. Its orientation-preserving rotations form a cyclic group. A generator has rational trace, which is also an algebraic integer in $[-2,2]$. Its order is therefore one, two, three, four or six. Allowing orientation reversal gives at most twelve matrices. The threshold thirteen is independent of the curve. The growth constant can depend on the curve.

The characteristic-zero assertion has a finite exceptional set in the following precise sense. For each fixed curve $C$ there is a finite list of algebraic numbers such that, if two nonzero exponent pairs at a nontorsion algebraic number violate the symmetry rule, some nonzero power of that number belongs to the list. The proof below constructs the list as coordinates of finitely many zero-dimensional intersections. This assertion has no restriction on the sizes of the exponents. The list depends on the curve.

### Lifting and reduction to two-dimensional tori

Suppose there is a contrary sequence with $E_n/n\to0$. The all-prime inverse estimate gives a marked nontorsion algebraic unit $\alpha$ of degree $d=o(n)$ and $H=\ln M(\alpha)=o(1)$ reducing to $x$. Every incidence lifts to $F(\alpha^a,\alpha^b)=0$. Indeed its Laurent specialization, shifted by a monomial, has degree $O_{F,A}(n)$ and coefficient one-norm at most that of $F$. A nonzero value at $\alpha$ would have integral norm divisible by $p$ with logarithm at most $`d\ln\|F\|_1+O_{F,A}(n)H=o(n)`$. [All-prime inverse estimate and norm transfer](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

No nontorsion power $\gamma=\alpha^j$, $j\ne0$, along such a sequence can belong infinitely often to a fixed finite list. For fixed $\gamma$, set $K=\mathbb Q(\gamma)$ and $v=N_{\mathbb Q(\alpha)/K}(\alpha)$. Then $v^j=\gamma^{[\mathbb Q(\alpha):K]}$, so $[K:\mathbb Q]h(v)=H$ with $h$ the absolute logarithmic height. The norm $v$ is nontorsion. Northcott finiteness in $K$ bounds its height away from zero. This proves the single-incidence assertion as well. By Smyth's bound the units on a sufficiently late tail are reciprocal. Their power pairs lie both on $C$ and on its coordinatewise inverse. Distinct irreducible curves meet in only finitely many points. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

Use the bounded-character theorem of Bombieri, Masser and Zannier. On a fixed irreducible torus subvariety of codimension at least two, a tuple of integer powers of a nontorsion element satisfies a nonzero multiplicative relation whose integer coefficients are bounded in terms of the variety. Its exponent vector is thus orthogonal to one of finitely many primitive integer vectors. [Theorem 3.1 in Amoroso, Leroux and Sombra](https://arxiv.org/pdf/1307.5788#page=11)

Apply this first to the two incidences on $C\times C$ in the four-dimensional torus. It puts the paired point in one of finitely many connected three-dimensional subtori. The product is contained in no proper torus translate. Indeed a constant character would give a constant character on each independent curve factor, whereas a nontrivial constant character on $C$ would make it a binomial curve. Intersecting the product with each three-dimensional torus therefore leaves a variety of dimension at most one. Choose monomial coordinates on that torus by an integral change of basis, so the coordinates remain powers of $\alpha$. Apply the theorem again to each irreducible component. This leaves a finite list of connected two-dimensional subtori in the original space.

### Why the two projections have the same degree

In one such torus the projections onto the two curve factors are $\phi_{M_i}$ with fixed integral two-by-two matrices. The exponent pairs satisfy $e_i=M_i v$ for the same integer vector $v$. A projection of rank at most one meets $C$ in a finite set, again impossible since $e_i\ne0$. Both projections are therefore isogenies with degrees $h_i=|\det M_i|$. Their inverse images of $C$ must have an irreducible component $D$ in common, or they too intersect in a fixed finite set.

Write $k_i$ for the number of geometric components of $\phi_{M_i}^{-1}(C)$. These pullbacks are reduced since torus isogenies in characteristic zero are étale. Each kernel acts transitively on the components by translations, as seen on a fiber over a generic smooth point. Write $C^\nu,D^\nu$ for the normalizations in the torus, retaining the punctures as missing points. Base change to $C^\nu$ gives the disjoint union of the component normalizations. The resulting cover is normal, finite and birational over the original pullback, so singularities of $C$ cause no additional ramification. Thus $D^\nu$ covers $C^\nu$ with degree $h_i/k_i$.

The topological Euler characteristic of $C^\nu$ is negative. Otherwise the nonconstant affine curve would have genus zero and at most two punctures, or would be complete of genus one. Complete curves have only constant regular functions. On a genus-zero curve with at most two punctures the group of units modulo constants has rank at most one, forcing a character relation between the two coordinates. Euler characteristic multiplies in finite covers, so $h_1/k_1=h_2/k_2$.

The Newton polygon of the pullback is $M_i^{\mathsf T}\Pi$. Its factors have the same Newton polygon up to translation since torus translates change coefficients and Laurent monomial units shift exponents. The polygon of a product is the Minkowski sum of those of its factors, as follows by taking initial forms in every direction. Thus the area of the polygon of $D$ equals $`h_i\mathop{\mathrm{area}}(\Pi)/k_i^2`$. Comparing the two areas gives $h_1/k_1^2=h_2/k_2^2$, whence $k_1=k_2$ and $h_1=h_2$. Consequently $M_1^{\mathsf T}\Pi$ and $M_2^{\mathsf T}\Pi$ differ only by translation.

Take $S=(M_1^{\mathsf T})^{-1}M_2^{\mathsf T}$. Then $S$ preserves $\Pi$ up to translation and $e_2=S^{\mathsf T}e_1$. For $L=S^{\mathsf T}$ the identity $(qL)M_1=qM_2$ gives (2) upon projecting $D$, since both its projections cover $C$. This proves the theorem. The same argument on $C_1\times C_2$ also proves that one incidence on each of two fixed curves with affinely inequivalent two-dimensional Newton polygons forces exponential growth. Indeed a common pullback component already makes their polygons affinely equivalent, irrespective of the two Euler characteristics.

## Why two reflected patterns suffice

Put $B(T)=\sum_{j\in I}T^j$ and $`B^*(T)=T^m B(1/T)`$. The reduced ratio $`R=B/B^*`$ is nonconstant, with $R(0)=R(\infty)=1$. Its reduced numerator and denominator have the same positive degree $s$ and nonzero constants. It has no pole on the unit circle. Indeed $R$ has real coefficients and satisfies $R(T)R(1/T)=1$, so such a pole and its conjugate would contradict the identity.

For cancellation in (1), write $`G=\gcd(B,B^*)`$ over the rationals, chosen monic integral. If $G(x^a)=0$ at a slow input, the same norm bound lifts that equality. Then $\alpha^a$ belongs to a fixed finite set, already excluded. Thus both equalities give incidences on the reduced graph $Y=R(X)$ at every sufficiently late index of a putative slow sequence.

The graph is absolutely irreducible. Its polygon is the rectangle $[0,s]\times[0,1]$. For positive ordered pairs its affine symmetries, after transposition, allow only identity and the exchange $L(a,b)=(b/s,sa)$. The exchange fails (2). With $q=s$ the image curves there are parametrized by
~~~math
                      (t^s,R(t)^s),\qquad (R(t),t^{s^2}).
~~~
In the closure of the first in the product of projective lines the only point over first coordinate infinity is $(\infty,1)$, since the parametrization extends to the projective line. Equality of the image curves would force $z^{s^2}=1$ at every pole $z$ of $R$. At least one pole exists, all are finite, and none lie on the unit circle. This excludes the exchange and proves the two-pair test.

The unrestricted exponential lower bound still requires an argument covering multipliers with no such incidences. The published finite-field formulation asks, for each $\epsilon>0$, for an exponent $\delta>0$ with only $O_\epsilon(X^\epsilon)$ primes through $X$ admitting a multiplier of the specified high order for which all the ordinary supports have size at most $p^\delta$. [Breuillard and Varjú, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)
