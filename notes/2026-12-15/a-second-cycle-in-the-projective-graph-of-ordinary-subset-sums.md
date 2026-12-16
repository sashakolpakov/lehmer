# A second cycle in the projective graph of ordinary subset sums

Let $`p`$ be an odd prime, $`x\in\mathbb F_p^\times`$, $`n=\lceil\log_2p\rceil`$, and let $`S`$ be the set of distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$. Put $`Y=|S|`$. On the vertex set $`S`$ draw one labeled edge from $`z`$ to each of

~~~math
                    U(z)=z+2,\qquad V(z)=\frac z{2z+1}
~~~

whenever the image is finite and belongs to $`S`$. Count loops and parallel edges. For paths and cycles forget the orientations, retaining the individual edges. On a density-one set of primes, simultaneously for **every** nonzero $`x`$,

~~~math
 \text{one connected component has at least two independent cycles}
 \quad\Longrightarrow\quad
 Y\ \ge\ \sqrt p\,\exp\!\left(-C\frac{\log p}{\log\log p}\right).       \tag{1}
~~~

Here $`C`$ is absolute. A component with $`v`$ vertices has at least two independent cycles precisely when it has at least $`v+1`$ edges. Thus the test can succeed using only part of the graph. A spectral radius at least $`\sqrt3/2`$ for the symmetric walk giving weight $`1/4`$ to each of $`U,U^{-1},V,V^{-1}`$ and killing exits from $`S`$ also suffices.

There is an all-prime test on shorter sums. Let $`S_{\le100}`$ use at most 100 of the original sites. If $`x`$ has order at least $`n`$, then at every sufficiently large prime, **even one cycle in a component of $`S_{\le100}`$ containing an original power $`x^a`$ with $`1\le a<n`$** implies $`Y>e^{n/55}`$. So does any path connecting $`x^a`$ to $`x^{2a}`$ with $`1\le 2a<n`$. These statements allow arbitrarily long paths. The proof below also controls additive relations between all the exponent labels in a component.

## Lifting all the vertices and edges below the square-root threshold

Use a dyad $`X<p<2X`$ with $`X=2^{n-1}`$. Fix $`K=\lfloor\sqrt X\exp(-A n/\log n)\rfloor`$ for an absolute constant $`A`$ to be chosen. We first show that, outside $`O(nK^2\log n)`$ primes, each $`x`$ with $`Y\le K`$ admits a monic irreducible integer unit polynomial $`P`$ marked at $`x`$, of degree at most $`n`$, whose root $`\alpha`$ has at most $`2K`$ native binary endpoints at width $`n`$.

Take a difference $`F`$ of two independent fair binary words, regarded as a signed integer polynomial. For each monic irreducible unit polynomial $`P`$ let $`w_P=\Pr(F\ne0,\ P\mid F)`$. The total weight is at most $`n`$ by degree. Removing the initial monomial and choosing the leading sign of a nonzero $`F`$ leaves a monic polynomial with constant coefficient $`\pm1`$. Thus for every $`x\ne0`$

~~~math
       \sum_{P(x)=0\bmod p}w_P\ge\Pr(F(x)=0)-2^{-n}\ge 1/Y-2^{-n}.
~~~

The last inequality is Cauchy–Schwarz on the endpoint probabilities. Every label of positive weight has $`\log M(P)\le\frac12\log n`$ by Jensen and Parseval on one signed host.

For each such $`P`$ with more than $`2K`$ native endpoints, preselect words representing $`2K`$ different endpoints. Any pair difference $`W`$ in this collection has a nonzero integer norm at $`\alpha`$ of absolute logarithm at most $`\deg(P)\log n+(n-1)\log M(P)=O(n\log n)`$. It has $`O(\log n)`$ prime divisors on the dyad. Call a prime bad for this label if it divides the norms of at least $`K`$ pairs, counted as pairs even if the norms coincide. Summing over pairs bounds the number of such primes by $`O(K\log n)`$. If $`Y\le K`$ and $`P(x)=0`$, the preselected endpoints must coalesce in at least $`K`$ pairs. Indeed a fiber of size $`l`$ loses $`l-1\le\binom l2`$ endpoints. If *all* marked positive-weight labels had native size greater than $`2K`$, this prime would therefore be bad for labels of total weight at least $`1/(2K)`$. Summing the weighted bad-prime counts proves the assertion.

Write $`H=\log M(P)`$. The finite-width native binary bound gives $`\log Y_n(\alpha)\ge n(1-e^{-2H})/2`$ for nontorsion unit roots. Since $`\log(2K)/n\le(\log2)/2+o(1)<(1-e^{-2})/2`$, the selected $`P`$ has $`H\le1`$. A torsion root already has $`H=0`$. This step gives a catalogue of at most $`\exp(C_0 n/\log n)`$ possible polynomials. [Finite-width native bound](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md) · [Bounded-measure catalogue](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

For each catalogue member with at most $`2K`$ native endpoints, choose one binary representative per endpoint. For every ordered pair $`u,v`$ of representatives sieve the nonzero norms of

~~~math
                  u-v,\qquad u+2-v,\qquad u-v(2u+1)
~~~

evaluated at $`\alpha`$. The three polynomials have degree at most $`2n`$ and coefficient one-norm $`O(n^2)`$. This costs $`O(\log n)`$ dyadic primes per pair. With $`2A>C_0+1`$ both sieves together discard $`o(X/\log X)`$ primes. The summation over dyads gives relative density zero. At all retained primes every native endpoint is identified with exactly one modular endpoint, and all the indicated edges agree in both directions. At a pole of $`V`$ the cleared equation cannot vanish because its determinant is one. This proves an exact labeled graph isomorphism for each $`x`$ with $`Y\le K`$. No bound on its multiplicative order was required.

## Why two cycles cannot survive the lift

The two displayed transformations freely generate a subgroup of $`\mathrm{PSL}_2(\mathbb Z)`$. In the usual ping-pong proof, every nonzero power of $`U`$ sends the real interval $`|z|<1`$ to $`|z|>1`$, and every nonzero power of $`V`$ sends $`|z|>1`$ to $`|z|<1`$, with the natural convention at infinity. [Free subgroup proof, Löh](https://loeh.app.uni-regensburg.de/teaching/ggt_ws1011/lecture_notes_211210.pdf#page=76)

In characteristic zero the stabilizer of any projective point in this free group is cyclic or trivial. Over $`\mathbb C`$ a point stabilizer in the full projective group is conjugate to the solvable affine group. A solvable subgroup of a free group is cyclic or trivial, by the subgroup theorem for free groups. In the labeled graph reduced edge paths give reduced words, because a generator and its inverse have unique moves at each vertex. The fundamental group of every connected subgraph consequently injects into the stabilizer of a base vertex. Its rank is at most one. This proves (1).

For the spectral test use adjacency with weight one on each of the four moves, loops contributing twice. In a tree component take $`f(z)=3^{-\operatorname{dist}(z,o)/2}`$ from a chosen root. In a component with a unique cycle use distance to the cycle instead. Each off-root or off-cycle vertex has one parent and at most three children. Hence $`Af\le2\sqrt3 f`$, with strict inequality at the root or on the cycle. On the cycle there are two cycle incidences and at most two edges leaving it. Positivity of the top eigenvector of a finite connected component gives a strict upper bound $`2\sqrt3`$ on its spectral radius. Dividing by four proves the spectral assertion.

## Allowing every projective change of coordinates

The chart can also be chosen *after seeing the entire set*. On a density-one set of primes, simultaneously for every $`x\ne0`$ and every $`g\in\mathrm{PGL}_2(\mathbb F_p)`$, if the graph on $`g(S)\subseteq\mathbb P^1(\mathbb F_p)`$ has a component with two independent cycles, then

~~~math
                    Y\ge p^{1/9}\exp(-C'\log p/\log\log p).           \tag{5}
~~~

This includes charts sending a vertex to infinity. At most six directed edges on nine endpoints suffice to specify a chart for a component with two independent cycles. Start on the retained primes of (1) with $`Y\le J=\lfloor X^{1/9}\exp(-A' n/\log n)\rfloor`$. The transfer above gives a polynomial of log measure at most one with precisely $`Y`$ native endpoints. Only catalogue members of native size at most $`J`$ need enter the following additional sieves.

Write the chart as $`g(z)=(az+b)/(cz+d)`$ and normalize $`ad-bc=1`$ over the algebraic closure. A directed edge with untransformed endpoints $`z,w`$ imposes one of

~~~math
    2(cz+d)(cw+d)=w-z\quad(U),\qquad
    2(az+b)(aw+b)=z-w\quad(V).
~~~

These are the homogeneous projective incidence equations and include poles and loops. For either edge color consider the rows $`(zw,z+w,1,w-z)`$. Their rank in the prime field is at most three since each color has a common nonzero annihilator with last coordinate $`\pm1`$. Sieve the nonzero four-row determinants for each catalogue member and every choice of four ordered pairs. The $`O(J^8)`$ choices per polynomial have norm logarithms $`O(n\log n)`$: the entries are bounded-degree expressions in endpoints, each represented by a binary polynomial of width $`n`$. On the remaining primes the native rows for the observed edges also have rank at most three, for each color.

Fix a connected component with two independent cycles. It contains both colors, since a single projectivity acts as a permutation and each connected subgraph of one of its orbits has at most one cycle. If the component has fewer than four edges, impose all its edges. Otherwise start with two incident edges of different colors and extend to four edges with connected union. They use at most five endpoints, and at most three edges have either color.

For each color these initially selected rows are linearly independent modulo $`p`$. In the original coordinates its edges lie on the graph of one projectivity $`w=(Az+B)/(Cz+D)`$, with distinct sources for distinct directed edges. Because $`p`$ is odd, the displayed row is an invertible linear change of $`(zw,z,w,1)`$. Multiplying by the nonzero denominator gives evaluations at $`z`$ of $`z(Az+B),z(Cz+D),Az+B,Cz+D`$. The two linear polynomials span all polynomials of degree at most one, so these four span all quadratics of degree at most two. Evaluation at any three or fewer distinct sources has full row rank by Vandermonde. This is the plane conic obtained from the graph under the Segre embedding, and the argument includes loops and charts with poles.

The same four rows are therefore independent within their respective colors natively: a minor nonzero on reduction is nonzero before reduction. Extend each color's rows to a native basis among all its edges in the component. The two ranks sum to at most six, so at most two extra edges are needed. They can introduce at most four further endpoints, giving at most nine in total. In the component with fewer than four edges, the same endpoint bound already holds.

For each such selection consider its at most six edge quadrics in $`a,b,c,d`$ and the equation $`ad-bc-1=0`$. If this system has no solution over the algebraic closure of the native field, the effective Nullstellensatz expresses 1 in the ideal with an absolute degree bound: the number of variables, number of equations and their degrees are all bounded absolutely. Expand the coefficients of this identity as a linear system in the unknown coefficients of the multipliers. Its size is bounded by an absolute constant. Select a nonzero minor of maximum rank in its coefficient matrix. Since the system is consistent in characteristic zero, every larger minor of its augmented matrix vanishes. Away from primes dividing the norm of the chosen minor the linear system stays consistent. There the quadrics cannot acquire a solution even over the algebraic closure. The minor is an algebraic integer expressed as a polynomial of bounded degree and bounded coefficient norm in the at most nine endpoints. Thus its norm logarithm is again $`O(n\log n)`$, with an absolute implied constant. [Effective Nullstellensatz, Kollár](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Kollar/kollarnullstellen.pdf)

There are $`O(J^9)`$ such selections per catalogue member: after choosing up to nine endpoints there are only constantly many ways to specify the directed edges and their colors. Choose $`A'`$ sufficiently large compared with the catalogue constant. Summing both sieves costs $`o(X/\log X)`$ primes per dyad. At any surviving prime the observed chart supplies a solution to the reduced basis equations. There is consequently a native solution. It is an invertible chart and the basis property makes every edge of the chosen component hold there. Distinct native vertices remain distinct under this chart. The whole component embeds in a characteristic-zero orbit graph, contradicting its two independent cycles. This proves (5).

## A spectral bound at every prime

For any nonempty $`A\subseteq\mathbb P^1(\mathbb F_p)`$, let $`\lambda(A)`$ be the spectral radius of the same killed walk on $`A`$, now permitting the vertex at infinity if it belongs to $`A`$. At every sufficiently large prime let $`R`$ be the largest nonnegative integer such that $`36\cdot3^{8R+4}<p`$. Then

~~~math
                       |A|\ \ge\
                  \left(\frac{2\lambda(A)}{\sqrt3}\right)^{2R}.          \tag{4}
~~~

This gives exponential binary growth at the original prime whenever $`\lambda(S)\ge\sqrt3/2+\epsilon`$ for fixed $`\epsilon>0`$. It requires no arithmetic model for $`x`$.

In the full projective graph, take a ball of radius $`R`$ about a vertex and a shortest-path spanning tree. The words of its fundamental cycles, based at the center, have lengths at most $`2R+1`$. Each integral matrix of a word of length $`l`$ has entries bounded by $`3^l`$, using the maximum absolute row sum at each step. A nonidentity projective matrix with rows $`(a,b),(c,d)`$ has homogeneous fixed-point polynomial $`cX^2+(d-a)XZ-bZ^2`$. For any two fundamental words their fixed-point polynomials have a common root at the marked point modulo $`p`$. Their homogeneous quadratic resultant is divisible by $`p`$ and has absolute value at most $`36\cdot3^{4(2R+1)}`$ by the four-row Sylvester determinant and Hadamard's bound. It vanishes in characteristic zero. The two words consequently have a common complex projective fixed point, so belong to a cyclic stabilizer and commute. Two distinct fundamental generators of a graph cannot have commuting reduced labels, by the injection of the fundamental group proved above. Thus every such ball has at most one independent cycle.

A closed walk of length $`2R`$ stays in the radius-$`R`$ ball about its initial vertex. On that ball its normalized return weight is at most $`(\sqrt3/2)^{2R}`$ by the positive-vector bound. Summing over starting points in $`A`$ bounds the trace of the $`2R`$th power of the killed walk by $`|A|(\sqrt3/2)^{2R}`$. Its spectral radius to that same even power is at most the trace. This proves (4).

## Power labels in a connected component

Let $`\alpha`$ be a reciprocal nontorsion algebraic unit. For any $`a>0`$ put $`L=\mathbb Q(\alpha^a)`$, $`D=[L:\mathbb Q]`$ and $`\gamma=N_{\mathbb Q(\alpha)/L}(\alpha)`$. All relative conjugates above each embedding of $`L`$ have equal moduli because their $`a`$th powers agree. Consequently $`M(\gamma)^{[L:\mathbb Q(\gamma)]}=M(\alpha)>1`$. Dimitrov's house bound for the nontorsion unit $`\gamma`$ gives

~~~math
                        D\ge\frac{\log 2}{4\log M(\alpha)}.             \tag{2}
~~~

Suppose a finite list of distinct positive powers $`u_i=\alpha^{a_i}`$ belong to a common $`\mathrm{PGL}_2(\mathbb Q)`$ orbit. They generate the same field, and write $`D`$ for its degree. If $`D>2`$, any nonzero integer relation on their exponents obeys

~~~math
               \sum_i e_i a_i=0\quad\Longrightarrow\quad
                              \sum_i|e_i|\ge D.                        \tag{3}
~~~

Indeed write $`u_i=f_i(u_1)`$ with rational Möbius maps $`f_i`$, including the identity. The automorphism sending $`\alpha`$ to $`1/\alpha`$ gives $`f_i(1/u_1)=1/f_i(u_1)`$. The numerator of the difference has degree at most two, so the identity holds as rational functions. Each $`f_i`$ therefore has a simple zero paired with a simple pole at its reciprocal on the projective line, with zero paired with infinity if needed. A shared zero or pole between two divisors, counting either orientation, would make the functions proportional or reciprocal-proportional over $`\mathbb Q`$. Evaluation would give a rational unit $`\alpha^{a_i-a_j}`$ or $`\alpha^{a_i+a_j}`$, impossible. The divisors have disjoint supports. Thus $`\prod_i f_i^{e_i}`$ has degree exactly $`\sum_i |e_i|`$ as a nonconstant rational map. Subtracting one and clearing its denominator gives a nonzero polynomial of at most that degree vanishing at $`u_1`$. This proves (3). Also the stabilizer of $`u_1`$ in $`\mathrm{PGL}_2(\mathbb Q)`$ is trivial, since a nonidentity projectivity has fixed points of degree at most two. [Dimitrov's explicit house bound](https://annals.math.princeton.edu/articles/22975)

To apply this at every sufficiently large prime with $`\operatorname{ord}_p(x)\ge n`$, assume $`Y\le e^{n/55}`$. The fixed-scale inverse theorem supplies a marked reciprocal nontorsion unit with $`H=\log M(\alpha)<19/1000`$ and $`d=\deg\alpha\le(\log p)/12`$. For the graph on sums drawn from at most 100 sites, choose their binary polynomial representatives. Every equality test and every edge test for a matrix with entries of absolute value at most five has coefficient one-norm at most $`5(101)^2`$ and degree below $`2n`$. The log norm of any nonzero test at $`\alpha`$ is at most $`d\log(5(101)^2)+2nH<\log p`$, since $`(\log p)/n>11/16`$ eventually. Thus the entire graph lifts, even when all such matrices with nonzero determinant modulo $`p`$ are allowed. Equation (2) gives $`D>9`$ for each original positive power. For $`U,V`$ the component at such a power is a tree. For the larger list of matrices (3) still applies to the exponents in each component. In particular a path from $`x^a`$ to $`x^{2a}`$ would give a relation of weight three. Here and in the all-prime cycle test an original power means $`x^a`$ with $`1\le a<n`$; the rational point $`1=x^0`$ can have a nontrivial stabilizer. [All-prime inverse and numerical bounds](when-three-points-on-a-line-force-exponential-cyclic-subset-growth.md#how-far-a-sparse-modular-equality-lifts)

More generally the sums of at most four positive exponent labels in each component, with repetition permitted, are pairwise distinct as sums of multisets. If a component contains $`m`$ such labels, this gives $`\binom{m+4}{4}\le4n+1`$. Thus slow growth forces at least a constant times $`n^{3/4}`$ different components meeting the powers at every sufficiently large eligible prime.

On a density-one set the same power-label restrictions hold on the **full** $`S`$ when $`Y\le e^{n/55}`$. To see that the selected native source has the required small measure here, use the marked polynomial from the all-prime inverse directly. In the first sieve, discard for each member of the bounded-measure catalogue with native support larger than $`2K`$ the primes dividing the norms of at least $`K`$ of its preselected differences. This costs only $`O(K\log n)\exp(O(n/\log n))`$ primes. At a remaining mark of this polynomial, $`Y\le e^{n/55}<K`$ implies its native support is at most $`2K`$. The second sieve now lifts the full graph to precisely this reciprocal unit. Replacing the numerical inverse by $`H\le g+O(e^{-c/g})`$, $`g=(\log Y)/n`$, makes $`D`$ tend to infinity along every sequence $`g\to0`$. Applying (3) to multisets of any fixed size then gives $`n^{1-o(1)}`$ components meeting the powers. [Small-rate inverse](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

The positive-exponent question is thus reduced to the eligible inputs whose induced graph has at most one cycle per component in **every** chart $`g\in\mathrm{PGL}_2(\mathbb F_p)`$. Even on that restricted family the full binary support may vary substantially. Establishing an absolute positive exponent there remains open: if it failed globally because of units of arbitrarily small measure, their completely split primes of positive density would meet the retained set and yield arbitrarily small rates in this class. [Fixed-unit implication and published prime quantifiers](a-generator-of-the-same-order-with-no-short-relation-and-nearly-the-same-binary-growth.md#controlling-the-original-binary-count-after-replacement)
