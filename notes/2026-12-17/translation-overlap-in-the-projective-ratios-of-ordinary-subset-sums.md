# How much of the ratio set of ordinary binary sums can survive a translation?

At an odd prime put $`n=\lceil\log_2 p\rceil`$. Let $`x`$ have order at least $`n`$, let $`A`$ be the ordinary binary subset sums of the first $`n`$ powers of $`x`$, and put $`Y=|A|`$, $`s=\ln Y/\ln p`$. Form the projective ratio set and its translation overlaps

~~~math
 B=\{[a:b]:a,b\in A,\ (a,b)\ne(0,0)\},\qquad J(t)=|B\cap(B+t)|.
~~~

Translation fixes infinity, which contributes one. These counts use distinct projective points.

**Theorem.** On a set of primes of relative natural density one, the following implications hold uniformly over eligible multipliers as $`p\to\infty`$ for each fixed choice of the parameters.

1. If $`2J(2)\ge |B|`$, then $`Y\ge p^{1/4-o(1)}`$. More generally, fix $`0\le\kappa<1`$. A single integer $`2\le m\le p^\kappa`$ with $`2J(m)\ge |B|`$ gives $`Y\ge p^{(1-\kappa)/4-o(1)}`$. Any prescribed $`p^{o(1)}`$ ceiling is allowed when $`\kappa=0`$.
2. If $`t\in A`$ is nonzero and $`2J(2t)>|B|`$, then $`Y\ge p^{1/5-o(1)}`$. For each fixed $`\eta>0`$, if at least $`Y^\eta`$ different $`t\in A`$ satisfy $`2J(t)>|B|`$, then $`Y\ge p^{c_\eta}`$ for some $`c_\eta>0`$ at all sufficiently large retained primes.
3. Let $`P=\{t\in\mathbb F_p:2J(t)>|B|\}`$. If $`u`$ and $`4/u`$ both belong to $`P`$ for any $`u\ne0`$, then $`Y\ge p^{1/8-o(1)}`$. If two members of $`P`$ have difference equal to an integer $`4\le m\le p^\kappa`$, then $`Y\ge p^{(1-\kappa)/8-o(1)}`$. Consequently for $`s\le(1-\kappa)/8-\eta`$ every interval of $`\lfloor p^\kappa\rfloor+1`$ consecutive residues contains at most four members of $`P`$ at sufficiently large retained primes.

## The graph on the projective line

Work first in a subfield of the complex numbers. Let $`D`$ be a finite subset of its projective line closed under $`I(z)=1/z`$. Put $`U_b(z)=z+b`$ and $`L_b(z)=z/(bz+1)=I U_b I(z)`$. For each of these two labels draw one oriented edge at every point whose image belongs to $`D`$. Keep loops and all labeled edges, including parallel ones. An oriented edge may be traversed backwards. The number of edges is exactly $`2|D\cap(D+b)|`$.

If $`|b|\ge2`$, these two generators freely generate a free group of rank two. Each nonzero power of $`U_b`$ sends $`|z|<1`$ into $`|z|>1`$, and each nonzero power of $`L_b`$ does the reverse. The free-product ping-pong lemma applies since both cyclic groups are infinite. An embedding where $`|b|\ge2`$ also suffices. [Ping-pong lemma and the unipotent example, Druţu and Kapovich](https://people.maths.ox.ac.uk/drutu/tcc2/ChaptersBook.pdf#page=108)

The fundamental group of each connected component injects into the stabilizer of its starting point in this free group. An edge followed by the inverse label must retrace that edge, by bijectivity of the transformations. A reduced closed path therefore gives a freely reduced word. A projective point stabilizer lies in a conjugate of the triangular group and is solvable. Its intersection with a free group is cyclic or trivial, since subgroups of free groups are free and a nonabelian free group is not solvable. Hence every component has at most as many edges as vertices. A component with trivial stabilizer is a tree and costs at least one in the edge count. Consequently

~~~math
                              2|D\cap(D+b)|\le |D|.
~~~

For an integer $`|b|\ge2`$, a point of algebraic degree greater than two has trivial stabilizer, since a nonidentity rational projectivity fixes only roots of a nonzero equation of degree at most two, or infinity. A finite ratio set containing such a point satisfies the strict inequality.

## Transferring all relevant edges together

Use dyads $`X=2^{n-1}<p<2X`$. On a density-one set, every eligible mark with $`Y\le p^{2/5}`$ has a marked reciprocal nontorsion algebraic unit $`\alpha`$, of degree $`d\le n`$ and bounded log Mahler measure $`H`$, whose native binary set $`A'`$ has exactly the modular endpoint partition. There are $`X^{o(1)}`$ possible minimal polynomials on the dyad. In fact $`d>2`$ at these marks. A quadratic reciprocal nontorsion unit has trace of absolute value at least three, hence a conjugate of modulus greater than two, at which all $`2^n`$ binary words have different values. Degree one would be torsion. [Catalogue and native endpoint partition](../2026-12-16/long-dilations-of-differences-of-symmetric-binary-blocks.md#source-and-size-of-a-difference-set)

At each source form $`B'=A'/A'`$ in the projective sense. Equality of projective readings is a two-by-two determinant on four endpoint inputs. Removing primes dividing any nonzero such determinant ensures $`B'\to B`$ is a bijection. For a shift with native value $`\beta`$, require also that a modular $`U`$-edge between two ratios lift. After clearing denominators this is another polynomial equation on their four input words and the inputs defining $`\beta`$. Every defined native edge reduces, and $`I`$ acts compatibly. Thus all $`L`$-edges lift as well. The modular graph has the same edge count as the native graph.

Suppose these cleared expressions use at most $`h`$ native word inputs, have bounded formal degree, and an integer parameter $`|m|\le(2X)^\kappa`$ entering with bounded degree and bounded fixed coefficients. The log absolute norm of each nonzero output is $`O(n\ln(2n)+d\ln(2+|m|))`$. This follows by taking the product over conjugates and bounding a word at $`a`$ by $`n\max(1,|a|)^{n-1}`$. There are $`O(Y^h X^\kappa)`$ choices at a source, allowing $`X^{o(1)}`$ further choices for subpower ceilings. At sources with $`Y^h X^\kappa\le X^{1-\epsilon}`$, the sum of log norms of all nonzero outputs is $`X^{1-\epsilon+o(1)}`$ across the catalogue. Discarding their prime divisors costs $`o(X/\ln X)`$ primes on the dyad. Letting $`\epsilon\downarrow0`$ on successively later tails gives the uniform little-oh bounds. The injectivity tests are included at the same or smaller cost. All denominators used to describe the shift have nonzero reduction.

For the first assertion take $`\beta=m`$ and $`h=4`$. The point $`\alpha\in B'`$ has degree greater than two, so the edge inequality is strict. For the first test in assertion 2 take the native value $`a`$ of the word for $`t`$. The nonzero algebraic integer $`a`$ has some conjugate of modulus at least one by its norm. Use $`\beta=2a`$ and $`h=5`$.

For the count in assertion 2, when $`g=(\ln Y)/n`$ is sufficiently small at an eligible prime, the all-prime inverse theorem supplies a reciprocal source with $`d\ll ng/\ln(1/g)`$, $`H\ll g`$, and $`|A'|\le\exp(n(g+O(e^{-c/g})))`$ for an absolute $`c>0`$. The bounded-measure census places all these sources in a dyadic list of $`X^{o(1)}`$ polynomials. At a sufficiently small fixed cutoff on $`g`$, the same five-input sieve applies to these sources, using $`|A'|`$ in the count before removing the exceptional primes. Any majority shift $`t\in A`$ must lift to an algebraic integer all of whose conjugate moduli are strictly less than two. In real Minkowski space of dimension $`d`$, all these points lie in the ball of radius two for the maximum of the conjugate moduli. Their mutual distances are at least one by the norm of each nonzero integral difference. Disjoint open balls of radius $`1/2`$ give at most $`5^d`$ such points. Thus the number of these shifts is at most $`Y^{O(1/\ln(1/g))}`$ at sufficiently slow marks. [All-prime source and degree estimate](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Bounded-measure census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

For assertion 3, a majority overlap supplies a pair of finite ratio points with difference $`u`$, using four original words, since $`B`$ also contains zero, one and infinity. Choose their native difference $`\beta`$. For shifts $`u`$ and $`4/u`$, use $`\beta`$ and $`4/\beta`$. At least one has modulus at least two at any complex embedding. For shifts $`u`$ and $`u+m`$, use $`\beta`$ and $`\beta+m`$. At least one has modulus at least two by the triangle inequality. These tests take at most eight words after including the endpoints of the edge. The case $`u=0`$ in the translation test uses the constant zero in place of the anchor difference.

A uniform exponential lower bound would follow from a supply of the indicated overlaps at every remaining slow multiplier. Their existence remains open.

## Counting the order-two and order-three orbits

There is an exact component test for the usual modular group. Let $`D=A-A`$ and take the projective ratios $`D/D`$. On this vertex set use $`S(z)=-1/z`$ and $`R(z)=1-1/z`$, keeping an edge whenever both ends are present. In the component $`C`$ containing $`x`$, let $`N_i`$ count the $`R`$-orbits on the full projective line meeting $`C`$ in exactly $`i`$ points. If

~~~math
                                 N_1\ne N_3+2 ,
~~~

then $`Y\ge p^{1/(4\log_2 3)-o(1)}`$ on a density-one set. The test uses only the component of $`x`$ even if it misses zero.

Indeed the native signed alphabet $`D'=A'-A'`$ has size at most $`Y^{\log_2 3}`$ by the binary-to-ternary comparison. Every signed word has the conjugate bound used in the sieve above. Each edge equality and each projective equality costs at most four signed endpoints. Hence below the displayed exponent with any fixed margin, all these edges and vertices lift simultaneously. [Binary-to-ternary estimate](../../research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md#counting-the-larger-words)

Every native point in this component is a rational projective image of $`\alpha`$ and has trivial stabilizer in the modular group because its degree exceeds two. Thus none is fixed by $`S`$ or $`R`$. Consider the bipartite graph with nodes the occupied $`S`$- and $`R`$-orbits and one edge for each point of the component, joining its two orbit nodes. The same orbit incidences hold after lifting: in an order-three orbit any two points are adjacent under $`R`$ or its inverse. A cycle without backtracking would give a product alternating between $`S`$ and nonidentity powers of $`R`$, fixing its starting point. Such a word is nonidentity since the modular group is the free product of its cyclic groups of orders two and three. Thus the incidence graph is a tree. All $`S`$-orbits have both points because the signed alphabet is closed under negation and the ratio set under inversion. Writing $`m=|C|`$ we get

~~~math
 m=\tfrac12m+N_1+N_2+N_3-1,\qquad m=N_1+2N_2+3N_3 .
~~~

Eliminating $`m`$ gives $`N_1=N_3+2`$ as claimed.

## A positive-density family below the half-overlap threshold

The fixed-shift sufficient condition cannot hold for every eligible input. Let $`\tau`$ be the degree-ten Salem benchmark, with $`1<\tau<2^{1/4}`$. Its native binary support at width $`n`$ is at most $`C n^C\tau^n`$ for an absolute constant attached to this fixed polynomial, by counting conjugate-coordinate boxes. At primes splitting completely in its normal closure each reduction has at most this many endpoints. These primes have positive relative density. Discard primes on a dyad where some reduction has order less than $`n`$: every such prime divides a nonzero norm of $`\tau^j-1`$ for $`1\le j<n`$, with total log norm $`O_\tau(n^2)`$. Thus on a positive-density set the reductions are eligible and have $`s\le\log_2\tau+o(1)<1/4`$. Intersecting with the first assertion shows $`2J(2)<|B|`$ there. A universal proof through these tests only needs to force a witness at putative arbitrarily small rates. [Native box bound and completely split primes](https://arxiv.org/pdf/1810.13363#page=4) · [Degree-ten measure bound](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

## A comparison of the five- and seven-letter alphabets

Read each pair of signed polynomials as a projective slope, omitting the pair if both evaluations vanish. Let $`B_5`$ use the five local digit pairs $`(0,0),(\pm1,0),(0,\pm1)`$ on each of the original $`n`$ sites. Let $`B_7`$ also allow $`(1,1)`$ and $`(-1,-1)`$. Both sets count distinct slopes at $`x`$. Then on a density-one set of primes,

~~~math
                  3|B_5|\ge2|B_7|\quad\Longrightarrow\quad
                             Y\ge p^{1/6-o(1)}.                          \tag{1}
~~~

In fact the same implication holds with $`|B_5|`$ replaced by $`|B_7\cap(-B_7)|`$. This test concerns two counts of attainable slopes across all components.

The seven-letter alphabet realizes precisely the pairs $`[a-b:c-b]`$ with $`a,b,c\in A`$, by enumerating the three bits at each site. Permuting the three words makes $`B_7`$ invariant under $`z\mapsto1/z`$ and $`z\mapsto1-z`$, hence also under $`R(z)=1-1/z`$. Negating just the first signed polynomial preserves the five-letter alphabet; therefore $`B_5\subseteq B_7\cap(-B_7)`$. Projective equality and $`S`$- and $`R`$-edges for triples have at most six native word inputs each. Include also tests for a nonzero difference of words vanishing after reduction to ensure no nonzero native pair acquires two zero coordinates. The same sieve lifts the finite graph and all these counts except on a density-zero set when $`Y\le p^{1/6-\epsilon}`$.

On the native seven-letter ratio set let $`m`$ be its cardinality, $`q`$ its overlap with its negative, and $`f_S,f_R`$ the counts of fixed points of $`S`$ and $`R`$. Form the incidence graph of the occupied $`S`$- and $`R`$-orbits as above, one edge per slope. Every component is a tree or has a single cycle. Indeed its fundamental group injects into a projective point stabilizer: the label of a reduced cycle is a reduced alternating word in the two factors of $`\mathrm{PSL}_2(\mathbb Z)=C_2*C_3`$. More generally at a base edge midpoint every reduced closed path gives such a nonempty reduced word. A stabilizer is solvable, so it cannot contain the free group of rank two. The component of $`\alpha=[\alpha-0:1-0]`$ is a tree since the stabilizer is trivial.

There are also at least $`f_S+f_R`$ different tree components coming from the fixed points, all distinct from the component of $`\alpha`$. Indeed the fixed points of each of $`S`$ and $`R`$ are a nonreal conjugate pair, one in each half-plane, and real determinant-one projectivities preserve the two half-planes separately. A nonreal point stabilizer in $`\mathrm{PSL}_2(\mathbb Z)`$ is finite cyclic, by discreteness and compactness of its stabilizer in $`\mathrm{PSL}_2(\mathbb R)`$. Any of its nonidentity elements has order two or three, by the integer trace and $`|\mathrm{tr}|<2`$ for an elliptic transformation. Hence no such stabilizer contains both an element of order two and one of order three. Lying in a common component would conjugate both into that point stabilizer.

All $`R`$-orbits in this set are complete. The number of occupied $`R`$-orbits is $`(m+2f_R)/3`$. The involution $`S`$ has $`q`$ points whose image lies in the set since inversion preserves the set. Its occupied orbits number $`m-(q-f_S)/2`$. Subtracting the number $`m`$ of edges from the total number of orbit nodes counts the tree components. This gives

~~~math
 \frac{m+2f_R}{3}-\frac{q-f_S}{2}\ \ge\ 1+f_S+f_R,\qquad
 q\le\frac{2m}{3}-2-f_S-\frac{2f_R}{3}.
~~~

The strict loss proves (1), including its version with the reflected overlap.
