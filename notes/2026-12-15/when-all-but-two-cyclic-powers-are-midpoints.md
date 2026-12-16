# When all but two cyclic powers are midpoints

Let $`p`$ be an odd prime, $`n=\lceil\log_2 p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`V=\{1,x,\ldots,x^{n-1}\}`$ and $`Y=|\{\sum_{v\in I}v:I\subseteq V\}|`$. A site $`v`$ is a midpoint if $`2v=u+w`$ for two distinct labels $`u,w\in V`$.

Every such list has at least two sites which are not midpoints. If there are exactly two, then at every prime

~~~math
          Y\ \ge\ \frac{\sqrt{p/2}}
           {(n-1)(1+(n-2)/\sqrt{2p})} .
~~~

Thus two exceptional sites give a binary growth exponent of at least $`1/2-o(1)`$ in base $`p`$. The two sites may be anywhere in the power list, and the midpoint pairs may vary independently at each of the other sites. A general arithmetic progression of length $`n`$ also has just two exceptional sites and can have only quadratically many subset sums. The geometric progression enters in the lower bound for the denominator of the harmonic function below.

On a single set of primes of relative density one, **every two-exception multiplier has $`Y\gg p/(\log p)^6`$**. The same bound holds with three exceptions apart from the roots of $`T^2-T-1`$ and $`T^2+T-1`$. At these roots there are exactly three exceptions and $`Y=F_{n+3}-1`$ for all sufficiently large primes, where $`F_1=F_2=1`$ are the initial Fibonacci numbers.

## A directed graph with two boundary values

Choose one midpoint pair as the two successors of each midpoint. No nonempty set of at most $`n`$ labels can be closed under these successors. Indeed such a set contains a terminal strongly connected component of size $`m\ge2`$. Choose one vertex $`s`$ in the component. After centering every label at $`s`$, firing two chips at a nonsink and sending one to each successor preserves the value modulo $`p`$. Discard chips at $`s`$. Every residue is a nonnegative multiple of one nonzero centered label. Firing terminates because infinitely many firings at any vertex would propagate to the sink, while the number of chips never increases. Each of the $`m-1`$ nonsink sites now has at most one chip. This would give $`p\le 2^{m-1}\le 2^{n-1}<p`$. The same reasoning rules out a single exceptional site, since every vertex would have to reach it. For balanced sets the translated-basis property goes back to Bedert. [Bedert, Proposition 2](https://doi.org/10.1007/s00493-023-00069-w) · [One-sink stabilization](stabilizing-midpoint-relations-among-cyclic-powers-at-one-sink.md)

Now take the two exceptional sites, with distinct labels $`u,v`$, as sinks. Every other vertex can reach a sink. On the nonsink vertices take the matrix $`L`$ having diagonal contribution $`2`$ at each vertex and contribution $`-1`$ at each nonsink successor in its row. Its determinant $`D`$ counts choices of one outgoing edge per nonsink under which every path ends at a sink. Indeed, expand each row as the sum of its two one-edge rows. A choice containing a directed cycle has determinant zero since the rows on that cycle sum to zero. For an acyclic choice, putting the vertices in order of decreasing distance to the sinks makes the matrix upper triangular with diagonal one. Choosing edges along shortest paths gives at least one such choice. Consequently

~~~math
                        1\le D\le 2^{n-2}<p.
~~~

Put the boundary values $`0,1`$ at $`u,v`$ respectively. Let $`h_i`$ be the probability that the walk starting at $`x^i`$ reaches $`v`$ first when a nonsink chooses either successor with equal probability. The walk is absorbed almost surely, since there is a path of bounded length and positive probability to a sink from every vertex. The numbers $`h_i`$ lie in $`[0,1]`$ and solve the midpoint equations over $`\mathbb Q`$. Cramer's rule gives $`Dh_i\in\mathbb Z`$. Let $`E`$ be their least positive common denominator and put $`r_i=E h_i`$. Then $`E\mid D`$, $`0\le r_i\le E`$, and the $`r_i`$ together with $`E`$ have gcd one. Invertibility of $`L`$ modulo $`p`$ gives the exact formula

~~~math
                     x^i=u+(v-u)r_i/E\quad\text{in }\mathbb F_p.
~~~

Indeed both sides have the same boundary values and satisfy the same nonsink midpoint equations.

## The denominator and ordinary binary sums

Assume first $`n\ge3`$. Write $`w_i=r_{i+1}-r_i`$ for $`0\le i\le n-2`$. Each is a nonzero integer of absolute value at most $`E`$. Modulo $`p`$, the list is a fixed nonzero multiple of $`1,x,\ldots,x^{n-2}`$. If $`2E^2<p`$, then $`w_iw_{i+2}=w_{i+1}^2`$ holds as an integer equality wherever the indices exist, by the bound on the difference of the two products. The ratios $`w_{i+1}/w_i`$ thus all equal one reduced rational number $`a/b`$ with $`b>0`$. This applies also when there is just one ratio. Its reduction is $`x\ne\pm1`$, so $`\max(|a|,b)\ge2`$. The equality $`w_{n-2}b^{n-2}=w_0a^{n-2}`$ gives $`b^{n-2}\mid w_0`$ and $`a^{n-2}\mid w_{n-2}`$. It follows that

~~~math
                   E\ge 2^{n-2}\ge \sqrt{p/2},
~~~

contradicting $`2E^2<p`$. Hence $`E\ge\sqrt{p/2}`$ in all cases with $`n\ge3`$.

Modulo $`E`$ both boundary labels $`r_i`$ are zero, while the nonsink labels generate $`\mathbb Z/E\mathbb Z`$. Represent any element by nonnegative chip counts and stabilize with the same graph, discarding at either sink. Its class modulo $`E`$ stays fixed, so the **ordinary integer** subset sums of the nonsink $`r_i`$ take at least $`E`$ different values. They lie between $`0`$ and $`(n-2)E`$. Upon reducing modulo $`p`$, each residue accounts for at most $`1+(n-2)E/p`$ distinct integers. The displayed affine formula relates each such subset of size $`j`$ to an original power sum, up to the fixed scale and the translation $`ju`$. There are $`n-1`$ possible values of $`j`$. Therefore

~~~math
                    Y\ge \frac{E}{(n-1)(1+(n-2)E/p)}.
~~~

The right side increases with $`E`$, which proves the claim. For $`n=2`$ the prime is $`3`$, the only eligible multiplier is $`-1`$, and $`Y=3`$ verifies the assertion directly.

## More than two exceptional sites

With $`k`$ exceptional sites every midpoint still has a path to at least one of them. Let $`S`$ be the original subset-sum set. For every positive integer $`t`$, start with arbitrary digits from $`0`$ through $`t`$ and stabilize. At most $`nt`$ chips remain at the $`k`$ sinks altogether, while the nonsink digits are binary. Counting the nonnegative sink vectors of total at most $`nt`$ gives the unconditional bound

~~~math
                         |tS|\le Y {nt+k\choose k}.
~~~

The same determinant argument gives $`D\le2^{n-k}`$ for the system of absorption probabilities at $`k`$ sinks. With two sinks a single rational coordinate gives both the ordinary integer subset sums and the rank-one product equations used above. For $`k>2`$ the absorption vector has $`k-1`$ independent coordinate slots, and its image modulo $`p`$ may identify different vectors.

## Bounded degree or nearly full binary collision entropy

For two independent uniform binary words let $`C_{p,x}`$ be the probability that they have the same sum. At a prime outside one exceptional set of relative density zero, the following holds simultaneously at every eligible $`x`$ and its actual number $`k`$ of exceptional sites. One has

~~~math
                    C_{p,x}\ \ll\ (\log p)^6/p
~~~

unless $`x`$ is a root modulo $`p`$ of a monic irreducible unit polynomial $`P`$ of degree at most $`k-1`$, with every complex root of modulus less than two. Moreover $`P`$ may be required to divide a nonzero signed binary difference after trimming its initial monomial, and to divide every midpoint relation in the list. For fixed $`k`$ the possible $`P`$ comprise a finite list. The probability bound implies $`Y\ge1/C_{p,x}`$ by Cauchy–Schwarz.

To prove this, call $`2T^i-T^j-T^\ell`$ a midpoint polynomial if $`i,j,\ell`$ are distinct indices in $`[0,n)`$ and the polynomial vanishes at $`x`$. Suppose an irreducible factor $`P`$ of a trimmed signed difference has $`P(x)=0`$ and divides all midpoint polynomials. Let $`\alpha`$ be a complex root of $`P`$. The labels $`\alpha^i`$ satisfy the same chosen nonsink equations as the modular labels. Each is a rational affine combination of its $`k`$ boundary values. Indeed, the absorption probabilities at the sinks sum to one in every row, and invertibility of the rational matrix $`L`$ gives uniqueness. Any rational affine dependencies among the boundary values can only reduce their affine dimension. Therefore the span over $`\mathbb Q`$ of the consecutive differences $`(\alpha-1)\alpha^i`$, $`0\le i<n-1`$, has dimension at most $`k-1`$. If $`\alpha\ne1`$ this span has dimension $`\deg P`$, because $`\deg P\le n-1`$ and multiplication by $`\alpha-1`$ is invertible. The case $`\alpha=1`$ would give $`x=1`$. Trimming a nonzero signed difference and adjusting its overall sign makes it monic with constant term $`\pm1`$. Comparison of the highest power with the remaining powers gives the strict house bound two. The elementary symmetric functions now bound all coefficients at each fixed degree.

It remains to handle collisions whose modular factors fail to divide some midpoint polynomial. Fix a dyad $`X<p\le2X`$, put $`L_0=\log(2X)`$, and fix one of its at most two widths $`n`$. Sample two independent words of that width and form their difference polynomial. The polynomial is identically zero with probability $`2^{-n}`$, accounted for separately. Otherwise trim and normalize it to $`W`$. For all distinct irreducible factors $`P`$ of $`W`$, one has $`\sum_P\deg P\le n-1`$ and $`\sum_P\log M(P)\le(\log n)/2`$, by the coefficient $`\ell^2`$ bound for Mahler measure. For each of the at most $`n^3`$ possible polynomials $`F=2T^i-T^j-T^\ell`$, sum only over factors $`P`$ that do not divide $`F`$. Then

~~~math
 \sum_{F}\sum_{P\nmid F}\log|\operatorname{Res}(P,F)|
          \ \le\ n^3\big((n-1)\log4+(n-1)(\log n)/2\big).
~~~

Here $`|F(z)|\le4\max(1,|z|)^{n-1}`$. At a prime $`p`$, every distinct common scalar root of $`P,F`$ contributes at least one factor of $`p`$ to the resultant. Indeed the integral matrix for multiplication by $`F`$ on $`\mathbb Z[T]/(P)`$ loses at least this many ranks modulo $`p`$, as seen by evaluating at the distinct common roots. If $`W(x)=0`$ and no factor $`P`$ at $`x`$ divides every midpoint relation, at least one of these nonzero resultants pays for that pair $`(p,x)`$. The bound counts all possible polynomials $`F`$ before the prime, multiplier or graph is chosen.

Averaging over the word pairs and summing over the two widths gives total probability of these charged collisions across all eligible $`(p,x)`$ in the dyad at most $`O(L_0^3\log L_0)`$, after division by $`\log X`$. Thus at most $`O(X\log L_0/L_0^3)`$ primes have any multiplier with charged probability greater than $`L_0^6/p`$. These exceptions have relative density zero among primes. At a remaining multiplier without the stated polynomial, adding back $`2^{-n}\le1/p`$ proves the collision bound.

## The third exceptional site and the Fibonacci count

For $`k=2`$, a polynomial of degree at most one in the preceding alternative would give $`x=\pm1`$, excluded for $`n\ge3`$. For $`k=3`$, a monic quadratic unit polynomial has the form $`T^2-tT\pm1`$ with integral $`t`$. With constant term $`+1`$ it is cyclotomic or has a root of modulus greater than two. With constant term $`-1`$ and house less than two, the only irreducible possibilities are $`T^2\pm T-1`$. The cyclotomic quadratics give orders at most six, excluded for large $`p`$.

The roots of $`T^2-T-1`$ satisfy $`2=x+x^{-2}`$. Those of $`T^2+T-1`$ satisfy $`2=x^2+x^{-1}`$. Each supplies a midpoint for at least $`n-3`$ sites. These roots have order at least $`n`$ for large $`p`$, since for $`1\le j<n`$ the nonzero norm of $`\alpha^j-1`$ has absolute value at most $`4\phi^{n-1}<p`$, where $`\phi=(1+\sqrt5)/2`$. Every modular midpoint equation there also holds at $`\alpha`$, since its nonzero resultant with the quadratic would have absolute value at most $`16\phi^{n-1}<p`$. The affine-dimension argument therefore requires at least three exceptional sites. The exact Fibonacci count follows from the binary lattice-point formula for these two roots. They occur on a positive proportion of primes, for example at primes $`p\equiv1\pmod5`$, by quadratic reciprocity and the prime number theorem in arithmetic progressions. Thus the lower limiting base-$`p`$ exponent with at most three exceptions on the density-one set is exactly $`\log_2\phi`$. [Fibonacci subset-sum formula](the-first-two-doubling-thresholds-for-ordinary-cyclic-subset-sums.md#a-cyclic-example-that-reaches-the-second-rate-already-at-the-boundary)

## The sharp exponent from seven exceptions onward

Let $`\theta`$ be the positive root of $`T^3-T-1`$. On one density-one set of primes, for each fixed $`k\ge7`$ the lower limit of $`\log Y/\log p`$ over eligible pairs $`(p,x)`$ with at most $`k`$ exceptional sites is $`\log_2\theta`$. The same density-one set works for every $`k`$.

For the lower bound the sieve leaves only finitely many polynomials at fixed $`k`$. Their roots of unity are excluded at large $`p`$ by the order cutoff. A surviving root $`\alpha`$ is a nontorsion unit. It has both an expanding and a contracting conjugate by Kronecker's theorem and the unit norm. Since $`n>k`$, at least one midpoint lifts. Its relation has the form $`2=\alpha^{-l}+\alpha^r`$ with $`l,r>0`$. Indeed, two positive exponents fail at a contracting conjugate, and two negative exponents fail at an expanding conjugate. There is no conjugate of modulus one, since equality in the triangle inequality there would make both powers one. The unit is nonreciprocal. Otherwise, writing $`u=\alpha^{-l}`$ and $`v=\alpha^r`$, the inverse conjugate would give $`2=u+v=u^{-1}+v^{-1}`$, forcing $`u=v=1`$. Smyth's theorem now gives $`M(P)\ge\theta`$. [Smyth's nonreciprocal measure bound](https://doi.org/10.1112/blms/3.2.169)

Write $`K_a`$ for the native binary count at $`\alpha`$ on $`a`$ sites. To see that $`K_a\ge M(P)^a`$, take arbitrarily large $`m`$ coprime to $`l`$. In the finite additive group $`G_m=\mathbb Z[\alpha]/(\alpha^m-1)`$, the midpoint rules send index $`j`$ to $`j-l`$ and $`j+r`$ modulo $`m`$. Every site reaches index zero. The centered labels $`\alpha^j-1`$ generate the subgroup $`(\alpha-1)G_m`$, since their successive differences are $`(\alpha-1)\alpha^j`$. Its index divides $`|P(1)|`$. Stabilization at the index-zero sink represents the entire subgroup by binary centered sums, in view of finiteness and reachability. Restoring the center costs at most $`m`$ subset sizes. Hence $`|G_m|\le |P(1)|mK_m`$. The left side is the absolute norm of $`\alpha^m-1`$. In the absence of unit-circle conjugates its logarithm divided by $`m`$ tends to $`\log M(P)`$. The sequence $`\log K_a`$ is subadditive by concatenation, so its limiting rate equals its infimum. This proves the native bound at every width. [Earlier directed chip-firing proof](../2026-12-11/binary-growth-when-two-powers-average-to-the-middle-site.md#binary-representatives-from-a-directed-chip-firing-relation)

Set $`H=\log M(P)`$ and $`a=\min(n,\lfloor(\log p-(\deg P)\log n-1)/H\rfloor)`$. At sufficiently large primes this width is positive. Each nonzero norm of a signed difference at $`\alpha`$ is at most $`n^{\deg P}\exp((a-1)H)<p`$, so its binary distinctions survive at $`x`$. Thus $`\log Y\ge aH\ge \min(nH,\log p)-O_P(\log n)`$. This proves the desired lower bound over the finite exceptional list as well as at the nearly full multipliers.

For the upper bound take a reduction of $`\theta`$. The identity $`2=\theta^2+\theta^{-5}`$ follows by reducing $`2\theta^5-\theta^7=1`$ using $`\theta^3=\theta+1`$. In fact this is its only unsigned midpoint pattern. Both summands cannot be strictly greater than one or both strictly less than one. Write $`2=\theta^r+\theta^{-l}`$ with $`r,l>0`$. Since $`\theta^3>2`$, only $`r=1,2`$ are possible. At $`r=1`$ the number $`2-\theta`$ lies strictly between $`\theta^{-2}`$ and $`\theta^{-1}`$. The first inequality follows from $`2\theta^2-\theta-2>0`$ and $`\theta>13/10`$. The second follows from $`(\theta-1)^2>0`$. At $`r=2`$ the displayed identity and strict monotonicity give $`l=5`$.

The other two conjugates form a nonreal pair with common modulus $`\theta^{-1/2}<1`$, so $`M(T^3-T-1)=\theta`$. As in the quadratic case every modular midpoint lifts for sufficiently large $`p`$, since a nonzero resultant is bounded by $`4^3\theta^{n-1}<p`$. A nonzero norm of $`\theta^j-1`$ is bounded by $`8\theta^{n-1}<p`$ for $`0<j<n`$, proving eligibility. Exactly the centers $`5\le i\le n-3`$ provide midpoints, leaving seven exceptions. The integer lattice $`\mathbb Z[\theta]`$ in its one real and two real coordinates from the complex embedding has fixed positive covolume. The native binary sums lie in an interval of length $`O(\theta^n)`$ at the real embedding and a disk of bounded radius at the complex embedding. Packing disjoint translates of a fixed fundamental cell gives $`O(\theta^n)`$ native sums, so the same upper bound holds after reduction.

Such reductions occur on a positive proportion of primes. The cubic has discriminant $`-23`$. For instance at primes $`p\equiv5\pmod{23}`$ the discriminant is a quadratic nonresidue by quadratic reciprocity. Frobenius negates the product of the three pairwise root differences, a square root of the discriminant. Its permutation of the three roots is consequently a transposition, leaving a root in $`\mathbb F_p`$. The prime number theorem in arithmetic progressions gives positive density, also after intersecting with the density-one set for the lower bound.
