# Ordinary binary growth from pair incidences among overlapping collisions

Let $`p`$ be an odd prime, $`n=\lceil\log_2 p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y_n`$ for the number of ordinary subset sums of its first $`n`$ powers and $`g=(\ln Y_n)/n`$. Place $`m\ge q\ge2`$ sites on an arithmetic progression of exponents of nonzero stride $`h`$ and span at most $`Cn`$, for a fixed $`C`$. The starting exponent is arbitrary. A block is successful if two different binary subsets of that block have the same sum at $`x`$. A successful block can use any subset of its sites in the signed difference.

Take any collection of $`q`$-element blocks in which every pair of sites occurs in exactly $`\lambda>0`$ blocks. Let $`\eta`$ be the fraction of successful blocks. At **every** eligible prime, any fixed $`q`$ and fixed positive lower bound on $`\eta`$ give $`Y_n\ge e^{cn}`$ with $`c>0`$ depending only on $`C,q`$ and that lower bound. The design, its placement on the progression, its multiplicities and all choices of successful signings may vary. No regularity of the successful subcollection is required.

For $`q\to\infty`$ at fixed $`C`$ and $`\eta\ge\eta_0>0`$, there is a quantitative bound

~~~math
 \liminf g\left(\frac{\ln q}{\ln\ln q}\right)^3\ \ge\ \frac1{12}.       \tag{1}
~~~

Conversely, along $`g\to0`$ any such design with $`g\ln(2q)=o(\ln(1/g))`$ satisfies

~~~math
 \eta\ \le\ \frac m{m-1}\,q(q-1)^2
       \exp\!\left[-(12^{-1/3}-o(1))g^{-1/3}\ln(1/g)\right].           \tag{2}
~~~

In particular almost every tested block is dissociated at the **original multiplier** even when $`\ln q\le (12^{-1/3}/3-\epsilon)g^{-1/3}\ln(1/g)`$, for fixed $`\epsilon>0`$. The span and relative density enter the estimate independently of the stride. The proof uses pair counts to bound the degree of a power at a common algebraic lift. An earlier criterion uses an assumed rank bound on an observed system of equations. [Earlier rank and cardinality tests](how-many-powers-fit-in-a-low-rank-system-of-binary-collisions.md)

## A degree bound from arbitrarily concentrated observations

Let $`z`$ be a nonzero algebraic number. On positions $`0,\ldots,m-1`$ suppose $`B>0`$ signed rows vanish at $`1,z,\ldots,z^{m-1}`$. This means each scalar product with the vector of powers is zero. Each row has at most $`q`$ sites, coefficients in $`\{-1,0,1\}`$, and is nonzero. Suppose any pair of sites belongs to at most $`t`$ rows, counting multiplicity. Then

~~~math
                          [\mathbb Q(z):\mathbb Q]\le\frac{m^2(q-1)t}{B}. \tag{3}
~~~

Delete any site in fewer than $`k=B/m`$ of the remaining rows, deleting the rows that contain it as well. If all sites were deleted, fewer than $`mk=B`$ rows would be lost, a contradiction. Write $`m'`$ for the number of surviving sites and $`R`$ for the surviving row matrix. Every site $`i`$ occurs in $`d_i\ge k`$ rows. Normalize column $`i`$ by $`d_i^{-1/2}`$, obtaining a positive semidefinite Gram matrix $`G`$ of size $`m'`$ with diagonal one. Its off-diagonal squared mass $`U`$ obeys

~~~math
 U=\sum_{i\ne j}G_{ij}^2
   \le \sum_{i\ne j}\frac{t\,t_{ij}}{d_i d_j}
   \le\frac{m'(q-1)t}{k},                                                \tag{4}
~~~

where $`t_{ij}`$ is the surviving pair count. Indeed $`|G_{ij}|\le t_{ij}/\sqrt{d_i d_j}`$, $`t_{ij}\le t`$, and $`\sum_{j\ne i}t_{ij}\le(q-1)d_i`$. For the nullity $`r`$ of $`R`$ one has

~~~math
                  \frac r{m'-r}\le \frac U{m'}.                        \tag{5}
~~~

The nonzero eigenvalues of $`G`$ sum to $`m'`$ and their squares sum to $`m'+U`$, so Cauchy–Schwarz gives this inequality.

Let $`D=[\mathbb Q(z):\mathbb Q]`$. The surviving powers have rational span of dimension at most $`r`$. Indeed all rational linear functionals on their ambient field take the power vector into $`\ker R`$, and the space of vectors obtained this way has dimension equal to their rational span. Within a block of $`D`$ consecutive original indices any sublist of the powers is independent by the minimal polynomial and $`z\ne0`$. Partition the original interval into $`\lceil m/D\rceil`$ such blocks, including a possible shorter last block. Then $`m'\le r\lceil m/D\rceil\le r(m/D+1)`$. Combining $`D\le mr/(m'-r)`$ with (4) and (5) proves (3). All inequalities allow repeated rows. The actual signed inner products in $`U`$ may also be used directly, including after retaining any collection of rows and its nonzero columns.

For the design in the theorem choose one collision per successful block. There are $`B=\eta\lambda m(m-1)/(q(q-1))`$ rows. Their pair counts are at most $`\lambda`$, including when the chosen collision omits sites. Formula (3) gives

~~~math
                      D\le \frac m{m-1}\,\frac{q(q-1)^2}{\eta}.         \tag{6}
~~~

There is a version which covers all short collisions on the progression at once. Choose a maximal family of collisions of weight at most $`q`$ in which any two supports meet in at most one site. Make an ordinary graph on the positions by joining all pairs occurring in any selected support. Every collision of weight at most $`q`$ contains an edge of this graph, by maximality, provided the collisions have lifted. Equation (3) with $`t=1`$ gives a single graph with at most

~~~math
                   \binom q2\,\frac{m^2(q-1)}{D}
~~~

edges meeting every such support in a pair. If the family is empty use the empty graph. Thus the pair concentration underlying (2) can be detected without specifying a design beforehand. The graph may be constructed from the modular collisions whenever they all lift by the next section.

## Transfer to the original prime

Along $`g\to0`$, the all-prime inverse gives a nontorsion algebraic unit $`\alpha`$ reducing to $`x`$, with $`d=[\mathbb Q(\alpha):\mathbb Q]\ll ng/\ln(1/g)`$ and $`H=\ln M(\alpha)\le g+O(e^{-c/g})`$. Every chosen row lifts as soon as $`d\ln q+CnH<\ln p`$. Indeed after translating to smallest exponent zero, a nonzero resultant with the minimal polynomial of $`\alpha`$ would be divisible by $`p`$ and have logarithm at most the left hand side. The inequality holds under the hypothesis on $`\ln q`$ in (2). Reversing the progression if necessary, take $`h>0`$. Dividing the lifted equations by the first power gives (6) for $`z=\alpha^h`$. [Inverse estimate, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

Put $`K=\mathbb Q(\alpha^h)`$ and $`u=N_{\mathbb Q(\alpha)/K}(\alpha)`$. This is a nontorsion unit because $`u^h=(\alpha^h)^{[\mathbb Q(\alpha):K]}`$. At every embedding of $`K`$ the positive logarithmic part of a product is at most the sum of the positive logarithmic parts. Consequently $`\ln M(u)\le H`$ and $`[\mathbb Q(u):\mathbb Q]\le D`$. At bounded $`D`$ this gives a positive lower bound for $`H`$ by finiteness of bounded-degree units of measure at most two. This contradicts $`g\to0`$ at any fixed $`q`$ and $`\eta\ge\eta_0>0`$.

At growing degree $`d_u`$, the Dobrowolski–Louboutin bound gives $`H\ge(9/4-o(1))(\ln\ln d_u/\ln d_u)^3`$. For (1), it suffices to take a subsequence along which the scaled $`g`$ is bounded. Then $`g\to0`$, $`g\ln q=o(1)`$ and all rows lift. As $`D\le O_{\eta_0}(q^3)`$, the eventually decreasing degree function gives the claimed constant $`(9/4)/3^3=1/12`$. For (2), if $`\eta>0`$ and $`g\to0`$ then $`d_u\to\infty`$ and $`\ln D\ge(12^{-1/3}-o(1))g^{-1/3}\ln(1/g)`$. Indeed $`v=\ln d_u`$ first satisfies $`v\gg g^{-1/3}`$, hence $`\ln v\ge(1/3)\ln(1/g)-O(1)`$, and substituting this in $`v\ge((9/4)^{1/3}-o(1))g^{-1/3}\ln v`$ gives the constant. Combining with (6) proves (2), which also holds for $`\eta=0`$. [Louboutin's constant as stated by Voutier](https://arxiv.org/pdf/1211.3110#page=2)

## When all sites of every block participate

If every block admits a collision with every coefficient a sign, choose such rows without pruning. All site counts equal $`d_0=\lambda(m-1)/(q-1)`$. Thus $`U\le m(m-1)\lambda^2/d_0^2=m(q-1)^2/(m-1)`$. Every site survives, so its power vector has rational span $`\min(m,D)\le r<m`$, yielding $`D\le r`$. Equation (5) now gives

~~~math
          D\le \frac{m(q-1)^2}{m-1+(q-1)^2}<(q-1)^2 \quad(q\ge3).     \tag{7}
~~~

Thus the constant in (1) improves to $`(9/4)/2^3=9/32`$ under full participation, by the same argument with $`D\le q^2`$. If all block signings can be chosen balanced, the constant vector supplies one further independent kernel vector whenever $`z`$ is nontorsion. Indeed $`1`$ is distinct from all conjugates of $`z`$ and the corresponding Vandermonde matrix has rank $`D+1`$ on the $`m>D`$ consecutive sites.

There is a numerical all-prime consequence. For $`3\le q\le8`$, span at most $`24n`$ and full participation, $`Y_n>e^{n/55}`$. If $`n\ge256`$ and $`g\le1/55`$, the explicit inverse supplies $`d\le(\ln p)/12`$ and $`H<3/160`$. The resultant lifts each row because

~~~math
          \frac{\ln8}{12}+\frac{24\cdot3}{160}\frac{256}{255\ln2}<1.
~~~

Then (7) yields $`D<49`$. The verified degree minima through degree 54, together with Smyth's nonreciprocal bound, place the measure of every nontorsion unit of degree at most 48 above $`e^{3/160}`$. Applying this to $`u`$ contradicts $`H<3/160`$. For $`n\le255`$, successive additions of nonzero directions give $`Y_n\ge\min(p,n+1)>e^{n/55}`$. The unresolved case includes multipliers for which every bounded-block-size design has a vanishing fraction of successful blocks. [Explicit inverse estimate](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [Degree minima and the exhaustive census](../2026-12-14/the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

## One set of distances hitting every short collision

Index the progression by the integers $`0,\ldots,m-1`$. For a support $`S`$ write $`\Delta^+ S=\{j-i:i,j\in S,\ i<j\}`$. Let $`\tau_q`$ be the minimum size of a subset of $`\{1,\ldots,m-1\}`$ intersecting $`\Delta^+ S`$ for **every** modular collision support $`S`$ of size at most $`q`$. Set $`\tau_q=0`$ when no such support exists. Whenever these rows lift to $`z=\alpha^h`$ as above, there is a set $`T`$ of distances, found directly from the modular supports, with

~~~math
                    \tau_q\le |T|\le\frac{2q(q-1)^3m}{D},
               \qquad D=[\mathbb Q(z):\mathbb Q].                       \tag{8}
~~~

To construct $`T`$, greedily select collision supports whose positive difference sets are disjoint from the difference sets of all previously selected supports. At maximality their union $`T`$ hits every collision. Each support has at least two sites since every power is nonzero. If $`B>0`$ supports have been selected, choose one signed row on each and translate each row by all $`0,\ldots,m-1`$. All $`mB`$ rows vanish at the native $`z`$ and fit in $`2m`$ sites. A fixed pair of positions has some positive difference $`a`$. At most one selected support realizes $`a`$. Within that support at most $`q-1`$ pairs realize it, and each such pair has at most one translate onto the fixed positions. Formula (3) with pair multiplicity $`q-1`$ gives $`mB\le(2m)^2(q-1)^2/D`$. Each selected support contributes at most $`q(q-1)/2`$ distances, proving (8), also when $`B=0`$. Translation here takes place after lifting the original rows, so the lifting estimate uses only the original span $`Cn`$.

Along $`g\to0`$ with $`g\ln(2q)=o(\ln(1/g))`$, (8) and the degree lower bound in the transfer proof give

~~~math
 \frac{|T|}{m}\le 2q(q-1)^3
       \exp\!\left[-(12^{-1/3}-o(1))g^{-1/3}\ln(1/g)\right].            \tag{9}
~~~

Consequently $`\tau_q/m\ge\delta>0`$ at bounded $`q`$ forces a positive original growth rate at all eligible primes. At $`q\to\infty`$ with this same lower density one has

~~~math
        \liminf g\left(\frac{\ln q}{\ln\ln q}\right)^3
                    \ge \frac{9}{256}.                                  \tag{10}
~~~

Indeed on any subsequence on which the scaled expression stays bounded, $`g\to0`$ and $`g\ln(2q)=o(1)`$, so all rows lift. Equation (8) implies $`D\le 2q(q-1)^3/\delta`$. The degree estimate for the nontorsion relative norm $`u`$ gives (10) with coefficient $`(9/4)/4^3`$. The tested lower density concerns the *minimum* size of a hitting set, so an unnecessarily large choice of $`T`$ supplies no growth inference.
