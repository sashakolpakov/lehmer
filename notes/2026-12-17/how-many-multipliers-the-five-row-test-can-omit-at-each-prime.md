# How many multipliers the five-row test can omit at each prime

Put $`n=\lceil\log_2p\rceil`$. Let $`B=B(p)`$ be any positive integer tending to infinity with $`\ln B=o(n)`$. Write $`S_{w,B}(x)=\{\sum_{j=0}^{w-1}c_jx^j:0\le c_j\le B\}`$ using integer digits. All multipliers in this note have order in the interval $`\sqrt p<\mathop{\rm ord}_p(x)\le(p-1)/2`$. Write $`h=\inf_\alpha\ln M(\alpha)`$ over nontorsion algebraic units, and $`\lambda=\ln M(P_0)`$ for the degree-ten Lehmer polynomial.

**Counting formula.** Fix $`D>0`$ and $`w=\lceil D\ln p\rceil`$. List the cardinalities $`|S_{w,B}(x)|`$ in nondecreasing order, one entry per multiplier in the interval. Write $`Q_r(p)`$ for entry $`r`$. For every constant $`C>0`$, every positive integer rank $`r(p)\le 1+Cn/\ln B`$, and every set $`\mathcal P`$ of relative natural density one among the primes,

~~~math
       \liminf_{\substack{p\to\infty\\p\in\mathcal P}}
             \frac{\ln Q_{r(p)}(p)}{\ln p}=\min(1,Dh).                     \tag{1}
~~~

Taking $`D=1`$ recovers the coefficient $`h`$ of the leading modular term since $`h\le\lambda<1`$. The same limit inferior holds for the smallest surviving count after any deletion of at most $`Cn/\ln B`$ multipliers, by comparison with ranks one and $`1+\lfloor Cn/\ln B\rfloor`$. The elements of order $`(p-1)/2`$ alone number $`\varphi((p-1)/2)\gg\sqrt p`$, so these ranks exist at all large primes. [The coefficient in the level-four Hecke limit](the-exact-distance-of-a-hecke-translate-of-the-odd-score-series-from-level-four.md#the-endpoints-of-the-coefficient-range)

**Collision test.** Put $`e_B=8\exp(-B/128)`$. For sufficiently large primes take

~~~math
 w=\left\lceil\frac{\ln p}{5(\lambda-e_B)}\right\rceil
   =\frac{\ln p}{5\lambda}+O(1+n e^{-B/128}).
~~~

For $`B=\lceil256\ln n\rceil`$ or $`B=n^2`$ one can instead take exactly $`w=\lceil\ln p/(5\lambda)\rceil`$. In each case $`w<n`$ eventually. Write $`y=(x-1)/(x+1)`$. A multiplier fails the test if the map

~~~math
 S_{w,B}(x)^5\longrightarrow\mathbb F_p,\qquad
 (s_0,\ldots,s_4)\longmapsto\sum_{i=0}^4u^is_i
~~~

is injective for every $`u=x^a y^b`$ with $`|a|\le n^2`$ and $`\lceil n/8\rceil\le |b|\le n^2`$. A collision requires unequal residues in at least one coordinate.

* If $`h=\lambda`$, there are zero failures at every sufficiently large prime. In fact there is a collision for every nonzero $`u`$.
* If $`h<\lambda`$, then for every fixed $`C>0`$ a positive proportion of primes in every sufficiently large dyadic interval have more than $`Cn/\ln B`$ failures.

Thus allowing $`O(n/\ln B)`$ failures per prime on a density-one set leaves the sharp benchmark test equivalent to $`h=\lambda`$. The allowance is $`O(n/\ln\ln n)`$ for the logarithmic cap. [Basic five-row theorem and ordinary binary bound](five-short-rows-at-the-exact-first-drop-threshold.md)

## Uniform lower bounds

Use the finite degree-and-measure estimate for the digit box. Its first alternative is $`\ln|S|\ge\ln p-8w e^{-T}`$. In the other alternative a primitive irreducible noncyclotomic polynomial vanishes at the multiplier, with degree $`d\ge1`$ and log measure $`H`$, and

~~~math
 \ln|S|\ge wH+(z-\ln K-2\ln p/w)d-8we^{-T},\qquad
 z=\ln\frac{\sqrt\pi B}{4\sqrt e\,T},\quad K=(1-e^{-1/(2e)})^{-1}.
~~~

Here $`T\ge2`$ and the coefficient of $`d`$ must be positive. The proof applies when $`w/\ln p`$ varies over a fixed compact interval of positive reals with that coefficient bounded below by a positive constant. It uses $`z>2\ln p/w`$ to find an equal pair of ranks and $`H<\ln p/w`$ to bound the codimension cost. The order hypothesis holds uniformly in our interval. Every marked factor in this argument has $`H\ge h`$ since a nonunit with nonzero constant term has measure at least two. [Prefix estimate and proof](../../research/lehmer-mahler-measure/effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#a-finite-bound-involving-the-degree-and-the-measure)

For (1) take $`T=\max(2,\sqrt{\ln B})`$. The degree coefficient tends to infinity and $`we^{-T}=o(\ln p)`$. This gives the lower bound even at rank one. For the collision test take $`T=B/128`$. Then $`z=\ln(32\sqrt{\pi/e})`$ and $`z-\ln K-10\lambda>0`$. If $`h=\lambda`$ both alternatives give $`|S|^5>p`$ for all large primes, using the positive degree term at the chosen width. The two unpadded cases follow from the basic five-row theorem. This proves the zero-failure branch.

The two-cusp comparison gives a quantitative consequence in the other direction at a single prime. Let $`C_0`$ denote the dyadic series weighted by benchmark log score minus minimum log score and $`R_{C_0}`$ its radial residues. The already established identity gives $`2R_{C_0}(1/8)-R_{C_0}(1/4)=64(\lambda-h)`$. Suppose the five-row map at cap $`n^2`$ and unpadded width is injective for even one scalar at a sufficiently large prime. The same-mark degree estimate gives a unit of degree $`d\ge56`$ with $`w(\lambda-H)\ge(2\ln n-\ln\ln n-O(1))d-O(1/n)`$. Substituting $`h\le H`$ yields

~~~math
 2R_{C_0}(1/8)-R_{C_0}(1/4)
 \ge (7168-o(1))\frac{\ln n}{w}.
~~~

This uses a failure at one finite-field multiplier to bound a discrepancy between two fixed modular cusps. Equation (1) instead recovers their exact discrepancy from the surviving counts on unbounded primes. [Two-cusp residue identity](the-exact-distance-of-a-hecke-translate-of-the-odd-score-series-from-level-four.md#a-transformation-test-on-the-original-dyadic-widths) · [Degree estimate for a failure at one prime](five-short-rows-at-the-exact-first-drop-threshold.md#why-the-number-of-rows-suffices-at-the-benchmark)

## Many roots of one residue at the same prime

Fix a nontorsion unit $`\alpha`$ of degree $`d`$ and log measure $`H`$. Let $`J(p)`$ be any positive integer tending to infinity with $`J(p)=O(\ln p)`$. Given any constant $`A>0`$, a positive proportion of the primes in each sufficiently large dyadic interval have a reduction $`z`$ of $`\alpha`$ and more than $`A J(p)`$ distinct multipliers as follows. Each of the counted elements $`x`$ is a square, has order greater than $`\sqrt p`$ and satisfies $`x^k=z`$ for some $`1\le k\le J(p)`$.

To prove this take a fixed primorial $`M`$ and the splitting field of the minimal polynomial of $`\alpha`$ evaluated at $`T^{2M}`$. Its degree is at most $`d!(2M)^{d+1}`$ by adjoining the original roots, the roots of unity and one radical per conjugate. Completely split primes have dyadic proportion tending to the reciprocal of the field degree. At them $`2M\mid p-1`$ and $`z`$ is a $`2M`$th power. Outside a set of dyadic proportion tending to zero the reduction also has order greater than $`\sqrt p`$. Indeed orders at most $`\sqrt X/\ln X`$ cost $`o(X/\ln X)`$ primes in $`(X,2X]`$ by the product of the norms of $`\alpha^j-1`$. The shifted-prime divisor estimate excludes $`o(X/\ln X)`$ more primes with a divisor of $`p-1`$ between $`\sqrt X/\ln X`$ and $`\sqrt{2X}`$. [Prime splitting and the norm argument](https://arxiv.org/pdf/1810.13363#page=4) · [Shifted-prime divisor estimate at the square-root scale](on-slow-multipliers-with-nearly-full-digit-boxes-at-scattered-positions.md)

Let $`Y=M^{d+4}`$ and first remove from the possible exponents all multiples of primes at most $`Y`$. Among the integers up to $`U`$ this retains $`U\prod_{q\le Y}(1-1/q)+O_Y(1)`$, with the product over primes. Its leading factor is $`\gg1/\ln Y`$ by Mertens' theorem. For a given prime $`p`$, larger prime divisors of $`p-1`$ remove at most $`U R_p`$ further choices, where $`R_p=\sum_{Y<q\le J(p),\,q\mid p-1}1/q`$. The mean of $`R_p`$ over the dyad is $`O(1/Y)`$ by Brun–Titchmarsh, since $`q=O(\ln X)`$. The proportion with $`R_p`$ exceeding half the Mertens product is therefore $`O((\ln Y)/Y)`$. For large fixed $`M`$ this is less than half the splitting proportion. At every remaining split prime, simultaneously for each $`s\mid M`$, the interval through $`J(p)/s`$ contains $`\gg J(p)/(s\ln Y)`$ integers $`j`$ coprime to $`p-1`$. The fixed errors $`O_Y(1)`$ are absorbed since $`J(p)\to\infty`$. [Brun–Titchmarsh inequality](https://www.math.nsysu.edu.tw/~pjwong/stuff/Titchmarsh.pdf#page=8)

For each such pair, $`k=sj`$ has $`\gcd(k,p-1)=s`$, so all exponents are distinct. The equation $`x^k=z`$ has precisely $`s`$ solutions, all squares since $`2s\mid p-1`$ and $`z`$ is a $`2M`$th power. Their orders are at least the order of $`z`$. The solution sets at two different exponents are disjoint, since a common root would have order at most their difference. The count is $`\gg_d J(p)\tau(M)/\ln(2M)`$, where $`\tau(M)`$ counts divisors. This factor divided by $`J(p)`$ tends to infinity along primorials. Choosing $`M`$ before sending $`X`$ to infinity proves the claim. The positive prime proportion may depend on $`\alpha`$ and $`A`$.

## Counting the endpoints at all these multipliers

For each complex $`\xi`$ with $`\xi^k=\alpha`$ split the $`w`$ positions by their indices modulo $`k`$. Each nonempty row of length $`l`$ is a scaled row of powers of $`\alpha`$. At $`\alpha`$ the number of signed endpoint values with digit magnitudes at most $`B`$ is bounded by $`C_\alpha (B l)^d e^{lH}`$ using the embedding lattice of the fixed number field. Thus, for $`1\le k\le w`$, the number of signed endpoints at $`\xi`$ is at most

~~~math
 \exp\{wH+dk\ln[C_\alpha B(1+w/k)]\}.                                    \tag{2}
~~~

The bound also holds after reduction at any solution $`x^k=z`$, by splitting positions directly at $`z`$ or by lifting $`x`$ to a root of $`T^k-\alpha`$. For the lifting statement, reduce the complete monic factorization into linear factors at any prime above the selected reduction of $`\alpha`$. [Embedding-box bound for bounded digits, Lemma 5](https://arxiv.org/pdf/1810.13363#page=4)

Given $`\epsilon>0`$, take $`J=\lfloor c n/\ln B\rfloor`$ for small enough $`c=c_{\alpha,\epsilon,D}>0`$. In (2) we have $`k\ln B\le cn`$, and $`k\ln[C_\alpha(1+w/k)]=o(n)`$ uniformly for $`k\le J`$ since $`J=o(n)`$. Thus the correction in (2) is at most $`\epsilon\ln p`$ for all large primes. For (1), if $`Dh<1`$, choose $`\alpha`$ with $`DH`$ as close to $`Dh`$ as desired. Apply the many-roots result with $`A`$ large enough that the number of roots exceeds the tested rank. At all these roots the normalized log count is at most $`DH+\epsilon+o(1)`$. Each dyad has a positive proportion of such primes, and a density-one set misses a vanishing proportion there. This proves the upper bound in (1). When $`Dh\ge1`$ the field size gives the upper bound directly.

## Simultaneous separation of the five-row maps

Suppose $`H<\lambda`$ and use the width of the collision test. Every root $`\xi`$ of $`T^k-\alpha`$ is a nontorsion unit. Its minimal polynomial divides $`P_\alpha(T^k)`$, of Mahler measure $`e^H`$. Hence $`\ln M(\xi)\le H<\lambda`$. In particular $`\xi`$ is reciprocal and has degree at least 56. The height separation used for one fixed multiplier holds uniformly here. With $`\beta=(\xi-1)/(\xi+1)`$ and $`\gamma=\xi^a\beta^b`$ we have $`h_{\rm W}(\gamma)\ge |b|h_{\rm W}(\beta)>0.117 |b|`$. A nonzero polynomial of degree at most four whose coefficients are signed row values at $`\xi`$ could vanish at $`\gamma`$ only if

~~~math
 h_{\rm W}(\gamma)\le\ln(5wB)+(w-1)\frac{\ln M(\xi)}{\deg(\xi)} .
~~~

The right side is at most $`o(n)+(1+o(1))n\ln2/(5\cdot56)`$, strictly below the lower bound for $`|b|\ge n/8`$. [Height inequalities and proof of nonvanishing](five-short-rows-at-the-exact-first-drop-threshold.md#separation-in-characteristic-zero)

Choose $`\epsilon>0`$ with $`H/\lambda+5\epsilon<1`$ and $`c`$ as in (2). A collision at a reduction of $`\xi`$ comes from five signed row values there. Their native lifts are not all zero because the tuples differ as residues. By (2) there are at most $`X^{H/\lambda+5\epsilon+o(1)}`$ native tuples per choice of parameters on $`(X,2X]`$. Each native evaluation is nonzero by height separation. Clear denominators by multiplying by $`(\xi+1)^{4b}`$ for $`b>0`$, or $`(\xi-1)^{4|b|}`$ for $`b<0`$. Each conjugate of $`\xi`$ and its inverse is bounded in modulus by a constant depending only on $`\alpha`$. The integer norm of the cleared value therefore has logarithmic absolute value $`O_\alpha(n^3)`$, since $`\deg(\xi)\le dk`$, $`|a|,|b|\le n^2`$, $`w=O(n)`$ and $`\ln B=o(n)`$.

Every collision prime divides one of these nonzero norms. There are only polynomially many choices of $`k,\xi,a,b,w`$, counting all roots of $`P_\alpha(T^k)`$ through $`k=O(n)`$. Even if $`B(p)`$ varies irregularly on the dyad, there are at most $`\exp(o(n))`$ distinct integer caps there. Include only pairs $`B,k`$ with $`k\le cn/\ln B`$. The set of collision primes still has size at most $`X^{H/\lambda+5\epsilon+o(1)}=o(X/\ln X)`$. After deleting it, the many-roots construction supplies more than $`Cn/\ln B`$ multipliers on the same primes, each failing at every allowed shear.

## A fixed number of ordinary binary rows

For the positive-gap question use $`S=S_{n,1}(x)`$ and $`u=x^a((x-1)/(x+1))^n`$ with $`|a|\le n^2`$. The following statement is equivalent to a positive gap.

> There are fixed $`K\ge2`$ and $`C>0`$ and a density-one set of primes such that, at every sufficiently large prime in the set, all but at most $`Cn`$ multipliers in the order interval have a collision on $`S^K`$ for at least one permitted $`u`$.

If $`h>0`$ the finite-field growth theorem gives $`|S|\ge p^\delta`$ on a density-one set throughout this order interval for some $`\delta>0`$. Taking $`K>1/\delta`$ gives collisions by pigeonhole. The published formulation uses base-two logarithms and includes degree $`\lfloor\log_2p\rfloor`$. At an odd prime this degree is exactly $`n-1`$, so the two endpoint sets agree. [Breuillard and Varjú, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

For the converse fix any proposed $`K,C`$ and suppose $`h=0`$. Choose $`0<\eta<1/55`$ so that $`K\eta\log_2 3<\ln2`$. Fix $`\alpha`$ with $`H<\eta/2`$. In (2) at $`B=1,w=n`$ we can take $`J=\lfloor c n\rfloor`$ by choosing $`c`$ small enough that $`dc\ln[C_\alpha(1+1/c)]<\eta/2`$. The correction term is increasing in $`k`$ for $`C_\alpha\ge1`$. Hence all the constructed roots have $`|S|\le e^{\eta n}`$. The ordinary binary separation theorem on a density-one set gives injectivity for every allowed $`a`$ once $`|S-S|^K\le p\exp(-C'\ln p/\ln\ln p)`$. This follows from $`|S-S|\le|S|^{\log_2 3}`$ and the strict choice of $`\eta`$. Taking $`A`$ large in the many-roots lemma now gives more than $`Cn`$ failures on a positive proportion of primes, contradicting the proposed upper count. [Binary separation and signed digit bound](five-short-rows-at-the-exact-first-drop-threshold.md#a-sufficient-condition-using-ordinary-binary-digits)

The upper count of failures for any fixed number of ordinary binary rows remains open. Its allowance is linear in the bit length at each tested prime.
