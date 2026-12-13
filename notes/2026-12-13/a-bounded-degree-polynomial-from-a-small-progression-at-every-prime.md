# A bounded-degree polynomial from a small progression at every prime

Let $`r\ge1`$ and $`0<\delta,\eta\le1`$, with $`\delta<1`$. Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$ and $`x\in\mathbb F_p^\times`$ have order greater than $`2n`$. Suppose that at least $`\eta n`$ of $`1,x,\ldots,x^{n-1}`$ belong to a translated generalized arithmetic progression $`B`$ on at most $`r`$ generators, with $`|B|\le p^{1-\delta}`$. Size means the number of distinct residues. The coordinate presentation may have repeated values.

**All-prime conclusion.** For every fixed $`\tau>0`$ and every sufficiently large prime satisfying these conditions, there exist a positive integer $`d\le D(r,\delta,\eta,\tau)`$ and a primitive irreducible polynomial $`P\in\mathbb Z[T]`$ such that
```math
 P(x^d)=0\pmod p,\qquad
 1\le\deg P\lt r/\delta,\qquad M(P)\le p^\tau.          \tag{1}
```
Here $`M`$ is multiplicative Mahler measure. The upper degree is $`\lceil r/\delta\rceil-1`$, independent of both the visit fraction and the chosen height exponent. It is attained by fixed algebraic sources below. In particular the number of eligible multipliers per prime is $`p^{o(1)}`$ at fixed $`r,\delta,\eta`$, allowing the progression itself to vary without constraint on its generators. Indeed a primitive polynomial of bounded degree and measure $`p^\tau`$ has all coefficients $`O_{r,\delta}(p^\tau)`$, and each $`P(T^d)`$ has bounded degree. Take $`\tau`$ arbitrarily small in this count.

**Binary conclusion.** Fix $`0<\kappa<1`$. With at most $`X^\kappa`$ exceptional primes in each sufficiently large dyad $`X<p\le2X`$, every such orbit has $`\exp(c_{r,\delta,\kappa} n)`$ distinct binary sums, with $`c_{r,\delta,\kappa}>0`$ independent of $`\eta`$. The visiting sites themselves have $`\exp(c_{r,\delta,\kappa,\eta} n)`$ distinct sums. A proof using one collision polynomial already gives a power saving in the exceptional count. The span of several polynomial relations below gives (1) and permits arbitrarily small fixed $`\kappa`$ for any fixed rank. [Single-polynomial argument and native growth](dense-visits-to-bounded-rank-progressions-force-exponential-binary-growth.md)

## Counting the short independent relations

Choose a large fixed integer $`k`$. The finite progression theorem gives $`k+1`$ visiting exponents in arithmetic progression with some bounded positive stride $`d`$. Indeed, by dividing the exponent range into blocks, one block of a sufficiently large fixed length has density at least $`\eta/2`$. Its length depends only on $`k,\eta`$. Put $`y=x^d`$. The consecutive differences along these visits are a common nonzero scalar times $`1,y,\ldots,y^{k-1}`$, and all belong to $`B-B`$. [Szemerédi's theorem](https://doi.org/10.4064/aa-27-1-199-245)

Let $`\Lambda`$ be the full-rank integer lattice of coefficient vectors of degree less than $`k`$ whose polynomials vanish at $`y`$ modulo $`p`$. Choose linearly independent lattice points successively, each of smallest supremum norm outside the span of its predecessors, and write $`H_1\le\cdots\le H_k`$ for their norms. For every integer $`h\ge1`$ the number $`N_h`$ of images of $`[0,h]^k\cap\mathbb Z^k`$ satisfies
```math
    c_k\prod_{i=1}^k\min(h,H_i)
             \ \le\ N_h\ \le\ (2kh+1)^r |B|.                          \tag{2}
```
The upper bound covers the dilated coordinate box for sums of $`k`$ visiting differences by translates of $`B`$. Specifically a coordinate interval originally of length $`L`$ needs at most $`2kh+1`$ translates to cover $`[-kh(L-1),kh(L-1)]`$. This uses image cardinality throughout.

For the lower bound a fiber contains at most $`|\Lambda\cap[-h,h]^k|`$ points, by subtracting one of them. Take an integer basis of $`\Lambda`$ adapted to the successive real spans of the chosen independent points. Such a basis exists since the intersection of each span with $`\Lambda`$ is saturated. For coordinate $`i`$ take the least nonnegative power of two $`q_i`$ strictly larger than $`2h/H_i`$. Two points of this lattice cube having the same respective coordinates modulo $`q_i`$ must coincide. Otherwise let $`j`$ be the last index at which their coordinates differ. Their difference divided by $`q_j`$ belongs to the lattice, since $`q_j`$ divides $`q_i`$ for $`i\le j`$. It lies outside the span of the first $`j-1`$ chosen vectors and has norm at most $`2h/q_j<H_j`$, a contradiction. Thus the fiber size is at most $`\prod q_i\ll_k\prod\max(1,h/H_i)`$, giving (2). In particular, taking $`h=H_{k-r}`$ gives
```math
                   \prod_{i=1}^{k-r} H_i\ll_{k,r} p^{1-\delta}.       \tag{3}
```

## Extending a rational polynomial span by shifts

Write $`a_i=\log_p H_i`$. Choose an integer $`S=S(r,\delta)`$ large enough that $`\sum_{s=0}^S 1/(r+s)>8/\delta`$, and take $`k>2(r+S)`$. For sufficiently large $`p`$, (3) gives $`\sum_{i\le k-r}a_i\le1-\delta/2`$. Consequently some $`0\le s\le S`$ satisfies $`2(r+s)a_{k-r-s}\le\delta/4`$. Otherwise summing these individual lower bounds exceeds one. Put $`c=r+s`$ and $`m=k-c`$. The first $`m`$ coefficient vectors represent independent integral polynomials $`F_1,\ldots,F_m`$. Let $`V`$ be their span over $`\mathbb Q`$, let $`l-1`$ be its largest degree, and let $`G`$ be their primitive integral greatest common divisor. In particular $`m\le l\le k`$.

For any polynomial space $`V`$ of positive dimension $`m`$, multiplication by $`T`$ increases the dimension of $`V+TV`$ to at least $`m+1`$. Equality implies that $`V`$ consists of one polynomial times all polynomials of degree below $`m`$. To see this, when equality holds the part of $`V+TV`$ of degree at most $`l-1`$ is precisely $`V`$, because $`TV`$ contains a polynomial of degree $`l`$. A polynomial of smallest degree in $`V`$ can therefore be successively multiplied by $`T`$ while its degree stays at most $`l-1`$. Its resulting powers span the whole space, since all degrees in $`V`$ lie between these two extremes. This proves the equality claim.

Let $`V_j=V+TV+\cdots+T^j V`$. Until it consists of all multiples of $`G`$ in its degree range, its dimension increases by at least two per step, while the degree range increases by one. Its codimension starts at most $`c`$ and cannot fall below $`\deg G`$. Once all such multiples occur, subsequent steps retain this property. Thus $`V_c`$ consists of precisely all multiples of $`G`$ of degree less than $`l+c`$, and $`\deg G\le c`$.

Extend the original $`m`$ rows to a basis of $`V_c`$ using available shifted rows. This takes at most $`2c`$ extra rows, each of norm at most $`H_m`$. Every maximal minor of the extended coefficient matrix has magnitude at most
```math
     C_k\left(\prod_{i\le m}H_i\right)H_m^{2c}
                  \ll_{k,r}p^{1-\delta+\delta/4}\lt p.                    \tag{4}
```
A nonzero maximal minor survives reduction, so the row rank equals its rational value. All the rows are integral multiples of $`G`$ in the polynomial ring, by Gauss's lemma. Their reductions thus lie in the span of $`\overline G,T\overline G,\ldots,T^{l+c-\deg G-1}\overline G`$. These are independent since $`G`$ is primitive. Their number is exactly the row rank, even if the leading coefficient of $`G`$ vanishes modulo $`p`$. The reduced span therefore contains $`\overline G`$. Every row vanishes at $`y`$, which forces $`G(y)=0`$ modulo $`p`$. Choose a primitive irreducible factor $`P`$ of $`G`$ vanishing at $`y`$. Since $`P`$ divides $`F_1`$, multiplicativity of measure, Jensen's inequality and (3) give
```math
 \deg P\le r+S,\qquad M(P)\le M(F_1)\le\sqrt k\,H_1
              \ll_{k,r}p^{(1-\delta)/(k-r)}.                           \tag{5}
```
Here $`S`$ was chosen before $`k`$. Thus one can prescribe an arbitrarily small exponent in (5) with a single bound on the degree.

## The degree cutoff and the binary sums

Suppose $`e=\deg P>r/\delta`$. Use the first $`e`$ consecutive differences on the same progression; take $`k\ge r+S`$ as above. Applying the upper covering bound in (2) at length $`e`$ to a coefficient cube of side $`h\asymp_{e,r}p^{(1-\delta)/(e-r)}`$ with a sufficiently large implicit constant produces a collision. Its difference gives a nonzero polynomial $`W`$ of degree less than $`e`$, with coefficients of magnitude at most $`h`$, and $`W(y)=0`$ modulo $`p`$. The integer resultant of $`W,P`$ is nonzero, divisible by $`p`$, and bounded by
```math
             (eh)^e M(P)^{e-1}.
```
This follows by evaluating $`W`$ at the complex roots of $`P`$ and including the leading coefficient of $`P`$. The exponent $`e(1-\delta)/(e-r)`$ is strictly less than one for each possible integer $`r/\delta<e\le r+S`$. Choose $`k`$ in (5) large enough for all of these finitely many margins and for the requested $`\tau`$. This makes the nonzero resultant smaller than $`p`$, which is impossible. This proves (1) except for strictness when This follows by evaluating $`W`$ at the complex roots of $`P`$ and including the leading coefficient of $`P`$. The exponent $`e(1-\delta)/(e-r)`$ is strictly less than one for each possible integer $`r/\delta<e\le r+S`$. Choose $`k`$ in (5) large enough for all of these finitely many margins and for the requested $`\tau`$. This makes the nonzero resultant smaller than $`p`$, which is impossible. r/\delta`$ is an integer.

## Removing the integer endpoint

It remains to prove
```math
                              \deg P\lt r/\delta.                           \tag{6}
```
This matters when $`r/\delta`$ is an integer. It allows a different bounded stride, with the same prescribed height bound.

Here is a finite estimate that also detects the height at the endpoint. Suppose $`r<e=\deg P`$ and choose a fixed $`L>e(e-1)/r+2`$ with $`L>e`$. Use a possibly much longer initial progression for (5) so that the preliminary recovery uses a height exponent less than $`1/(2(L+e))`$ and with at least $`L+1`$ visits on that stride. The preceding proof allows this since $`L`$ can be chosen in advance for all possible degrees in (1). Use (2) at length $`L`$ on this progression. If an integral modular relation of coefficient norm $`H`$ and degree less than $`L`$ is not divisible by $`P`$ in the polynomial ring, its resultant with $`P`$ is a nonzero multiple of $`p`$, and hence
```math
                        H\ge L^{-1}p^{1/e}M(P)^{-(L-1)/e}.
```
This is larger than the coefficient norm of $`P`$ for large $`p`$, by the height exponent just prescribed. There are $`L-e`$ independent shifts of $`P`$ at width $`L`$. Thus the first $`L-e`$ minima are achieved by multiples of $`P`$, and all remaining minima obey the resultant lower bound.

The integral multiples of $`P`$ of degree below $`L`$ have the integer basis $`P,TP,\ldots,T^{L-e-1}P`$ by primitivity. Its Euclidean covolume is at least $`c_{L,e}M(P)^{L-e}`$. Indeed it is homogeneous of degree $`L-e`$ in the coefficient vector of $`P`$. On the compact real unit sphere of such vectors the shifted rows are always independent, so their covolume has a strictly positive minimum. The Euclidean coefficient norm bounds the measure from above by Jensen. Hadamard's inequality now bounds the product of the first $`L-e`$ minima below by this covolume up to a constant depending on $`L`$. Using the next $`e-r`$ minima in (3), with the upper bound $`C_{L,r}|B|`$ from (2), gives
```math
       |B|\ \ge\ c_{L,e,r}\,p^{1-r/e}
                    M(P)^{\,r(L-1)/e-(e-1)}.                           \tag{7}
```
The exponent of the measure is positive. In particular if $`e\delta=r`$, then $`M(P)`$ is bounded independently of $`p,\eta`$ and of the stride. Only finitely many primitive irreducibles are possible at that degree.

Fix such a polynomial and a root $`\beta`$. It is nonzero and nontorsion, since the order of $`x^d`$ tends to infinity with $`p`$ and $`d`$ is bounded. In particular $`M(\beta)>1`$. If a positive power of $`\beta`$ has smaller degree, its minimal polynomial supplies (6) at the corresponding multiple of the original stride. To check reduction, the minimal polynomial of $`\beta^h`$ evaluated at $`T^h`$ is divisible by $`P(T)`$ over the integers. All heights and chosen powers here are bounded since the list is finite.

Otherwise $`\mathbb Q(\beta^h)=\mathbb Q(\beta)`$ for every $`h\ge1`$, and $`M(\beta^h)=M(\beta)^h`$ by the power rule for the absolute Weil height and the fixed degree. Choose a fixed integer $`h`$ so large that (7) with measure $`M(\beta)^h`$ exceeds $`p^{1-r/e}`$. A densest residue class of visiting indices modulo $`dh`$ still has density at least $`\eta`$. In its stride units find $`L+1`$ visits in arithmetic progression with a further bounded stride $`u`$. The new marked polynomial is the minimal polynomial of $`\beta^{hu}`$, of degree $`e`$ and measure at least $`M(\beta)^h`$. These choices range over a fixed finite list, so for sufficiently large $`p`$ the height condition for (7) holds. Applying (7) on that progression contradicts $`|B|\le p^{1-\delta}`$. This proves (6) at every sufficiently large prime, including for nonmonic marked polynomials. In particular the all-prime source degree is at most $`\lceil r/\delta\rceil-1`$.

## Exact threshold for a fixed algebraic source

For a fixed nonzero nontorsion algebraic number $`\alpha`$, put $`e_*=\min_{h\ge1}[\mathbb Q(\alpha^h):\mathbb Q]`$. At degree-one reductions of $`\alpha`$ the criterion for a fixed positive density of visits in a rank-$`r`$ progression of cardinality at most $`p^{1-\delta}`$ is exactly
```math
                               e_*\lt r/\delta .                            \tag{8}
```
Here the order cutoff is imposed on the reduction as above. If the inequality fails, the maximum fraction of visits tends uniformly to zero on the eligible reductions. If it holds, one positive fraction works at every sufficiently large eligible reduction.

For necessity take $`\tau<1/(2[\mathbb Q(\alpha):\mathbb Q])`$. The bound for the possible strides in (6) is fixed. The resultant of the candidate $`P`$ and the minimal polynomial of $`\alpha^d`$, if nonzero, is at most $`C_{\alpha,D,r,\delta}M(P)^{[\mathbb Q(\alpha):\mathbb Q]}<p`$, by evaluation at the fixed conjugates. Since $`x^d`$ is a common modular root, the two polynomials must be associates. Thus (6) gives (8).

For sufficiency choose a stride $`d`$ attaining the minimum, put $`\beta=\alpha^d`$ and $`e=e_*`$. In a fixed rational power basis, multiplication by $`\beta`$ has a fixed rational matrix. Clearing the denominators of the first $`L`$ powers by one common integer power gives coordinate magnitudes at most $`C_\beta^L`$ and hence a rank-$`e`$ box of volume at most $`\exp(C'_\beta L)`$. Its modular image contains a scalar copy of the first $`L`$ powers of $`\beta`$ at all sufficiently large degree-one reductions. For $`r\ge e`$ this box suffices. For $`r<e`$, a rank-$`e`$ box of presentation volume $`V`$ in the prime field admits a rank-$`r`$ cover of volume at most $`C_e V^{r/e}p^{1-r/e}`$ when this bound is below $`p`$, by projection along short reduction-kernel vectors. Take $`L=\lfloor c\ln p\rfloor`$ with $`c>0`$ sufficiently small. The strict margin in (8) gives the required volume in either case and $`d(L-1)<n`$. Undo the common scalar in the generators. [Proof of the rank reduction, equation (5)](the-rank-needed-to-capture-most-sites-of-a-slow-binary-list.md)

In particular the all-prime degree bound $`\lceil r/\delta\rceil-1`$ is optimal. For any $`e`$ up to that bound, $`2+2^{1/e}`$ has degree $`e`$ after every positive power: its positive real conjugate has uniquely largest modulus, and its defining polynomial is irreducible by translation and Eisenstein. There are positive-density sets of splitting primes, and the high order cutoff removes a relative-density-zero set by taking norms of the fixed source minus one after powering through $`2n`$. At these primes (8) applies. The necessity argument with the same resultant shows that no smaller degree can replace $`e`$ for an arbitrarily small prescribed height exponent and a bounded stride.

## Transferring the binary sums

For the exceptional-prime estimate choose the height exponent in (1) so small that the number of possible $`P`$ in the dyad is at most $`X^{\kappa/4}`$ for large $`X`$. The stride has a fixed bound. Take $`m_0=\lfloor\gamma\log_2 X\rfloor`$, with $`\gamma>0`$ small enough that $`3^{m_0}\le X^{\kappa/4}`$. For each irreducible primitive factor $`A`$ of $`P(T^d)`$ and every nonzero signed polynomial $`W`$ of degree less than $`m_0`$, exclude the prime divisors of all nonzero resultants of $`A,W`$. Each nonzero resultant has logarithm of absolute value $`O_{r,\delta,\eta,\tau}((\ln X)^2)`$, by the same root evaluation bound and $`M(A)\le M(P(T^d))=M(P)`$. This costs at most $`X^\kappa`$ primes for large $`X`$. Outside them choose a marked factor $`A`$ and a root $`\alpha`$. Every signed zero test at $`x`$ through width $`m_0`$ agrees with evaluation at $`\alpha`$. The forward implication follows from the sieve and the reverse from divisibility over the integers. The factor is nontorsion since its degree is bounded independently of $`p`$, and the order of a reduction of a root of unity divides that root's order.

If the prefix has a collision then $`\alpha`$ is an algebraic unit, since a signed polynomial has unit leading and trailing nonzero coefficients. Let $`\beta=\alpha^d`$, of degree at most $`\lfloor r/\delta\rfloor`$, and $`u`$ be the relative norm of $`\alpha`$ from $`\mathbb Q(\alpha)`$ to $`\mathbb Q(\beta)`$. This is a nontorsion unit since $`u^d`$ is a positive integer power of $`\beta`$. Multiplying bounds on conjugates in each relative embedding gives $`M(u)\le M(\alpha)`$. Bounded degree gives a positive gap in measure for the possible $`u`$ by Kronecker's theorem and finiteness below any fixed upper bound on measure. The native binary growth theorem then gives $`\ln|\Sigma_{m_0}(\alpha)|\gg_{r,\delta}m_0`$, including at this finite width by submultiplicativity. If the prefix has no collision it already gives $`2^{m_0}`$ sums. This proves the full-orbit assertion with a constant independent of the visiting density. [Breuillard and Varjú, Theorem 1](https://arxiv.org/pdf/1810.13363#page=1)

In fact there is a constant $`c'_{r,\delta,\kappa}>0`$ independent of the visit fraction such that *every* mask $`I\subseteq[0,n)`$ at each of these marks contains a dissociated sublist of size at least $`c'_{r,\delta,\kappa}|I|`$. To see this, choose the lexicographically first binary representative of each full sum. Any coordinate set shattered by this family is dissociated. Otherwise the lexicographically later of two distinct patterns with equal partial sums could never occur as the restriction of a first representative, since one can replace that pattern at the same outside coordinates. By Sauer–Shelah, a family of size $`\exp(c_{r,\delta,\kappa}n)`$ thus gives a dissociated set $`E`$ with $`|E|\ge c''_{r,\delta,\kappa}n`$. Now
```math
      \sum_{s=1-n}^{n-1}|I\cap(E+s)|=|I|\,|E|.
```
Every intersection is dissociated by dilation by $`x^s`$. One shift gives the assertion for the specified mask, and the proof applies simultaneously to all masks. [Binary support and the dissociated rank](../2026-12-09/how-additive-doubling-in-one-shuffled-power-list-measures-its-dissociated-rank.md)

At fixed $`r,\delta,\eta`$, the power progression therefore has a short algebraic explanation at every prime when it has the stated concentration. The binary lower bound still requires control of multipliers outside all such fixed-rank concentrations to settle Lehmer's conjecture.
