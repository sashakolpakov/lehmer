# How many copies of the original short sumset fit without collisions?

Let $p$ be prime, $n=\lfloor\log_2p\rfloor$, and let $A=S_n(y)$ be the ordinary subset sums of $1,y,\ldots,y^{n-1}$ in $\mathbb F_p$. Write $D=A-A$, $Y=|A|$, and $E=-\ln c_n(y)$, where $c_n$ is the probability of equality for two independent fair words. Consider any sequence with $\operatorname{ord}_p(y)>p^{1/3}$ and $\ln Y=o(n)$. On one density-one set of primes, the following holds eventually on **every** such sequence.

There is a positive integer $B\ge n$ such that the same radix map works for every number of blocks:
```math
 R_k:A^k\longrightarrow\mathbb F_p,\qquad
 (a_0,\ldots,a_{k-1})\longmapsto\sum_{i=0}^{k-1}y^{iB}a_i .
```
Each letter ranges over the entire original short sumset. Implement each block by a representing binary word on its own $n$ sites with $B-n$ intervening zeros. With an absolute constant $C$:

* Every tuple is uniquely decodable if $k\ln |D|\le\ln p-E-C\ln n$.
* The fraction of tuples failing unique decoding is at most $\min(1, Y^k \exp(E+C\ln n)/p)$. In particular a $1-o(1)$ fraction is uniquely decodable if $k\ln Y\le\ln p-E-C\ln n-z_n$ with $z_n\to\infty$.

Optimizing the first integer $k$ gives a completely injective Cartesian product of size at least $p^{\log_3(2)-o(1)}$. Optimizing the second gives $p^{1-o(1)}$ uniquely decodable tuples. Both use the same multiplier $y$ and the same spacing. The packing bound is $p$ decoded tuples. When $\ln |D|/\ln Y\to1$, the completely injective product also reaches $p^{1-o(1)}$.

For the algebraic unit lift below let $d$ be its degree and $H$ its log Mahler measure. One may take $B=n+O(d\ln(2n)/H)$. At either optimizing $k$ the highest occupied position plus one is $O((\ln p)\ln(2n)/H)$. If $d\ln(2n)=o(nH)$, both the exact and the almost-everywhere bounds are attained within $(1+o(1))\ln p/H$ sites, with $B=n+o(n)$. Here a hypothetical small-measure sequence has $H\to0$, so this scale still exceeds the original $n$.

## Lifting the actual short alphabet

On the dyad $X=2^n\le p<2X$, take the lists of unit factors from the longer-width estimate. For each $0\le j<n$ they contain $O(2^j n^2)$ monic irreducibles of degrees $d\le j$ and measures at most $\sqrt n$. Every mark with $c_n(y)\ge2^{-j}$ is a root of some listed factor modulo $p$. For a slow sequence take $j=\lceil E/\ln2\rceil=o(n)$. The earlier collision estimate for fair words at width $n$ and the native binary atom bound imply $H\to0$ for the selected lift. Order excludes cyclotomic factors. Smyth's nonreciprocal bound ensures that the selected factors are reciprocal for all sufficiently large members of the sequence. [Lists, fair law transfer and native atom bound](how-many-subset-sums-a-slow-multiplier-reaches-at-longer-widths.md) · [Smyth's lower bound for nonreciprocal polynomials](https://doi.org/10.1112/blms/3.2.169)

There is a single density-one set on which the following two tests work. Preassign the objects in each test for every factor $P$ on list $j$, using one root $\alpha$ and working in $\mathbb Z[\alpha]$. All word lengths are bounded by a fixed power of $n$, the coefficients are bounded by a constant, and there are only polynomially many tests per factor. The constants below may absorb these fixed powers.

1. For a prescribed distribution on word representatives write $C_y$ and $C_\alpha$ for the reduced and native collision probabilities. Simultaneously, $0\le C_y-C_\alpha\le 2^j n^{C_0}/X$ at all remaining roots. For a fixed pair with nonzero native difference $G(\alpha)$, the count of contributing dyadic primes is at most $\ln|N(G(\alpha))|/\ln X$ and each prime gives at most $d$ roots. The numerator is $O(d\ln(2l)+l\ln M(P))$ at width $l$ by the product over embeddings. Average this polynomial bound over the two words, sum over the tests and factors with weight $2^{-j}$, and remove primes whose total exceeds $n^{C_0}/X$. Choosing $C_0$ large leaves $O(X/n^2)$ exceptions.
2. For a prescribed set of at most $X/(2^j n^{C_1})$ nonzero native elements, each with such a representative, none reduces to zero at any remaining root. If a candidate set exceeds the cap, skip that test. The same norm bound now counts the prime divisors over the whole capped list. Summing over lists, tests and factors costs $O(X/n^2)$ primes for large enough $C_1$. The dyadic exclusions in both tests have relative density zero among primes.

Write $A_0=S_n(\alpha)$ and $D_0=A_0-A_0$. To identify the sizes, apply test 1 to the uniform distribution on one fixed representative of each distinct native value in $A_0$. It gives $1/Y\le1/|A_0|+p^{-1+o(1)}$. Hence $|A_0|\le(1+o(1))Y=p^{o(1)}$. Test 2 now applies to the nonzero elements of $D_0-D_0$, of size at most $|A_0|^4=p^{o(1)}$, using signed coefficients of modulus at most two. This identifies $D_0$ bijectively with $D$ and $A_0$ bijectively with $A$.

The slow hypothesis is equivalent to $E=o(n)$. One direction is Cauchy–Schwarz. In the other, any dissociated sublist of $r$ sites gives $c_n(y)\le2^{-r}$ by conditioning outside the sublist. Choose one lexicographically first word for each endpoint. Any shattered set of sites of these representatives is dissociated, since replacing the later of two colliding restricted patterns by the earlier contradicts the representative choice. The Sauer–Shelah lemma gives $Y\le\sum_{i\le E/\ln2}\binom ni=\exp(o(n))$. [Independent positions and representatives](independent-positions-and-the-boundary-integral-for-binary-subset-sums.md)

## Bounding the gap between successive blocks

Let $u$ count conjugates of $\alpha$ on the unit circle. Set
```math
 P_\alpha=\prod_{|z|\ne1}(1-\min(|z|,|z|^{-1}))^{-1},
 \qquad
 g=\left\lceil\frac{\ln P_\alpha+u\ln n}{H}\right\rceil,\qquad B=n+g.
```
The product is over conjugates. The native radix map on $A_0^k$ is injective for every $k$. To see this, divide a putative relation by $\alpha$ to the starting exponent of the highest differing block. The nonzero difference $F$ at that block has, for each exterior root of radius $r>1$, $|F(z)|<r^{-g-1}/(1-1/r)$ from the earlier blocks. For $r<1$ use the block itself to bound $|F(z)|\le1/(1-r)$, and for $r=1$ use $n$. The resulting absolute norm is strictly less than $e^{-(g+1)H}P_\alpha n^u\le1$, impossible for a nonzero algebraic integer. [Native spacer argument](../../solved-conjectures/research/lehmer-mahler-measure/independent-binary-blocks-and-the-saturation-width-at-salem-primes.md)

For a reciprocal factor, pair each exterior root $z$ with $z'=1/\bar z$. Write $s$ for the number of exterior roots. In the Vandermonde matrix on all conjugates keep the column for $z'$ and replace the column for $z$ by their difference divided by $z-z'$. Its length is at most $d^{3/2}|z|^{d-1}$ by the finite geometric series at each coordinate. All remaining columns have length at most $\sqrt d$. Since the initial determinant has modulus $|\mathrm{disc}(P)|^{1/2}\ge1$, Hadamard gives
```math
 \prod_{|z|>1}|z-z'|\ge d^{-d/2-s} M(P)^{1-d}.
```
Each reciprocal pair contributes $[(|z|+1)/|z-z'|]^2$ to $P_\alpha$. Hence $\ln P_\alpha=O(d\ln(2d)+dH)$, proving the claimed bound on $g$. The test lists need only include reciprocal nontorsion factors. Their degrees are at most $n$, and Dobrowolski's bound makes $1/H$ at most a fixed power of $n$ uniformly. Thus the representatives at all $k\le n$ used below fit the polynomial-width tests. [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

## Comparing the two decoding bounds

Distinct native tuples have nonzero differences in $D_0+\alpha^B D_0+\cdots+\alpha^{(k-1)B}D_0$. Its cardinality is at most $|D_0|^k$. Each difference has a signed binary representative of width at most $kB$, since the blocks do not overlap. Take the nonzero elements for test 2 whenever within its cap. Since $2^j\le2e^E$ and $p<2X$, the first condition of the theorem suffices, by increasing $C$.

For test 1 take uniform independent native letters from $A_0$ and concatenate their representatives. Native collision probability is exactly $Y^{-k}$. On reduction, the ordered distinct collisions number $Y^{2k}(C_y-Y^{-k})$. Every ambiguous tuple contributes at least one collision, so their fraction is at most $Y^k 2^j n^{C_0}/X$. This gives the second assertion for every relevant $k\le n$. For $k>n$ the upper bound on the fraction is trivial, and the condition for complete decoding cannot hold since $Y\ge n+1$ at these orders.

For binary subset sums in an abelian group, $|A-A|\le Y^{\log_2 3}$. This is the bounded-digit doubling inequality for a binary support. Taking the integer part at either threshold loses at most one block, which costs $\ln Y=o(\ln p)$ in the log code size. This gives the two exponents. [Signed difference bound, equation (6)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#how-many-signed-differences-a-binary-support-can-have)

For the length estimate observe that $d\ln2\le\ln Y$ because the first $d$ powers are independent over the rationals and native and modular short supports agree. Also $\ln Y\ge n I(H)$ by the native atom bound and $I(H)=H+O(H^2)$. Thus $kn=O((\ln p)/H)$ and $kg=O((\ln p)\ln(2n)/H)$ at both optimizing $k$. If $d\ln(2n)=o(nH)$, then $g=o(n)$. In that range $\ln|D_0|\le nH+O(d\ln(2n))$ by the elementary embedding box: the modulus at $z$ is at most $n\max(1,|z|)^{n-1}$, and sufficiently small coordinate cubes contain at most one algebraic integer by the integer norm of a difference. As $D_0$ contains $A_0$, both logarithms equal $(1+o(1))nH$. This proves the sharper span.

There is an all-prime form of the last conclusion for specified units. Suppose $H\to0$, $n=\lfloor\log_2p\rfloor$ and $d\ln(2n)=o(nH)$. At **every** reduction of the given unit modulo $p$, for sufficiently large $p$, the native full radix with the displayed spacer yields $p^{1-o(1)}$ uniquely decoded tuples within $(1+o(1))\ln p/H$ sites. Indeed take $k=\lfloor(1-\eta)\ln p/(BH)\rfloor$ with $\eta\to0$ slowly enough that $d\ln(kB)=o(\eta\ln p)$. This is possible by Dobrowolski and the degree hypothesis. Every nonzero difference of two native radix tuples has a signed digit representative of width at most $kB$, and its absolute norm is at most $(kB)^d\exp(kBH)<p$. Its reduction is nonzero. Here $B=(1+o(1))n$, $BH=o(\ln p)$, and the ordinary native alphabet has log size $(1+o(1))nH$, proving the claimed size and span. This argument uses neither a density exclusion nor an order restriction.

## Finite checks

Exact arithmetic in six unit orders of degrees two through ten tested 31 choices of polynomial, block width and number of blocks, including reciprocal Salem and nonreciprocal examples. All 6,844 native tuples were distinct at their prescribed spacings. The resulting 195,655 native block differences, counted separately in each setup including zero, gave exactly the predicted criterion for a modular collision in all 786 tested reductions with faithful short alphabets at primes through 149. Of these reductions 121 preserved all tuples. For a sample of 186 nonzero differences, every encountered modular vanishing prime divided the integer norm. The counted ambiguous tuples satisfied the ordered-pair bound. These enumerations test the finite identities used by the sieve.
