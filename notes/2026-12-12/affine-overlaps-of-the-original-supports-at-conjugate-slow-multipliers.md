# Affine overlaps of the original supports at conjugate slow multipliers

Fix conjugates $`u,v`$ of an algebraic unit of degree $`d`$ and logarithmic Mahler measure $`H>0`$. Their binary word partitions agree at every width. Write $`S_m(u)=\{\sum_{j<m}e_j u^j:e_j\in\{0,1\}\}`$. Put $`E=\mathbb Q(u)\cap\mathbb Q(v)`$ inside a common splitting field and $`l=[\mathbb Q(u):E]`$. At every width and for every affine alignment with $`c\ne0`$,

```math
  |S_m(u)\cap(a+cS_m(v))|\le (C m)^{d/l}\exp((m-1)H/l) .               \tag{1}
```

The constant $`C`$ is absolute. At all but $`X^{4H/\log2+o(1)}`$ primes in the dyad $`(X,2X]`$, this remains true in $`\mathbb F_p`$ for **every** translation and nonzero dilation between the reductions of any two conjugates at the same place, at the full width $`m=\lfloor\log_2 p\rfloor`$. Here the source is fixed and the exceptional bound gives a density-one set when $`H<(\log2)/4`$.

In particular consider the degree-ten Lehmer source. At good splitting primes each of its ten original supports has $`p^{0.2342325\ldots+o(1)}`$ elements. Affine alignment of supports from distinct reciprocal pairs gives at most $`O((\log p)p^{0.0234232\ldots})`$ common elements. Their untranslated intersection is exactly $`\{0,1\}`$. The unlabeled supports form exactly **five affine-equivalence classes**, although their labeled binary word partitions all coincide. The exceptional-prime exponent in this example is $`4\log_2(1.1762808\ldots)=0.9369300\ldots`$. [Lehmer's trace group and native binary growth](every-mixed-product-of-two-lehmer-conjugates-separates-binary-words.md)

## Packing in the common field

Use the notation $`K=\mathbb Q(u)`$, $`L=\mathbb Q(v)`$ and $`e=[E:\mathbb Q]=d/l`$. Suppose an intersection has at least two points. Fix two of them $`s_0,s_1`$ and put $`b=s_1-s_0\ne0`$. For every further intersection point $`s`$, the quotient $`(s-s_0)/b`$ belongs to $`K`$ and, by cancellation of $`a,c`$ on the other side, to $`L`$. Thus all these points lie on the single affine $`E`$-line $`s_0+bE`$. This holds even for $`a,c`$ outside either field.

For an embedding $`\tau:K\to\mathbb C`$ set $`T_\tau=m\max(1,|\tau u|^{m-1})`$, which bounds $`|\tau(s-s')|`$ for word differences. For an embedding $`\sigma`$ of $`E`$ put $`R_\sigma=\min_{\tau\mid\sigma} T_\tau/|\tau b|`$. The points $`z=(s-s_0)/b`$ have $`|\sigma z|\le R_\sigma`$. Distinct points $`z,z'`$ satisfy

```math
 |N_E(z-z')|\ge |N_K(b)|^{-1/l},\qquad
 |N_K(b)|^{1/l}\prod_\sigma R_\sigma\le\left(\prod_\tau T_\tau\right)^{1/l}.
```

The first inequality uses integrality of $`b(z-z')`$. The second follows by raising each minimum to the $`l`$th power and bounding it by the product of the $`l`$ terms. Products run over all embeddings, including both members of a complex pair. In the normalized coordinates $`(\sigma z/R_\sigma)_\sigma`$, distinct points have sup distance at least $`D=(|N_K(b)|^{1/l}\prod_\sigma R_\sigma)^{-1/e}`$. The difference bound gives $`D\le1`$ when at least two points exist. Dividing each real interval and complex disk of radius one into pieces of diameter below $`D`$ uses at most $`(C/D)^e`$ boxes. Each contains at most one point, and $`\prod_\tau T_\tau=m^d\exp((m-1)H)`$. This proves (1).

If $`u,v`$ are on distinct rational lines modulo torsion, Pontreau's two-height inequality gives $`[KL:\mathbb Q]\gg d^2/(H^2(\log(3d))^{26})`$. Since $`[KL:\mathbb Q]\le d[K:E]`$, the overlap exponent in (1) is divided by

```math
                          l\gg d/(H^2(\log(3d))^{26}).
```

The same estimate for $`[KL:\mathbb Q]`$ is used in the mixed-product theorem. [Pontreau, Corollary I.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=3) · [Joint-degree bound](a-dissociated-product-of-two-conjugate-slow-multipliers.md#choosing-a-product-with-large-degree-and-large-height)

## Transfer of every affine alignment to characteristic zero

Let $`D_m(u)=S_m(u)-S_m(u)`$. Its embeddings lie in the archimedean box of radii $`T_\tau`$. Covering each real coordinate by short intervals and each complex coordinate up to conjugation by small squares shows

```math
       |D_m(u)|\le(Cm)^d\exp((m-1)H).
```

Distinct algebraic integers in the same box of coordinate diameters below one would have difference of absolute norm less than one. The estimate counts the **different native signed values**, regardless of how many signed words represent one value.

For a common normal field containing all conjugates, exclude dyadic primes dividing the absolute norms of any nonzero $`U\in D_m(u)`$ or any nonzero expression

```math
              U_1 V_2-U_2 V_1,\qquad U_i\in D_m(u),\quad V_i\in D_m(v).
```

Each expression has norm of logarithm $`O_{u}(\log X)`$ in absolute size from the embedding bounds and fixed normal-field degree. Thus each nonzero norm has only $`O_u(1)`$ prime divisors on the dyad. Summing over all values, the fixed number of pairs of conjugates, and the at most two dyadic widths costs $`X^{4H/\log2+o(1)}`$ primes. Every native word set then reduces injectively and retains its partition.

Any two different points of an affine overlap at the prime have uniquely lifted endpoints on both sides, say $`s_0,s_1`$ and $`t_0,t_1`$. The ratio of their differences defines a nonzero native dilation. For every further overlap point with lifts $`s,t`$, the two cross products in $`(s-s_0)(t_1-t_0)=(s_1-s_0)(t-t_0)`$ agree modulo the prime. After the exclusion they agree natively. Thus the entire modular overlap lifts to one native affine alignment. Conversely each native alignment containing at least two points reduces to a valid modular alignment for those same points. In particular the **maximum** overlap in characteristic $`p`$ equals the native maximum at this width.

For a reciprocal unit whose distinct conjugates have nontorsion ratios, the only conjugates on the same rational line are a reciprocal pair or the identical root. Indeed equality up to torsion of two nonzero powers forces equality of their absolute exponents by height, and then the assertion follows by reciprocity. At sufficiently large $`d`$ with $`H`$ bounded the displayed joint-degree bound gives $`l\ge2`$ on every other pair. If $`H<(\log2)/4`$, each native support has at least $`\exp(m I(H))`$ elements with $`I(H)>H/2`$, by the finite-word atom bound. For a fixed such source and $`m\to\infty`$ this exceeds (1) on all noninverse pairs. Finally $`S_m(u^{-1})=u^{1-m}S_m(u)`$. The resulting $`d/2`$ affine-equivalence classes at good splitting primes are therefore precisely the reciprocal pairs. [Binary atom estimate and its strict lower bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Counting large overlaps separately

Write $`L=(Cm)^{d/l}\exp((m-1)H/l)`$ and fix a common width on the dyad. For any threshold $`T\ge\max(4,2L)`$, the number of primes with any modular overlap of size at least $`T`$ is

```math
 O_u\!\left((Cm)^d e^{mH}+(Cm)^{4d}e^{4mH}/T^2\right).
```

The first term excludes the primes collapsing any native pair of endpoints. For a remaining prime choose an overlap of size $`N\ge T`$. Two ordered distinct matched points define one native affine alignment, containing at most $`L`$ of the matched points. Thus at least $`N(N-1)(N-L)`$ ordered triples give a cross-product equality which fails natively. Each associated quadruple $`(U_1,U_2,V_1,V_2)`$ of signed differences determines such a triple upon choosing its first point, so it arises from at most $`N`$ triples of this alignment. At least $`(N-1)(N-L)\gg T^2`$ distinct nonzero norm tests therefore fail at the prime. Each test has $`O_u(1)`$ possible prime divisors across the dyad. This proves the count.

For every fixed Salem source with $`1<\lambda<\sqrt2`$ and $`d\ge6`$, let $`h=\log_2\lambda`$. The full-width overlap between distinct reciprocal pairs on a density-one set of primes is at most

```math
                 p^{\max(h/l,\,2h-1/2)+o(1)}.
```

For example, one can take $`T`$ to be the larger of $`2L+4`$ and $`(Cm)^{2d+2}e^{2mH}/\sqrt X`$. The exceptional count is $`o(X/\log X)`$. The sign flip below gives $`l\ge2`$. Thus the exponent is strictly below the common support exponent $`h`$, and the $`d/2`$ affine-equivalence classes persist throughout this larger interval. At width $`\lfloor (\log_2 p)/2\rfloor`$ the same argument replaces $`h`$ by $`h/2`$ and recovers the classes for every fixed Salem source $`1<\lambda<2`$ of degree at least six.

The exact transfer also allows a varying list of sources. At a fixed log-measure ceiling $`B`$, take all degrees up to $`D=o(\log X/\log\log X)`$. The number of polynomials is $`\exp(O_B(D))`$, by the integral polynomial counting theorem of Dubickas and Konyagin. Each cross-product test involves only the two chosen conjugates, in a field of degree at most $`d^2`$. Its norm log is at most $`d^2\log(2m^2)+2d(m-1)B`$, by the embedding bound. Together with the $`(Cm)^{4D}`$ packing term and $`O(D^2)`$ pair choices per polynomial, these costs contribute $`X^{o(1)}`$. Consequently one exceptional set of $`X^{4B/\log2+o(1)}`$ primes suffices for the exact maximum-overlap transfer for every source in this catalogue. [Dubickas and Konyagin, formula (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4)

## Salem conjugates in distinct reciprocal pairs

For every Salem source of degree $`2r\ge6`$ the sign subgroup fixing all $`r`$ trace labels contains the even sign flips. Indeed complex conjugation fixes the real pair pointwise and flips all other pairs. Its conjugates omit each position in turn. Composing two such involutions flips precisely the corresponding two pairs. Given two distinct pairs, choose a third to compensate a flip at the first pair while fixing the second pointwise. An equality $`F(u)=G(v)`$ for binary words is therefore invariant under flipping $`u`$ by itself on the two selected coordinates. It yields $`F(u)=F(u^{-1})`$. After an embedding sending $`u`$ to the Salem number $`\lambda>1`$, positivity of $`\lambda^j-\lambda^{-j}`$ at every $`j\ge1`$ forces $`F`$ to be constant, and the same holds for $`G`$. Thus the intersection of the untranslated supports is exactly $`\{0,1\}`$ for all positive widths. The argument also works for nonnegative integer digits, yielding only the common constant digits. Lifting the differences $`F(u)-G(v)`$ alone costs $`X^{2H/\log2+o(1)}`$ exceptional primes per dyad. [Dubickas and Jankauskas, linear relations among Salem conjugates](https://www.numdam.org/articles/10.5802/jtnb.1116/)

Let $`G`$ be the full Galois group and $`J`$ its permutation image on the trace labels. The intersection $`E`$ is fixed by the subgroup generated by the two individual root stabilizers. Their generated subgroup contains the full sign kernel. Indeed the kernel is the even subgroup or the full sign group, and in either case the subgroups fixing the first or the second sign generate it when $`r\ge3`$. Each oriented root stabilizer projects onto its entire trace-point stabilizer by correcting its sign using the sign kernel. Consequently $`E`$ corresponds in the trace splitting field exactly to the subgroup $`\langle J_i,J_j\rangle`$ generated by the two point stabilizers.

For a primitive nonregular trace action these two stabilizers are distinct maximal subgroups. They are distinct since equality of stabilizers defines an invariant partition, and if all stabilizers were equal the faithful action would be regular. Thus $`E=\mathbb Q`$ and $`l=d`$. In this case the maximum overlap in (1) is exactly the maximum number of points of $`S_m(u)`$ lying on one rational affine line $`a+b\mathbb Q`$. One direction is the common-field argument. Conversely an automorphism $`\sigma`$ taking $`u`$ to $`v`$ sends those points to $`\sigma(a)+\sigma(b)\mathbb Q`$ with the same individual rational coefficients, so a single affine alignment takes those images back to the original points. The line parameters may be chosen from $`\mathbb Q(u)`$ whenever there are at least two points.

More generally suppose the trace group has blocks of size $`b\ge4`$, contains the alternating group on each individual block, and preserves the block partition. Write $`J_{B_i}`$ for the stabilizer of the block containing $`i`$. For distinct labels,

```math
                       \langle J_i,J_j\rangle=\langle J_{B_i},J_{B_j}\rangle.
```

For labels from the same block, their point stabilizers generate its full alternating group, and adjoining that transitive alternating action to $`J_i`$ gives the entire block stabilizer. For labels from different blocks, $`J_j`$ already contains the individual alternating group on the block containing $`i`$, and conversely. This proves the equality and identifies $`E`$ as the intersection of the two corresponding single-block fields. In the same block its degree is exactly the block count, giving $`l=2b`$. In different blocks $`l\ge2b`$. This applies to bounded-measure Salem sources in sufficiently large degree. [Independent alternating actions on the minimal blocks](../../solved-conjectures/research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md)

The Lehmer example has primitive trace action by its irreducible trace quintic and its four-cycle. Its native support growth is $`\log |S_m(\lambda)|=m\log\lambda+O_\lambda(\log(2m))`$ by the one expanding real coordinate and the lattice estimate. Formula (1) and the transfer give the exponents above. The results distinguish the original supports under every affine alignment. A positive lower bound on a single input's growth rate uniform in the source remains open.
