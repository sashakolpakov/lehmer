# A fixed-prime inertia test for the square-torus score ratio

Let $`q>3`$ be prime, $`X=(q-1)/2`$ and $`N=3q`$. Write $`G_r`$ for the minimum of $`2^{\deg P}\|P^{[r]}\|_1`$ over minimal polynomials of nontorsion algebraic units. The transform raises every root to its $`r`$th power with multiplicity. Write $`T_r`$ for the score of the degree-ten Lehmer polynomial $`P_0`$ and $`v_r=G_r/T_r`$. The square-torus comparison at $`i`$ is a positive real algebraic number $`C_X`$. Let $`f_X`$ be its primitive integral minimal polynomial with positive leading coefficient. Put $`h_0=\ln M(P_0)`$ and $`h=\inf_P\ln M(P)`$.

**Theorem.** If some unit has smaller measure than $`P_0`$, then at all sufficiently large auxiliary primes $`q`$ the primitive homogenization of $`f_X`$ modulo three is a scalar times an eighth power. The same conclusion holds at every sufficiently large $`q`$ if there exists a prime $`p`$ and a multiplier of order at least $`n=\lceil\log_2p\rceil`$ with at most $`e^{n/55}`$ ordinary subset sums through $`n`$ positions and $`n\le30X`$.

In either case the degree of $`f_X`$ is divisible by

~~~math
 (q-1)\,2^{v_2(q-\chi_{-4}(q))},
~~~

where $`\chi_{-4}(q)=1`$ for a split prime in $`\mathbb Q(i)`$ and $`-1`$ for an inert prime. In particular it is at least $`2X`$, and the extra factor is unbounded over auxiliary primes by Dirichlet's theorem. The scalar orbit itself has size exactly $`q-1`$. The earlier prime-width lower bound for the degree was $`X`$. [Scalar conjugates and the stabilizer](scalar-conjugates-of-the-score-ratio-on-the-square-torus.md) · [Finite-scale separation from a slow input](common-denominators-of-the-score-ratios-at-a-slow-prime.md)

For the finite implication it suffices to check the four residues modulo three of $`f_X(0),f_X(1),f_X(-1)`$ and its leading coefficient. If both nonzero residues occur, every eligible input with $`n\le30X`$ has more than $`e^{n/55}`$ sums. On an unbounded sequence of prime widths the same residue condition excludes every first drop. At the benchmark $`f_X(T)=T-1`$ for $`X\ge4096`$, so both residues occur. An independent argument for their occurrence at unbounded widths remains open.

## The scalar supported at three

Write $`|a|_N`$ for distance to zero. The scalar conjugates $`C(a)`$, for units $`a`$ modulo $`N`$, are weighted means of the $`v_r`$ for $`X<r\le2X`$, with weight at $`r`$ given by $`T_r/r`$ times

~~~math
 B^a_r=\sum_{\substack{m,k\ge1\\m\equiv\pm ar\bmod N\\k\equiv\pm a\bmod N}}
                 m e^{-2\pi mk}.
~~~

They are a single orbit over $`K=\mathbb Q(i)`$, with $`C(1)=C_X`$. A scalar stabilizing $`C_X`$ preserves every $`C(a)`$ under multiplication of the index. The sign $`-1`$ always acts trivially. [Scalar reciprocity and the kernel](scalar-conjugates-of-the-score-ratio-on-the-square-torus.md#positive-conjugates)

Take $`u\equiv-1\bmod3`$, $`u\equiv1\bmod q`$. This scalar has order two. Choose a positive representative $`b=r\in(X,4X/3]`$ with $`b\equiv-q\bmod3`$. Then $`ub\equiv b-q\bmod N`$, and $`b^{-1}\equiv-q\bmod3`$ as well. For $`a=b^{-1}`$ the smallest divisor index $`m`$ allowed at any width is one, attained only at $`r`$. For $`a'=(ub)^{-1}`$ the index one would select $`|ub|_N=q-r\le X`$, outside the block. The first index actually used is two, selecting just $`j=2(q-r)\in(X,2X]`$ for all large $`X`$. These two widths can approach opposite ends of the block.

Suppose $`|a|_N,|a'|_N\ge N/20`$. In either kernel let $`m_*=1`$ or $`2`$ be its first index and $`A`$ the distance $`|a|_N`$ or $`|a'|_N`$. The selected width has kernel weight at least $`m_*e^{-2\pi m_* A}`$. At all other widths together the unweighted tail is at most $`\sum_{m\ge m_*+1,k\ge A}m e^{-2\pi mk}\ll e^{-2\pi(m_*+1)A}`$, since the residue pairs are disjoint. The inequalities $`2^{10}e^{h_0r}\le T_r\le4^{10}e^{h_0r}`$ bound all ratios of the weights $`T_r/r`$ on the block by $`O(e^{h_0X})`$. The absolute error in reading either selected $`v_r`$ or $`v_j`$ is thus $`O(e^{h_0 X-2\pi N/20})`$. This is $`o(e^{-4h_0X})`$, smaller than half the separation of distinct rational scores on the block. It also gives exponentially small relative error because $`v_r\ge4^{-10}e^{-2h_0X}`$.

As $`b`$ ranges uniformly over units with $`b\equiv-q\bmod3`$, the pair $`(b/N,b^{-1}/N)`$ equidistributes on the two-torus as $`q\to\infty`$. Each fixed nonzero Fourier mode reduces by the Chinese remainder theorem to a prime Kloosterman sum or a nonconstant additive character on units, with normalized absolute value at most $`2\sqrt q/(q-1)`$. Also $`(ub)^{-1}\equiv b^{-1}-q\bmod N`$. For any small fixed $`\epsilon>0`$ we can therefore select $`X<r<(1+\epsilon)X`$ in this class with both inverse distances at least $`N/20`$. The two forbidden inverse intervals are disjoint and together remove only one fifth of the possible turns. [Weil bound for prime Kloosterman sums](https://users.renyi.hu/~gharcos/weil.pdf)

After a drop, $`\ln v_r=-(h_0-h)r+o(X)`$ uniformly in the block by the two score root limits. The selected, separated widths have distinct ratios. At a finite slow input the marked unit of degree $`d`$ and log measure $`H`$ satisfies $`2H+60(\ln2)d/n<0.162<h_0`$. Using that unit to bound $`G_j`$ gives

~~~math
 \ln(v_j/v_r)\le2d\ln2+2XH-(j-r)h_0+O(1).
~~~

Here $`j-r=2q-3r>(1-3\epsilon)X`$ and $`n\le30X`$. Taking $`(1-3\epsilon)h_0>0.162`$ also separates the two ratios in this case. Hence $`C(a)\ne C(a')`$ and $`u`$ cannot stabilize $`C_X`$. [Score root limits](approximating-the-raw-score-series-by-holomorphic-modular-forms.md) · [Finite power-row bound](common-denominators-of-the-score-ratios-at-a-slow-prime.md#a-saving-of-one-in-the-degree-at-a-prime-width)

After a drop every stabilizer element reduces to $`\pm1\bmod q`$. The same exclusion outside $`\pm1`$ holds along any sequence of the stated slow inputs with $`n\le30X`$. The finite common-divisor bound first bounds the stabilizer order, and a bounded-order element outside $`\pm1\bmod q`$ gives joint equidistribution of the two widths and their inverses. This contradicts the finite separation at two widths near opposite ends of the block. Of the four scalars above $`\pm1\bmod q`$ only $`\pm1`$ can now stabilize, since the other two are $`\pm u`$. Thus the scalar orbit has size $`q-1`$ and the scalars congruent to one modulo three act freely. [Prime-width stabilizer argument](scalar-conjugates-of-the-score-ratio-on-the-square-torus.md#prime-widths) · [Finite four-coordinate argument](common-denominators-of-the-score-ratios-at-a-slow-prime.md#a-saving-of-one-in-the-degree-at-a-prime-width)

## Ramification and the four residues

Put $`F=\mathbb Q(C_X)`$ and $`L=K(C_X)`$. The field $`F`$ lies in $`\mathbb R`$, so $`[L:K]=[F:\mathbb Q]`$. By complex multiplication $`L`$ is contained in the ray class field over $`K`$ of modulus $`N^2`$ and is abelian over $`K`$. It is Galois over $`\mathbb Q`$ because complex conjugation fixes $`C_X`$ and preserves $`K`$. Local units act by inertia in the global reciprocity map. In this action a rational local scalar unit has the effect of its scalar matrix on the modular value. The action of rational scalar ideles supported at $`3,q`$ depends only on the two residues modulo $`3,q`$, respectively, by the two explicit filters. [Complex multiplication reciprocity at a torsion level, Gee](https://www.numdam.org/item/JTNB_1999__11_1_45_0/) · [Local and global reciprocity, Milne](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

The idele that is $`-1`$ at the prime above three and one elsewhere induces the nontrivial scalar $`u`$. The residue field at that prime is $`\mathbb F_9`$. Its primitive eighth roots lift to local roots of unity of order eight, whose fourth powers equal $`-1`$. Thus inertia has an element of order eight in $`\mathrm{Gal}(L/K)`$. In particular every ramification index over three is divisible by eight.

For completeness consider the inertia at $`q`$ as well. If $`q`$ is inert, the local residue group is cyclic of order $`q^2-1`$. Its Teichmüller lifts form the group of roots of unity of that order. The rational local roots of unity of order dividing $`q-1`$ inject into the Galois group, by the scalar stabilizer calculation. In particular the element $`-1`$ of the local group has nontrivial image, so the whole cyclic Sylow two subgroup injects. Since the scalar orbit size is $`q-1`$, the group order is divisible by the least common multiple of $`q-1`$ and $`2^{v_2(q^2-1)}`$, giving the claimed divisor in the inert case.

If $`q`$ splits, the two primes have local root groups of order $`q-1`$. The images of their two signs are interchanged by complex conjugation. Their product is the action of the scalar that is one at three and $`-1`$ at $`q`$. It is nontrivial because it differs from $`u`$ by the globally trivial scalar sign. Hence the two sign images are nontrivial and distinct. The two local cyclic Sylow two subgroups each inject. Their images intersect trivially since any nontrivial intersection would contain their common involution. They commute in $`\mathrm{Gal}(L/K)`$. The group order is therefore divisible by $`2^{2v_2(q-1)}`$ as well as by $`q-1`$, giving the stated split-prime divisor.

The extension $`K/\mathbb Q`$ is unramified at three, and adjoining $`i`$ to a completion of $`F`$ there gives an unramified or trivial extension. Thus every ramification index of $`F`$ over three is also divisible by eight. To see its effect on $`f_X`$, embed its splitting field in a finite Galois extension of $`\mathbb Q_3`$, and reduce the projective points $`[\alpha:1]`$ for all its roots, allowing the point at infinity. These reductions with multiplicities give the zeros of the homogenized primitive polynomial modulo three. Indeed scale each local linear factor to have coefficient maximum norm one; the product still has maximum norm one by the Gauss norm, so the remaining scalar is a unit by primitivity. The inertia orbits on the local embeddings of each completion of $`F`$ have sizes equal to its ramification index, since the residue extension is separable. Each entire orbit has a single projective reduction. Every geometric root of the reduced form therefore has multiplicity divisible by eight, including infinity. Factoring over $`\mathbb F_3`$ yields the scalar times an eighth power. At the four projective representatives $`[0:1],[1:1],[-1:1],[1:0]`$ every nonzero eighth-power value is one. The four-residue test follows.

## Variation of this one inertia involution

Restrict the sum to positive representatives $`b\in(X,4X/3]`$ with $`b\equiv-q\bmod3`$ and $`|b^{-1}|_N,|(ub)^{-1}|_N\ge N/20`$. Denote this set by $`S_q`$. The actual scalar values satisfy the formula at all auxiliary primes

~~~math
 \lim_{q\to\infty}\frac1{X\varphi(N)}
   \sum_{b\in S_q}\left|\ln C(b^{-1})-\ln C((ub)^{-1})\right|
       =\frac{h_0-h}{90}.
~~~

Indeed the summand is $`(h_0-h)|2q-3b|+o(X)`$ by the relative localization and the two score limits. Half of the units have the specified class modulo three. The interval for $`b/N`$ has limiting length $`1/18`$ and the allowed inverse intervals have total length $`4/5`$. The limiting mass of $`S_q`$ is thus $`1/45`$ by the two-coordinate equidistribution. Conditionally $`b/X`$ tends to the uniform law on $`[1,4/3]`$, for which the mean of $`|4-3b/X|`$ tends to $`1/2`$. This gives the formula for the order-two scalar in the inertia at three. An upper bound below $`h_0/90`$ for the limit along an unbounded sequence would prove a positive gap; the required strict upper bound remains open.
