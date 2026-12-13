# The exact quadratic excess on Lehmer's entire division line

Let $`\tau=1.176280818\ldots`$ be the real root above one of

```math
 P(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1.
```

Include all algebraic numbers whose nonzero integer powers are nonzero integer powers of a conjugate of $`\tau`$, up to a root of unity. These are the nontorsion units on the division lines of the ten conjugates. At width $`m`$ let $`K_m(z)`$ count the binary subset sums of the first $`m`$ powers. To restrict the signed prime average to these lines, take their characteristic-zero bases with $`K_m(z)<e^{um}`$ and count their distinct reductions with the Legendre symbol. Only finitely many minimal polynomials occur at fixed $`m`$, by the signed-word collision. We also give a test using only $`\mathbb F_p`$ at a width that grows with $`p`$ below.

Write $`H=\ln\tau`$. On these entire lines the signed quadratic prime mean is zero at every width whenever $`0<u\le2H`$, in **every fixed reduced arithmetic progression**. If $`2H<u<\ln2`$, the unrestricted signed prime mean grows at least linearly with $`m`$. At $`u=(\ln2)/4`$, the unweighted family includes linearly many slow labels even though the signed prime mean vanishes. All the eligible minimal polynomials at this rate are obtained from $`P(T^k)`$ and $`P(-T^k)`$, retaining precisely the exponents selected by (3) below. Minimal polynomials are taken monic throughout. [Prime-average criterion](quadratic-residues-among-slow-binary-multipliers.md) · [Trace quintic, Salem roots and exact Galois data](../../solved-conjectures/research/lehmer-mahler-measure/the-density-of-very-bad-primes-at-fixed-parameters.md#a-positive-density-obstruction-at-explicit-parameters)

## The radical degree of the degree-ten unit

Put $`K=\mathbb Q(\tau)\subset\mathbb R`$ and $`K_c=K\mathbb Q^{\rm ab}=K(\mu_\infty)`$. All nonzero powers of $`\tau`$ generate $`K`$. Indeed two distinct conjugates cannot have a root-of-unity quotient, since a Galois automorphism taking the first to $`\tau`$ would take the second to a different root of the same largest modulus. The Salem number is the unique root of that modulus.

For every odd prime $`\ell`$, $`\tau`$ is not an $`\ell`$-th power in $`K`$. Otherwise the positive real $`b=\tau^{1/\ell}`$ is a unit generating $`K`$, with one conjugate outside the unit circle, one inside and eight on it. Its minimal polynomial is reciprocal since a conjugate on the unit circle and its inverse are complex conjugates. The five conjugates of $`b+b^{-1}`$ are its value above two and four values in $`(-2,2)`$. Its monic integral minimal polynomial $`Q`$ satisfies

```math
  1\le |Q(2)|\le4^4(b-1)^2/b<1.
```

The last inequality follows from $`\tau<1.18<(17/16)^3`$ and $`4^4(17/16-1)^2/(17/16)=16/17`$. The polynomial $`T^\ell-\tau`$ is irreducible over $`K`$, since a radical of degree $`0<j<\ell`$ has norm whose $`\ell`$-th power is $`\tau^j`$, and Bézout would give a root in $`K`$. Adjoining the positive real radical gives a real extension which omits the nonreal roots. This extension is not Galois, so it cannot be contained in the abelian extension $`K_c/K`$. Since $`K_c`$ contains the roots of unity, it contains no $`\ell`$-th root at all.

At two one prime certifies the stronger assertion $`\sqrt\tau\notin K_c`$. Modulo 103, the roots of $`P`$ are $`29,32,48,88`$. The corresponding Legendre symbols are $`+1,+1,-1,-1`$. This prime divides neither $`2`$ nor $`{\rm disc}(P)=36497^2`$. If $`\sqrt\tau\in K_c`$, its sign character on $`G_K`$ would factor through the image of $`G_K`$ in the global abelianization. This character extends to a finite-order character of the global abelianization. Indeed first take a finite abelian quotient through which the restriction factors, then extend the character of its subgroup to the full finite abelian group. At every prime outside the conductor and the finite discriminant exceptions, all degree-one primes of $`K`$ above the same rational prime would have the same sign. The Frobenius class at 103 in the splitting field of $`P(T^2)`$ has both signs, and Chebotarev gives infinitely many unramified primes with this same class. This is a contradiction.

Consequently $`[K_c(\tau^{1/n}):K_c]=n`$ for every $`n`$. The Galois group acts by translations on the radical labels. If its order were a proper divisor $`b`$ of $`n`$, the $`b`$-th power of a radical would be fixed, supplying a forbidden prime root of $`\tau`$. More generally the same full degree holds for radicals of $`\omega\tau^a`$ whenever $`\omega`$ is a root of unity and $`(a,n)=1`$.

## Exact supports and a lower bound from one complex embedding

After replacing a base by a conjugate, write $`z^k=\omega\tau^a`$ with $`k>0`$, $`a\ne0`$ and $`(k,a)=1`$. This form is obtained by reducing the rational exponent and absorbing the remaining phase into $`\omega`$. Put $`E=K(\omega)=\mathbb Q(\omega\tau^a)`$, where equality follows by raising to the order of $`\omega`$ and using power stability. The preceding degree calculation gives $`[\mathbb Q(z):E]=k`$. Thus

```math
 \ln M(z)=|a|[K(\omega):K]H,
 \qquad K_m(z)=\prod_{i=0}^{k-1}K_{n_i}(\omega\tau^a),                     \tag{1}
```

where $`n_i`$ counts the positions $`0\le j<m`$ with $`j\equiv i\pmod k`$, and $`K_0=1`$. For the first formula use absolute Weil heights and field degrees. For the second, the $`k`$ initial powers of $`z`$ form a basis over $`E`$, so two different tuples of block sums are distinct. In particular the rate $`g(z)=\lim_m m^{-1}\ln K_m(z)`$ equals $`g(\omega\tau^a)`$. By concatenation this rate is the infimum of all finite ratios.

For every complex $`v`$ with $`r=|v|>1`$, $`g(v)\ge\min(\ln r,\ln2)`$. To see this, let $`A`$ be the attractor of the two contractions $`x\mapsto(x+i)/v`$, $`i\in\{0,1\}`$. With disjoint first-level images, all words of any fixed length give distinct maps and distinct translations. If the images intersect, start with a closed disk containing $`A`$ and carried into itself by both maps. The iterated unions of images of the disk are nested connected compact sets, since at each step the two copies contain the common point of the two images of $`A`$. Their intersection $`A`$ is connected. Projecting onto the line of a diameter of $`A`$ gives an interval of the full diameter. The $`K_m(v)`$ level-$`m`$ pieces have diameters reduced by $`r^{-m}`$, so $`K_m(v)\ge r^m`$. A conjugate embedding yields the same bound for $`a<0`$, using the embedding taking $`\tau`$ to $`\tau^{-1}`$. We have proved

```math
                 g(z)\ge\min(|a|H,\ln2).                                   \tag{2}
```

If a prime integer $`\ell`$ does not divide $`a`$, adjoining an $`\ell`$-th root of $`z`$ to $`\mathbb Q(z)\mathbb Q^{\rm ab}=K_c(z)`$ has degree $`\ell`$ by the calculation at $`k\ell`$ and at $`k`$. For the weight $`\#\{y:y^\ell=x\}-1`$, the corresponding representation of $`G_{\mathbb Q(z)}`$ is the functions of sum zero on the radical fiber. Its restriction to $`G_{K_c(z)}`$ has no fixed vectors because all translations occur. Thus its induction to the rational Galois group is orthogonal to every Dirichlet character by Frobenius reciprocity. In particular its prime mean is zero on every fixed reduced residue class. This includes the Legendre weight at $`\ell=2`$.

Whenever $`u\le\ell H`$ and $`u<\ln2`$, (2) forces $`\ell\nmid a`$ at every deficient base. Conversely, if $`\ell H<u<\ln2`$, the unit $`\tau^\ell`$ has rate exactly $`\ell H`$ by (2) and the usual conjugate-box upper bound. It has an $`\ell`$-th root in its own field. Taking all its $`t`$-th roots for $`t`$ coprime to $`\ell`$ up to a small fixed multiple of $`m`$ gives linearly many distinct positive labels by splitting the positions modulo $`t`$. Each other label has nonnegative global prime mean. This proves the stated threshold, including vanishing at equality. For $`\ell\ge5`$ the mean vanishes on the entire admissible interval $`0<u<\ln2`$.

## Which labels contribute at the two numerical rates?

For a unit with log Mahler measure $`s`$, the binary rate is at least $`I(s)`$, where $`I(s)\ge(1-e^{-2s})/2`$. [Native binary atom estimate](https://github.com/1337isnot1337/solved-conjectures/blob/2e2b2f7b6115b89260263207564c5e4388ceea84/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

At $`u=(\ln2)/4`$, equation (2) requires $`|a|=1`$. In (1) an extension degree at least two would give a rate at least $`(1-\tau^{-4})/2>u`$, using $`\tau>7/6`$. Thus $`\omega\in K\cap\mu_\infty=\{1,-1\}`$. Reciprocals are conjugate and the signs give distinct root sets. At the higher rate $`u=(\ln2)/2`$, the only even numerator allowed by (2) is $`|a|=2`$. A nonreal phase would give rate at least $`(1-\tau^{-8})/2>u`$. Both signs at $`|a|=2`$ require odd $`k`$. The positive sign gives a square in its own field: for $`z^k=\tau^2`$ a square root is $`\tau z^{(1-k)/2}`$. The negative sign has a negative real embedding by the odd degree of the radical over the chosen copy of $`K`$. It gives zero global signed mean. Labels with odd numerator already have zero mean by (2) and the radical argument.

There is an explicit description of the width cutoff. For $`b=\tau`$ or $`\tau^2`$ put $`b_j=\ln K_j(b)`$ and define $`J_b(u)\subset (0,1]`$ by

```math
 x\in J_b(u)\quad\Longleftrightarrow\quad
 (1-jx)b_{j+1}+((j+1)x-1)b_j\lt u,\qquad j=\lfloor1/x\rfloor .               \tag{3}
```

At $`k\le m`$, equation (1) passes the strict cutoff exactly when $`k/m\in J_b(u)`$. Inversion and negation preserve the support cardinality by reversing positions or reversing the odd-position bits. There are no qualifiers at $`k\ge m`$. When $`\ln b<u`$ and $`b<2`$, the rate at $`b`$ is $`\ln b`$. Thus all sufficiently small positive $`x`$ belong to $`J_b(u)`$ and its remaining part is a finite union of intervals, by the piecewise affine formula. Their endpoints and any isolated exclusions do not affect the length.

At $`u=(\ln2)/2`$ the global signed mean of the entire line at width $`m`$ is consequently **exactly** the number of odd positive $`k`$ with $`k/m\in J_{\tau^2}(u)`$. It equals $`m|J_{\tau^2}(u)|/2+O(1)`$. All $`k`$ count once since the positive-sign polynomials are irreducible of degree $`10k`$. The explicit bound $`K_j(\tau)<2^{j/4}`$ for $`j\ge8192`$ implies $`K_j(\tau^2)\le K_{2j}(\tau)<2^{j/2}`$ for $`j\ge4096`$. Hence the slope is at least $`1/8192`$. [Finite width certificate](the-limiting-sizes-of-all-slow-multiplicative-classes-in-a-prime-field.md)

## Direct cancellation in the prime field at logarithmic width

For each prime take $`m=\lfloor\log_2 p\rfloor`$. Using arithmetic only in $`\mathbb F_p`$, retain the $`x`$ with $`{\rm ord}(x^2)>p^{1/3}`$, $`K_m(x)<2^{m/4}`$, and

```math
                P(x^k)P(-x^k)=0\quad\text{for some }1\le k\le m.            \tag{4}
```

Let $`U_p`$ count the distinct retained multipliers and $`S_p`$ sum their Legendre symbols. Put $`J=J_\tau((\ln2)/4)`$. Then

```math
   \lim_{X\to\infty}\mathbb E_{X\lt p\le2X} U_p/m=2|J|\ge1/4096,
 \qquad \lim_{X\to\infty}\mathbb E_{\substack{X\lt p\le2X\\p\equiv a\pmod q}}
                     S_p/m=0                                                \tag{5}
```

for every fixed reduced residue class $`a\bmod q`$. The unsigned limit in (5) also holds on every such progression. The same conclusions hold with $`K_m(x)\le p^{1/4}`$. Thus squares and nonsquares each have limiting mean on each progression of $`|J|m`$ in the sense of normalization in (5).

First, the characteristic-zero word test in (3) gives the correct prime-field membership outside a negligible part of the dyad. For every candidate $`P(\pm T^k)`$ whose native support fails, choose $`\lceil2^{m/4}\rceil`$ binary words of distinct native values. Any pairwise difference $`W`$ has nonzero norm of log absolute value at most $`10k\ln m+mH`$. A modular false positive forces one of these differences to vanish. There are at most two widths per dyad and $`O(m)`$ exponents. Consequently at most $`X^{1/2+o(1)}`$ primes carry a false positive. A native qualifier always passes upon reduction. The different polynomials have no common algebraic roots, so the nonzero pairwise resultants exclude only polynomially many further primes in $`\ln X`$; the fixed coefficient norms bound their log sizes by $`O(m)`$. Primes where an underlying root of $`P(\pm T)`$ has order at most $`2(2X)^{1/3}`$ have relative density $`X^{-1/3+o(1)}`$ by the norms of its powers minus one. Each remaining preimage passes the squared-order test. The discarded primes cost $`o(1)`$ in the normalized mean since (4) gives $`O(m^2)`$ bases at every prime.

For each sign, put $`Q(T)=P(\pm T)`$, $`R(T)=Q(T^2)`$ and $`f_{Q,p}(k)=\#\{x:Q(x^k)=0\}`$. All $`Q(T^k)`$ and $`R(T^k)`$ are irreducible by the radical calculation. At a retained exponent the unsigned count is $`f_{Q,p}(k)`$ and the signed count is $`f_{R,p}(k)-f_{Q,p}(k)`$. For every fixed interval of indices $`k/B`$ with $`B=\lfloor\log_2X\rfloor`$, the normalized unconditional prime mean of either root count over this interval tends to its length. This is the short-power mean theorem. Its proof gives an absolute tail for the Möbius coefficients $`c_p(t)=\sum_{v\mid t}\mu(t/v)f_p(v)`$:

```math
           \lim_{T\to\infty}\limsup_{X\to\infty}
             \sum_{T\lt t\le B}\mathbb E_X |c_p(t)|/t=0 .                     \tag{6}
```

This bound holds separately for $`Q`$ and $`R`$. Conditioning on a fixed reduced progression multiplies the upper bound by at most a fixed factor for large $`X`$. For the signed difference, the mean of every fixed Möbius coefficient tends to zero on that progression: every fixed $`f_{R,p}(v)-f_{Q,p}(v)`$ does, by the absence of abelian constituents proved above for $`|a|=1`$. After fixing $`T`$, Möbius inversion on any interval and division by $`B`$ therefore give conditional signed limit zero up to a tail tending to zero by (6). For the unsigned assertion, $`K\cap\mathbb Q^{\rm ab}=\mathbb Q`$ by the even signed permutation Galois group of $`P`$. Its sign-change subgroup lies in the commutator subgroup: a commutator of a two-coordinate sign flip with a transposition sharing just one coordinate flips two coordinates. These generate all even flips. The abelianization is thus the sign of the permutation of the five pairs, and the stabilizer of one root maps onto it. The radical calculation now gives irreducibility over $`\mathbb Q^{\rm ab}`$ of both families at each fixed exponent. The commutator subgroup therefore acts transitively on their roots. The mean number of fixed points on each coset specified by a prime progression is one, by taking the trace after projecting onto the constant functions. The same absolute-tail argument gives the unsigned conditional limit. This gives (5) for each interval in (3). The bounded variation in $`m-B`$ changes the interval endpoints by $`o(B)`$. Squeezing in fixed strips of arbitrarily small relative width and using the unsigned mean handles this change, including endpoint singletons. Finally $`(0,1/8192]\subset J`$ by the degree-ten width certificate. [Short-power mean and absolute tail (3)](../../solved-conjectures/research/lehmer-mahler-measure/the-exact-prime-mean-of-binary-power-preimages.md)

For the cutoff $`p^{1/4}`$, sandwich it between the cutoffs at fixed rates $`u-\epsilon,u+\epsilon`$, with $`u=(\ln2)/4`$ and $`\epsilon`$ small enough that $`2(u+\epsilon)<\ln2`$ and the lower rate exceeds $`H`$. The norm argument still has a power saving. For the signed count bound the change by the unsigned count in the threshold strip. On (3) no nonempty affine interval can be constant with value $`u`$, since that would require both $`2^{j/4}`$ and $`2^{(j+1)/4}`$ to be integers. The strip's length therefore tends to zero with $`\epsilon`$, and the unconditional unsigned mean also bounds its cost on a fixed progression. This proves the assertion at the prime-dependent cutoff. The contribution of multipliers outside (4) remains open.

The signed cancellation averages opposite signals of linear size. More precisely there is $`c>0`$ such that $`S_p>cm`$ and $`S_p<-cm`$ each hold on sets of positive lower dyadic prime density. To see the positive contribution, condition on complete splitting in the fixed field $`F`$ that splits $`P(T^2)P(-T^2)`$. For each sign and every fixed $`k`$, the conditional mean of the signed root count is a nonnegative integer: it is the invariant dimension of the genuine representation consisting of odd functions on square-root fibers, restricted to $`G_F`$. At odd $`k`$, the map $`z\mapsto z^k`$ on the square roots embeds the ten-dimensional sign representation at the base into this representation. Since $`F`$ splits it, the invariant dimension is at least ten. Apply (6) to both root counts after conditioning on this fixed positive-density event. The conditional limit on the union of intervals $`J`$ is $`|J|`$ times the Cesàro mean of those fixed-exponent conditional dimensions, separately for each sign. Indeed the Möbius truncation computes this mean using periodic finite divisor sums with absolute tail; equivalently, average the limiting fixed-exponent Möbius coefficients, whose reciprocal-divisor series is absolutely convergent by (6) and Fatou. The odd exponents have density one half. The conditional signed limit of $`S_p/m`$ is consequently at least $`10|J|`$. Globally its mean tends to zero. Its absolute value is uniformly integrable by the unweighted short-power theorem and the pointwise domination by the two nonnegative unfiltered root counts through $`m`$. The first absolute moments on the two signs are therefore both bounded below, and uniform integrability gives positive lower density above some fixed threshold for each sign.

## A criterion for removing other Salem lines

The fixed-width proof applies to every positive Salem number $`\lambda`$ which is primitive in $`\mathbb Q(\lambda)^\times`$ modulo roots of unity and has two simple degree-one reductions above a single odd unramified prime with opposite Legendre symbols. At odd primes the positive-real radical again rules out cyclotomic divisibility; at two the mixed symbols give exactly the preceding obstruction. Thus every rate $`0<u<\ln2`$ on such a line has globally positive linear signed excess for the prime exponent $`\ell`$ precisely when $`\ell\ln\lambda<u`$. Below or at this threshold, the signed means vanish in every fixed progression at every width.

For the quadratic test the cancellation also holds after division by the actual logarithmic width $`m=\lfloor C\ln p\rfloor`$ when $`u\le2\ln\lambda`$ and $`2Cu<1`$. Indeed a qualifying base must have reduced numerator $`|a|=1`$ by (2). The measure cap $`I^{-1}(u)`$ bounds $`[K(\omega):K]`$ by a constant, so only finitely many orders of $`\omega`$ can occur. For each such phase use the minimal polynomial of $`\omega\lambda^{\pm1}`$ as the fixed source in (4), removing duplicate conjugacy classes. Its compositions and their quadratic substitutions are irreducible because all prime radicals of $`\lambda`$ are absent over $`K_c`$. If its growth rate is at least $`u`$, the strict native filter is empty; otherwise (3) gives a finite union of intervals from its own block counts. The norm argument now costs $`X^{2Cu+o(1)}`$ exceptional primes. The two Möbius tails and the vanishing fixed-exponent progression means apply as before. One can therefore remove any fixed finite collection of distinct lines satisfying these hypotheses from the normalized signed prime-field mean at that rate. Bounding the remainder uniformly over all other multipliers is the unresolved step.
