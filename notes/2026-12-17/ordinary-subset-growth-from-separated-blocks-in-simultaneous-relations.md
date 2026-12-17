# Ordinary subset growth from separated blocks in simultaneous relations

Let $`p`$ be prime, $`n=\lceil\log_2 p\rceil`$, and suppose $`x\in\mathbb F_p^\times`$ has multiplicative order at least $`n`$. Write $`Y_n(x)`$ for the number of distinct ordinary sums $`\sum_{i=0}^{n-1}\epsilon_i x^i`$ with $`\epsilon_i\in\{0,1\}`$. A pair of relations with different long shifts can force $`Y_n(x)\ge\exp(cn)`$ even when the lowest exponents of each relation are arbitrarily close on the scale of its span. The following test uses only the coefficients, without factoring the relations.

Take nonzero integral polynomials $`F_j`$ of degree at most $`T\le Kn`$, where $`K\ge1`$. Suppose each vanishes at $`x`$ and can be written

~~~math
 F_j(X)=B_j(X)+X^{m_j}D_j(X),\qquad m_j\ge m\ge1 .
~~~

Put $`L=\inf_{|z|\le1}(\sum_j|B_j(z)|^2)^{1/2}`$ and $`V=\sup_{|z|\le1}(\sum_j|D_j(z)|^2)^{1/2}`$. Assume $`L>0`$, and set $`b=(T/m)\ln\max(1,V/L)`$. Write $`A`$ for the sum of the absolute Fourier coefficients of $`\sum_j|F_j(e^{i\theta})|^2`$ divided by its constant coefficient. Put $`W=\max_j\sup_{|z|=1}|F_j(z)|`$. For all sufficiently large $`p`$, with an absolute implied constant,

~~~math
 \frac{\ln Y_n(x)}{n}\gg
 \min\left\{\frac1K,\quad
 \frac{\ln(2+\ln(2W))}{\ln(2W)},\quad
 \frac1{3+\sqrt{120}\,A\sqrt b}\right\}.                       \tag{1}
~~~

The result also holds for a simultaneous reversal of the relations, after shifting each to start at exponent zero. The three entries account for the length of the relations, the size of their coefficients, and the geometry of their first blocks.

## The bound for every common unit factor

Let $`\alpha`$ be a common nontorsion algebraic unit root, with $`d=[\mathbb Q(\alpha):\mathbb Q]`$ and $`H=\ln M(\alpha)`$. We claim

~~~math
                       H\ge\frac1{3+\sqrt{120}\,A\sqrt b}.                \tag{2}
~~~

For each conjugate $`z`$ with $`|z|<1`$, the relation gives $`L\le |z|^m V`$. Such a conjugate exists for a nontorsion unit by Kronecker's theorem and the unit norm. Hence $`V>L`$ whenever there is a common nontorsion unit, and $`R=\max_\sigma|\sigma(\alpha^{-1})|`$ satisfies $`\ln R\le b/T`$. The family coefficient estimate gives $`d<12TA^2 H`$. The one-sided capacity bound on $`\alpha^{-1}`$ gives $`(1-3H)_+^2\le10d H\ln R`$, since the sum of the squares of the positive conjugate logarithms is bounded by their maximum times their sum $`H`$. Combining yields $`(1-3H)_+^2\le120A^2 bH^2`$, which proves (2). These steps also apply with $`b`$ replaced by any directly proved upper bound on $`T\ln R`$ for each common unit. [Family coefficient bound](angular-energy-of-the-coefficients-in-a-short-prime-cycle-relation.md#combining-relations-before-taking-absolute-values) · [Earlier simultaneous correlation estimate](../../research/lehmer-mahler-measure/a-coefficient-correlation-bound-for-every-multiple-of-a-small-measure-factor.md) · [One-sided capacity bound](../../research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md)

Write $`g=\ln Y_n(x)/n`$. For sufficiently small $`g`$ the all-prime inverse gives a nontorsion unit $`\alpha`$ reducing to $`x`$, with $`H\ll g`$ and $`d/n\ll g/\ln(1/g)`$. If $`g`$ is smaller than a sufficiently small absolute multiple of each of the first two entries in (1), then $`TH+d\ln W<\ln p`$. Indeed, with $`u=\ln(2W)`$ and $`g<c\ln(2+u)/u`$, one has $`gu/\ln(1/g)\ll c`$ for small absolute $`c`$, by separating bounded $`u`$ and using $`\ln(1/g)\ge(\ln u)/2`$ for large $`u`$. A nonzero $`F_j(\alpha)`$ would have absolute norm divisible by $`p`$ and at most $`W^d e^{TH}`$. Thus all the relations vanish at the same unit and (2) proves (1). [Simultaneous transfer at the full binary width](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width)

## An explicit pair with independently chosen shifts

Fix $`u\ge1`$ with $`3u<m`$, and take the two initial blocks
$`B_1=1+X^u+X^{2u}`$ and $`B_2=1-X^u+X^{3u}`$. For $`w=X^u`$ their identity $`B_2-(w-1)B_1=2-w`$ gives $`L\ge1/\sqrt5`$ on the entire closed disk. Every nonzero constant linear combination of these blocks still has at least two terms. If the two tails have integer coefficient $`\ell^1`$ norm at most $`s\ge1`$, then $`V\le\sqrt2s`$, $`W\le3+s`$, and $`A\le3+s`$. The last bound follows by applying $`(\sum_i|c_i|)^2\le(3+s)\sum_i|c_i|^2`$ to each row, since it occupies at most $`3+s`$ sites.

Consequently (1) gives a uniform positive exponential rate for fixed $`K,s`$ and $`m/T\ge\eta>0`$, uniformly in $`u`$, both shifts and both tails. For instance $`u/T`$ may tend to zero. After accounting for the two transfer entries, the third entry is at least $`1/(3+\sqrt{120}(3+s)\sqrt{\ln(\sqrt{10}s)/\eta})`$. The disk bound uses the two initial polynomials jointly. Neither initial block by itself is bounded away from zero on that disk: the first has unit-circle zeros, and the second, as a cubic in $`w`$, has a real zero below $`-1`$ and therefore has a root of modulus less than one by its unit constant term.

## Common zeros on the boundary

For fixed integral patterns $`B_j(X)=b_j(X^u)`$ with an arbitrary positive common stride $`u`$, the block condition can be weakened. Assume the $`b_j`$ have no common zero in the **open** unit disk, their number is fixed, and the integer tails satisfy $`\sum_i|[X^i]D_j|\le s`$. If $`K,s`$ and $`T/m`$ are bounded, then $`Y_n(x)\ge\exp(cn)`$ with a positive constant depending only on these bounds and the fixed patterns. Common zeros on the unit circle are allowed. Thus for any fixed collection of such patterns appearing together on a sequence with $`g\to0`$, at bounded values of these parameters, the patterns must share a strictly interior zero.

Choose integral polynomials $`a_j`$ and a nonzero integral multiple $`C`$ of the monic rational gcd, differing from that gcd only by a scalar, with $`\sum_j a_j b_j=C`$. In particular $`C(0)\ne0`$. With $`Z`$ an indeterminate, the corresponding combination of the original relations is

~~~math
 E(Z)=\sum_j a_j(Z^u)F_j(Z)=C(Z^u)+\sum_j Z^{m_j}a_j(Z^u)D_j(Z).
~~~

It has $`E(0)=C(0)`$. On $`|Z|=e^{-t}`$ the error $`|E(Z)-C(Z^u)|`$ is at most $`S e^{-mt}`$ for $`S=s\sum_j\|a_j\|_1`$, independent of $`u`$. Let $`v=1/(2\max(1,\deg C))`$. On any circle $`|Z|\le1`$ centered at zero, normalized angular averaging satisfies $`\mathbb E|C(Z^u)|^{-v}\le2|C(0)|^{-v}`$. To see this, factor $`C(w)/C(0)`$ into $`\deg C`$ terms $`1-w/\zeta`$ with $`|\zeta|\ge1`$. Apply Hölder and the uniform bound $`\mathbb E_\theta |1-r e^{i\theta}|^{-1/2}\le2`$ for $`0\le r\le1`$, which follows from $`|1-r e^{i\theta}|\ge|\sin\theta|`$ and integration. The constant-polynomial case is immediate. Jensen's formula, together with $`\ln(1+y)\le y^v/v`$, now gives

~~~math
 J_E(t)=\sum_{E(z)=0}(-\ln|z|-t)_+
       =\mathbb E\ln|E(e^{-t+i\theta})/E(0)|
       \le C_1 e^{-vmt},
 \qquad C_1=2(S/|C(0)|)^v/v .
~~~

Indeed $`\mathbb E\ln|C(e^{-ut+iu\theta})/C(0)|=0`$ since $`C`$ has no interior roots. For $`S=0`$ the same Jensen identity excludes any common nontorsion unit directly. For a common nontorsion unit $`\alpha`$ with minimal polynomial $`P`$, one has $`P\mid E`$, so $`J_P(t)\le\min(H,C_1e^{-vmt})`$. Twice its integral over $`t\ge0`$ is the sum of squared negative conjugate logarithms. Bounding this integral and applying the capacity and correlation estimates from (2) gives

~~~math
 (1-3H)_+^2\le\frac{240}{v}\frac{T}{m}A^2H^2
                         \big(1+\ln^+(C_1/H)\big).
~~~

Here $`A`$ is bounded because the number of terms in each original integral relation is bounded. The right side tends to zero if $`H\to0`$, proving a uniform positive lower bound. The same transfer as in (1) applies with bounded $`W`$. This combines the radial integral for a leading block with a polynomial identity between the initial patterns of several relations. [Radial Jensen bound and the factor integral](../../research/lehmer-mahler-measure/a-jensen-bound-for-small-factors-and-separated-leading-terms.md#exponential-decay-of-the-radial-integral)

## A single relation with a weighted endpoint

For one integral relation $`F=\sum_{i=0}^T c_i X^i`$ with $`c_0\ne0`$, any $`b_0\ge0`$ satisfying $`\sum_{i>0}|c_i/c_0|e^{-b_0i/T}\le1`$ bounds $`T\ln R\le b_0`$. For $`|z|<e^{-b_0/T}`$ the constant term strictly dominates the other terms, excluding such a root. The same argument at the other end bounds the house of $`\alpha`$ itself. Thus $`b_0`$ can replace $`b`$ in both (1) and (2).

In particular, if the $`k\ge3`$ terms have coefficients $`\pm1`$ and the gap next to either end is at least $`\eta T`$, one may take $`b_0=\ln(k-1)/\eta`$ and $`A\le k`$. This gives $`H\gg\sqrt\eta/(A\sqrt{\ln(2k)})`$ for every nontorsion factor, and (1) transfers it to the ordinary sumset. The earlier coefficient-independent estimate gives $`H\gg\sqrt\eta/(k^{3/2}\sqrt{\ln(2k)})`$ for arbitrary rational coefficients. A separate Jensen estimate controls the width of the first three terms of a signed host. [Coefficient-independent end-gap bound](../../research/lehmer-mahler-measure/coefficient-independent-end-gaps-for-factors-of-sparse-polynomials.md) · [Jensen estimates for leading blocks](../../research/lehmer-mahler-measure/a-jensen-bound-for-small-factors-and-separated-leading-terms.md)

A proof for all eligible multipliers would still need to find appropriate simultaneous relations at every slow multiplier, or give growth when those relations are absent.
