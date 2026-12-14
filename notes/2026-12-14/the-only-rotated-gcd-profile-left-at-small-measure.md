# The only rotated gcd profile left at small measure

Let $P$ be a nontorsion reciprocal unit mark at an original input prime of width $a\ge20$, and put $H=\ln M(P)$. Group its conjugates by equality up to a root of unity, and multiply the elements of each class. Write $n$ for the number of these products. They form the roots of a monic reciprocal polynomial $Q$ of degree $n$ with $\ln M(Q)=H$. The normalization can be read at the original prime as described below. For each geometric rotation $v\ne0$ let $t_v=\deg\gcd(\bar Q(X),\bar Q(vX))$.

**A uniform positive fraction of the original positions survives if the following profile fails even once.** The identity has $t_v=n$, each of the $n$ squares of roots has $t_v=1$, and each of $n(n-2)/2$ mixed ratios has $t_v=2$. All other rotations give zero. In the degree-two gcd for a mixed rotation $v$, the two roots are the unique unordered pair $`\{u,w\}`$ of distinct noninverse roots satisfying $vuw=1$. This criterion includes deviations at an isolated rotation even when the normalized total squared gcd count tends to zero. Every Salem mark has exactly the indicated profile. A uniform bound for all marks having that profile is open. [The total squared gcd count and the Salem calculation](the-sum-of-squared-rotated-gcds-at-the-original-prime.md)

The proof uses the earlier independent-alternating-block result in this repository. For each fixed ceiling $B$ on the Mahler measure, at all sufficiently large reduced reciprocal degrees $n$ the Galois action on the $n/2$ inverse pairs preserves a partition into $t$ blocks of equal size $b$, with $b\to\infty$, and contains the natural alternating group of each individual block acting trivially on all labels outside it. The threshold can depend on $B$. [Independent alternating actions on all minimal blocks](../../research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md)

## Every absolute coefficient in a relation occurs on whole blocks

Choose one root $z_i$ from each inverse pair of $Q$. Let $u_i$ be its image in the multiplicative group of conjugates modulo torsion, tensored with $\mathbb Q$ and written additively. The $u_i$ represent distinct lines. A Galois action on these lines lifts to a signed permutation on the $u_i$. Consider the kernel consisting of all rational vectors $c$ with $\sum_i c_i u_i=0$.

A relation cannot meet a block on between one and $b-2$ labels. If it did, choose an occupied label $i$ and two unused labels in that block. Lift their three-cycle, with trivial action on all other labels, to a Galois element. Its square fixes all the other oriented vectors individually, as their signs are squared. It sends the sole occupied vector on the triple to a different line. Subtract the two relations; a nonzero multiple of one vector would equal a signed multiple of the vector on a distinct line, a contradiction.

Take $b\ge5$. For **any** relation $c$, apply the square of a lift of an arbitrary three-cycle in one block. The resulting difference from $c$ is a relation supported on at most three labels. The preceding paragraph rules it out. Invariance under these signed three-cycles shows that $|c_i|$ is constant on each whole block. The projection of the relation space to a block has dimension at most one, since the value at any one coordinate determines the projected vector by injectivity. Globally the rational rank of the $u_i$ is at least $n/2-t$. In particular, with $b\ge6$ every relation on four or fewer distinct lines has all coefficients zero.

An equality of two ratios uses at most four lines. Thus all such equalities are obtained by formal cancellation among signed basis vectors. An ordered zero difference has $n$ representations. A difference twice a basis vector has exactly one. Every other represented difference uses two lines and has exactly two representations, related by exchanging and inverting the endpoints. For example $v=z_i/z_j$ has gcd roots $z_j,z_i^{-1}$. This proves the claimed profile over the complex numbers at large $n$ under each fixed ceiling $B$. The original prime preserves it. If it fails, take $B=2$: either $H>\ln2$ or the reduced degree $n$ is bounded. Below the ceiling the latter gives a uniform positive gap since only finitely many monic integer polynomials have bounded degree and measure. Both alternatives imply positive selection by the all-width estimate. [Selection estimate](how-many-original-positions-survive-at-large-mahler-measure.md)

## A gcd from arbitrarily many multiplicative relations

Collect any family of **nontrivial relations modulo torsion** among the $z_i$. For every relation clear its denominators and orient it in the chosen representatives. For each nonzero absolute coefficient value record its number of occurrences. Let $g$ be the gcd of all these positive counts together with $n/2$. Orientations do not affect it. The whole-block property gives $b\mid g$, simultaneously over the entire family, independently of its length or its coefficients. Testing just one coefficient value that occurs once forces $g=1$.

There is a quantitative cutoff even when $g$ grows. Under any fixed ceiling, at all sufficiently large $n$ choose distinct lines in the same block and a root on each. They are multiplicatively independent by equality of their positive heights and the distinctness of their lines. The joint field has degree at most $2n(b-1)$: once the first of the $n$ roots is specified, the second lies on one of the other $b-1$ labels in the uniquely determined block, with two sign choices. Interpolation on the orbit therefore gives a nonzero rational curve of degree at most $\lceil2\sqrt{nb}\rceil$. Pontreau's Theorem 2 and the bound $2H/n$ on the point height give
```math
     H\gg\sqrt{n/g}\,\frac{(\ln\ln(16n))^{11}}{(\ln(16n))^{13}} .              \tag{1}
```
The absolute constant inside (1) is independent of the ceiling, though the threshold for the block theorem still depends on it. Consequently $g=O(n(\ln\ln(16n))^{22}/(\ln(16n))^{26})$ gives a uniform positive fraction at the original mark. A little-oh bound gives near-full selection along sequences with $n\to\infty$: any subsequence with bounded $H$ would contradict (1). [Pontreau, Theorem 2](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=2) · [Point-height and interpolation bounds](curves-through-pairs-of-residue-roots-at-the-original-prime.md)

The counts in this gcd must come from actual multiplicative relations or from modular relations that have been lifted. The following explicit norm check permits some such tests at the original prime. For $c\in\mathbb Z^{n/2}$ put $L=\sum_i|c_i|$ and $\gamma=\prod_i z_i^{c_i}$. Let $s$ be the support size. Its Galois orbit has at most
```math
       D_c=\frac{2^s(n/2)!}{(n/2-s)!\prod_{j>0}(\#\{i:|c_i|=j\})!}
```
elements by signed permutations. If a modular product equals one and $D_c(\ln2+L H/n)<\ln p$, then $\gamma=1$, since otherwise $0<|N(1-\gamma)|\le\exp(D_c(\ln2+L H/n))$ is divisible by $p$. The original bound $H\le(\ln a)/2$ can replace the unknown $H$ in this test. [Signed-collision measure and original width](the-sum-of-squared-rotated-gcds-at-the-original-prime.md#why-the-original-prime-preserves-every-ratio-multiplicity)

## Normalizing at the input prime

Let $e$ be the common size of the torsion classes of the roots of $P$, and take $h$ killing every ratio within a class. The conjugates of $\alpha^h$ distinguish all classes. The norm $\beta=N_{\mathbb Q(\alpha)/\mathbb Q(\alpha^h)}\alpha$ is the product over the class of $\alpha$. It satisfies $\beta^h=(\alpha^h)^e$. The $n$ different classes still have distinct $he$-th powers since any equality would give a torsion ratio. Thus $\beta$ has degree $n$, has no torsion quotient between distinct conjugates, and $\ln M(\beta)=n h_{\rm abs}(\beta)=ne h_{\rm abs}(\alpha)=H$. Reciprocity pairs the classes by inversion. [Norm descent with exact preservation of the measure](../../research/lehmer-mahler-measure/how-the-rank-of-the-conjugates-limits-the-low-support-multiplier-count.md#preserving-the-measure-when-the-degree-drops)

Compute the cyclotomic part of the rational ratio resultant of $P$. In the original residue field two roots belong to the same class exactly when their ratio is a root of the reduction of that part: distinct ratio values survive reduction, and all roots of its cyclotomic part are among those ratios. Take the products of the roots within the recovered classes. These give the reductions of the conjugates of $\beta$. The same ratio discriminant bound applies to $Q$, since $n\le\deg P<a$ and its logarithmic measure is unchanged. This proves that its full gcd profile is detected at the original prime even if $Q$ itself was not found as a factor of the signed word. A nonreciprocal mark already has a positive selection fraction by Smyth's theorem. [All-ratio discriminant estimate](the-sum-of-squared-rotated-gcds-at-the-original-prime.md#why-the-original-prime-preserves-every-ratio-multiplicity) · [Nonreciprocal selection](selection-from-the-boolean-degree-and-reflection-of-a-coefficient-mask.md)

## An absolute degree bound for signed inputs outside the profile

For signed inputs the ceiling can be removed. Let $P(X)=R(X^q)$ with $q$ maximal and $D=\deg R$. Each nonzero lane modulo $q$ of a signed host divisible by $P$ is a signed multiple of $R$ after compression. Trim initial zero powers. For any marked integral unit factor of degree $D$ in a signed host, Jensen at radius $0<\rho<1$ gives
```math
              H\le -D\ln\rho-\tfrac12\ln(1-\rho^2).
```
Indeed every factor has unit constant and so contributes a nonnegative radial Jensen sum. For each marked root the contribution at radius one exceeds its radial contribution by at most $-\ln\rho$. Parseval bounds the mean square of the host on the smaller circle by $(1-\rho^2)^{-1}$. Put $\rho^2=D/(D+1)$ to obtain $2H\le1+\ln(D+1)$. This estimate is independent of the original host length. [Radial Jensen estimate for signed multiples](../2026-12-12/a-dissociated-product-of-two-conjugate-slow-multipliers.md#from-mahler-measure-to-exact-binary-support)

The number of torsion classes for $R$ is the same $n$ as for $P$. The class products differ by a common sign, since the product over the $q$ roots above a root $w$ of $R$ is $(-1)^{q+1}w$. For $R$ the class-size estimate at maximal power substitution is $D/n\ll H(\ln(2n))^{13}$, using the relative height bound over cyclotomic fields. Thus $2H\le O(1)+\ln n+13\ln\ln(2n)+\ln^+H$, whence $H=O(\ln(2n))$ uniformly over all signed marks. [Kummer descent and the relative height estimate](../2026-12-13/multiplicative-coincidences-among-residue-roots-force-binary-growth.md#removing-all-restrictions-on-torsion-ratios)

The earlier block proof gives $H\gg n^{1/4}/(\ln(3n))^C$ in each case excluded before obtaining independent alternating actions: excluded primitive block actions, bounded block size, at least as many blocks as labels per block, or two linked alternating factors. This lower bound contradicts the signed upper bound at large $n$. Hence the independent block actions and all their preceding consequences hold at **every** sufficiently large normalized degree of a signed reciprocal mark, without imposing a Mahler-measure ceiling. In particular an extra ratio equality gives an absolute bounded $n$, so the signed height upper bound also makes the set of possible normalized polynomials finite. [Block estimates without a measure ceiling](../../research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md#a-height-bound-in-terms-of-the-splitting-degree)

More generally (1), before replacing $b$ by the tested gcd $g$, gives for all such large $n$
```math
       b\gg n\,\frac{(\ln\ln(16n))^{22}}{(\ln(16n))^{28}},\qquad b\mid g.
```
In particular an observed bounded gcd permits only finitely many normalized polynomials. The rank deficiency from the full $n/2$ inverse-pair rank is at most the number of blocks, now $O((\ln(16n))^{28}/(\ln\ln(16n))^{22})$. The same block divisor must govern every absolute coefficient level in every relation, including relations on a growing fraction of all $n/2$ labels.

## Subgroups containing several reduced roots

There is a different finite test even when the normalized ratio profile is exactly the displayed one. Let $s$ distinct inverse-pair representatives be multiplicatively independent modulo torsion. If their reductions are in a single subgroup of multiplicative order $T$, then for every nonnegative integer $B_0$ with
```math
                  n^s(\ln2+sB_0H/n)<\ln p
```
we have $T\ge(B_0+1)^s$. Indeed two equal products from the exponent box $[0,B_0]^s$ give a nontrivial unit $\gamma$ whose reduction is one. Its degree is at most $n^s$ by adjoining the $s$ roots, and its height is at most $s B_0 H/n$. The norm of $1-\gamma$ cannot then be divisible by $p$. At fixed $s$ and sufficiently large $p$ this gives, with a constant depending only on $s$,
```math
              T\gg_s\frac{(\ln p)^s}{n^{s(s-1)}(1+H)^s}.                         \tag{2}
```
For example take $B_0=\lfloor (\ln p)/(3s(1+H)n^{s-1})\rfloor$. The original width ensures $n^s\ln2=o(\ln p)$ for fixed $s$.

For every fixed integer $s\ge2$ and $\epsilon>0$, an original test with
```math
             T\le(\ln p)^{s-\epsilon},\qquad
             \deg\gcd(\bar Q(X),X^T-1)\ge 2s
```
therefore permits only bounded normalized degree. Indeed it captures at least $s$ inverse pairs, which are independent at all sufficiently large normalized degrees by the block result. Then (2) contradicts $n\le a$ and $H=O(\ln(2n))$ as $p\to\infty$. There is no degree loss from repeated roots since $\bar Q$ is squarefree. This yields a uniform positive fraction on the stated inputs, even for group orders far above the normalized degree. At Salem marks every choice of different inverse pairs is independent, in every degree.

More generally any $q$ inverse-pair representatives at sufficiently large normalized degree have rank at least $q-\lfloor q/b\rfloor$. A relation supported on their labels is nonzero only on whole blocks; its values on one chosen coordinate from each completely included block determine it. Taking any independent $s$ of at most that rank with $s\le(\ln\ln p)/(4\ln(2n))$ gives $T\ge(\ln p)^{s/2}$ for all sufficiently large $p$, by using $B_0=\lfloor\sqrt{\ln p}\rfloor$ in the box inequality. The estimates $n^s\le(\ln p)^{1/4}$, $s\le n$ and $H=O(\ln(2n))$ absorb the remaining factors. For a single irreducible factor of $\bar Q$ of degree $f$, its Frobenius orbit supplies at least $\lceil f/2\rceil$ different inverse pairs all in the subgroup generated by one root. Thus this count can also be applied directly to the order of each residue factor.

## What the profile sees at a Salem mark

For a Salem polynomial the chosen representatives are multiplicatively independent modulo torsion: an embedding putting any one representative or its inverse at the exterior root puts all the other labels on the unit circle. Hence every formal multiplicative equality of its conjugates is determined by the inverse matching alone. Permuting those pairs arbitrarily and flipping either orientation preserves every such equality. Conversely preserving inverses preserves the matching, so the automorphism group of this entire multiplicative relation structure is the full signed permutation group. On the mixed gcd edges this is the complete graph with its inverse matching removed. On ordered $s$-tuples from distinct inverse-pair labels the signed permutation group acts transitively. For $s\le n/2$ a polynomial of total degree below $n-2(s-1)$ vanishing on this entire tuple orbit must be zero: fix the first $s-1$ entries and interpolate in the at least $n-2(s-1)$ possible final entries, then repeat for the coefficients. Thus an invariant of the unlabelled multiplicative relations alone cannot split this orbit into smaller graphs.

This description survives far beyond the pair ratios at the original prime. At a signed Salem mark $H<\ln2$ by the exterior-root bound. For every integer vector with $L\le a/4$ as above, the degree of $\gamma$ is at most the number of integer points in the $L$-ball in $n/2$ coordinates. For $0<t<1$ this count is at most $t^{-L}((1+t)/(1-t))^{n/2}$ by its generating series. Taking $t=1/4$ gives $D\le(10/3)^{a/2}$. Since $n\ge4$, the log norm bound for $1-\gamma$ is at most
```math
        (\ln2)(1+a/16)(10/3)^{a/2}<(\ln2)(2^a-1)<\ln p.
```
For the comparison, $(1+a/16)(5/6)^{a/2}$ is below $1/2$ at $a=20$ and decreases thereafter. Every modular equality of signed products of total difference length at most $a/4$ is therefore already the formal equality of their exponent vectors. This gives a finite range in which longer multiplicative tests also recover the same incidence structure for all Salem marks of the same degree.
