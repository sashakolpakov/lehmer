# Isolating the least measure through a degree by shortening the prime word

Let $`n=\lceil\log_2p\rceil`$ at an odd prime. For a width $`m`$ and any $`x\in\mathbb F_p^\times`$ of order at least $`n`$, let $`A`$ be the distinct ordinary subset sums of $`1,x,\ldots,x^{m-1}`$. Put $`J=2^m`$, let $`S=(J-1)A`$ be an iterated sumset, and let $`B=S-S`$. In $`JB`$, multiplication by $`J`$ is scalar. Write

~~~math
             I=|B\cap JB|,\qquad R=|S|^2/|S+JS|.
~~~

Let $`M_D`$ be the least Mahler measure of a nontorsion algebraic unit of degree at most $`D`$, for $`D\ge2`$. Write $`H_*=\inf_D\ln M_D`$. Two choices of the width have the following consequences.

* For each fixed $`D`$, take $`m=\lceil n/(2D+1)\rceil`$. Then $`\liminf_{p\to\infty}\min_x I^{1/m}=M_D`$, and the same holds for $`R`$. All degrees above $`D`$ contribute a lower exponential rate of at least $`\ln2`$ in the proof. The count gives the actual running minimum through the requested degree.
* Take $`m=\lceil\sqrt{2n}+10\log_2(2n)\rceil`$. Then $`\liminf_{p\to\infty}\min_x m^{-1}\ln I=H_*`$, also with $`R`$ in place of $`I`$. This uses only $`O(\sqrt{\log p})`$ different powers. The allowed coefficient cap at each site is $`J-1`$.

Both assertions hold on every density-one set of primes. The maximum size of a fiber of $`(u,v)\mapsto u+Jv`$ on $`S^2`$ and the additive energy divided by $`|S|^2`$ lie between $`R`$ and $`I`$, so both give the same limits. The upper bound by $`I`$ follows by subtracting a fixed pair from every pair in a largest fiber. [Two digit blocks at the natural prime width](the-exact-overlap-of-two-digit-blocks-at-fixed-prime-field-radices.md)

## Native volume and reduction, including nonmonic sources

Use natural logarithms, $`L=\ln p`$, $`j=\ln J`$. If $`S`$ fills the field then $`R=I=p`$. Otherwise put $`w=j-\tfrac12\ln\ln(2m)-4`$. At all the widths used below $`w>2L/m`$ for large $`p`$. The covering inverse at width $`m`$ gives a marked primitive irreducible polynomial $`P`$ of degree $`d\le L/w`$ with $`H=\ln M(P)<L/m`$. Indeed the inverse's tested cap $`\lceil4e^w\sqrt{(e/\pi)\ln(2m)}\rceil`$ is at most $`J-1`$. Its constant coefficient is nonzero because $`x\ne0`$. Here the upper bound for $`H`$ can exceed $`\ln2`$. We allow a leading coefficient $`a>1`$, choosing the primitive sign with $`a>0`$. Roots of unity are excluded throughout: a cyclotomic factor of conductor $`r`$ gives $`n\le r`$, $`r\le2d^2`$ and $`r/d\le1+\log_2r`$. These imply $`r=O(d\ln(2d))`$, whereas the bounds below give $`d=O(\sqrt n)`$ or fixed $`d`$. [Single-width covering inverse, including general primitive factors](lifting-every-binary-collision-at-one-residue-without-increasing-the-width.md#a-common-divisor-of-every-short-relation)

Let $`\alpha`$ be a root of $`P`$, and take the lattice $`\Lambda_m=\sum_{i<m}\mathbb Z\alpha^i`$ in its real span, with all archimedean embeddings present. Normalize the volume of a fundamental region to one. Let $`Z`$ be the image of the centered unit cube at width $`m`$ and write $`V=\mathrm{vol}(Z)`$. For integral $`T>\|P\|_1+2`$, the number $`Y_T`$ of distinct native words with digits from zero to $`T`$ satisfies

~~~math
        (T-\|P\|_1-2)^d V\le Y_T\le(T+1)^d V,\qquad
        V\ge M(P)^{m-d}.                                             \tag{1}
~~~

Here a measurable fundamental region for $`\Lambda_m`$ can be chosen inside $`Z`$. Indeed round the real coefficients of any preimage to integers. This covers the space by translates of $`Z`$ about lattice points, and one can partition using a nearest lattice point in the norm of $`Z`$, breaking ties by a translation-invariant ordering. The upper count follows by attaching the disjoint translated regions to the word endpoints. For the lower count start with a lattice point in $`(T-\|P\|_1-1)Z`$. It has both an integral word and a real word in the indicated box. Their difference is $`P`$ times a real polynomial of degree less than $`m-d`$, by polynomial division in the real power map. Rounding that multiplier to integers gives an integral word of absolute coefficient height at most $`(T-1)/2`$. A fixed translation puts these words in the cap. The corresponding fundamental regions cover $`(T-\|P\|_1-2)Z`$.

For the volume bound, express the power columns in an integral basis of $`\Lambda_m`$. Their integral kernel has as its basis the $`m-d`$ consecutive shifts of $`P`$ by Gauss's lemma. The absolute maximal minors of the power matrix equal the complementary absolute minors of these shifts. Indeed the two exterior products have proportional coordinates by orthogonality, and each is primitive by surjectivity of the power matrix and saturation of the kernel. The zonotope volume is the sum of these absolute minors, at least their Euclidean norm $`G_{m-d}`$ by Cauchy–Binet. Here $`G_s`$ is the covolume of the first $`s`$ shifts. Each Gram–Schmidt distance $`G_s/G_{s-1}`$ is at least $`M(P)`$ by Parseval and Jensen applied to $`PU`$ for monic real $`U`$. This proves (1). [Shift determinants and their increments](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices) · [Native zonotope bounds for a unit](../../research/lehmer-mahler-measure/the-mahler-infimum-from-one-binary-list-in-a-prime-field.md)

For a unit and $`m\ge2d`$ there is a useful strengthening. At width $`2d`$ the power matrix is $`(1_d,C^d)`$, where $`1_d`$ is the identity and $`C`$ is the integral companion matrix. Its Euclidean maximal-minor norm is $`\sqrt{\det(1_d+C^d(C^d)^{\mathsf T})}\ge2^{d/2}`$ by $`1+s^2\ge2s`$ for the singular values and $`|\det C|=1`$. By complementary minors this norm is $`G_d`$. Multiplying the subsequent shift distances gives

~~~math
       V\ge 2^{d/2}M(P)^{m-2d}
          \ge \min(M(P),2^{1/4})^m .                                \tag{2}
~~~

In the last step the exponent $`m-2d`$ is nonnegative. For a nonunit (1) already gives $`V\ge2^{m/2}`$ when $`m\ge2d`$.

Put $`E=a^{m-1}\prod_\sigma\sum_{i<m}|\sigma\alpha|^i`$, counting both complex embeddings. Then $`E\le m^d e^{(m-1)H}`$. The reduction map $`\Lambda_m\to\mathbb F_p`$ is well defined by the marked root. For a polynomial $`U`$ of degree less than $`m`$,
$`a^{m-1}N(U(\alpha))`$ is an integer, divisible by $`p`$ if $`U(x)=0`$. This follows from the resultant and $`p\nmid a`$, the latter also following from $`a\le M(P)<p^{1/m}`$. Thus all cap-$`(J-1)`$ words at $`\alpha`$ remain distinct on reduction whenever $`J^d E<p`$. More precisely this says that two distinct native endpoints remain distinct, since their difference has digits of absolute value at most $`J-1`$. In this case (1), the identity $`S+JS=(J^2-1)A`$, and reduction of native words give

~~~math
 R\ge V\left(\frac{(J-\|P\|_1-3)^2}{J^2}\right)^d .              \tag{3}
~~~

If $`J^d E\ge p`$, any modular fiber on native cap-$`(J-1)`$ sums has at most $`3^d J^d E/p`$ points. In the product of embedding intervals and disks with radii $`\sum_{i<m}|\sigma\alpha|^i`$, two distinct points in the kernel are separated in the maximum norm by at least $`(p/E)^{1/d}`$. Packing balls of half that radius about points of a fiber in the $`J`$-fold box gives the stated bound. Consequently when $`J>2(\|P\|_1+3)`$,

~~~math
 \ln R\ge L+2\ln(V/E)-2d\ln6
          \ge L-2dH-2d\ln(6m).                                    \tag{4}
~~~

The first inequality uses $`|S+JS|\le p`$. For later use a bound valid in both cases is

~~~math
 \ln R\ge\min(L,\max(mH,2mH+2dj-L))
                  -2dH-d\big(\ln16+3\ln(1+2m)\big).                \tag{5}
~~~

Indeed the same packing gives a fiber bound $`(1+2m)^d\max(1,J^de^{mH}/p)`$ in both cases. Use (1) at cap $`J-1`$ in the numerator. The upper bound on $`|S+JS|`$ is the smaller of $`p`$ and $`(1+2m)^d J^{2d}e^{mH}`$ by native norm packing with integer norm numerator at least one. Finally $`2\min(L,mH+dj)-\min(L,mH+2dj)=\min(L,\max(mH,2mH+2dj-L))`$ for $`mH<L`$.

## The finite cutoff and an integer test for strict improvements

Fix $`D\ge2`$, and take $`m=\lceil n/(2D+1)\rceil`$. Then $`L=(2D+1)m\ln2+O(D)`$, $`d\le2D+1+o(1)`$, and $`\|P\|_1\le2^dM(P)=O_D(1)`$. At $`d\le D`$ the lower bound (5) divided by $`m`$ is at least $`H-o(1)`$, hence at least $`\ln M_D-o(1)`$, including nonunits since $`M_D\le(1+\sqrt5)/2<2`$. At $`d\ge D+1`$ the term $`2dj-L`$ alone is at least $`m\ln2`$. This proves the lower bound.

For the upper bound fix a unit with $`d\le D`$ and $`M=M_D<2`$. At sufficiently large primes splitting its polynomial, every root has order at least $`n`$: for $`1\le k<n`$ the nonzero norm of $`\alpha^k-1`$ has absolute value at most $`2^d M^k<p`$. If two native representatives $`u,v`$ of centered cap-$`(J-1)`$ words satisfy $`u=Jv`$ after reduction, the resultant bound gives equality already at the native root when

~~~math
                 (m J^2)^d M^{m-1}\lt p .                               \tag{6}
~~~

This holds since $`2d\le2D`$ and $`M<2`$. Now $`v=u/J`$ lies in the native embedding box of a cap-one signed word. Packing gives $`I\le(1+2m)^d M^{m-1}`$. Split primes have positive density, proving the required upper bound even after restricting to a density-one set. The same proof works at every sufficiently large prime having a marked root of this fixed polynomial.

There is an exact test for a strict improvement on Lehmer's number $`\tau`$. At every sufficiently large prime, simultaneously for every eligible mark $`x`$, one has

~~~math
  2^{\lceil\sqrt m\rceil} I<\tau^m
  \quad\Longleftrightarrow\quad
  P(x)=0\pmod p\text{ for a nontorsion unit polynomial of degree }
                    d\le D\text{ with }1\lt M(P)<\tau .              \tag{7}
~~~

Here $`P`$ denotes a monic irreducible polynomial on the right. Either $`I`$ or $`R`$ may be used. The test stays exact for growing $`D`$, for example whenever $`2\le D`$ and

~~~math
                         4^{10\cdot 2^D}\le n^{1/4}.                 \tag{8}
~~~

To verify uniformity, this choice gives $`D=O(\ln\ln n)`$ and $`m\asymp n/D`$. At a missing cap we have $`d\le 2D+2`$, $`H\le(2D+1)\ln2`$, and the error in (5) is $`O(D^2+D\ln m)=o(\sqrt m)`$. Therefore any passing mark has a source of degree at most $`D`$ and height strictly below $`\ln\tau`$ by (5). The same comparison excludes a full cap. Conversely for a source on the right of (7), the measure is an algebraic unit of degree $`e\le2^d`$: its conjugates are signed products of subsets of the $`d`$ roots of $`P`$. Their absolute values are at most $`M<\tau`$. Its minimal polynomial differs from that of $`\tau`$, whose other conjugates have modulus at most one. Their nonzero integral resultant gives $`|M-\tau|\ge4^{-10e}`$: each of the other factors has absolute value less than four. Under (8) the logarithmic separation is at least $`n^{-1/4}/\tau`$. Its product with $`m`$ dominates $`\sqrt m+D\ln m`$. Condition (6) holds uniformly here since $`M\le\tau<2`$. The bound on $`I`$ after (6) proves the other implication. All comparisons in the left side of (7) use integers and the one fixed real algebraic number $`\tau`$.

In particular a degree cutoff may grow with the prime, while one finite subset-sum statistic at a mark still detects every strict record below $`\tau`$ in the specified range that has a root there. At any such mark even the entire partition into ordinary binary sums through the full width $`n`$ lifts to this source: $`n^d M^{n-1}<p`$ uniformly for $`d=O(\ln\ln n)`$ and $`M<\tau`$. This recovers the multiplicities as well.

## One prime decides each finite cutoff

For every specified $D\ge2$ a single prime can be selected **before counting any subset sums or computing any Mahler measures**. The following fully finite test decides whether any unit through degree $D$ improves on $\tau$.

Take the squarefree part over $\mathbb Q$ of the product of all monic integer polynomials of degrees at most $D$, with constant coefficient $\pm1$ and coefficient magnitudes bounded by $2^{D+1}$. Search primes at which this squarefree product splits into distinct linear factors. Such primes have positive density by complete splitting in one fixed number field. Reject small primes using the numerical conditions below. For the resulting prime compute

~~~math
     T_D=\min_{\mathrm{ord}_p(x)\ge n}|B(x)\cap 2^mB(x)|,
              \qquad m=\lceil n/(2D+1)\rceil .
~~~

Then $M_D<\tau$ if and only if $2^{\lceil\sqrt m\rceil}T_D<\tau^m$. Every polynomial on the right of (7) occurs in the product by the coefficient bound $|P_i|\le\binom di M(P)$. Complete splitting ensures that the minimizing polynomial has a root at this particular prime.

For explicit stopping conditions write $b=2D+2$, $h=(2D+1)\ln2$, $E_0=2bh+b(\ln16+3\ln(1+2m))$ and $\phi=(1+\sqrt5)/2$. Require the following strict inequalities when selecting the prime.

~~~math
 \begin{gathered}
 w>\max(2L/m,L/b),\qquad n>2b^2,\qquad
 J>2(2^b e^h+3),\qquad L>m\ln2,
 \\ (mJ^2)^D\phi^{m-1}\lt p,\qquad 2^D\phi^{n-1}\lt p,
 \\ E_0<\lceil\sqrt m\rceil\ln2,\qquad
 \frac{m\,4^{-10\cdot2^D}}{\tau}>
                 \lceil\sqrt m\rceil\ln2+D\ln(1+2m).
 \end{gathered}
~~~

For fixed $D$ all these inequalities hold eventually. They imply the estimates used in both directions of (7), including admissibility of the root. A parallel search with certified increasing precision in the strict comparisons avoids any need to decide equality in a logarithmic comparison. More generally the same prime gives

~~~math
     \frac{\ln T_D-D\ln(1+2m)}{m}
             \le\ln M_D\le\frac{\ln T_D+E_0}{m}.
~~~

Thus an arbitrarily short certified interval for the finite-degree minimum can also be prescribed as a stopping condition. The last separation condition requires at least $m>\tau^2(\ln2)^2 4^{20\cdot2^D}$, already of order $2^{160}$ at $D=2$. This certifies termination. The estimate is too large for a practical census. The calculation gives no uniform last $D$ for the original gap.

## The square-root width

Take the square-root choice of $`m`$ above and put $`r=\sqrt{2n}`$. Then $`w= m\ln2-O(\ln\ln m)`$, $`m-r\ge10\log_2(2n)`$, and $`L\le n\ln2`$. For large $`n`$ one has $`w\ge(r+0.9(m-r))\ln2`$, so $`w>2L/m`$ and $`d\le r/2<m/2`$. Also $`H\le L/m\le r\ln2/2`$ and $`\|P\|_1/J\le2^{r-m}\le(2n)^{-10}`$. If $`J^d E<p`$, (3) loses $`o(1)`$ in its logarithm. By (2) and $`\tau<2^{1/4}`$ it gives $`\ln R\ge m H_*-o(1)`$ for units, and (1) suffices for nonunits. In the remaining case (4) is larger still. Indeed

~~~math
 L-2dH\ge L(1-r/m)=L(m-r)/m .
~~~

Here $`L/m\sim r\ln2/2`$ while $`2d\ln(6m)\le r\ln(6m)`$. Their difference in (4) is $`\gg m\ln m`$ by our explicit logarithmic buffer. This proves the uniform lower bound. For an arbitrary fixed nontorsion unit of measure $`M<2`$, (6) holds as $`m=o(n)`$. The split-prime upper bound gives $`\liminf \min_x m^{-1}\ln I\le\ln M`$. Taking the infimum proves equality.

At shorter widths there is also an unconditional obstruction. If $`m\to\infty`$ and $`2m^2+m+\log_2 m-n\to-\infty`$, then $`I=R=1`$ for all but $`o(p)`$ multipliers, and an eligible one exists at every large prime. Indeed at most $`m(2J^2-1)^m`$ roots arise from all nonzero polynomials of degree less than $`m`$ and coefficient magnitudes at most $`J^2-1`$. These polynomials remain nonzero modulo $`p`$. Off their roots every word at cap $`J^2-1`$ is distinct and the two adjacent blocks have no common nonzero difference. The order restriction removes at most $`n^2`$ further marks. The square-root transition has since been located: the exponent vanishes for $m^2/n\to c\le1/2$ and detects positivity of the unrestricted gap at every fixed $c>1/2$. [Exact threshold and bounds for the intervening exponents](the-half-threshold-for-two-block-overlap-in-a-prime-cycle.md)

At $`m=\lfloor\sqrt{(n-1)/2}\rfloor`$ there is an explicit witness on a density-one set of primes. Use $`x=J^2\bmod p`$. All cap-$`(J^2-1)`$ sums are ordinary base-$`J^2`$ integers in $`[0,2^{2m^2}-1]`$, which lies inside $`[0,p-1]`$. Thus $`I=R=1`$. The order condition holds whenever $`\mathrm{ord}_p(2)>2mn`$. On a dyadic interval $`(X,2X]`$, primes failing that condition divide the product of $`2^a-1`$ for $`a=O((\ln X)^2)`$. The logarithm of that product is $`O((\ln X)^4)`$, giving density zero. This proves an exact unit overlap on the lower square-root scale, with the same radix $`J=2^m`$ as in the positive-gap equivalence.
