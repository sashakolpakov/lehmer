# Forcing full cyclotomic grids in ordinary prime-field subset sums

Put $`n=\lceil\log_2p\rceil`$ and $`A=S_n(x)=\{\sum_{i=0}^{n-1}\epsilon_i x^i:\epsilon_i\in\{0,1\}\}`$ in $`\mathbb F_p`$, with $`Y=|A|`$. Fix $`h\ge3`$, a primitive complex $`h`$th root $`\zeta`$, a finite set $`F\subset\mathbb Q(\zeta)`$, and $`0<\delta<1`$. Enlarge $`F`$ by $`0,1`$ if needed. At $`p\equiv1\bmod h`$ outside the denominator primes, choose any reduction of $`\zeta`$ of exact order $`h`$ and denote the shape it gives by $`F_p`$. Say a center $`c`$ admits $`T`$ dilates if $`c+tF_p\subset A`$ for every $`t\in T\subset\mathbb F_p^\times`$. We count distinct scalars $`t`$.

**Equivalence.** A uniform positive lower bound for the logarithmic Mahler measure of nontorsion algebraic units is equivalent to the following assertion. Some $`s>0`$ and some set of primes of relative natural density one have the property that at their sufficiently large primes, every multiplier satisfying

~~~math
          \sqrt p\lt \mathrm{ord}_p(x)\le(p-1)/2,\qquad
          |T|\ge Y^{1-\delta}\quad\text{at one center}
~~~

has $`Y>p^s`$. It suffices to test primes $`p\equiv1\bmod h`$. One may even require the same center and the same dilates for every choice of primitive $`h`$th root defining $`F_p`$. For $`F=\{1,\zeta,\ldots,\zeta^{h-1}\}`$ these are full regular polygons. For $`h=3`$ they are equilateral triangles. Requiring just one affine copy gives another equivalent assertion.

The equivalence still holds with the following stronger hypothesis on the multiplier. List the nonzero elements of the reduced shape as $`f_1,\ldots,f_m`$. For some $`c\in\mathbb F_p`$ there is one set $`T_0\subset\mathbb F_p`$ containing zero, with at least $`Y^{1-\delta}`$ nonzero elements, such that

~~~math
              c+ f_1T_0+\cdots+f_mT_0\ \subseteq\ A.                    \tag{*}
~~~

Each summand may use a different member of the same $`T_0`$. This contains all the shared-scale copies above. For a full polygon the sum is $`c+T_0+\bar\zeta T_0+\cdots+\bar\zeta^{h-1}T_0`$, where $`\bar\zeta`$ is the chosen primitive root in the prime field.

More precisely, if the measure gap is zero, then for **each** $`s>0`$ a positive proportion of primes in every sufficiently large dyadic interval have a multiplier in the displayed order range with $`Y\le p^s`$ and the stated number of dilates. The proportion can depend on $`s,F,\delta`$. The forward implication of the equivalence follows from the all-prime inverse theorem, since a sequence with $`\ln Y/n\to0`$ and order at least $`n`$ supplies nontorsion units of log measure tending to zero. Equivalently, the density-one forward implication already follows from the published bad-prime formulation, since $`\sqrt p`$ exceeds its order cutoff. [All-prime inverse, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Breuillard and Varjú, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

## A common center from disjoint residue classes of exponents

Let $`\beta`$ be any fixed nontorsion unit, $`E=\mathbb Q(\beta)`$, $`H_\beta=\ln M(\beta)`$. Fix $`R\ge2`$ with $`E=\mathbb Q(\beta^R)`$ and nonzero directions $`f_0=1,f_1,\ldots,f_{R-1}\in E`$, allowing repetitions. Write $`D=\{\sum_{i<R}\epsilon_i f_i:\epsilon_i\in\{0,1\}\}`$. For some $`c_n\in S_n(\beta)`$ and a set $`T_n\subset E`$ we will prove $`c_n+tD\subset S_n(\beta)`$ for every $`t\in T_n`$, with

~~~math
 \ln |T_n|\ge n\big[I(RH_\beta)-(R-1)H_\beta\big]
                   -O_{\beta,R,D}(\ln(2n)).                              \tag{1}
~~~

Here $`I(v)=u\,\mathrm{arctanh}(u)-v`$ with $`u=\sqrt{1-e^{-2v}}`$. The finite native word bound is $`\ln|S_j(\gamma)|\ge jI(\ln M(\gamma))`$ for every nontorsion unit $`\gamma`$. In particular $`I(v)=v-2v^2/3+O(v^3)`$ at zero. For sufficiently small $`v`$, the stronger high-moment bound allows $`v(1-Ce^{-a/v})`$ in place of $`I(v)`$, with absolute $`C`$ and $`a=\pi^2\ln(2)/8`$. Both bounds follow by reciprocating an upper bound for the largest fair-word atom. [Exact function and expansion](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [High-moment estimate, equation (5)](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums)

For $`0\le i<R`$, let $`B_i`$ be the sums on sites congruent to $`i\bmod R`$. They are $`\beta^i S_{m_i}(\beta^R)`$ with $`\sum_i m_i=n`$. Field equality gives $`\ln M(\beta^R)=RH_\beta`$. Thus the product of their cardinalities is at least $`\exp(nI(RH_\beta))`$. Send tuples $`(b_i)\in\prod B_i`$ to the $`R-1`$ differences $`b_i/f_i-b_0`$ for $`i\ne0`$.

Each difference lies in a fixed fractional ideal in $`E`$ and at each embedding $`\sigma`$ has absolute value at most $`C_{\beta,D}n\max(1,|\sigma\beta|)^n`$. The embedded fractional ideal is a lattice. Cover the real intervals and complex disks in this box by cubes of a fixed side small enough to contain at most one lattice point each. Counting complex coordinates with two real dimensions bounds each difference set by $`\exp(nH_\beta+O_{\beta,D}(\ln(2n)))`$. The same box gives this upper bound for $`|S_n(\beta)|`$.

Divide the tuple count by the bound on the number of images and choose a largest fiber. Fix one member $`(b_i^*)`$. Each member has $`b_i=b_i^*+tf_i`$ for all $`i`$, with $`t=b_0-b_0^*`$ unique. The set of these scales has the size in (1). The projection on each separate residue class contains $`b_i^*+f_iT_n`$. We may choose the value $`t_i\in T_n`$ independently in each of these classes. Since $`0\in T_n`$, this gives $`c_n+\sum_{i<R} f_iT_n\subset S_n(\beta)`$, including every subsum formed by setting other scales to zero. In particular, choosing the same nonzero shift on selected classes realizes $`c_n+tD`$ at the single center $`c_n=\sum_i b_i^*`$. The high-moment version of (1) yields

~~~math
   \ln|T_n|\ge nH_\beta\big(1-CR e^{-a/(RH_\beta)}\big)
                       -O_{\beta,R,D}(\ln(2n)).                          \tag{2}
~~~

## Putting the prescribed configuration in the field

Adjoin all conjugates of $`F`$ to the list of prescribed directions, and include $`1`$. Choose $`R`$ at least the number of nonzero directions, coprime to $`h`$, and pad the list by copies of $`1`$. The subset sums $`D`$ of these directions contain $`F`$ and all its conjugates. One may also repeat every direction any prescribed number of times to force a grid with several choices along each direction.

If the gap is zero, choose a nontorsion unit $`\alpha`$ of arbitrarily small positive log measure $`H`$ with $`K=\mathbb Q(\alpha)=\mathbb Q(\alpha^{Rh})`$. Here is an elementary descent giving the field equality. Start at any such small-measure unit. If $`K'=\mathbb Q(\alpha^{Rh})`$ is proper, replace $`\alpha`$ by $`\gamma=N_{K/K'}(\alpha)`$. Since $`\gamma^{Rh}=(\alpha^{Rh})^{[K:K']}`$, the norm is nontorsion. Grouping conjugates over embeddings of $`K'`$ gives $`\ln M(\gamma)\le\ln M(\alpha)`$, and the absolute degree strictly drops. Iterating terminates.

Set $`\beta=\zeta\alpha`$. The field $`\mathbb Q(\beta^R)`$ contains $`\alpha^{Rh}=\beta^{Rh}`$ and hence $`K`$. It then contains $`\zeta^R=\beta^R/\alpha^R`$, which generates $`\mathbb Q(\zeta)`$. Thus

~~~math
 E=\mathbb Q(\beta^R)=\mathbb Q(\beta)=K(\zeta),\qquad
 H_\beta=[E:K]H\le\varphi(h)H .
~~~

The height identity follows because every embedding extending a given embedding of $`K`$ gives $`\beta`$ the same modulus as $`\alpha`$. All the directions now belong to the field in (1). Choose $`H`$ so small that $`H_\beta<\min(s\ln2,\ln2,1/2)`$ and $`CR e^{-a/(RH_\beta)}<\delta/2`$ in (2).

## Keeping the scales distinct at the original prime

At any sufficiently large degree-one prime of $`E`$ over $`p`$, reduce $`\beta`$ to $`x\in\mathbb F_p`$. Omit the finitely many denominator primes for the directions and the primes dividing $`h`$. The roots of unity reduce with their exact orders. Set $`n=\lceil\log_2p\rceil`$ before applying (1). Every difference of two distinct scales is a nonzero difference of two endpoints of $`B_0`$. Its absolute norm is at most $`n^{[E:\mathbb Q]}\exp(nH_\beta)`$ by bounding its signed coefficients at all embeddings. This is less than $`p`$ eventually since $`H_\beta<\ln2`$, so the entire set of scales reduces injectively. Equations (1) and (2) apply at every sufficiently large such prime, with at most one scale lost if zero is omitted. The ordinary support satisfies

~~~math
 \ln Y\le \ln |S_n(\beta)|\le n H_\beta+O_\beta(\ln(2n)).
~~~

With the preceding choice of $`H_\beta`$, this gives $`Y\le p^s`$ and at least $`Y^{1-\delta}`$ nonzero scales for all sufficiently large $`p`$. In particular, for fixed small $`H_\beta`$, the lower limit of the ratio of the log scale count to $`\ln Y`$ is at least $`1-CR e^{-a/(RH_\beta)}`$. If only (1) is used, the corresponding lower bound is $`I(RH_\beta)/H_\beta-(R-1)`$, tending to one as $`H_\beta\downarrow0`$.

To impose the order interval, use degree-one primes of $`E'=E(\sqrt\beta)`$, of relative degree $`e'\le2`$. They give square residues $`x`$, hence $`\mathrm{ord}_p(x)\le(p-1)/2`$ at odd primes. In a dyad $`X<p\le2X`$ the total degree-one prime weight is $`X+o_{E'}(X)`$ by the prime ideal theorem. The degree-one primes with $`\mathrm{ord}_p(x)\le\sqrt p`$ contribute at most

~~~math
 e'\sum_{j\le\sqrt{2X}}\ln |N_{E/\mathbb Q}(\beta^j-1)|
 \le e' H_\beta X+O_{E'}(\sqrt X).
~~~

Indeed a degree-one prime ideal of $`E`$ giving order $`j`$ divides the indicated nonzero algebraic integer and has at most $`e'`$ primes above it. As $`e'H_\beta<1`$ and each rational prime has at most $`[E':\mathbb Q]`$ primes above it, a positive fraction of the rational primes in every sufficiently large dyad remains. Choosing the source first keeps every field and implied constant fixed as $`X\to\infty`$. This proves the equivalence. The positive growth bound even on the full-polygon subclass is open. [Order-interval counting argument](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md#putting-roots-in-the-order-interval)

For general subsets of the prime field the containment (*) can have bounded expansion. For instance let $`\omega`$ be a primitive cube root modulo $`p`$ and take $`T=\{a+b\omega: |a|,|b|\le L\}`$ with integer coefficients and $`12L^2<p`$. Its $`(2L+1)^2`$ elements are distinct, since a collision would make $`p`$ divide a positive integer $`u^2-uv+v^2\le12L^2`$. Multiplication by $`\omega`$ or $`\omega^2`$ keeps both coefficients within $`2L`$. Thus $`|T+\omega T+\omega^2T|\le(10L+1)^2`$, even with $`L\to\infty`$ and $`L=p^{o(1)}`$. The remaining inequality uses the fact that the containing set consists of ordinary subset sums of consecutive powers.

## A bound at every prime from a progression containing the endpoints

Suppose $`A`$ contains even one affine copy of the full subgroup of order $`h`$, and is contained in a generalized arithmetic progression

~~~math
     a+\left\{\sum_{i=1}^r u_i v_i:0\le u_i\lt L_i,\quad u_i\in\mathbb Z\right\}
     \subseteq\mathbb F_p .
~~~

Use the volume $`V=\prod_i L_i`$, with positive integer lengths, allowing nonunique representations. Put $`m=\varphi(h)`$. If $`r<m`$, then

~~~math
                        V\ge (4m)^{-m}\,p^{1-r/m}.                      \qquad (3)
~~~

Indeed the affine span of $`\mu_h`$ over $`\mathbb Q`$ is all of $`\mathbb Q(\zeta)`$. It contains zero by averaging the $`h`$ roots, and their linear span is the field. Choose $`m+1`$ affinely independent vertices and write $`w_1,\ldots,w_m`$ for their differences from the first. These are linearly independent algebraic integers, each of absolute value at most two at every embedding. For a vector $`v\in\mathbb Z^m`$ with $`\|v\|_\infty\le Z`$ and $`v\ne0`$, the nonzero norm of $`\sum_i v_i w_i`$ has absolute value at most $`(2mZ)^m`$.

Choose $`Z=\lfloor p^{1/m}/(4m)\rfloor`$. All $`(Z+1)^m`$ sums with coefficients between zero and $`Z`$ are distinct after reduction, by the norm estimate. Each reduced vertex difference, after multiplication by the common polygon scale, is a difference of two elements of the progression. Therefore those sums have at most $`\prod_{i\le r}(2mZ(L_i-1)+1)\le(2m(Z+1))^r V`$ possible values. Rearrangement proves (3), including when $`Z=0`$.

One can also apply (3) at any divisor of $`h`$ by selecting its subpolygon. In particular if $`h`$ and $`r<\varphi(h)`$ are fixed and $`V\le Y^C`$ for a fixed $`C>0`$, then

~~~math
                 Y\ge (4\varphi(h))^{-\varphi(h)/C}
                          p^{(1-r/\varphi(h))/C}.
~~~

This gives a positive exponential rate on that class at every prime. For an equilateral triangle in an arithmetic progression it gives $`V\gg\sqrt p`$. The Eisenstein boxes above show why permitting rank two in the equilateral case changes the conclusion. The existence of a progression of the indicated volume and rank is an additional assumption on the ordinary endpoints.


## A positive fraction of all endpoints for a small Salem source

If the gap fails already for Salem numbers, then the number of common nonzero dilates in the construction can be at least $`c_{\alpha,F}Y`$ at the same primes. The constant is positive after fixing the Salem number and shape and may change with either.

Clear a common denominator $`b\in\mathbb Z_{>0}`$ of the directions so they lie in $`\mathbb Z[\zeta]`$ after scaling. Every member of $`bF`$ and its conjugates is a sum of $`1,\zeta,\ldots,\zeta^{h-1}`$ with nonnegative integer coefficients, since adding the same integer to every coefficient leaves its value unchanged. Choose $`L\ge1`$ bounding, at each root direction, the **sum** of its coefficients in these chosen representations. Thus each direction has enough available sites even if all the listed elements are requested at once. The grid

~~~math
            Q_L=\left\{\sum_{i=0}^{h-1}k_i\zeta^i:0\le k_i\le L,\quad
                 k_i\in\mathbb Z\right\}
~~~

contains $`bF`$ and is preserved by rotation by $`\zeta`$. To include the whole cube on any given list of directions, enlarge $`F`$ by its finite subset sums first.

Use a Salem number $`\alpha`$ of degree $`d`$ so small that $`\alpha^{hL\varphi(h)}`$ is below the plastic number, the real root of $`T^3-T-1`$. All its positive powers have the same degree. Indeed if two conjugates had equal powers, an automorphism taking one to the unique expanding conjugate would give a second conjugate of that same modulus. Its powers are therefore Salem numbers as well. Set $`E=\mathbb Q(\alpha,\zeta)=\mathbb Q(\zeta\alpha)`$, $`e=[E:\mathbb Q(\alpha)]`$, $`R=ehL`$ and $`V_n=\alpha^n n^{d-2}`$. Partition the native $`\alpha`$-rows into the $`R`$ residue classes modulo $`R`$. Each class has $`\asymp_{\alpha,R}V_n`$ endpoints by the small Salem count applied to the fixed Salem number $`\alpha^R`$ at width $`n/R+O(1)`$. Each difference of two such endpoint sets has at most $`O_{\alpha,R}(V_n)`$ elements. In its conjugate box the expanding coordinate has size $`O_\alpha(\alpha^n)`$, the contracting coordinate is bounded, and the $`d-2`$ neutral real dimensions have size $`O(n)`$. [Ordinary subset count below the plastic number](../../research/lehmer-mahler-measure/how-many-binary-subset-sums-does-a-small-salem-number-have.md)

Group these classes into $`e`$ batches of $`hL`$ consecutive residues. Within a batch use the common-difference map of (1) on its $`\alpha`$-endpoints, taking every $`f_i=1`$. The domain has at least a constant times $`V_n^{hL}`$ tuples and the image at most a constant times $`V_n^{hL-1}`$. Each batch thus supplies a fixed tuple and a set $`T_j\subset\mathbb Q(\alpha)`$ of at least a constant times $`V_n`$ simultaneous displacements. Passing to $`\beta=\zeta\alpha`$ multiplies a displacement on residue $`i`$ by $`\zeta^i`$. Every batch contains each direction exactly $`L`$ times. Its independent switches therefore give a translated copy of $`t_jQ_L`$ for every $`t_j\in T_j`$, with one center per batch.

For any $`v\in Q_L`$ select the point corresponding to $`\zeta^jv\in Q_L`$ in batch $`j`$, where $`0\le j<e`$. Adding across the disjoint batches gives a single center and all scales $`z=\sum_{j<e}\zeta^jt_j`$ for $`Q_L`$. They are distinct because $`1,\zeta,\ldots,\zeta^{e-1}`$ are linearly independent over $`\mathbb Q(\alpha)`$. Thus there are $`\gg_{\alpha,F}V_n^e`$ scales. A nonzero difference of these scales is an algebraic integer having norm at most $`O_{\alpha,F}(V_n^e)`$, by the same conjugate bounds repeated $`e`$ times. All scales survive reduction at large degree-one primes since $`e\ln\alpha<\ln2`$ under the smallness condition. The conjugate box also gives $`|S_n(\beta)|\ll_{\alpha,F} V_n^e`$, so deleting the zero and taking $`t=bz`$ gives the stated positive fraction for $`F_p`$. The same positive fraction works for (*). In batch $`j`$ reserve disjoint groups of sites spelling out $`\zeta^j b f_m`$ for each prescribed direction $`f_m`$, using the bound defining $`L`$. For each $`m`$, choose its own $`t_{j,m}\in T_j`$ on its reserved sites. Across the batches its independent scale is then $`b\sum_{j<e}\zeta^j t_{j,m}`$. All these scales range over the same set containing zero. Taking $`\alpha`$ smaller if necessary ensures $`2e\ln\alpha<1`$ and $`e\ln\alpha<s\ln2`$ for the specified order and support bounds.
