# Ordinary subset sums covering an additive basis of polygon vertices

Let $`p`$ be prime, $`n=\lceil\log_2 p\rceil`$, and let $`A\subset\mathbb F_p`$ consist of the distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$, where $`\mathrm{ord}_p(x)\ge n`$. Write $`Y=|A|`$. Fix $`z\in\mathbb F_p^\times`$ of order $`h\ge3`$, a nonzero $`t`$ and an arbitrary $`c\in\mathbb F_p`$. The set of observed vertex labels is

~~~math
 E=\{j\in\mathbb Z/h\mathbb Z:c+tz^j\in A\}.
~~~

The following tests apply at all orders dividing $`p-1`$. For each fixed exponent $`s>0`$ in the indicated range they hold simultaneously at every eligible multiplier with $`Y\le p^s`$, on a set of primes of relative natural density one.

* If $`E=\mathbb Z/h\mathbb Z`$, use $`4s<1`$. For a specified center $`c=0`$, use $`3s<1`$.
* If $`E`$ contains the residues of an addition chain from one to $`h`$, including $`0,1,2`$, use $`6s<1`$. There is such a test using at most $`2\lfloor\log_2 h\rfloor+2`$ vertices.
* Fix $`k\ge1`$. Suppose $`k(E-E)=\mathbb Z/h\mathbb Z`$ and two different unordered pairs from $`E`$, allowing repetition, have the same sum modulo $`h`$. Use $`(6k+4)s<1`$. In particular $`|E|>h/2`$ suffices at $`k=1`$ for $`h\ge5`$.

In each test let $`L`$ be the least common multiple of all orders observed at the same multiplier and meeting that test, taking $`L=1`$ if there are none. Then

~~~math
                 \varphi(L)\ll\frac{\ln^4(2n)}{(\ln\ln(5n))^3}.       \tag{1}
~~~

For example, if $`h>(\ln n)^5`$ and an entire affine polygon is observed, then $`Y>p^{1/4-\epsilon}`$ for every fixed $`0<\epsilon<1/4`$ on its density-one set. The addition-chain and half-coverage tests give the exponents $`1/6-\epsilon`$ and $`1/10-\epsilon`$ respectively for fixed positive $`\epsilon`$ below those thresholds. These estimates apply also to composite orders, since $`\varphi(h)\ge h/(1+\log_2 h)`$. Indeed the increasing prime divisors satisfy $`p_i\ge i+1`$, so $`\prod_{p\mid h}p/(p-1)\le1+\omega(h)`$. For fixed $`h`$, (1) allows the polygon if the native field contains its roots of unity. A native field with a real embedding excludes every order $`h\ge3`$ satisfying a test.

## Lifting integer identities among endpoints

On a dyad $`X=2^{n-1}<p<2X`$, use the density-one catalogue of $`X^{o(1)}`$ minimal polynomials of nontorsion units. For each mark with $`Y\le p^s`$, $`s<1/2`$, it supplies $`K=\mathbb Q(\alpha)`$ with degree $`d\le n`$ and bounded $`H=\ln M(\alpha)`$. Reduction sending $`\alpha\mapsto x`$ gives a bijection between the native binary endpoints and $`A`$. Keep only native lists of size at most $`(2X)^s`$. [Catalogue and transfer](multiplicative-orders-on-every-hamming-sphere-of-the-original-binary-word.md#the-list-of-centers-at-one-prime-width)

For any fixed integer polynomial in $`r`$ endpoint variables, delete the primes dividing the absolute norms of all its nonzero evaluations on these lists. In an embedding $`\sigma`$, a native endpoint is bounded by $`n\max(1,|\sigma\alpha|)^{n-1}`$. For fixed degree and coefficients the log norm of a nonzero evaluation is therefore $`O(d\ln(2n)+nH)`$. The number of excluded primes is at most $`X^{rs+o(1)}`$, including for any fixed finite collection of such polynomials. If $`rs<1`$, at the surviving primes every observed zero lifts to a native zero. The identities below have bounded degree independently of $`h`$. Denominators are cleared before applying this assertion. Their nonzero reductions justify division at the marked place.

## Four consecutive vertices around an entire cycle

Let $`b_j\in K`$ lift $`c+tz^j`$, and put $`u_j=b_{j+1}-b_j`$, with indices modulo $`h`$. In the prime field every identity $`u_{j+1}^2=u_ju_{j+2}`$ holds. Each uses four endpoints, so all lift under the first hypothesis. The differences reduce to nonzero elements. Consequently $`u_{j+1}/u_j=\beta`$ is constant and $`\beta^h=1`$. Its reduction is $`z`$, of exact order $`h`$, so $`\mu_h\subset K`$. If $`c=0`$, apply the same ratio argument directly to $`b_{j+1}^2=b_jb_{j+2}`$, using only three endpoint variables.

## An addition chain uses logarithmically many vertices

Choose an increasing addition chain of positive integers starting at one, ending at $`h`$, in which every subsequent entry is the sum of two earlier entries, allowing the same entry twice. Reading the binary expansion of $`h`$ uses at most two steps per additional bit, doubling the previous entry and, when needed, adding one. Suppose its residues all occur. The lifts at labels $`0,1,2`$ recover a native center

~~~math
            C=\frac{b_1^2-b_0b_2}{2b_1-b_0-b_2},\qquad
            v_j=\frac{b_j-C}{b_0-C}.
~~~

The denominator in the first expression reduces to $`-t(z-1)^2\ne0`$. The two expressions reduce to $`c`$ and $`z^j`$, respectively. Each step $`i+j=l\pmod h`$ gives $`v_iv_j=v_l`$ on reduction. Clearing denominators uses only the endpoints at $`0,1,2,i,j,l`$, irrespective of chain length. The identities hold natively, and induction gives $`v_{a\bmod h}=v_1^a`$ for every chain entry $`a`$. The last entry yields $`v_1^h=v_0=1`$ while $`v_1`$ reduces to $`z`$. This gives $`\mu_h\subset K`$.

## A bounded additive basis of differences

Choose two distinct unordered pairs with $`i+j=l+m\pmod h`$ in $`E`$. The native center is now

~~~math
                   C=\frac{b_i b_j-b_l b_m}{b_i+b_j-b_l-b_m}.
~~~

The denominator is nonzero modulo $`p`$. Indeed the two unordered pairs of shifted endpoints have equal products and, if the denominator vanished, equal sums, which would identify their two roots as multisets. The formula reduces to $`c`$. Set $`u_a=b_a-C`$ for $`a\in E`$. Whenever two $`j`$-term sums of labels agree modulo $`h`$, the corresponding products of the $`u_a`$ agree modulo the place. For every $`1\le j\le3k`$ the cleared identities involve at most $`6k+4`$ endpoints, including the four center anchors. Hence all those products agree in $`K^\times`$.

Represent each residue $`y\pmod h`$ as a sum of $`k`$ differences of labels, and let $`\chi(y)`$ be the corresponding product of $`k`$ ratios of the $`u_a`$. The identities with $`2k`$ terms make this independent of the representation. Those with $`3k`$ terms give $`\chi(y)\chi(y')=\chi(y+y')`$ by comparing representations of the three residues. Thus $`\chi(1)^h=1`$ and $`\chi(1)`$ reduces to $`z`$. When $`|E|>h/2`$, every translate of $`E`$ meets $`E`$, so $`E-E=\mathbb Z/h\mathbb Z`$. For $`h\ge5`$ the number $`|E|(|E|+1)/2`$ of unordered pairs exceeds $`h`$, providing center anchors.

The same native field works for every observation at this mark, so it contains $`\mu_L`$. The relative height bound of Amoroso and Delsinne over $`\mathbb Q(\mu_L)`$, with $`D=d/\varphi(L)\le n`$, gives $`H\gg\varphi(L)(\ln\ln(5D))^3/(\ln(2D))^4`$. Bounded $`H`$ proves (1). [Relative height bound and its application to polygon orders](three-ordinary-subset-sums-in-an-affine-copy-of-roots-of-unity.md#lifting-the-observed-triples-together)

## A Fourier norm at every prime for a specified source

Let $`x`$ be the reduction of a specified nontorsion algebraic unit $`\alpha`$ with field $`K`$, degree $`d`$ and log measure $`H`$. Here the binary width $`m`$ is arbitrary. Suppose its endpoints contain a full affine polygon of order $`h\ge3`$, and choose native lifts $`b_j`$ of its vertices. Set $`D=[K(\mu_h):K]`$. Then

~~~math
            (1-1/D)\ln p\le (m-1)H+d\ln(mh).                          \tag{2}
~~~

Choose $`\zeta\in\mu_h`$ reducing to $`z^{-1}`$ at an extension of the marked place, and form $`W=\sum_{j=0}^{h-1} b_j\zeta^j`$. Its reduction is $`ht\ne0`$ by summing the geometric series. Under each other embedding over $`K`$ the reduction vanishes, since its root of unity reduces to a distinct primitive root different from $`z^{-1}`$. Indeed $`h\mid p-1`$ puts every $`h`$th root in $`\mathbb Q_p`$ by Hensel lifting. Hence the completion of $`K`$ at the marked prime contains all those roots and the prime splits completely in $`K(\mu_h)/K`$. The $`D`$ relative embeddings give distinct primes above this marked prime. Consequently $`D-1`$ distinct prime ideals over $`p`$ divide $`W`$, and $`p^{D-1}\mid |N_{K(\mu_h)/\mathbb Q}W|`$. Bounding the absolute value at every complex embedding over $`\sigma:K\hookrightarrow\mathbb C`$ by $`hm\max(1,|\sigma\alpha|)^{m-1}`$ gives (2).

An independent bound handles a real embedding and arbitrary $`h`$ without the $`\ln h`$ term. For a cyclic list of lifts, either all four-endpoint identities above already hold, giving $`\mu_h\subset K`$, or some nonzero $`u_{j+1}^2-u_ju_{j+2}`$ has norm divisible by $`p`$. Each binary word difference has coefficients of magnitude at most one. Thus in the latter case

~~~math
                 \ln p\le 2(m-1)H+d\ln(2m^2).                          \tag{3}
~~~

In particular, for any fixed source admitting a real embedding and satisfying $`H<(\ln2)/2`$, its reductions at all sufficiently large primes have **no** entire affine polygon of any order $`h\ge3`$ at the natural width $`m=\lceil\log_2p\rceil`$. This includes the degree-ten Salem benchmark. The coverage tests above therefore do require an occurrence hypothesis. [Benchmark measure](exact-half-sum-displacements-and-partial-frobenius-orbits-of-a-salem-polynomial.md#the-benchmark-and-its-radicals)

## The first width for a prescribed prime polygon at a Salem source

Fix a Salem number $`\lambda`$ with $`H=\ln\lambda`$, and a prime $`h\ge3`$ such that $`[\mathbb Q(\lambda,\mu_h):\mathbb Q(\lambda)]=h-1`$ and $`\lambda\le h/(h-1)`$. For primes $`p\equiv1\pmod h`$ admitting a reduction $`x`$ of $`\lambda`$, let $`m_p`$ be the first binary width containing any affine copy of the subgroup of order $`h`$. Then, along those primes tending to infinity,

~~~math
                  \frac{m_p H}{\ln p}\longrightarrow\frac{h-2}{h-1}.  \tag{4}
~~~

Put $`r=h-1`$, take the $`h`$ chain vectors $`v_j=(\mathbf1_{i\le j})_{1\le i\le r}`$ for $`0\le j\le r`$, and let $`S`$ be their full-dimensional simplex. It is covered by the copies $`\lambda^{-1}S+(1-\lambda^{-1})v_j`$, since at least one barycentric coordinate of every point is at least $`1/h\ge1-\lambda^{-1}`$. Iterating this covering through $`m`$ steps gives a cover by translates of $`\lambda^{-m}S`$ indexed, up to a common nonzero scalar, by the distinct vectors $`\sum_{a<m}\lambda^a v_{j_a}`$. Comparison of volumes gives at least $`\lambda^{rm}`$ distinct vectors. Their reductions stay distinct when $`m^d e^{(m-1)H}<p`$, since a nonzero coordinate difference has integral norm at most this bound.

Put $`T_p=(1-1/r)(\ln p)/H`$ and take $`m=\lfloor T_p\rfloor+1`$. For large $`p`$ the distinctness condition holds and there are more than $`p^{r-1}`$ reduced vectors. For any generator $`z`$ of order $`h`$ take the line in $`\mathbb F_p^r`$ spanned by $`(z^i-1)_{1\le i\le r}`$. Two distinct vectors have the same image modulo this line. At each digit their two chain colors differ by a vector with entries either all in $`\{0,1\}`$ or all in $`\{0,-1\}`$. Add one common binary bit to every coordinate at each negative digit, and take zero at the others. The resulting $`r`$ binary endpoints, together with the endpoint of the common bits, form the required affine polygon because the original difference is a nonzero multiple of the prescribed direction. This proves $`m_p\le\lfloor T_p\rfloor+1`$.

The archimedean estimate in (2) improves for a fixed Salem source. At its expanding embedding the Fourier sum is at most $`h(\lambda^m-1)/(\lambda-1)`$ in absolute value, at its contracting embedding at most $`h/(1-\lambda^{-1})`$, and at each of its other $`d-2`$ embeddings at most $`hm`$. The same bounds hold for every extension of an embedding, since the Fourier weights have modulus one. Consequently

~~~math
        p^{r-1}\le |N_{K(\mu_h)/\mathbb Q} W|
           \ll_{\lambda,h}\big(\lambda^m m^{d-2}\big)^r.                \tag{5}
~~~

Applying (5) at $`m=m_p\le T_p+1`$ gives, for a constant depending only on $`\lambda,h`$,

~~~math
      T_p-\frac{d-2}{H}\ln\ln p-O_{\lambda,h}(1)
                \le m_p\le\lfloor T_p\rfloor+1 .                       \tag{6}
~~~

This proves (4) under its original hypotheses.

## The logarithmic correction at the degree-ten benchmark

Suppose in addition that $`r\lambda(\lambda^2-1)<1`$ or $`\lambda^r<\sqrt2`$. In the first range the number of distinct native vectors $`\sum_{a<m}\lambda^a v_{j_a}`$ is bounded below by $`c_{\lambda,r}(\lambda^m m^{d-2})^r`$, with a positive constant independent of $`m`$. The chain simplex is an integral change of coordinates of the simplex with digits zero and the standard basis vectors: its successive vertex differences are the standard basis. [Vector-word count](counting-vector-words-at-the-first-equilateral-triangle.md)

In the second range the same lower bound follows directly from scalar binary sums. Set $`\beta=\lambda^r`$ and $`l=\lfloor m/r\rfloor`$. Then $`\beta`$ is Salem of degree $`d`$. Indeed any embedding over $`\mathbb Q(\lambda^r)`$ sends $`\lambda`$ to a conjugate of modulus $`\lambda`$, and $`\lambda`$ is its only expanding conjugate. For standard simplex digits, reserve sites congruent to $`i\pmod r`$ for either zero or the $`i`$th basis vector, numbering the coordinates from zero. Choosing these independent bits displays a Cartesian product of $`r`$ copies of $`S_l(\beta)`$, up to coordinate scalings, already in the vector words. For a fixed Salem number $`\beta<\sqrt2`$, the scalar binary sums contain all order points in an interior box whose expanding width is comparable to $`\beta^l`$, contracting width to one and neutral widths to $`l`$. The box lattice count gives $`|S_l(\beta)|\gg_\beta\beta^l l^{d-2}`$. Raising this to the $`r`$th power gives precisely the required vector lower bound. [Scalar inner box and order-lattice count](../2026-12-09/how-many-affine-vertices-return-at-every-large-length-for-a-small-salem-number.md#which-integral-endpoints-are-binary-sums)

A nonzero difference in any coordinate of two such vectors has absolute norm $`\ll_\lambda\lambda^m m^{d-2}`$, by the same embedding bounds as in (5), using signed coefficients of magnitude at most one. For a sufficiently large constant $`C=C(\lambda,h)`$, take

~~~math
         m=\left\lceil T_p-\frac{d-2}{H}\ln\ln p+C\right\rceil .      \tag{7}
~~~

Indeed $`\lambda^m m^{d-2}/p^{1-1/r}`$ is bounded above and below by positive constants times $`e^{CH}`$ for large $`p`$: here $`m/\ln p\to(1-1/r)/H`$. Choose $`C`$ so the vector-count lower bound exceeds $`p^{r-1}`$. For this fixed $`C`$ the difference norms are $`O_{\lambda,h,C}(p^{1-1/r})<p`$. Thus the vectors remain distinct on reduction and the same line projection produces the polygon at width (7). Combined with (6) this proves

~~~math
          m_p=\frac{1-1/r}{H}\ln p-\frac{d-2}{H}\ln\ln p
                      +O_{\lambda,h}(1).                               \tag{8}
~~~

For the degree-ten Salem number $`\tau=1.1762808\ldots`$, take $`h=3`$. The real field $`\mathbb Q(\tau)`$ cannot contain the nonreal cube roots of unity, so $`r=D=2`$. The bound $`\tau<1.1763`$ gives both $`2\tau(\tau^2-1)<1`$ and $`\tau^2<\sqrt2`$, as well as $`\tau<3/2`$. Either the vector count or the disjoint even and odd scalar sums therefore give the required lower count. At every sufficiently large prime $`p\equiv1\pmod3`$ with a root of its polynomial, uniformly in the choice of that root, the first width containing the three vertices of an affine triangle of order three is therefore

~~~math
              m_p=\frac{\ln p}{2\ln\tau}
                      -\frac{8\ln\ln p}{\ln\tau}+O(1).
~~~

[Degree-ten polynomial and its Salem root](exact-half-sum-displacements-and-partial-frobenius-orbits-of-a-salem-polynomial.md#the-benchmark-and-its-radicals)
