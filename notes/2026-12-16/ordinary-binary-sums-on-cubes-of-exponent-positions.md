# Ordinary binary sums on cubes of exponent positions

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ of order at least $n$. Write $Y_n(x)$ for the number of distinct sums of subsets of $1,x,\ldots,x^{n-1}$. For integer strides $a=(a_1,\ldots,a_k)$ form the exponent positions $a\cdot v$ with $v\in\{0,1\}^k$. Call the cube proper if these integers are all distinct. A translation of all positions scales every endpoint by the same nonzero factor, so it suffices to consider cubes based at zero. The span is $\sum_i|a_i|$. Let $Y(a;x)$ count the ordinary subset sums on its $2^k$ sites.

* At every prime, if $Y_n(x)\le e^{n/55}$, at most $3^8\exp(4\cdot42^{21})$ ordered triples of nonzero strides with proper cube and span at most $32n$ have $Y(a;x)<256$. All other proper triples in that window give exactly 256 sums. The count is per multiplier and includes both signs of the strides.
* Outside a finite union of planes through the origin in the space of triples, a stronger test uses just one cube. A proper triple of span at most $32n$ with $Y(a;x)\notin\{252,255,256\}$ forces $Y_n(x)> e^{n/55}$. The planes are independent of $x,n,p$. Thus among triples with $|a_i|\le T$, only $O(T^2)$ need the plane exceptions in this single-cube test.
* On a density-one set of primes both tests apply with $|a_i|\le p^\kappa$ and conclusion $Y_n(x)\ge 2^{s_{\rm nr} n}$, for each fixed $\kappa<1/4$ with $\kappa>0$. Here $s_{\rm nr}\ge0.40361289$ is the infimum of the base-two ordinary support rate at nonreciprocal nontorsion units. [Nonreciprocal rate and native source at this threshold](../2026-12-15/strides-without-distant-power-quotients-of-ordinary-binary-words.md)

There is also an exact reduction at the endpoint. Fix $L>0$. In the finite cyclic growth problem it suffices to establish $Y_n(x)\ge p^\epsilon$ for some $\epsilon>0$ on a density-one set of primes, testing only $x$ with
~~~math
  \sqrt p<\operatorname{ord}_p(x)\le(p-1)/2,\qquad
  Y(a;x)=256\quad\text{for every proper triple with }
                     |a_i|\le Lp^{1/4}.
~~~
A sequence of arbitrarily small log measures would give counterexamples passing this test at a positive proportion of primes in every large dyadic interval. The growth bound for the remaining multipliers is open.

## Counting all exceptional triples at one multiplier

At $g=n^{-1}\ln Y_n(x)\le1/55$, the fixed-scale inverse supplies a reciprocal nontorsion algebraic unit $\alpha$ whose minimal polynomial vanishes at $x$ modulo $p$. Every collision of at most 18 signed terms and span at most $32n$ vanishes at $\alpha$. For small primes the inequality on $g$ itself is excluded by $Y_n(x)\ge n+1$. Native equalities always reduce to modular equalities. Thus the entire cube partition transfers in both directions with one $\alpha$ for all triples. [Norm estimate and constants](ordinary-binary-growth-from-collisions-on-lattice-triangles-and-grids.md#norms-for-a-collision-observed-on-the-plane)

From any signed equality at $\alpha$, select an inclusion-minimal vanishing subsum. For a proper cube its signed terms $z_i=\pm\alpha^{a\cdot v_i}$ are nonzero and no two have quotient a root of unity. Reciprocity gives $\sum z_i^{-1}=0$ as well as $\sum z_i=0$. Two terms cannot cancel. For three terms the first two elementary symmetric functions vanish, so their cubes are equal. For four terms the first and third elementary symmetric functions vanish, so the monic polynomial of the four terms is even and the terms pair into opposites. Hence the minimal subsum uses at least five vertices.

Five vertices of a three-dimensional binary cube affinely span the ambient space. More generally an affine flat of dimension $r$ contains at most $2^r$ vertices, by projecting injectively onto some $r$ coordinate axes. Divide a minimal subsum by one signed term. With the support and its signs fixed, the vector of ratios of unsigned powers is in the image of
~~~math
    \mathbb Z^3\longrightarrow(\overline{\mathbb Q}^{\,\times})^{m-1},
       \qquad a\longmapsto
       (\alpha^{(v_i-v_1)\cdot a})_{2\le i\le m},\qquad 5\le m\le8 .
~~~
The image has rank at most three. The normalized equation has fixed coefficients and no vanishing subsum. The Evertse–Schlickewei–Schmidt bound gives at most $\exp(4\cdot42^{21})$ values of this vector. Each fixes $a$ uniquely by affine spanning and the infinite order of $\alpha$. There are at most $3^8$ signed supports for the minimal relation, proving the first assertion. In dimension $k\ge3$ the same argument covers the bad proper tuples at a fixed reciprocal $\alpha$ by $O_k(1)$ affine subspaces of codimension at least three. In any box of side $T\ge1$ this gives $O_k(T^{k-3})$ integer tuples. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04)

## Which partitions occur off the exceptional planes

For each fixed $k$ form the finite family of nonzero multilinear polynomials in $k$ variables with ternary coefficients on the cube. Factor the family in the rational Laurent polynomial ring and include all factor inverses obtained by inverting the variables. Work up to a nonzero scalar and a monomial. Each irreducible factor is geometrically irreducible. Indeed in an ordinary multilinear product two factors cannot depend on the same variable. Geometric factors conjugate over $\mathbb Q$ depend on the same variables and would violate this property unless they are associates. Primitive integral factors have only ternary coefficients: after removing monomials, the variables in a factor and its cofactor are disjoint, so each nonzero pair of coefficients multiplies to a coefficient of modulus one.

Nonassociate irreducible factors have common zero set of codimension at least two in the torus, or have empty intersection. On every geometric component, the rank-one intersection theorem gives a finite list of nonzero integer vectors $b$ such that a point $(\alpha^{a_1},\ldots,\alpha^{a_k})$ on that component with $\alpha$ nontorsion requires $b\cdot a=0$. Take the union over the finite family and include the hyperplanes giving repeated cube sites. Outside this finite union, at most one factor can vanish. If a relation occurs there, call its vanishing factor $G$. Its inverse also vanishes by reciprocity, hence is associate to $G$. Every ternary row vanishes exactly when it is divisible by $G$. [Amoroso, Leroux and Sombra, Theorem 3.1](https://www.maia.ub.edu/~sombra/publications/Surdetermine/SparsePolys.pdf#page=12)

After trimming and choosing a sign, $G$ depends on $l$ variables, has degree one in each, and agrees up to sign with its reversal on that $l$-cube. Its support therefore has even size $m$. It is itself a signed relation at distinct exponents, so the preceding exclusion through four terms gives $m\ge6$ and $l\ge3$. A multiple of $G$ inside the original multilinear box has a cofactor in the other $k-l$ variables only. Thus on each of the $2^{k-l}$ parallel slices the difference of two colliding words is $0,G$, or $-G$. Conversely any combination of those slice differences gives an equality when realized by two words. Within one slice exactly $2^{2^l-m}$ disjoint unordered pairs of words agree, since the two patterns on the support of $G$ are specified and the other bits are free. Therefore the exact number of sums is either $2^{2^k}$ or
~~~math
              \left[2^{2^l}\left(1-2^{-m}\right)\right]^{2^{k-l}} .
~~~
At $k=3$ this gives the three stated counts. In general the base-two logarithm per site is at least $1+\frac18\log_2(63/64)$. These are local conclusions on structured sets of sites. No bound on the size of the finite list of planes is needed for the counting assertion at a fixed multiplier.

## The two signed profiles in dimension three

For a proper triple outside the exceptional planes, the irreducible row responsible for either collision count has one of two forms. The equivalences here are permutation of the coordinates, changes $X_i\mapsto-X_i$, inversion of individual coordinates followed by clearing a monomial, and an overall sign. These operations classify the coefficient patterns. The actual signed equation at the marked powers retains its original signs and strides.

| Number of sums | Signed row up to the stated operations |
| --- | --- |
| $252$ | $X+Y+Z+XY+XZ+YZ$ |
| $255$ | $1+X+Y+Z-XY-XZ-YZ-XYZ$ |

In weight six the two missing vertices are antipodal. Coordinate inversions move them to the empty and full vertices. The coefficient at each doubleton is the coefficient at its complementary singleton times a fixed sign. Make the three singleton coefficients positive by variable sign changes. The three doubleton coefficients are then all equal. Changing all three variable signs and the overall sign together changes the common doubleton sign while preserving the singletons.

In weight eight write the coefficient at $v$ as $(-1)^{f(v)}$, with $f$ the unique multilinear polynomial function on $\mathbb F_2^3$. Reversal gives $f(v+(1,1,1))+f(v)$ constant. Its quadratic coefficients are all equal to the cubic coefficient of $f$, which must therefore be zero. Its linear coefficients then force the three quadratic coefficients of $f$ to agree. An overall sign and three variable sign changes remove the constant and linear part of $f$. If its quadratic part were zero, the row would factor as $(1+X)(1+Y)(1+Z)$ after these transformations. Irreducibility therefore gives $f(v)=v_1v_2+v_1v_3+v_2v_3$, yielding the second row.

## A common order divisor from full signed rows

Take a nonempty finite family of proper cubes with nonzero integer strides $a_{ij}$, with $j$ indexing the coordinates of cube $i$. Suppose each cube has an actual full signed row

~~~math
 F_i(T)=\sum_{v\in\{0,1\}^{k_i}}\epsilon_{i,v}
                  T^{\sum_j a_{ij}v_j},\qquad \epsilon_{i,v}\in\{-1,1\}.
~~~

Every corner occurs once. Properness makes the shifted polynomial nonzero with all coefficients on its support of modulus one. For a fixed nontorsion algebraic unit $\alpha$ with $F_i(\alpha)=0$ for all $i$, write $P$ for its minimal polynomial, $d=\deg P$, and $H=\ln M(P)$. Let $\operatorname{odd}(t)$ be the largest odd divisor of $t>0$, and set

~~~math
 D=\operatorname{odd}\!\left(\gcd_i\operatorname{lcm}_j |a_{ij}|\right),
 \qquad B=\min\!\left(d,\min_i\sum_j 2^{v_2(|a_{ij}|)}\right),
 \qquad b=2^{\lceil\log_2 B\rceil}.
~~~

Then

~~~math
                    H\ \ge\ \frac{d\ln5}{4Db}
                        \ >\ \frac{\ln5}{8D}.
~~~

Indeed shift $F_i$ by a monomial so its least exponent is zero. It is divisible by the monic polynomial $P$ in $\mathbb Z[T]$. Modulo two it equals $\prod_j(1+T^{|a_{ij}|})$. Thus every root of $\bar P$ in $\overline{\mathbb F}_2$ has odd order dividing at least one stride in each cube, so its order divides $D$. The factor $1+T^s$ has maximum root multiplicity $2^{v_2(s)}$, by Frobenius and separability of its odd part. Consequently every root of $\bar P$ has multiplicity at most $B$. Since $D$ is odd, $T^D-1$ is separable. Hence $\bar P$ divides $(T^D-1)^b=T^{Db}-1$ modulo two. Evaluating an integral lift at $\alpha$ now gives $\alpha^{Db}-1\in 2\mathbb Z[\alpha]$. The norm inequality for a nontorsion algebraic integer congruent to one everywhere above two gives $DbH\ge d\ln5/4$. Finally $b<2B\le2d$. In particular, for fixed arity and bounded $2$-adic valuations of the strides in even one cube, any such family with $H\to0$ must satisfy $D/d\to\infty$. [Norm inequality RO3 and its auxiliary polynomial](../../research/lehmer-mahler-measure/ramification-weighted-residue-orders.md#a-numerical-gap-when-a-power-returns-modulo-two-everywhere)

At a prime multiplier as above, require $F_i(x)=0$ for every cube. If the spans are at most $32n$, each cube has at most $16$ sites, and $D\le10$, then $Y_n(x)>e^{n/55}$. Otherwise the fixed-scale inverse and the norm estimate preceding the cube count lift every full row to the same unit with $H<3/160$. The displayed bound gives $H>\ln5/80>3/160$, a contradiction. In particular a count of $255$ on each of two proper triples outside the exceptional planes supplies the required full rows. For two triples the integer $D$ equals the least common multiple of the odd parts of the nine pairwise cross-stride gcds, by comparing the valuations of each odd prime.

More generally fix a dimension bound $k$, a span bound $Cn$, and an order-divisor bound $D_0$. There is $c=c(k,C,D_0)>0$ such that every eligible multiplier admitting such a family with $k_i\le k$ and $D\le D_0$ has $Y_n(x)\ge e^{cn}$. Along a contrary sequence of rates tending to zero the all-prime inverse supplies $d=o(n)$ and $H=o(1)$ at a single marked unit per multiplier. A nonzero native value of any full row would have absolute norm divisible by $p$ and log norm at most $d k\ln2+CnH=o(n)$. This lifts all of the rows simultaneously, irrespective of the number of cubes, and contradicts $H>\ln5/(8D_0)$. [All-prime inverse, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

## Cubes of power-size span

Fix $0<\kappa<1/4$. On a density-one set of primes, if $Y_n(x)<2^{s_{\rm nr}n}$ with the stated order condition, the multiplier is marked by a reciprocal nontorsion unit polynomial from a dyadic catalogue. At $X=2^{n-1}$ there are $X^{o(1)}$ such polynomials, each of degree at most $n$ and bounded log measure. The source proof matches the native support at the original width. For larger strides we need only exclude the primes at which one of the new comparisons fails to lift. [Catalogue and stopping at the threshold](../2026-12-15/strides-without-distant-power-quotients-of-ordinary-binary-words.md)

Take $T=\lceil(2X)^\kappa\rceil$. Each ternary cube row becomes an integer Laurent polynomial of span at most $3T$ and coefficient one-norm at most eight. For each catalogue unit consider the absolute norm of its value whenever nonzero. Its logarithm is $O(n+T)$ by the norm estimate. There are $O(T^3)$ choices of triples and a fixed number of signed rows. Summing over the catalogue costs $X^{4\kappa+o(1)}=o(X)$ in log prime weight. Remove those primes in the dyad dividing any of the nonzero norms. At every remaining mark all partitions on these cubes coincide with the native ones. The first two assertions then apply throughout the larger window under the new threshold.

## Requiring every cube to be dissociated at the endpoint

If the uniform Mahler gap fails, fix a nontorsion unit $\beta$ of arbitrarily small log measure $H$ which has no nonzero signed Laurent relation of at most eight terms at any exponents. Such units exist by the fixed-power removal theorem applied to units of arbitrarily small measure. Hence every proper cube row here has nonzero value at $\beta$. Set $K=\mathbb Q(\beta)$, $d=[K:\mathbb Q]$, $E=K(\sqrt\beta)$, $e=[E:K]\le2$. For a degree-one prime ideal of $E$ above $p$ reduce $\beta$ to $x$. It is a nonzero square. On $X<p\le2X$ such ideals have total log prime weight $X+o_E(X)$. Those giving $\operatorname{ord}_p(x)\le\sqrt p$ cost at most $eHX+O_{\beta,E}(\sqrt X)$ by summing log norms of $\beta^j-1$ for $j\le\sqrt{2X}$. [Fixed-power removal](../2026-12-11/one-fixed-power-removes-every-bounded-arity-test-on-a-small-measure-line.md) · [Prime-ideal count and order exclusion](ordinary-subset-sums-at-powers-that-reduce-to-singular-moduli.md#a-density-one-reduction-at-the-endpoint)

Here $T=\lceil L(2X)^{1/4}\rceil$. For every proper triple and nonzero row the norm log from $E$ is at most $e(d\ln8+3TH)$. The total excluded ideal weight is therefore $O_{d,L}(X^{3/4})+O_L(HX)$. The coefficient of $HX$ is independent of the field and degree. Take $H$ sufficiently small in terms of $L$ and the proposed $\epsilon$. For all large dyads a positive fraction of ideal weight remains, giving a positive lower fraction of rational primes since each supports at most $2d$ degree-one ideals. Every surviving reduction passes every cube test. It has $Y_n(x)\le(6n)^d e^{nH}$ by native conjugate-coordinate packing, and therefore $Y_n(x)<p^\epsilon$ eventually for $H<\epsilon\ln2$. Conversely any positive uniform gap excludes a sequence of eligible prime multipliers with $n^{-1}\ln Y_n(x)\to0$ by the all-prime inverse theorem. This proves the equivalence. [All-prime inverse and packing](ordinary-subset-sums-at-powers-that-reduce-to-singular-moduli.md#a-density-one-reduction-at-the-endpoint)

More generally one may simultaneously test any fixed finite collection of dimensions $k$, with proper $k$-cubes of strides through $Lp^{1/(k+1)}$. Choose the source avoiding all signed relations through $2^{\max k}$ terms. For dimension $k$ the number of tests is $O_k(T^k)$ and their span is at most $kT$, giving the same $o_{d,k,L}(X)+O_{k,L}(HX)$ cost. The same proof permits forbidding every signed relation with at most $s$ terms in an entire exponent interval of length $Lp^{1/s}$ for each of finitely many fixed $s\ge2$. Translate the smallest exponent to zero first, leaving $O_s(T^{s-1})$ tests. The existence of these completely dissociated local configurations is compatible with arbitrarily slow full-width growth if a uniform gap fails.

The cube and sparse-relation restrictions can also be imposed together with the ordinary elliptic restrictions. For example fix a finite set of rational singular moduli $c$ including zero. Require every $c\pm x^a$ to be ordinary for $0<|a|\le Lp^{1/8}$. For all nonzero $a$ exclude ordinary hits $j(A)=c\pm x^a$ with $a^2|\operatorname{disc}\operatorname{End}(A)|\sqrt{|\operatorname{disc}\mathbb Q(\pi_A)|}\le Lp/(\ln p)^4$, where $A$ is an elliptic curve and $\pi_A$ its Frobenius. The fixed-unit estimates for these additional exclusions hold in exactly the same field $E=K(\sqrt\beta)$ used above. Their log costs add and still have the form $o_{\beta,L,c}(X)+O_{L,c}(HX)$. Thus one and the same positive proportion of primes passes all the indicated tests when $H$ is chosen sufficiently small. [Ordinary Frobenius restrictions, including the endpoint estimate (4)](ordinary-subset-growth-from-the-two-indices-of-an-elliptic-frobenius.md#an-endpoint-reduction-imposing-both-discriminant-bounds)
