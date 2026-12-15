# A finite list of bases and slopes for bounded binary doubling

Fix a rational $K\ge1$. Let $A_m(y)$ be the distinct binary sums of $1,y,\ldots,y^{m-1}$ in $\mathbb F_p$. For all effectively sufficiently large $m$ assume

~~~math
 p>(2m^2)^{3m},\qquad \mathop{\mathrm{ord}}_p(y)>2m^2 .
~~~

These conditions hold throughout the original short-width schedule at all sufficiently large eligible primes. There is a **finite computable list of pairs** $(\beta,z)$, independent of $m,p$, such that any $y,c\in\mathbb F_p^\times$ satisfying

~~~math
 |A_m(y)+cA_m(y)|\le K|A_m(y)|                                      \tag{1}
~~~

is obtained from one of these pairs by reduction. The reduction preserves every equality and inequality between the two-row binary words. The base $\beta$ can be chosen once for all qualifying slopes at the same $y$. Its degree is at most $\lfloor\log K/\log(3/2)\rfloor$, and $z\in\mathbb Q(\beta)$. The list may include extra candidates. A single computable prefix length $t=t(K)$ suffices: **each qualifying $c$ is already a quotient of two nonzero signed differences at width $t$**. In particular the number of qualifying pairs at each prime is bounded solely in terms of $K$. Previous results gave a bounded list of bases using bounded additive doubling. The argument here controls the arbitrary second scalar and the width needed to see it. [Earlier one-row inverse](../../research/lehmer-mahler-measure/bounded-rank-progressions-containing-slow-binary-power-sums.md#binary-support-and-bounded-doubling)

## Lifting both rows and bounding the degree

Write $A=A_m(y)$, $Y=|A|$. The symmetry of $A$ up to translation and Ruzsa's triangle inequality give $|A+A|\le K^2Y$. If there is no nonzero width-$`m`$ relation at $y$ on coefficients $-2,\ldots,2$, then $|A+A|=3^m$, impossible for $(3/2)^m>K^2$. Strip the initial monomial from such a relation and choose a primitive irreducible factor $P$ vanishing at $y$ modulo $p$, normalized with positive leading coefficient. Its degree $d<m$, its two endpoint coefficients have absolute values at most two, and $M(P)\le 2\sqrt m$ by Parseval and Jensen. Each complex root and its inverse has modulus below three by the geometric series applied to the relation and its reversal. Let $\beta$ be one root. It is nontorsion because a cyclotomic factor of degree below $m$ has order at most $2m^2$, and reduction cannot increase that order.

The initial choice of $P$ captures every nonzero modular collision slope, even slopes outside (1). A collision between two distinct pairs of row values expresses $c=U(y)/V(y)$ for signed polynomials of degree less than $m$, with both values nonzero. The denominator and numerator stay nonzero at $\beta$ by reduction. Put $z=U(\beta)/V(\beta)$. For any other signed pair $G,J$ test the cross-product $D=GV-JU$. Every such $D$, as well as every single signed word, has degree at most $2m-2$ and coefficient one-norm at most $2m^2$. If $D(y)=0$, the resultant with $P$ is divisible by $p$, whereas

~~~math
 |\mathop{\mathrm{Res}}(P,D)|\le (2m^2)^d M(P)^{2m-2}\lt p .
~~~

Thus $D(\beta)=0$; the converse follows by Gauss's lemma and reduction. These tests show that $z$ is unique for this choice of $\beta$ and that the two-row partition agrees exactly. One may reduce in $\mathbb Z[\beta]$ localized at the nonvanishing denominator. For (1) such a collision exists when $m>K$, since the singles and zero give $Y\ge m+1>K$.

For the degree bound work with the native sets. The first $d$ powers give an independent binary cube $C$ and $A_m(\beta)=B+C$. For finite $U,V$ and a free basis cube $C$ of dimension $d$, the discrete Brunn–Minkowski inequality gives $|U+V+C|^{1/d}\ge |U|^{1/d}+|V|^{1/d}$. It follows by thickening a pair of lattice fibers by the unit half-open cube and pairing each fiber on either side with a largest fiber on the other. Take $U=zA_m(\beta)$ and $V=B$, where $|B|\ge Y/2^d$. Then $K\ge(3/2)^d$. Consequently the primitive polynomials needed for the first coordinate lie in the explicit coefficient list $|P_{d-i}|\le 2\binom di 3^i$ through the asserted degree. In this enumeration discard zero constant terms, nonprimitive and reducible polynomials, and cyclotomic polynomials. An empty list settles (1) immediately. [Basis-cube inequality and fiber proof](../../research/lehmer-mahler-measure/bounded-binary-doubling-recovers-every-native-quinary-relation.md#the-degree-cost-of-doubling)

## Why the slope belongs to a finite list

Fix one of the finitely many bases and write $a$ for the positive leading coefficient of $P$, $F=\mathbb Q(\beta)$ and $\mathcal O$ for its ring of integers. For each embedding $\sigma$ define

~~~math
 B_\sigma(m)=\sum_{0\le j\lt m}|\sigma\beta|^j,\qquad
 V_m=a^{m-1}\prod_\sigma B_\sigma(m).
~~~

The product counts both members of each complex pair. There are effective $b=b(\beta)>0$ and an integer $L=L(\beta)$ such that

~~~math
 |L A_m(\beta)|\ge b V_m\quad(m\ge d),\qquad
 Y\ge \kappa V_m,\quad \kappa=bK^{-L}.                               \tag{2}
~~~

For the second bound apply Plünnecke with initial set $zA_m(\beta)$ and summand $A_m(\beta)$. It gives $|L A_m(\beta)|\le K^L Y$. For the first, the lattice $\Lambda_m=\sum_{j<m}\mathbb Z\beta^j$ has covolume $`a^{d-m}\mathop{\mathrm{covol}}(\Lambda_d)`$ in the real embedding space. Indeed for $j\ge d$ the class of $\beta^j$ modulo $\Lambda_j$ has order exactly $a$. The multiple $T^{j-d}P$ gives the upper bound, and every integral polynomial vanishing at $\beta$ has leading coefficient divisible by $a$ by Gauss's lemma.

The real coefficient cube on the first $d$ sites contains a product of intervals and complex discs of a computable common radius $r>0$, by inversion of the power-basis matrix. Summing its images under the powers $\beta^{di}$ for the complete blocks shows that the real cube on $m$ sites, with coefficients in $[-1,1]$, contains a centered box of radii $r' B_\sigma(m)$. One may take $r'$ to be $r$ divided by the maximum of $B_\sigma(d)(1+\max(1,|\sigma\beta|^d))$ over embeddings, which covers the final incomplete block. A translate of the half-sized box contains at least its volume divided by the covolume many points of $\Lambda_m$. Subtracting one of those points gives at least that many in the centered box. This gives $bV_m$ points with $b$ computable from $r',a,d$ and the power-basis determinant.

Each point has both an integral word and a real word of width $m$, the latter with coefficients in $[-1,1]$. Their difference is a real polynomial multiple of $P$ since it vanishes in the full embedding space. Round its cofactor to integral coefficients. The resulting integral word representing the same point has coefficient magnitudes at most $`1+\|P\|_1/2`$. One fixed translation puts every such point in $L A_m(\beta)$ for $`L=2\lceil1+\|P\|_1/2\rceil`$, proving (2). This proof includes nonmonic inputs and the linear growth of each neutral radius. [Integral-base box argument](../2026-12-11/how-much-a-powered-binary-word-forces-at-the-original-multiplier.md#exact-characterization-of-bounded-loss-at-a-fixed-power)

For $z\in F^\times$ use the multiplicative projective height in this field,

~~~math
 h_F(z)=\frac{\prod_\sigma\max(1,|\sigma z|)}{N(\mathcal O+z\mathcal O)} .
~~~

Put $D=\mathcal O\cap\beta^{-1}\mathcal O$. Then $N(D)=a$. For example $\Lambda_m\mathcal O=D^{1-m}$ by taking ideal valuations. Some fixed integer $f>0$ has $f\mathcal O\subset\Lambda_d$, so $f\Lambda_m\mathcal O\subseteq\Lambda_{m+d-1}$. Together with $\Lambda_m\subseteq\Lambda_m\mathcal O$, the covolume formula above gives $N(D)=a$ by taking $m$-th roots.

Every change of the second endpoint in a single mixed fiber lies in the fractional ideal $D^{1-m}(\mathcal O+z\mathcal O)^{-1}$, since it and its product by $z$ both lie in $D^{1-m}$. Its modulus at each embedding is at most $B_\sigma(m)/\max(1,|\sigma z|)$. In any fractional ideal $I$ distinct points in a box of radii $b_\sigma$ have scaled maximum-norm distance at least $(NI/\prod b_\sigma)^{1/d}$, by taking the norm of their difference. Packing disjoint half-radius balls in the enlarged box bounds occupancy by $3^d\max(1,\prod b_\sigma/NI)$. The analogous packing of the outputs themselves uses the ideal $D^{1-m}(\mathcal O+z\mathcal O)$ and radii $2B_\sigma(m)\max(1,|\sigma z|)$. We obtain

~~~math
 \max_s\#\{(u,v)\in A_m(\beta)^2:u+zv=s\}\le3^d\max(1,V_m/h_F(z)),
 \qquad |A_m(\beta)+zA_m(\beta)|\le 6^d V_m h_F(z).                  \tag{3}
~~~

The average of the occupied fiber sizes is at least $Y/K$. For $m>3^dK$ the maximum exceeds $3^d$, so (2) and (3) force $h_F(z)\le 3^dK/\kappa$. This is a computable finite list. Indeed a slope of degree $e\le d$ has primitive polynomial of measure $h_F(z)^{e/d}$ by the height formula, so its coefficients are bounded by $2^d\max(1,3^dK/\kappa)$. Enumerate the roots in $F$ of all such polynomials. Each marked reduction of $\beta$ gives at most one reduction of any one of the candidate slopes wherever its denominator is invertible. [Mixed-fiber height estimate for an integral base](../../research/lehmer-mahler-measure/the-exceptional-dilations-of-a-slow-binary-endpoint-law.md#a-collision-identifies-the-slope-at-the-same-prime)

## Detecting a qualifying slope on a fixed prefix

Let $H=\log M(P)>0$, so $e^{(m-1)H}\le V_m\le m^d e^{(m-1)H}$. Write $Y_t=|A_t(\beta)|$. Subdividing the $m$ sites into blocks of length at most $t$ gives $Y_m\le Y_t^{\lceil m/t\rceil}$. By (2), for each fixed $t$ and all effectively sufficiently large qualifying $m$, we have $\log Y_t\ge (3/4)tH$. For example it is enough that $(m-1)H+\log\kappa\ge(3/4)(m+t)H$.

Choose $t$ so large that, for every base in the finite list, $e^{tH/2}>6^d t^d (3^d K/\kappa)$. This finite search terminates by $H>0$. At any slope satisfying (1), the second inequality of (3) at width $t$ now gives $|A_t(\beta)+zA_t(\beta)|<Y_t^2$. Hence $z$ is a quotient of two nonzero differences of width $t$. For $m\ge t$ the exact partition transfer proves the stated prime-field test. Conversely, at a base with one slope satisfying (1), every ratio of nonzero differences read at a prescribed fixed width $t_0\le m$ has bounded expansion at width $m$. Its native height is at most $V_{t_0}$ by its signed representatives and their common fractional ideal $D^{1-t_0}$. Equations (2) and (3) bound its doubling ratio by $6^d V_{t_0}/\kappa$.

The theorem also gives an effective $\delta_K>0$ with $|A_m(y)|\ge e^{\delta_K m}$ under (1): take half the minimum of $\log M(P)$ on the nonempty finite base list and apply (2) for all large $m$. This conclusion assumes a fixed bound on the mixed doubling ratio. It leaves open sequences where that ratio and the field degrees both diverge.
